#!/usr/bin/env python3
"""Diff two run_cases.py outputs and say whether the newer one regressed.

  py -3.12 compare.py regression_baseline.json regression_working.json
  py -3.12 compare.py OLD NEW --allow allowed_changes.json --only 01* 07* --show-same --json diff.json

Every key output of every case is flattened to a dotted path (mutations.NPM1_exon12_frameshift.calibrated_probability,
survival.p2y, gate.call, ...) and each path is classified:

  SAME           identical (numbers within the tolerance: |a-b| <= tol or relative difference <= tol, default 1e-6)
  CHANGED        present in both, value differs (a "numeric" change when both are numbers, otherwise a "text" change)
  NEW-FIELD      only in the new file, or null in the old file and filled in the new one
  REMOVED-FIELD  only in the old file, or filled in the old file and null in the new one
                 (lists of plain values, e.g. warnings or the report's top-level keys, are compared as sets, one path per item)

The exit code is 1 when, after the allow-list, there is any
  * REMOVED-FIELD,
  * numeric CHANGED,
  * text CHANGED on a safety-relevant path (status, gate call, mutation call/confidence/grade, ELN, risk group,
    emergency / urgent flags, availability flags; see CRITICAL_TEXT) - or on any text path with --fail-on-text-change,
  * case present in the old file but missing from the new one, or a case that ran before and now fails.
NEW-FIELD never fails. Runtime differences are printed but never fail.

allowed_changes.json (starts empty; the lead fills it):
  {"allowed": [ {"case": "01*", "path": "survival.*", "kinds": ["CHANGED"], "reason": "why this is expected"} ]}
"case" and "path" are fnmatch globs ("*" matches dots too; case defaults to "*"); "kinds" defaults to ["CHANGED"] and may also
list "REMOVED-FIELD" or "NEW-FIELD". An allowed difference is still printed, marked ALLOWED, and does not fail the run.
"""
from __future__ import annotations

import argparse
import fnmatch
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SAME, CHANGED, NEW, REMOVED = "SAME", "CHANGED", "NEW-FIELD", "REMOVED-FIELD"

CRITICAL_TEXT = [re.compile(p) for p in (
    r"(^|\.)status$", r"^gate\.call$", r"^specimen_class$", r"^mode$",
    r"^mutations\.[^.]+\.(call|confidence|evidence_grade|supplied_truth)$",
    r"risk_group$", r"^flags\.(emergency|urgent_confirm|sequencing_emergency_apl|suspected_apl_rna)",
    r"^eln\.(supplied|hint|hint_definite|hint_emergency|hint_provisional_tier)$",
    r"\.(available|gated|abstained)$", r"^gate\.available$", r"^fusion_signatures\.per_fusion\.[^.]+\.call$",
    r"^sequencing\.(n_variants|n_fusions)$", r"^ingest\.(unrecognized_mutations|mutations_supplied)",
)]
PLAIN = (str, int, float, bool, type(None))


# --------------------------------------------------------------------------- flatten
def is_plain_list(x):
    return isinstance(x, list) and all(isinstance(i, PLAIN) for i in x)


def flatten(o, prefix="", out=None):
    out = {} if out is None else out
    if isinstance(o, dict):
        if not o:
            out[prefix] = "<empty object>"
        for k, v in o.items():
            flatten(v, "%s.%s" % (prefix, k) if prefix else str(k), out)
    elif is_plain_list(o):                         # set semantics: one path per item
        if not o:
            out[prefix + "[]"] = "<empty list>"
        for i in o:
            out["%s[%s]" % (prefix, i)] = True
    elif isinstance(o, list):
        for i, v in enumerate(o):
            flatten(v, "%s[%d]" % (prefix, i), out)
    else:
        out[prefix] = o
    return out


def isnum(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def equal(a, b, tol):
    if isnum(a) and isnum(b):
        if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
            return True
        return math.isclose(a, b, rel_tol=tol, abs_tol=tol)
    return a == b


def fmt(v):
    s = json.dumps(v, ensure_ascii=False) if not isinstance(v, str) else repr(v)
    return s if len(s) <= 110 else s[:107] + "..."


# --------------------------------------------------------------------------- diff
def diff_case(old: dict, new: dict, tol: float):
    """Yield (path, kind, subtype, old_value, new_value) for every path in either side (SAME included)."""
    fo, fn = flatten(old), flatten(new)
    for p in sorted(set(fo) | set(fn)):
        in_o, in_n = p in fo, p in fn
        if in_o and in_n:
            a, b = fo[p], fn[p]
            if equal(a, b, tol):
                yield p, SAME, None, a, b
            elif a is None and b is not None:
                yield p, NEW, "was null", a, b
            elif a is not None and b is None:
                yield p, REMOVED, "now null", a, b
            else:
                yield p, CHANGED, ("numeric" if isnum(a) and isnum(b) else "text"), a, b
        elif in_n:
            yield p, NEW, None, None, fn[p]
        else:
            yield p, REMOVED, None, fo[p], None


def load_allow(path):
    if not path or not Path(path).exists():
        return []
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    return d.get("allowed", []) if isinstance(d, dict) else list(d)


def allowed_by(rules, case, path, kind):
    for r in rules:
        if not fnmatch.fnmatchcase(case, r.get("case", "*")):
            continue
        if not fnmatch.fnmatchcase(path, r.get("path", "*")):
            continue
        if kind not in r.get("kinds", [CHANGED]):
            continue
        return r
    return None


def is_failing(path, kind, subtype, fail_on_text):
    if kind == REMOVED:
        return True
    if kind == CHANGED:
        if subtype == "numeric":
            return True
        return fail_on_text or any(rx.search(path) for rx in CRITICAL_TEXT)
    return False


# --------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("old", help="run_cases.py output of the reference (baseline) run")
    ap.add_argument("new", help="run_cases.py output of the run under test")
    ap.add_argument("--allow", default=str(HERE / "allowed_changes.json"), help="allow-list (default: allowed_changes.json next to this script)")
    ap.add_argument("--tol", type=float, default=1e-6, help="numeric tolerance (absolute or relative), default 1e-6")
    ap.add_argument("--only", nargs="*", default=None, help="only these case ids (globs)")
    ap.add_argument("--show-same", action="store_true", help="also list SAME paths")
    ap.add_argument("--fail-on-text-change", action="store_true", help="every text CHANGED fails, not only the safety-relevant ones")
    ap.add_argument("--json", default=None, help="write the full diff to this file")
    a = ap.parse_args(argv)

    old = json.loads(Path(a.old).read_text(encoding="utf-8"))
    new = json.loads(Path(a.new).read_text(encoding="utf-8"))
    rules = load_allow(a.allow)
    om, nm = old.get("meta", {}), new.get("meta", {})
    print("OLD: %s  (%s, head %s, %s dirty files)" % (a.old, om.get("label"), str(om.get("git_head"))[:9], om.get("git_dirty_files")))
    print("NEW: %s  (%s, head %s, %s dirty files)" % (a.new, nm.get("label"), str(nm.get("git_head"))[:9], nm.get("git_dirty_files")))
    print("tolerance %g, %d allow-list rule(s)\n" % (a.tol, len(rules)))

    ids = sorted(set(old["cases"]) | set(new["cases"]))
    if a.only:
        ids = [i for i in ids if any(fnmatch.fnmatchcase(i, p) for p in a.only)]
    totals = {SAME: 0, CHANGED: 0, NEW: 0, REMOVED: 0, "ALLOWED": 0, "FAILING": 0}
    summary_rows, full = [], {}
    fail_cases = []
    for cid in ids:
        o, n = old["cases"].get(cid), new["cases"].get(cid)
        if o is None:
            print("== %s: only in NEW (not compared)\n" % cid)
            summary_rows.append((cid, "new case", "", "", "", "", ""))
            continue
        if n is None:
            print("== %s: MISSING from NEW   [FAIL]\n" % cid)
            totals["FAILING"] += 1
            fail_cases.append(cid)
            summary_rows.append((cid, "MISSING", "", "", "", "", ""))
            continue
        ro, rn = o.get("runtime_s"), n.get("runtime_s")
        so, sn = o["key"]["status"], n["key"]["status"]
        print("== %s   status %s -> %s   runtime %ss -> %ss" % (cid, so, sn, ro, rn))
        counts = {SAME: 0, CHANGED: 0, NEW: 0, REMOVED: 0, "ALLOWED": 0, "FAILING": 0}
        rows = []
        for path, kind, sub, va, vb in diff_case(o["key"], n["key"], a.tol):
            counts[kind] += 1
            if kind == SAME:
                if a.show_same:
                    print("  SAME           %s = %s" % (path, fmt(va)))
                continue
            rule = allowed_by(rules, cid, path, kind)
            fails = is_failing(path, kind, sub, a.fail_on_text_change) and not rule
            if rule:
                counts["ALLOWED"] += 1
            if fails:
                counts["FAILING"] += 1
            tag = "ALLOWED " if rule else ("FAIL    " if fails else "        ")
            if kind == CHANGED:
                delta = ""
                if sub == "numeric":
                    delta = "  (delta %+.6g)" % (vb - va)
                print("  %s%-14s %s: %s -> %s%s%s" % (tag, kind, path, fmt(va), fmt(vb), delta, "" if sub == "numeric" else "  [text]"))
            elif kind == NEW:
                print("  %s%-14s %s = %s%s" % (tag, kind, path, fmt(vb), "  (%s)" % sub if sub else ""))
            else:
                print("  %s%-14s %s (was %s)%s" % (tag, kind, path, fmt(va), "  (%s)" % sub if sub else ""))
            rows.append({"path": path, "kind": kind, "subtype": sub, "old": va, "new": vb, "allowed": bool(rule), "failing": fails,
                         "allow_reason": (rule or {}).get("reason")})
        print("   -> %d SAME, %d CHANGED, %d NEW-FIELD, %d REMOVED-FIELD, %d allowed, %d failing\n" % (
            counts[SAME], counts[CHANGED], counts[NEW], counts[REMOVED], counts["ALLOWED"], counts["FAILING"]))
        for k in totals:
            totals[k] += counts[k]
        if counts["FAILING"]:
            fail_cases.append(cid)
        full[cid] = {"counts": counts, "differences": rows, "runtime_s": [ro, rn], "status": [so, sn]}
        summary_rows.append((cid, "%s>%s" % (so, sn), counts[SAME], counts[CHANGED], counts[NEW], counts[REMOVED], counts["FAILING"]))

    print("=" * 78)
    print("%-44s %-11s %5s %5s %5s %5s %5s" % ("case", "status", "same", "chg", "new", "rem", "FAIL"))
    for r in summary_rows:
        print("%-44s %-11s %5s %5s %5s %5s %5s" % r)
    print("-" * 78)
    print("TOTAL: %d SAME, %d CHANGED, %d NEW-FIELD, %d REMOVED-FIELD; %d allowed by the allow-list; %d FAILING" % (
        totals[SAME], totals[CHANGED], totals[NEW], totals[REMOVED], totals["ALLOWED"], totals["FAILING"]))
    if a.json:
        Path(a.json).write_text(json.dumps({"old": a.old, "new": a.new, "tolerance": a.tol, "totals": totals, "cases": full}, indent=1, default=str), encoding="utf-8")
    if totals["FAILING"]:
        print("RESULT: FAIL (%d case(s): %s)" % (len(fail_cases), ", ".join(fail_cases)))
        return 1
    print("RESULT: PASS (no removed field, no unallowed numeric or safety-relevant change)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
