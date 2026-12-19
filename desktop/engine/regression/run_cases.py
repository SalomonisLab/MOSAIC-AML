#!/usr/bin/env python3
"""Run the MOSAIC-AML hand-test cases through mosaic_engine.py and save the KEY outputs as one compact JSON.

  py -3.12 run_cases.py --engine <path-to>\\mosaic_engine.py --label baseline --out regression_baseline.json
  py -3.12 run_cases.py --engine ..\\mosaic_engine.py --label working --out regression_working.json
  py -3.12 compare.py regression_baseline.json regression_working.json

The case folders (MOSAIC-test-inputs, one folder per case with a case.json) are not part of the repository;
point at them with --cases or the MOSAIC_TEST_INPUTS environment variable.

What is recorded per case (see extract_key): status and runtime; the control-gate call and score; every QC-like field;
all 50 mutation calls with probability, calibrated probability, evidence grade; ELN fields; survival risk group and
1/2/5-year probabilities (both survival models); complete-remission probability; the top 5 drugs of each tier; the
urgent/emergency flags; warnings; sequencing-file results; the set of top-level report keys.

The engine is run exactly the way the desktop app runs it (flags as --name=value, PYTHONNOUSERSITE=1, an absolute
--out-root). MOSAIC_PIPELINE is set from the engine's own repository so a baseline worktree can never read the
pipeline of another checkout. Cases run one after another (the numbers are deterministic; timings are not, because
other work on the same machine changes them).
"""
from __future__ import annotations

import argparse
import datetime
import fnmatch
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_ENGINE = HERE.parent / "mosaic_engine.py"
DEFAULT_CASES = Path(os.environ.get("MOSAIC_TEST_INPUTS", str(Path.home() / "Downloads" / "MOSAIC-test-inputs")))
STRONG_AUC, MODERATE_AUC = 0.90, 0.75          # same thresholds as pipeline/amlmm/therapy.py evidence_grade
SCHEMA = 1


# --------------------------------------------------------------------------- small helpers
def g(d, *path, default=None):
    """Safe nested get through dicts."""
    for p in path:
        if isinstance(d, dict) and p in d:
            d = d[p]
        else:
            return default
    return d


def num(x):
    return x if isinstance(x, (int, float)) and not isinstance(x, bool) else None


def short(s, n=240):
    if s is None:
        return None
    s = str(s)
    return s if len(s) <= n else s[: n - 1] + "…"


def compact(o, depth=4, maxlen=240):
    """Trim an arbitrary JSON value so it stays small and diff-able."""
    if isinstance(o, dict):
        if depth <= 0:
            return "{...%d keys}" % len(o)
        return {str(k): compact(v, depth - 1, maxlen) for k, v in o.items()}
    if isinstance(o, list):
        if depth <= 0:
            return "[...%d items]" % len(o)
        return [compact(v, depth - 1, maxlen) for v in o[:30]]
    if isinstance(o, str):
        return short(o, maxlen)
    return o


def eff_auc(p):
    """Copy of therapy._eff_auc_with_source: the AUROC a call's evidence grade is based on."""
    if p.get("external_auroc") is not None:
        return float(p["external_auroc"]), "external AUROC"
    if p.get("external_gene_auroc") is not None:
        eg = float(p["external_gene_auroc"])
        cv = p.get("cv_auroc")
        return (min(eg, float(cv)) if isinstance(cv, (int, float)) else eg), "external gene AUROC"
    if p.get("heldout_auc") is not None:
        return float(p["heldout_auc"]), "held-out AUROC"
    if p.get("cv_auroc") is not None:
        return float(p["cv_auroc"]), "BeatAML CV AUROC"
    return None, "unmeasured"


def grade(auc):
    if not isinstance(auc, (int, float)):
        return "unknown"
    return "strong" if auc >= STRONG_AUC else ("moderate" if auc >= MODERATE_AUC else "weak")


# --------------------------------------------------------------------------- key-output extraction
def extract_key(rep: dict, log_warnings: list[str]) -> dict:
    """The parts of patient_report.json a regression check cares about, as a stable, diff-able structure."""
    gate = rep.get("control_gate") if isinstance(rep.get("control_gate"), dict) else {}
    out: dict = {}
    out["report_top_keys"] = sorted(rep.keys())
    out["mode"] = rep.get("mode")
    out["specimen_class"] = rep.get("specimen_class")
    cons = rep.get("consensus") or {}
    out["headline"] = {"leading_hypothesis": short(cons.get("leading_hypothesis")),
                       "overall_confidence": short(cons.get("overall_confidence")),
                       "leading_confirmed_by_genetics": cons.get("leading_confirmed_by_genetics")}

    # ---- control gate
    out["gate"] = {
        "available": gate.get("available"), "call": gate.get("call"), "p_diseased": num(gate.get("p_diseased")),
        "thresholds": gate.get("thresholds"), "modality": gate.get("modality"),
        "progenitor_enriched_warning": short(gate.get("progenitor_enriched_warning")),
        "chip_warning": short(gate.get("chip_warning")),
        "interpretation": short(gate.get("interpretation")),
        "signatures": gate.get("signatures"),
    }

    # ---- QC-like fields, whatever they are called (new fields show up as NEW-FIELD in compare)
    qc: dict = {}
    for k, v in rep.items():
        if re.search(r"qc|quality|marrow_rna|not_marrow", k, re.I):
            qc["report." + k] = compact(v)
    for k, v in gate.items():
        if re.search(r"qc|quality|marrow|coverage|library|reference_mismatch|ood", k, re.I):
            qc["control_gate." + k] = compact(v)
    for sect in ("ingest", "provenance", "mutation_caller", "survival", "drug_response"):
        d = rep.get(sect)
        if isinstance(d, dict):
            for k, v in d.items():
                if re.search(r"qc|quality|marrow_rna|not_marrow|library_size|reference_mismatch|zero_fraction|detected_genes", k, re.I):
                    qc[sect + "." + k] = compact(v)
    dp = g(rep, "drug_response", "patient", default={}) or {}
    qc["genes_shared_with_model"] = dp.get("genes_shared_with_model")
    qc["ood_distance"] = num(dp.get("ood_distance"))
    qc["ood_percentile"] = num(dp.get("ood_percentile"))
    qc["survival.genes_matched"] = g(rep, "survival", "genes_matched")
    qc["survival.gene_coverage_warning"] = short(g(rep, "survival", "gene_coverage_warning"))
    qc["gene_overlap_fusion_caller"] = num(g(rep, "bulk_fusion_predictions", "gene_overlap"))
    out["qc"] = qc

    # ---- ingest
    ing = rep.get("ingest") or {}
    out["ingest"] = {
        "input_kind": ing.get("input_kind"), "bulk_column": ing.get("bulk_column"),
        "bulk_columns_available": ing.get("bulk_columns_available"),
        "bulk_scale_detected": ing.get("bulk_scale_detected"), "n_genes": ing.get("n_genes"),
        "mutations_supplied": ing.get("mutations_supplied"), "unrecognized_mutations": ing.get("unrecognized_mutations"),
        "bulk_multi_sample_warning": short(ing.get("bulk_multi_sample_warning")),
        "composition_n_cells": g(ing, "composition_quality", "n_cells"),
    }
    out["clinical_supplied"] = rep.get("clinical_supplied")

    # ---- mutation calls: ALL of them, keyed by category
    tp = {t.get("driver"): t for t in (rep.get("treatment_panel") or []) if isinstance(t, dict)}
    muts = {}
    for p in rep.get("mutation_predictions") or []:
        a, src = eff_auc(p)
        m = p.get("mutation")
        muts[m] = {
            "call": p.get("call"), "confidence": p.get("confidence"),
            "probability": num(p.get("probability")), "calibrated_probability": num(p.get("calibrated_probability")),
            "cohort_percentile": num(p.get("cohort_percentile")),
            "evidence_grade": p.get("evidence_grade") or grade(a), "auroc_used": a, "auroc_source": src,
            "panel_evidence": g(tp, m, "evidence"), "supplied_truth": p.get("supplied_truth"),
        }
    out["mutations"] = muts
    present = sorted(m for m, v in muts.items() if v["call"] == "present")
    confident = sorted(m for m, v in muts.items() if v["call"] == "present" and v["confidence"] == "ok")
    out["mutation_summary"] = {"n_categories": len(muts), "present": present, "confident_present": confident,
                               "caller_mode": g(rep, "mutation_caller", "mode"), "gated": g(rep, "mutation_caller", "gated")}
    out["treatment_panel"] = {d: {"evidence": t.get("evidence"), "predicted": t.get("predicted"), "match": t.get("match")}
                              for d, t in tp.items()}
    out["tests_panel"] = sorted(str(t.get("test")) for t in (rep.get("tests_panel") or []) if isinstance(t, dict))

    # ---- fusion signatures (expression caller)
    bf = rep.get("bulk_fusion_predictions") or {}
    out["fusion_signatures"] = {
        "available": bf.get("available"), "called": sorted(bf.get("called_fusions") or []), "suspected_apl": bf.get("suspected_apl"),
        "per_fusion": {p.get("fusion"): {"call": p.get("call"), "calibrated_probability": num(p.get("calibrated_probability"))}
                       for p in (bf.get("predictions") or []) if isinstance(p, dict)},
    }

    # ---- sequencing files
    seq = rep.get("sequencing_ingest") or {}
    eh = seq.get("eln_2022_hint") if isinstance(seq.get("eln_2022_hint"), dict) else {}
    out["sequencing"] = {
        "present": bool(seq),
        "n_variants": seq.get("n_variants"), "n_fusions": seq.get("n_fusions"),
        "variants": {"%s|%s|%s" % (v.get("gene"), v.get("token"), v.get("hgvsp")): {"vaf": num(v.get("vaf")), "dp": v.get("dp"), "clonality": v.get("clonality")}
                     for v in (seq.get("variants") or []) if isinstance(v, dict)},
        "fusions": {"%s|%s" % (f.get("fusion"), f.get("caller")): {"support_reads": f.get("support_reads"), "confidence": f.get("confidence"),
                                                                    "emergency": f.get("emergency"), "low_confidence_urgent_confirm": f.get("low_confidence_urgent_confirm")}
                    for f in (seq.get("fusions") or []) if isinstance(f, dict)},
    }
    out["eln"] = {
        "supplied": g(rep, "clinical_supplied", "eln"),
        "hint": eh.get("eln_2022"), "hint_definite": eh.get("definite"), "hint_emergency": eh.get("emergency"),
        "hint_provisional_tier": eh.get("provisional_tier"), "hint_reasons": [short(r, 200) for r in (eh.get("reasons") or [])],
        "survival_eln_supplied": g(rep, "survival", "eln_supplied"),
    }

    # ---- survival (both models), complete remission, drugs
    s = rep.get("survival") or {}
    sp = s.get("survival_probability") or {}
    out["survival"] = {
        "available": s.get("available"), "arm": s.get("arm"), "risk_group": s.get("risk_group"),
        "risk_percentile": num(s.get("risk_percentile")), "risk_score": num(s.get("risk_score")),
        "p1y": num(sp.get("1y")), "p2y": num(sp.get("2y")), "p5y": num(sp.get("5y")),
        "median_survival_years": num(s.get("median_survival_years")),
        "reason": short(s.get("reason")), "gated": s.get("gated"),
    }
    cs = rep.get("cohort_survival") or {}
    csp = cs.get("survival_probability") or {}
    out["cohort_survival"] = {
        "available": cs.get("available"), "risk_group": cs.get("risk_group"), "risk_percentile": num(cs.get("risk_percentile")),
        "p1y": num(csp.get("1y")), "p2y": num(csp.get("2y")), "p5y": num(csp.get("5y")), "reason": short(cs.get("reason")),
    }
    tr = rep.get("treatment_response")
    tr = tr if isinstance(tr, list) else ([tr] if tr else [])
    out["cr"] = {str(t.get("name")): {"available": t.get("available"), "probability": num(t.get("probability")),
                                      "score_percentile": num(t.get("score_percentile")), "abstained": t.get("abstained"),
                                      "reason": short(t.get("reason"), 120)}
                 for t in tr if isinstance(t, dict)}
    dr = rep.get("drug_response") or {}
    tiers = {}
    for tier, lst in (dr.get("top_by_tier") or {}).items():
        tiers[tier] = {str(i + 1): {"inhibitor": d.get("inhibitor"), "utility": num(d.get("utility")), "prob_sensitive": num(d.get("prob_sensitive"))}
                       for i, d in enumerate((lst or [])[:5]) if isinstance(d, dict)}
    out["drugs"] = {"available": dr.get("available"), "n_reported": dr.get("n_drugs_reported"), "reason": short(dr.get("reason")),
                    "gated": dr.get("gated"), "top5_by_tier": tiers}

    # ---- urgent / emergency flags
    same_day = [t for t in out["tests_panel"] if re.search(r"same[- ]day|urgent", t, re.I)]
    out["flags"] = {
        "emergency_alert": short(cons.get("emergency_alert"), 200), "emergency": bool(cons.get("emergency_alert")),
        "urgent_confirm_alert": short(cons.get("urgent_confirm_alert"), 200), "urgent_confirm": bool(cons.get("urgent_confirm_alert")),
        "sequencing_emergency_apl": seq.get("emergency_apl"), "suspected_apl_rna": bf.get("suspected_apl"),
        "same_day_tests": same_day,
    }

    # ---- warnings (text), de-duplicated
    w = set()
    for text in (ing.get("bulk_multi_sample_warning"), gate.get("progenitor_enriched_warning"), gate.get("chip_warning"),
                 g(rep, "survival", "gene_coverage_warning"), g(rep, "drug_response", "model_b_warning")):
        if text:
            w.add(short(text, 300))
    for lw in log_warnings:
        w.add("log: " + short(lw, 300))
    out["warnings"] = sorted(w)
    return out


# --------------------------------------------------------------------------- expectations (informational)
def check_expectations(expect: dict, key: dict, status: str) -> list[dict]:
    """Compare the run with the case's own 'a correct result looks like' list. Informational: never changes the exit code."""
    res = []

    def add(name, ok, detail=""):
        res.append({"check": name, "pass": bool(ok), "detail": detail})

    errored = status != "ok"
    if "error" in expect:
        add("error==%s" % expect["error"], errored == bool(expect["error"]), "status=%s" % status)
    if errored:
        for k in expect:
            if k != "error":
                add(k, False, "run did not finish (status=%s)" % status)
        return res
    gate_call = key["gate"].get("call")
    if "gate_call" in expect:
        add("gate_call==%s" % expect["gate_call"], gate_call == expect["gate_call"], "got %s" % gate_call)
    if "gate_call_not" in expect:
        add("gate_call!=%s" % expect["gate_call_not"], gate_call != expect["gate_call_not"], "got %s" % gate_call)
    if expect.get("no_emergency"):
        add("no emergency banner", not key["flags"]["emergency"] and not key["flags"]["sequencing_emergency_apl"])
    if expect.get("urgent_confirm_required"):
        add("urgent-confirm alert present", key["flags"]["urgent_confirm"] or bool(key["flags"]["same_day_tests"]))
    if "eln_not_prefix" in expect:
        vals = [key["eln"].get("supplied"), key["eln"].get("hint")]
        bad = [v for v in vals if isinstance(v, str) and v.startswith(expect["eln_not_prefix"])]
        add("ELN not %s" % expect["eln_not_prefix"], not bad, "supplied=%r hint=%r" % tuple(vals))
    if expect.get("unrecognized_empty"):
        add("no unrecognized mutation tokens", not key["ingest"].get("unrecognized_mutations"), str(key["ingest"].get("unrecognized_mutations")))
    for tok in expect.get("unrecognized_includes", []):
        add("token %r reported as unrecognized" % tok, tok in (key["ingest"].get("unrecognized_mutations") or []))
    if "min_sequenced_variants" in expect:
        add("sequenced variants >= %d" % expect["min_sequenced_variants"], (key["sequencing"].get("n_variants") or 0) >= expect["min_sequenced_variants"],
            "n_variants=%s" % key["sequencing"].get("n_variants"))
    if expect.get("not_marrow_rna_flagged"):
        flagged = any(re.search(r"not[ _-]*(a[ _-]*)?(bone[ _-]*)?marrow|marrow[ _-]*rna|no[ _]expression|empty[ _]library", json.dumps(v), re.I)
                      for v in list(key["qc"].values()) + key["warnings"] + [key["gate"].get("interpretation")])
        qc_failed = isinstance(key["qc"].get("report.input_qc"), dict) and key["qc"]["report.input_qc"].get("status") == "fail"
        add("flagged as not marrow RNA", flagged or qc_failed, "input_qc.status=%s" % (key["qc"].get("report.input_qc") or {}).get("status") if isinstance(key["qc"].get("report.input_qc"), dict) else "")
    return res


# --------------------------------------------------------------------------- running one case
def kill_tree(pid: int):
    try:
        if sys.platform == "win32":
            subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"], capture_output=True, timeout=20)
        else:
            os.killpg(os.getpgid(pid), 9)
    except Exception:
        pass


_SCRUB: list[tuple[re.Pattern, str]] = []


def set_scrub(pairs: list[tuple[Path | str, str]]) -> None:
    """Register folders whose absolute path must not leak into recorded text (error messages, log lines): the baseline worktree
    and the working tree live in different folders, and the same failure would otherwise compare as a text change."""
    _SCRUB.clear()
    for folder, token in sorted(pairs, key=lambda t: -len(str(t[0]))):
        s = str(folder).rstrip("\\/")
        back = s.replace("/", "\\")
        for variant in sorted({s, s.replace("\\", "/"), back, back.replace("\\", "\\\\")}, key=lambda v: -len(v)):   # last one: as a Python repr shows it
            _SCRUB.append((re.compile(re.escape(variant), re.I), token))


def scrub(text):
    if not isinstance(text, str):
        return text
    for rx, token in _SCRUB:
        text = rx.sub(token, text)
    return text


def log_warning_lines(log_text: str) -> list[str]:
    """Pipeline WARN lines and Python warnings, with file paths and line numbers removed so two checkouts compare equal."""
    out = []
    for ln in scrub(log_text).splitlines():
        s = ln.strip()
        if s.startswith("WARN"):
            out.append(s)
            continue
        m = re.match(r"^.*?:\d+: ((?:\w+)?Warning: .*)$", s)
        if m:
            out.append(m.group(1))
    return sorted(set(out))


def run_case(case_dir: Path, case: dict, engine: Path, python: str, pipeline: Path, work_root: Path, timeout: int) -> dict:
    cid = case["id"]
    run_dir = work_root / cid
    if run_dir.exists():
        shutil.rmtree(run_dir, ignore_errors=True)
    args = [a.replace("{case}", str(case_dir)) for a in case["engine_args"]]
    cmd = [python, str(engine), "ingest", *args, "--out-root=%s" % work_root, "--run-id=%s" % cid]
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONNOUSERSITE="1", MOSAIC_PIPELINE=str(pipeline))
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    t0 = time.perf_counter()
    status, err, rc, events = "ok", None, None, []
    stdout = stderr = ""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", env=env,
                         cwd=str(work_root))
    try:
        stdout, stderr = p.communicate(timeout=timeout)
        rc = p.returncode
    except subprocess.TimeoutExpired:
        kill_tree(p.pid)
        try:
            stdout, stderr = p.communicate(timeout=30)
        except Exception:
            pass
        status, err, rc = "timeout", "no result after %d s; process tree killed" % timeout, None
    runtime = round(time.perf_counter() - t0, 2)
    for ln in (stdout or "").splitlines():
        try:
            events.append(json.loads(ln))
        except Exception:
            pass
    done = next((e for e in events if e.get("event") == "done"), None)
    errev = next((e for e in events if e.get("event") == "error"), None)
    if status == "ok" and (rc != 0 or errev or not done):
        status = "error"
        tail = (stderr or "").strip().splitlines()
        err = (errev or {}).get("message") or (short(tail[-1], 300) if tail else "exit code %s" % rc)
    log_text = ""
    lp = run_dir / "engine.log"
    if lp.exists():
        log_text = lp.read_text(encoding="utf-8", errors="replace")
    rep = None
    rp = run_dir / "patient_report.json"
    if status == "ok" and rp.exists():
        rep = json.loads(rp.read_text(encoding="utf-8"))
    elif status == "ok":
        status, err = "error", "engine reported done but patient_report.json is missing"
    key = {"status": status, "error_message": short(scrub(err), 400)}
    if rep is not None:
        key.update(extract_key(rep, log_warning_lines(log_text)))
    else:
        key["log_tail"] = [short(scrub(x), 200) for x in log_text.strip().splitlines()[-4:]] if log_text else []
        key["warnings"] = ["log: " + w for w in log_warning_lines(log_text)]
    stages = [e.get("stage") for e in events if e.get("event") == "progress"]
    return {"runtime_s": runtime, "exit_code": rc, "stages_seen": stages, "key": key}


# --------------------------------------------------------------------------- main
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--engine", default=str(DEFAULT_ENGINE), help="path to the mosaic_engine.py to test (baseline worktree or working tree)")
    ap.add_argument("--cases", default=str(DEFAULT_CASES), help="folder holding the case folders (default: MOSAIC-test-inputs)")
    ap.add_argument("--label", default=None, help="name stored in the output (default: baseline / working guessed from the engine path)")
    ap.add_argument("--out", default=None, help="output JSON (default regression_<label>.json next to this script)")
    ap.add_argument("--only", nargs="*", default=None, help="run only cases whose id matches one of these glob patterns (e.g. 01* 07*)")
    ap.add_argument("--timeout", type=int, default=None, help="per-case timeout in seconds (default: case.json timeout_s, 900)")
    ap.add_argument("--python", default=sys.executable, help="python used to run the engine (default: this interpreter)")
    ap.add_argument("--pipeline", default=None, help="pipeline folder (default: <engine repo>/pipeline)")
    ap.add_argument("--work-dir", default=None, help="where run folders go (default: <this folder>/_runs/<label>)")
    a = ap.parse_args(argv)

    engine = Path(a.engine).resolve()
    if not engine.exists():
        print("engine not found: %s" % engine, file=sys.stderr)
        return 2
    repo = engine.parent.parent.parent
    pipeline = Path(a.pipeline).resolve() if a.pipeline else repo / "pipeline"
    label = a.label or ("baseline" if "baseline" in str(engine).lower() else "working")
    out_path = Path(a.out).resolve() if a.out else HERE / ("regression_%s.json" % label)
    work_root = (Path(a.work_dir).resolve() if a.work_dir else HERE / "_runs" / label)
    work_root.mkdir(parents=True, exist_ok=True)
    cases_dir = Path(a.cases)
    set_scrub([(work_root, "<runs>"), (cases_dir.resolve(), "<cases>"), (repo, "<repo>"), (Path.home(), "<home>")])
    cases = []
    for d in sorted(p for p in cases_dir.iterdir() if p.is_dir() and (p / "case.json").exists()):
        c = json.loads((d / "case.json").read_text(encoding="utf-8"))
        if a.only and not any(fnmatch.fnmatch(c["id"], pat) or fnmatch.fnmatch(d.name, pat) for pat in a.only):
            continue
        cases.append((d, c))
    if not cases:
        print("no cases found in %s" % cases_dir, file=sys.stderr)
        return 2

    def git(*args):
        try:
            return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, timeout=30).stdout.strip()
        except Exception:
            return None

    meta = {
        "schema": SCHEMA, "label": label, "engine": str(engine), "pipeline": str(pipeline), "python": a.python,
        "python_version": platform.python_version(), "started": datetime.datetime.now().isoformat(timespec="seconds"),
        "git_head": git("rev-parse", "HEAD"), "git_dirty_files": len([x for x in (git("status", "--porcelain") or "").splitlines() if x.strip()]),
        "cases_dir": str(cases_dir), "host": platform.node(),
    }
    result = {"meta": meta, "cases": {}}
    print("engine %s\n%d cases -> %s\n" % (engine, len(cases), out_path))
    for d, c in cases:
        timeout = a.timeout or int(c.get("timeout_s", 900))
        print("[%s] running ..." % c["id"], end="", flush=True)
        r = run_case(d, c, engine, a.python, pipeline, work_root, timeout)
        r["title"] = c.get("title")
        r["expectations"] = check_expectations(c.get("expect", {}), r["key"], r["key"]["status"])
        if c.get("equivalent_to"):
            r["equivalent_to"] = c["equivalent_to"]
        result["cases"][c["id"]] = r
        k = r["key"]
        bad = [e["check"] for e in r["expectations"] if not e["pass"]]
        print(" %s in %.1fs  gate=%s present=%s%s" % (
            k["status"], r["runtime_s"], g(k, "gate", "call"), len(g(k, "mutation_summary", "present", default=[]) or []),
            ("  EXPECTATION FAILS: " + "; ".join(bad)) if bad else ""))
        if k["status"] != "ok":
            print("    -> %s" % k.get("error_message"))
        out_path.write_text(json.dumps(result, indent=1, ensure_ascii=False, sort_keys=False), encoding="utf-8")   # saved after every case
    # equivalence between cases that should give the same numbers (e.g. the column-picker case and case 01)
    for cid, r in result["cases"].items():
        other = result["cases"].get(r.get("equivalent_to", ""))
        if other and r["key"]["status"] == "ok" and other["key"]["status"] == "ok":
            same = all(r["key"].get(f) == other["key"].get(f) for f in ("mutations", "gate", "survival", "cohort_survival", "cr", "drugs"))
            r["equivalent_to_result"] = "identical" if same else "DIFFERENT"
            print("[%s] vs %s: %s" % (cid, r["equivalent_to"], r["equivalent_to_result"]))
    meta["finished"] = datetime.datetime.now().isoformat(timespec="seconds")
    meta["total_runtime_s"] = round(sum(r["runtime_s"] for r in result["cases"].values()), 1)
    out_path.write_text(json.dumps(result, indent=1, ensure_ascii=False), encoding="utf-8")
    print("\nsaved %s  (total %.1f s)" % (out_path, meta["total_runtime_s"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
