"""Step by step, what v0.2.9 changes in the BeatAML cross-validation of the read evidence (30 donor-fold seeds, missense scan on, the shipped grade; donor bootstrap for seed 0).

  A  v0.2.8 as shipped: its evidence, every site only one donor carries hidden from that donor, a category needs two training carriers in a fold   (the code of v0.2.8)
  D  = A with the carrier gate of v0.2.9 (a category the final fit rates is rated in every fold)                                                    -> measurement only
  B  = D with the single-donor sites that two or more public patients share left visible                                       -> the measurement, and a little the app's ratios
  C  = B with the new evidence (12 public alleles and the FLT3 I836 deletion in the catalogue)                                                      -> what the app gains

Only A -> C is a difference in what the app finds; D and B make the cross-validation closer to what the app does (B also moves the ratios of the hotspot categories a little: the last block of the output splits it). The numbers are in README.md (section "Public alleles, the FLT3 I836 deletion
and the carrier gate") and in the accuracy plan (section 12).

usage: python ablation_v029.py --old-repo <checkout of v0.2.8> --old-evidence <beataml evidence of v0.2.8> --new-evidence <beataml evidence of this catalogue>
                               --data <scripts/accuracy_audit/data> [--seeds 30] [--out ablation.json]
(the evidence tables are made by collect_evidence.py from the per-BAM files, step 4 of "Rebuilding it"; the old checkout is read for its fit_rates.py only)
"""
import argparse
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = ("cat", "sid", "donor", "p", "y", "source", "status", "abstained", "alt", "vaf", "ms", "site")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old-repo", required=True)
    ap.add_argument("--old-evidence", required=True)
    ap.add_argument("--new-evidence", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--seeds", type=int, default=30)
    ap.add_argument("--resamples", type=int, default=2000)
    ap.add_argument("--out", default="ablation.json")
    a = ap.parse_args()

    old = load("fit_old", os.path.join(a.old_repo, "scripts", "rna_reads", "fit_rates.py"))
    new = load("fit_new", os.path.join(HERE, "fit_rates.py"))
    ev_old, ev_new = old.read_evidence(a.old_evidence), new.read_evidence(a.new_evidence)

    def table(module, evidence):
        return [dict(zip(KEYS, r)) for r in module.expression_table(a.data, evidence)[0]]

    tables = {"A": table(old, ev_old)}
    keep = new.singleton_sites
    new.singleton_sites = lambda *args, **kw: old.singleton_sites()          # the old rule: every site only one donor carries is hidden
    tables["D"] = table(new, ev_old)
    new.singleton_sites = keep
    tables["B"] = table(new, ev_old)
    tables["C"] = table(new, ev_new)
    for v in "ABCD":
        print(v, "rows", len(tables[v]), "carriers", sum(r["y"] for r in tables[v]))
    assert len({len(t) for t in tables.values()}) == 1
    for v in "BCD":
        assert [(r["cat"], r["sid"]) for r in tables[v]] == [(r["cat"], r["sid"]) for r in tables["A"]], "row order differs"
    y = np.array([r["y"] for r in tables["A"]])
    assert all((np.array([r["y"] for r in tables[v]]) == y).all() for v in tables)

    module = {"A": old, "B": new, "C": new, "D": new}
    res = {v: [] for v in tables}
    p0 = {}
    for s in range(a.seeds):
        for v in tables:
            m = module[v]
            p = m.run_cv(tables[v], m.GRADE, s)
            res[v].append(m.headline(m.words(p, y)))
            if s == 0:
                p0[v] = np.array(p)
    print("done %d seeds" % a.seeds)

    summary = {}
    for v in "ADBC":
        summary[v] = {k: {"seed0": res[v][0][k], "mean": float(np.mean([r[k] for r in res[v]])), "min": float(np.min([r[k] for r in res[v]])), "max": float(np.max([r[k] for r in res[v]]))}
                      for k in ("likely_real", "likely_rows", "unlikely_real", "false_likely", "log_loss")}
    print("\n%-3s %-26s %-26s %-26s %-26s" % ("", "likely real (seed0; mean min-max)", "unlikely real", "false likely", "log-loss"))
    for v in "ADBC":
        s = summary[v]
        print("%-3s %4d; %6.1f %4d-%4d   %4d; %6.1f %4d-%4d   %4d; %6.1f %4d-%4d   %.4f; %.4f %.4f-%.4f" % (
            v, s["likely_real"]["seed0"], s["likely_real"]["mean"], s["likely_real"]["min"], s["likely_real"]["max"],
            s["unlikely_real"]["seed0"], s["unlikely_real"]["mean"], s["unlikely_real"]["min"], s["unlikely_real"]["max"],
            s["false_likely"]["seed0"], s["false_likely"]["mean"], s["false_likely"]["min"], s["false_likely"]["max"],
            s["log_loss"]["seed0"], s["log_loss"]["mean"], s["log_loss"]["min"], s["log_loss"]["max"]))

    steps = (("A", "D", "carrier gate"), ("D", "B", "public support of single-donor sites"), ("B", "C", "new evidence (12 alleles + I836del)"), ("A", "C", "all of v0.2.9"))
    diffs = {}
    print("\npaired differences over %d seeds (mean; min..max; seeds below/above zero):" % a.seeds)
    for x, z, name in steps:
        row = {}
        for k in ("likely_real", "unlikely_real", "false_likely", "log_loss"):
            d = [res[z][s][k] - res[x][s][k] for s in range(a.seeds)]
            row[k] = {"mean": float(np.mean(d)), "min": float(np.min(d)), "max": float(np.max(d)), "below": int(sum(1 for t in d if t < 0)), "above": int(sum(1 for t in d if t > 0))}
        diffs["%s->%s" % (x, z)] = row
        print("%s -> %s  %-38s likely %+5.1f (%+d..%+d)  unlikely %+5.1f (%+d..%+d)  false likely %+5.1f (%+d..%+d)  log-loss %+.4f (%d below zero, %d above)" % (
            x, z, name, row["likely_real"]["mean"], row["likely_real"]["min"], row["likely_real"]["max"], row["unlikely_real"]["mean"], row["unlikely_real"]["min"],
            row["unlikely_real"]["max"], row["false_likely"]["mean"], row["false_likely"]["min"], row["false_likely"]["max"], row["log_loss"]["mean"],
            row["log_loss"]["below"], row["log_loss"]["above"]))

    boot = {}
    for x, z in (("A", "C"), ("B", "C"), ("A", "D")):
        ma_, mb_ = new.donor_matrix(tables[x], p0[x], y), new.donor_matrix(tables[z], p0[z], y)
        n = ma_.shape[0]
        idx = np.random.RandomState(0).randint(0, n, size=(a.resamples, n))
        ea, eb = new.effect_metrics(ma_[idx].sum(axis=1)), new.effect_metrics(mb_[idx].sum(axis=1))
        pa_, pb_ = new.effect_metrics(ma_.sum(axis=0)), new.effect_metrics(mb_.sum(axis=0))
        out = {}
        for k in ("likely_real", "unlikely_real", "false_likely", "log_loss"):
            out[k] = {"value": float(pb_[k] - pa_[k]), "ci95": [float(t) for t in np.percentile(eb[k] - ea[k], [2.5, 97.5])]}
        boot["%s->%s" % (x, z)] = out
        print("bootstrap %s -> %s (seed 0, %d donors): " % (x, z, n) + "; ".join("%s %+.4g [%+.4g, %+.4g]" % (k, v["value"], v["ci95"][0], v["ci95"][1]) for k, v in out.items()))

    print("\nper category, A -> C (seed 0): likely real, unlikely real, false likely")
    pa_, pc_ = p0["A"], p0["C"]
    moved = []
    for c in sorted({r["cat"] for r in tables["A"]}):
        ix = [i for i, r in enumerate(tables["A"]) if r["cat"] == c]

        def counts(p):
            likely = [i for i in ix if p[i] >= new.LIKELY]
            unlikely = [i for i in ix if p[i] < new.POSSIBLE]
            return (sum(1 for i in likely if y[i]), sum(1 for i in unlikely if y[i]), sum(1 for i in likely if not y[i]))
        before, after = counts(pa_), counts(pc_)
        if before != after:
            moved.append((c, before, after))
            print("  %-26s %s -> %s" % (c, before, after))

    # Public support (D -> B) in two parts: the ratios fitted with the sites visible, rows scored as before (what the app's own fit changes), and the rows counted with
    # the sites visible, ratios fitted as before (the measurement). The two parts do not add up exactly.
    grade = new.GRADE
    td, tb = tables["D"], tables["B"]
    part = {"fit_visible": [], "test_visible": []}
    for s in range(a.seeds):
        new.set_states(td, grade)
        new.set_states(tb, grade)
        new.cross_fit(td, grade, s)
        new.cross_fit(tb, grade, s)
        rate_d, rate_b = [r["rate"] for r in td], [r["rate"] for r in tb]
        for r, rb in zip(td, rate_b):
            r["rate"] = rb
        part["fit_visible"].append(new.headline(new.words(new.after(td), y)))
        for r, rd in zip(td, rate_d):
            r["rate"] = rd
        for r, rd in zip(tb, rate_d):
            r["rate"] = rd
        part["test_visible"].append(new.headline(new.words(new.after(tb), y)))
    split = {}
    print("\npublic support in two parts, difference to D (mean over %d seeds):" % a.seeds)
    for name, label in (("fit_visible", "ratios fitted with the sites visible (the app's fit)"), ("test_visible", "rows counted with the sites visible (the measurement)")):
        split[name] = {k: float(np.mean([r[k] for r in part[name]]) - np.mean([r[k] for r in res["D"]])) for k in ("likely_real", "unlikely_real", "false_likely", "log_loss")}
        print("  %-58s likely %+.1f  unlikely %+.1f  false likely %+.1f  log-loss %+.4f" % (label, split[name]["likely_real"], split[name]["unlikely_real"], split[name]["false_likely"], split[name]["log_loss"]))

    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "differences": diffs, "bootstrap": boot, "moved": moved, "public_support_parts": split, "seeds": a.seeds}, fh, indent=1)
    print("written", a.out)


if __name__ == "__main__":
    main()
