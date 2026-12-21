"""Round 2, test 1: would training the fusion signatures on adults AND children (and a bigger gene panel) beat the shipped, BeatAML-only recipe?
Leave-one-cohort-out over BeatAML, TCGA-LAML, TARGET-AML and FIMM, on the 17,912 genes the four files share (build_ext.py).
For each held-out cohort H, 'multi' trains on the other three only (features, reference median, standardisation, Platt calibration and the cut-off all
come from them) and scores H; 'BA-only' is the shipped recipe (BeatAML only) scored on H, and for BeatAML itself 5-fold donor-grouped cross-validation.
Gene panels: shipped (the shipped panel as far as the shared genes allow), runx1t1 (that plus RUNX1T1), top4000 / top8000 (the genes whose rank varies most
in the training cohorts, plus the curated fusion genes).  VARIANTS=shipped,runx1t1,top4000,top8000 (default), C=0.02, CW=balanced."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from joblib import Parallel, delayed
import round2_lib as R
from round2_lib import NAMES, ORDER

C = float(os.environ.get("C", "0.02")); CW = os.environ.get("CW", "balanced")
VARIANTS = os.environ.get("VARIANTS", "shipped,runx1t1,top4000,top8000").split(",")
CUT = {"t15_17": 0.45, "complex_or_del7": 0.55}                      # version 2's cut-offs, which this comparison was designed with: 45% for the urgent APL screen, 55% complex, 50% the rest (version 3 puts complex at 20%)


def make_panel(variant, cs, train):
    if variant == "shipped": return R.Panel(R.shipped_idx())
    if variant == "runx1t1": return R.Panel(R.shipped_idx(["RUNX1T1"]))
    if variant.startswith("top"): return R.Panel(R.topvar_idx(cs, train, int(variant[3:])))
    raise SystemExit("unknown variant " + variant)


def baseline(pre, panel, te, j):
    return R.ba_cv(pre, panel, j, C, CW) if te == "BeatAML" else R.fit_predict(pre, panel, ["BeatAML"], te, j, C, CW)


def run(variant, cs):
    res = {}
    for te in ORDER:
        train = [n for n in ORDER if n != te]
        panel = make_panel(variant, cs, train)
        pre = R.precompute(cs, panel)
        jobs = [j for j in range(5) if not (te == "TARGET-AML" and j == 0)]            # TARGET-AML has no APL
        multi = Parallel(n_jobs=len(jobs), backend="threading")(delayed(R.fit_predict)(pre, panel, train, te, j, C, CW) for j in jobs)
        base = Parallel(n_jobs=len(jobs), backend="threading")(delayed(baseline)(pre, panel, te, j) for j in jobs)
        for j, m, b in zip(jobs, multi, base):
            cat = NAMES[j]; y = cs[te]["fus"][:, j]; ok = np.isfinite(y)
            if y[ok].sum() == 0: continue
            for tag, (p, ythr) in (("multi", m), ("BA_only", b)):
                res.setdefault(te, {}).setdefault(cat, {})[tag] = dict(at_cut=R.metrics(y[ok], p[ok], CUT.get(cat, 0.5)), at_youden=R.metrics(y[ok], p[ok], ythr), youden_thr=ythr)
        print("  %s | held out %s | panel %d genes" % (variant, te, panel.n), flush=True)
    return res


if __name__ == "__main__":
    t0 = time.time(); cs = R.load_all()
    print("\n".join(R.summary(c) for c in cs.values()), flush=True)
    allres = {v: run(v, cs) for v in VARIANTS}
    json.dump(allres, open(os.path.join(R.D, "exp20_loco.json"), "w"), indent=1)
    f = lambda m: "rec %5.1f%% prec %5s FP %4d | bal %5.1f%% AUROC %.3f" % (100 * m["recall"], ("%5.1f%%" % (100 * m["precision"])) if m["tp"] + m["fp"] else "  -  ", m["fp"], 100 * m["bal"], m["auroc"])
    for v in VARIANTS:
        print("\n== panel '%s', C=%s, %s: held-out cohort, signature | shipped recipe (BeatAML only) | trained on the other cohorts | at the shipped cut-offs" % (v, C, CW))
        for te in ORDER:
            for cat in NAMES:
                r = allres[v].get(te, {}).get(cat)
                if r: print("%-10s %-16s n=%4d pos=%3d | BA-only: %s | multi: %s" % (te, cat, r["multi"]["at_cut"]["n"], r["multi"]["at_cut"]["pos"], f(r["BA_only"]["at_cut"]), f(r["multi"]["at_cut"])))
    print("\n== compact view: AUROC | recall/precision at the shipped cut-off | recall/precision at the balanced-accuracy cut-off of the training cohorts (multi, %s)" % ", ".join(VARIANTS))
    for cat in NAMES:
        print("\n" + cat)
        for te in ORDER:
            line = []
            for v in VARIANTS:
                r = allres[v].get(te, {}).get(cat)
                if not r: continue
                a, b = r["multi"]["at_cut"], r["multi"]["at_youden"]
                line.append("%-8s %.3f | %3.0f/%3.0f | %3.0f/%3.0f" % (v, a["auroc"], 100 * a["recall"], 100 * (a["precision"] if a["tp"] + a["fp"] else float("nan")), 100 * b["recall"], 100 * (b["precision"] if b["tp"] + b["fp"] else float("nan"))))
            if line: print("  %-10s n_pos=%3d   %s" % (te, a["pos"], "   ".join(line)))
    print("done %.0fs" % (time.time() - t0))
