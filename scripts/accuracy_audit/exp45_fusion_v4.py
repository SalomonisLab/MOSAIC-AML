"""CONFIRMATORY.  Written and committed before it was run.  Fusion signatures with Leucegene added to training: does any of them meet the plan's rule?

Fixed beforehand, nothing tuned here:
  * the recipe of the shipped caller (version 3, train_fusion_pooled.py), unchanged: same genes, features, C, class weights, Platt; TARGET-AML never used for APL;
  * the only change: Leucegene (691 specimens; classes from the cell bank's cytogenetic group exactly as exp39 maps them) joins the training cohorts.
    Specimens are its cross-validation groups (no patient ids are published: 691 specimens of 656 patients);
  * the cut-off of each signature is chosen from the training rows of that copy only: the calibrated out-of-fold probability that maximizes min(recall, precision)
    (the median where several do).  The shipped caller's fixed cut-offs are reported beside it and decide nothing;
  * evidence is leave-one-cohort-out: a cohort is scored only by a copy built without it (TARGET-AML, Leucegene, TCGA-LAML).  FIMM stays external.
The plan's rule (section 6), applied as written: a signature passes when the copy without TARGET-AML scores TARGET-AML (100 or more cases and 100 or more without) with
the lower bound of the 95% Wilson interval 0.90 or more for recall AND precision, and the copy without Leucegene scores Leucegene with both point estimates 0.90 or more.
The version 3 copies are built in the same run by the same code (the training cohorts of version 3, the same cut-off rule), so the comparison changes one thing.
Disclosed: TARGET-AML has been scored by earlier copies many times (exp7, exp18, exp20); Leucegene's scores under the shipped caller were seen (exp39).
Output: results/exp45_fusion_v4.json."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy.special import expit
import round2_lib as R
from round2_lib import NAMES
import train_fusion_pooled as TP
from lib_acc import D, wilson_lower, wilson_upper

CYTO = {"t15_17": ["PML::RARA fusion"], "inv16": ["CBFB::MYH11 fusion"], "t8_21": ["RUNX1::RUNX1T1 fusion"], "kmt2a": ["KMT2A rearranged"],
        "complex_or_del7": ["Complex karyotype", "-7/del(7q) (not complex)"]}
LEFT_OUT = {"complex_or_del7": ["-5/del(5q) (not complex)"]}
NEVER = ["Other/Undetermined"]


def leucegene():
    z = np.load(os.path.join(HERE, "data", "ext_leucegene.npz"), allow_pickle=True)
    clin = pd.read_csv(os.path.join(HERE, "data", "leucegene_clin.csv"))
    ids = clin["id"].values.astype(str)
    assert list(z["ids"].astype(str)) == list(ids)
    groups = clin["cyto_group"].values.astype(str)
    fus = np.full((len(ids), len(NAMES)), np.nan)
    for j, n in enumerate(NAMES):
        ok = ~np.isin(groups, LEFT_OUT.get(n, []) + NEVER)
        fus[ok, j] = np.isin(groups[ok], CYTO[n]).astype(float)
    return dict(name="Leucegene", X=z["X"].astype(np.float32), fus=fus, groups=ids, ids=ids)


def cut_off(p, y):
    s = np.unique(p); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = p >= t; tp = int((c & (y == 1)).sum())
        score.append(min(tp / max(int(y.sum()), 1), tp / max(int(c.sum()), 1)))
    score = np.array(score)
    return float(np.median(cuts[score >= score.max() - 1e-12])), float(score.max())


def measure(y, p, t):
    c = p >= t; tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    return dict(cases=int(y.sum()), without=int((y == 0).sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
                recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
                precision=round(tp / (tp + fp), 4) if tp + fp else None,
                precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
                balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4))


t0 = time.time()
cs = R.load_all(); cs["Leucegene"] = leucegene()
elig = TP.eligible_beataml(cs)
panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
print("Leucegene cases:", {n: int(np.nansum(cs["Leucegene"]["fus"][:, j])) for j, n in enumerate(NAMES)}, "| panel %d genes | %.0fs" % (panel.n, time.time() - t0), flush=True)

SETS = {"v3": ["BeatAML", "TCGA-LAML", "TARGET-AML"], "v4": ["BeatAML", "TCGA-LAML", "TARGET-AML", "Leucegene"]}
TESTS = ["TARGET-AML", "Leucegene", "TCGA-LAML"]
out = {"cut_off_rule": "per copy: the calibrated out-of-fold probability of its training rows that maximizes min(recall, precision)", "signatures": {}}
for j, n in enumerate(NAMES):
    rec = out["signatures"][n] = {"tests": {}}
    for te in TESTS:
        if te == "TARGET-AML" and n == "t15_17":
            continue                                                                   # APL was excluded from TARGET-AML by protocol
        y = cs[te]["fus"][:, j]; ok = np.isfinite(y); yy = y[ok].astype(int)
        for tag, members in SETS.items():
            train = [m for m in members if m != te]
            m = TP.train(cs, pre, panel, train, j, elig)
            pc = expit(m["platt_a"] * m["oof"] + m["platt_b"]); t, score = cut_off(pc, m["y"])
            p = TP.predict(m, panel, pre[te])[ok]
            r = measure(yy, p, t); r.update(cut_off=round(t, 4), training=train, training_oof_min=round(score, 4), at_shipped_cut=measure(yy, p, TP.CUT[n]))
            rec["tests"].setdefault(te, {})[tag] = r
            print("  %-16s %-10s %s (trained without it): cut %.3f | cases %3d | found %3d, false %2d | recall %.1f%% (%.1f-%.1f) precision %s (%s) | at shipped cut %.2f: %d found, %d false" % (
                n, te, tag, t, r["cases"], r["found"], r["false_alarms"], 100 * r["recall"], *[100 * x for x in r["recall_ci"]],
                "-" if r["precision"] is None else "%.1f%%" % (100 * r["precision"]), "-" if not r["precision_ci"] else "%.1f-%.1f" % tuple(100 * x for x in r["precision_ci"]),
                TP.CUT[n], r["at_shipped_cut"]["found"], r["at_shipped_cut"]["false_alarms"]), flush=True)
    a = rec["tests"].get("TARGET-AML", {}).get("v4"); b = rec["tests"].get("Leucegene", {}).get("v4")
    rec["passes_the_plan_rule"] = bool(a and b and a["cases"] >= 100 and a["without"] >= 100 and a["recall_ci"][0] >= 0.9 and a["precision_ci"] and a["precision_ci"][0] >= 0.9
                                       and b["recall"] >= 0.9 and b["precision"] is not None and b["precision"] >= 0.9)
    print("  %s passes the plan's rule: %s" % (n, "YES" if rec["passes_the_plan_rule"] else "no"), flush=True)
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp45_fusion_v4.json"), "w"), indent=1)
print("wrote results/exp45_fusion_v4.json | %.0fs" % (time.time() - t0))
