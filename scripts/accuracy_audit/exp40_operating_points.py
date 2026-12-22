"""A yes/no operating point for a mutation, set on the training data only, then tried on cohorts that trained nothing.

Written and committed before it was run. The three words (likely 50% or more, possible 20% to 50%) are probability bands, not the best yes/no call: the plan's rule for
claiming 95% asks for recall AND precision. So the cut-off is fixed by that rule's own shape:

  * cut-off: on BeatAML cross-validation (the probability the report shows for a BeatAML row, calibrated without the row's own donor, exactly the published
    cross-validation column), the displayed probability that maximizes min(recall, precision); where several do, the median of them;
  * the mutations: those with 100 or more carriers in a cohort that trained nothing (NPM1, FLT3-ITD, DNMT3A in Leucegene; NPM1 and FLT3-ITD in TARGET-AML), one rule for all;
    a gene with two model categories (DNMT3A) takes the higher probability;
  * the rule of the plan (section 6), applied as written: passes when a cohort that did not train the model has 100 or more carriers and 100 or more without and the lower
    bound of the 95% Wilson interval is 0.90 or more for recall and for precision, AND a second independent cohort has both point estimates 0.90 or more.
    Adults: Leucegene is the first cohort and AMLCG the second. Children (TARGET-AML) are reported on their own.

Disclosed: the score pattern of Leucegene and of AMLCG had been seen through the words before this cut-off was chosen (not at this cut-off); 367 Leucegene specimens were a
cross-cohort check in July 2026 while an earlier recipe of the mutation models was built (the NovaSeq specimens are reported apart); TCGA-LAML fitted the NPM1 probability curve
(its column is not independent for NPM1); Leucegene holds 691 specimens of 656 patients, so the worst case for a second sample of one patient is reported too.
Output: results/exp40_operating_points.json."""
import os, sys, json, pickle, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from lib_acc import D, REPO, PIPELINE, wilson_lower, wilson_upper, auroc, one_row_per_child

LOCAL = os.path.join(HERE, "data")                       # the AMLCG and Leucegene caches of this worktree
spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
CALJ = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
MOD = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
sig = lambda x: 1 / (1 + np.exp(-np.clip(x, -20, 20)))
GENES = {"NPM1": ["NPM1_exon12_frameshift"], "FLT3_ITD": ["FLT3_ITD"], "DNMT3A": ["DNMT3A_R882", "DNMT3A_nonR882"]}


def displayed(cat, q, p):
    ca = MOD[cat]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": cat, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(q), "calibrated_probability": None if (weak or np.isnan(p)) else float(p),
         "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], CALJ, units=({}, {}))
    return np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]


# ---------------- BeatAML cross-validation, as make_evidence.py scores it ----------------
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
BA_SUBJECTS = np.array([str(x) for x in np.load(os.path.join(D, "ba.npz"), allow_pickle=True)["subjects"]])


def nested(ob, yb, groups, fallback):
    z = (ob - ob.mean()) / ob.std(); p = fallback.copy()
    if yb.sum() < 10 or len(set(groups[yb == 1])) < 5:
        return p
    for tr, te in StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0).split(z, yb, groups):
        if len(set(yb[tr])) < 2:
            continue
        lr = LogisticRegression(C=1e6, max_iter=1000).fit(z[tr].reshape(-1, 1), yb[tr])
        if lr.coef_[0, 0] > 0:
            p[te] = lr.predict_proba(z[te].reshape(-1, 1))[:, 1]
    return p


def beataml(cats):
    per = []
    for c in cats:
        pl = MOD[c].get("platt"); o = oof[c + "__oof"]; y = oof[c + "__y"]; idx = oof[c + "__idx"]; ok = ~np.isnan(o)
        ob, yb, ib = o[ok], y[ok].astype(int), idx[ok]
        q = np.searchsorted(np.sort(ob), ob, side="right") / len(ob)
        p = sig(pl["a"] * (ob - ob.mean()) / ob.std() + pl["b"]) if pl and pl.get("a", 0) > 0 else np.full(len(ob), np.nan)
        if pl and pl.get("a", 0) > 0:
            p = nested(ob, yb, BA_SUBJECTS[ib], p)
        per.append((dict(zip(ib, [displayed(c, qq, pp) for qq, pp in zip(q, p)])), dict(zip(ib, yb))))
    rows = sorted(set.intersection(*[set(d) for d, _ in per]))
    return np.array([max(d[i] for d, _ in per) for i in rows]), np.array([int(any(l[i] for _, l in per)) for i in rows])


def cut_off(p, y):
    s = np.unique(p[~np.isnan(p)]); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = p >= t; tp = int((c & (y == 1)).sum())
        score.append(min(tp / max(int(y.sum()), 1), tp / max(int(c.sum()), 1)))
    score = np.array(score); best = cuts[score >= score.max() - 1e-12]
    return float(np.median(best)), float(score.max())


# ---------------- the cohorts ----------------
def of_scores(path, cats_needed):
    z = np.load(path, allow_pickle=True); cats = [str(c) for c in z["cats"]]
    return lambda rows: np.column_stack([[displayed(c, z["PC"][i, cats.index(c)], z["CAL"][i, cats.index(c)]) for i in rows] for c in cats_needed])


def cohorts(g, cats):
    out = []
    lc = pd.read_csv(os.path.join(LOCAL, "leucegene_clin.csv"))
    col = {"NPM1": "mut_npm1", "FLT3_ITD": "mut_flt3itd", "DNMT3A": "mut_dnmt3a"}[g]
    lab = lc[col].values; rows = np.where(np.isfinite(lab))[0]
    P = of_scores(os.path.join(LOCAL, "leucegene_shipped_scores.npz"), cats)(rows).max(1); Y = lab[rows].astype(int)
    out.append(("Leucegene", "adults", P, Y))
    for tag, plat in (("Leucegene HiSeq", "GPL11154"), ("Leucegene NovaSeq", "GPL24676")):
        m = lc["platform"].values[rows] == plat
        out.append((tag, "adults", P[m], Y[m]))
    a = np.load(os.path.join(LOCAL, "amlcg.npz"), allow_pickle=True); gcols = [str(c) for c in a["gene_cols"]]
    y = a["G"][:, gcols.index(g)]; rows = np.where(np.isfinite(y))[0]
    out.append(("AMLCG", "adults", of_scores(os.path.join(LOCAL, "amlcg_shipped_scores.npz"), cats)(rows).max(1), y[rows].astype(int)))
    tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tcats = [str(c) for c in tc["cats"]]
    L = np.column_stack([tc["L"][:, tcats.index(c)] for c in cats]); ok = np.isfinite(L).all(1); rows = np.where(ok)[0]
    out.append(("TCGA-LAML", "adults", of_scores(os.path.join(D, "tcga_shipped_scores.npz"), cats)(rows).max(1), L[rows].max(1).astype(int)))
    tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
    if "lab_" + g in tg.files:
        y = tg["lab_" + g]; rows = np.where(one_row_per_child(tg["cases"], (tg["kind"] == "tumour") & np.isfinite(y)))[0]
        ts = np.load(os.path.join(D, "target_scores.npz"), allow_pickle=True)
        assert list(ts["cases"].astype(str)) == list(tg["cases"].astype(str)), "TARGET scores and labels are not in the same order"
        out.append(("TARGET-AML", "children", of_scores(os.path.join(D, "target_scores.npz"), cats)(rows).max(1), y[rows].astype(int)))
    return out


def measure(p, y, t, drop=0):
    c = p >= t; tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    d = min(drop, tp)
    rec = dict(carriers=int(y.sum()), without=int(len(y) - y.sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
               recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
               precision=round(tp / max(tp + fp, 1), 4), precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
               accuracy=round((tp + tn) / len(y), 4), accuracy_if_never_present=round(1 - float(y.mean()), 4),
               balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4), auroc=round(float(auroc(y, p)), 4))
    if drop:
        rec["worst_case_second_samples"] = {"dropped_correct_calls": d, "recall_lower_bound": round(wilson_lower(tp - d, tp + fn - d), 4),
                                            "precision_lower_bound": round(wilson_lower(tp - d, tp + fp - d), 4)}
    return rec


out = {"rule": "cut-off: the displayed probability maximizing min(recall, precision) on BeatAML cross-validation; pass: plan section 6", "mutations": {}}
for g, cats in GENES.items():
    p, y = beataml(cats)
    t, m = cut_off(p, y)
    rec = out["mutations"][g] = {"categories": cats, "cut_off": round(t, 4), "beataml_cv": measure(p, y, t), "cohorts": {}}
    print("\n=== %s: cut-off %.4f on BeatAML cross-validation (min of recall and precision %.3f, %d carriers in %d)" % (g, t, m, y.sum(), len(y)))
    for name, who, P, Y in cohorts(g, cats):
        r = measure(P, Y, t, drop=35 if name == "Leucegene" else 0); r["who"] = who
        rec["cohorts"][name] = r
        print("  %-18s n=%4d carriers=%3d | recall %.1f%% (%.1f-%.1f) precision %.1f%% (%.1f-%.1f) | accuracy %.1f%% vs %.1f%% never | AUROC %.3f" %
              (name, len(Y), Y.sum(), 100 * r["recall"], *[100 * x for x in r["recall_ci"]], 100 * r["precision"],
               *[100 * x for x in (r["precision_ci"] or [0, 0])], 100 * r["accuracy"], 100 * r["accuracy_if_never_present"], r["auroc"]))
    a = rec["cohorts"]
    big = [n for n in ("Leucegene",) if a[n]["carriers"] >= 100 and a[n]["without"] >= 100 and a[n]["recall_ci"][0] >= 0.9 and a[n]["precision_ci"] and a[n]["precision_ci"][0] >= 0.9]
    second = a["AMLCG"]["recall"] >= 0.9 and a["AMLCG"]["precision"] >= 0.9
    rec["passes_the_plan_rule_in_adults"] = bool(big and second)
    print("  passes the plan's rule in adults: %s" % ("YES" if rec["passes_the_plan_rule_in_adults"] else "no"))
json.dump(out, open(os.path.join(HERE, "results", "exp40_operating_points.json"), "w"), indent=1)
print("\nwrote results/exp40_operating_points.json")
