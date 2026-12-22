"""CONFIRMATORY.  Written and committed before it was run.  Does setting each gene's reference from the uploaded batch itself let one fixed cut-off carry to new cohorts?

Fixed beforehand (exp42 and exp43, TCGA-LAML and TARGET-AML only): the shipped model, unchanged; each gene standardized against the batch's OWN mean and sd (sd floored
at 0.15 as in training) instead of BeatAML's; no labels of the batch are used; one cut-off per category on the decision score, the value maximizing min(recall, precision)
on BeatAML cross-validation.  "batch_both" was chosen because NPM1's worst min(recall, precision) over the two development cohorts was highest with it (0.81, against
0.78 for the batch mean only, 0.37 for a mixture offset, 0.13 as shipped); it is known to fail when a batch is enriched for carriers (half or more), so it is only
usable for a batch that is an unselected AML cohort.

Primary question (NPM1), the plan's rule (section 6): in Leucegene (the whole cohort as one batch; 100 or more carriers and 100 or more without) the lower bound of the
95% Wilson interval is 0.90 or more for recall AND precision, and in AMLCG (the whole cohort as one batch) both point estimates are 0.90 or more.
Secondary, reported whatever they show: FLT3-ITD and DNMT3A (gene call = any of its categories) in the same two cohorts; Leucegene by sequencing platform, each
platform as its own batch; batches of 40 drawn at random from each cohort (500 draws), which is what a user with a small study would get.

Disclosed: both cohorts had been scored with the shipped reference and looked at (exp39, exp40) before this design was chosen; Leucegene's labels are at least partly
RNA-derived; Leucegene holds 691 specimens of 656 patients, so the worst case for second specimens (35 correct calls removed) is reported; 367 Leucegene specimens were a
cross-cohort check in July 2026 while an earlier recipe was built.  Output: results/exp44_batch_reference.json."""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import D, PIPELINE, wilson_lower, wilson_upper, auroc
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
from amlmm.bulk_predictor import BulkMutationPredictor as BMP

LOCAL = os.path.join(HERE, "data")
P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
genes = [str(g) for g in P.genes]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
GENES = {"NPM1": ["NPM1_exon12_frameshift"], "FLT3_ITD": ["FLT3_ITD"], "DNMT3A": ["DNMT3A_R882", "DNMT3A_nonR882"]}


def cut_off(cat):
    o = oof[cat + "__oof"]; y = oof[cat + "__y"]; ok = ~np.isnan(o); o = o[ok]; y = y[ok].astype(int)
    s = np.unique(o); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = o >= t; tp = (c & (y == 1)).sum()
        score.append(min(tp / y.sum(), tp / c.sum() if c.sum() else 0.0))
    score = np.array(score)
    return float(np.median(cuts[score >= score.max() - 1e-12]))


CUT = {c: cut_off(c) for cats in GENES.values() for c in cats}


def decisions(S, cat):
    m = P.models[cat]; sel = m["sel"]; X = S[:, sel]
    Z = np.clip((X - X.mean(0)) / np.maximum(X.std(0), 0.15), -5, 5)
    return m["est"].decision_function(Z) * m.get("sign", 1.0)


def calls_of(S, g):
    """Gene call: any of its categories at or above that category's cut-off; margin = the largest score minus cut-off (for the AUROC)."""
    margin = np.column_stack([decisions(S, c) - CUT[c] for c in GENES[g]]).max(1)
    return margin >= 0, margin


def measure(c, y, margin, drop=0):
    tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    rec = dict(carriers=int(y.sum()), without=int((y == 0).sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
               recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
               precision=round(tp / max(tp + fp, 1), 4), precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
               accuracy=round((tp + tn) / len(y), 4), accuracy_if_never_present=round(1 - float(y.mean()), 4), auroc=round(float(auroc(y, margin)), 4))
    if drop:
        d = min(drop, tp)
        rec["worst_case_second_specimens"] = {"recall_lower_bound": round(wilson_lower(tp - d, tp + fn - d), 4), "precision_lower_bound": round(wilson_lower(tp - d, tp + fp - d), 4)}
    return rec


lg = np.load(os.path.join(LOCAL, "leucegene.npz"), allow_pickle=True)
lc = pd.read_csv(os.path.join(LOCAL, "leucegene_clin.csv"))
assert list(lg["genes"].astype(str)) == genes and list(lg["cases"].astype(str)) == list(lc["id"].astype(str))
am = np.load(os.path.join(LOCAL, "amlcg.npz"), allow_pickle=True)
assert list(am["genes"].astype(str)) == genes
S_lg = BMP._rank_probit(np.asarray(lg["X"], float)); S_am = BMP._rank_probit(np.asarray(am["X"], float))
gcols = [str(c) for c in am["gene_cols"]]
LG_COL = {"NPM1": "mut_npm1", "FLT3_ITD": "mut_flt3itd", "DNMT3A": "mut_dnmt3a"}
COHORTS = {"Leucegene": (S_lg, {g: lc[c].values.astype(float) for g, c in LG_COL.items()}),
           "AMLCG": (S_am, {g: am["G"][:, gcols.index(g)].astype(float) for g in GENES})}
for tag, plat in (("Leucegene HiSeq", "GPL11154"), ("Leucegene NovaSeq", "GPL24676")):
    m = (lc["platform"].values == plat)
    COHORTS[tag] = (S_lg[m], {g: v[m] for g, v in COHORTS["Leucegene"][1].items()})

out = {"design": "batch_both: each gene standardized against the batch's own mean and sd; cut-off per category from BeatAML cross-validation", "cut_offs": {c: round(t, 4) for c, t in CUT.items()},
       "genes": {}}
for g in GENES:
    rec = out["genes"][g] = {"cohorts": {}, "batches_of_40": {}}
    print("\n=== %s" % g)
    for name, (S, lab) in COHORTS.items():
        y = lab[g]; ok = np.isfinite(y)
        call, margin = calls_of(S, g)                                   # the batch is the whole cohort, labelled or not
        r = measure(call[ok], y[ok].astype(int), margin[ok], drop=35 if name == "Leucegene" else 0)
        rec["cohorts"][name] = r
        print("  %-18s n=%4d carriers=%3d | recall %.1f%% (%.1f-%.1f) precision %.1f%% (%.1f-%.1f) | accuracy %.1f%% vs %.1f%% never | AUROC %.3f" %
              (name, ok.sum(), r["carriers"], 100 * r["recall"], *[100 * x for x in r["recall_ci"]], 100 * r["precision"], *[100 * x for x in (r["precision_ci"] or [0, 0])],
               100 * r["accuracy"], 100 * r["accuracy_if_never_present"], r["auroc"]))
    a = rec["cohorts"]["Leucegene"]; b = rec["cohorts"]["AMLCG"]
    rec["passes_the_plan_rule_in_adults"] = bool(a["carriers"] >= 100 and a["without"] >= 100 and a["recall_ci"][0] >= 0.9 and a["precision_ci"] and a["precision_ci"][0] >= 0.9
                                                 and b["recall"] >= 0.9 and b["precision"] >= 0.9)
    print("  passes the plan's rule in adults (batch of the whole cohort): %s" % ("YES" if rec["passes_the_plan_rule_in_adults"] else "no"))
    for name in ("Leucegene", "AMLCG"):
        S, lab = COHORTS[name]; y = lab[g]; rows = np.where(np.isfinite(y))[0]
        rng = np.random.default_rng(0); tp = fp = fn = 0
        for _ in range(500):
            i = rng.choice(len(S), 40, replace=False)                   # a small study: 40 samples, their labels unused
            call, _ = calls_of(S[i], g)
            yi = y[i]; m = np.isfinite(yi)
            tp += int((call[m] & (yi[m] == 1)).sum()); fp += int((call[m] & (yi[m] == 0)).sum()); fn += int((~call[m] & (yi[m] == 1)).sum())
        rec["batches_of_40"][name] = {"recall": round(tp / (tp + fn), 4), "precision": round(tp / (tp + fp), 4) if tp + fp else None}
        print("  batches of 40 from %-10s recall %.1f%%  precision %.1f%%" % (name, 100 * tp / (tp + fn), 100 * tp / max(tp + fp, 1)))

os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp44_batch_reference.json"), "w"), indent=1)
print("\nwrote results/exp44_batch_reference.json")
