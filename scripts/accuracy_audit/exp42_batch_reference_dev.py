"""Can a batch be its own reference?  DEVELOPMENT data only (BeatAML cross-validation, TCGA-LAML, TARGET-AML).  Leucegene and AMLCG are not read.

exp40: a cut-off fixed in BeatAML misses most NPM1 carriers in Leucegene and every one in AMLCG, although the ranking holds (AUROC 0.98 to 1.00): the score of a new
cohort sits at a different place.  Here the shipped model is unchanged and only the reference of each gene is replaced by what the uploaded batch itself shows
(no labels are used):
  shipped      z against the BeatAML mean and sd of each gene (what the app does for a single sample);
  batch_mean   z against the batch's own mean of each gene, BeatAML sd;
  batch_median the same with the median;
  batch_both   the batch's mean and sd (sd floored at 0.15 as in training);
  percentile   no recentring; the top share of the batch is called, the share being the category's carrier share in BeatAML.
The cut-off of the first four is one decision value per category, chosen once on BeatAML cross-validation (maximizing the smaller of recall and precision).
A batch is a whole cohort here; the last table draws small batches from a cohort to see how many samples are needed.  Writes results/exp42_batch_reference_dev.json."""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from lib_acc import D, PIPELINE, auroc
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
from amlmm.bulk_predictor import BulkMutationPredictor as BMP

P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
genes = [str(g) for g in P.genes]; mu0, sd0 = P.refs["beataml"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
assert [str(g) for g in tc["genes"]] == genes and [str(g) for g in tg["genes"]] == genes
S = {"TCGA-LAML": BMP._rank_probit(np.asarray(tc["X"], float)), "TARGET-AML": BMP._rank_probit(np.asarray(tg["X"], float)[tg["kind"] == "tumour"])}
tcats = [str(c) for c in tc["cats"]]
TARGET_LAB = {"NPM1_exon12_frameshift": "lab_NPM1", "FLT3_ITD": "lab_FLT3_ITD", "WT1_LOF": "lab_WT1", "CEBPA_bZIP": "lab_CEBPA"}


def labels(cohort, cat):
    if cohort == "TCGA-LAML":
        return tc["L"][:, tcats.index(cat)] if cat in tcats else None
    return tg[TARGET_LAB[cat]][tg["kind"] == "tumour"] if cat in TARGET_LAB else None


def z_of(Sm, design):
    if design == "shipped":
        return np.clip((Sm - mu0) / sd0, -5, 5)
    if design == "batch_mean":
        return np.clip((Sm - Sm.mean(0)) / sd0, -5, 5)
    if design == "batch_median":
        return np.clip((Sm - np.median(Sm, 0)) / sd0, -5, 5)
    if design == "batch_both":
        return np.clip((Sm - Sm.mean(0)) / np.maximum(Sm.std(0), 0.15), -5, 5)
    raise ValueError(design)


def cut_off(cat):
    o = oof[cat + "__oof"]; y = oof[cat + "__y"]; ok = ~np.isnan(o); o = o[ok]; y = y[ok].astype(int)
    s = np.unique(o); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = o >= t; tp = (c & (y == 1)).sum()
        score.append(min(tp / y.sum(), tp / c.sum() if c.sum() else 0.0))
    score = np.array(score)
    return float(np.median(cuts[score >= score.max() - 1e-12])), float(y.mean())


DESIGNS = ["shipped", "batch_mean", "batch_median", "batch_both", "percentile"]
CATS = [c for c in P.categories if (P.models[c]["cv_auroc"] or 0) >= 0.65 and c in tcats and np.nansum(tc["L"][:, tcats.index(c)] == 1) >= 8]
Zc = {(n, d): z_of(S[n], d) for n in S for d in DESIGNS if d != "percentile"}
out = {"cut_off_rule": "one decision value per category, the maximum of min(recall, precision) on BeatAML cross-validation", "cohorts": {}}
for cat in CATS:
    m = P.models[cat]; t, share = cut_off(cat)
    for n in S:
        y = labels(n, cat)
        if y is None:
            continue
        ok = np.isfinite(y); y = y[ok].astype(int)
        for d in DESIGNS:
            dec = m["est"].decision_function(Zc[(n, "shipped" if d == "percentile" else d)][:, m["sel"]]) * m.get("sign", 1.0)
            call = dec >= (np.quantile(dec, 1 - share) if d == "percentile" else t)
            call = call[ok]; tp = int((call & (y == 1)).sum())
            out["cohorts"].setdefault(n, {}).setdefault(cat, {})[d] = {"carriers": int(y.sum()), "patients": int(len(y)), "called": int(call.sum()), "found": tp,
                "recall": round(tp / max(int(y.sum()), 1), 3), "precision": round(tp / int(call.sum()), 3) if call.sum() else None, "auroc": round(float(auroc(y, dec[ok])), 4)}

print("recall / precision at the BeatAML cut-off (percentile: the BeatAML carrier share of the batch is called)\n")
for n, byc in out["cohorts"].items():
    print("=== %s" % n)
    print("%-28s %-5s " % ("category (carriers)", "AUROC") + "".join("%-16s" % d for d in DESIGNS))
    for cat, r in byc.items():
        print("%-28s %.3f " % ("%s (%d)" % (cat, r["shipped"]["carriers"]), r["shipped"]["auroc"]) +
              "".join("%-16s" % ("%3.0f%% / %s" % (100 * r[d]["recall"], "-" if r[d]["precision"] is None else "%3.0f%%" % (100 * r[d]["precision"]))) for d in DESIGNS))

# how many samples a batch needs: draw batches from the cohort, recentre each on itself, count found and false alarms over the draws
print("\nbatch_mean with small batches drawn at random from the cohort (200 draws): pooled recall / precision")
rng = np.random.default_rng(0); size_table = {}
for cat in ("NPM1_exon12_frameshift", "FLT3_ITD"):
    m = P.models[cat]; t, _ = cut_off(cat)
    for n in S:
        y = labels(n, cat); ok = np.isfinite(y)
        Sm = S[n][ok]; yy = y[ok].astype(int)
        for size in (10, 20, 40, 80):
            tp = fp = fn = 0
            for _ in range(200):
                i = rng.choice(len(yy), size, replace=False)
                Zb = np.clip((Sm[i] - Sm[i].mean(0)) / sd0, -5, 5)
                call = m["est"].decision_function(Zb[:, m["sel"]]) * m.get("sign", 1.0) >= t
                tp += int((call & (yy[i] == 1)).sum()); fp += int((call & (yy[i] == 0)).sum()); fn += int((~call & (yy[i] == 1)).sum())
            size_table["%s|%s|%d" % (cat, n, size)] = {"recall": round(tp / (tp + fn), 3), "precision": round(tp / (tp + fp), 3) if tp + fp else None}
            print("  %-24s %-10s batch of %-3d recall %3.0f%%  precision %3.0f%%" % (cat, n, size, 100 * tp / (tp + fn), 100 * tp / max(tp + fp, 1)))
out["small_batches_batch_mean"] = size_table
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp42_batch_reference_dev.json"), "w"), indent=1)
