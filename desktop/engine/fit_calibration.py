"""Fit the desktop app's calibration of the shipped mutation caller (dev-time tool; writes calibration.json).

The caller reports a percentile (where the patient's score falls among a reference cohort), not a chance of carrying
the mutation. On 929 held-out patients, Platt scaling of the score was the most reliable way to turn it into one
(32266596_experiments/results/PS_RESULTS.md). Here the map is fitted for the SHIPPED caller exactly as the app runs
it (one patient at a time, stored reference), on the two labelled cohorts it never trained on:
  TCGA-LAML  bulk RNA-seq, reference "beataml" (the app's bulk path)
  32266596   BD Rhapsody pseudobulk, reference "sc" (the app's single-cell path)
For each variant category: p = sigmoid(a * logit(percentile) + b) against the GENE-level label (e.g. IDH2_R140's
probability is the chance that IDH2 is mutated). Categories with fewer than 8 carriers in total are left out.
  py -3.12 fit_calibration.py <Downloads/32266596_experiments/scripts>
"""
import sys, json, pickle
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import logit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
PIPE = HERE.parent.parent / "pipeline"
MIN_CARRIERS = 8


def gene_of(cat):
    """Variant category -> gene-level label name in ps_cohorts.pkl, or None when no label exists."""
    if cat.startswith("FLT3_ITD"):
        return "FLT3-ITD"
    if cat.startswith("FLT3_TKD"):
        return "FLT3-TKD"
    if cat.startswith("FLT3_"):
        return None
    return cat.split("_")[0]


def clip_logit(p):
    return logit(np.clip(np.asarray(p, float), 0.001, 0.999))


def main(exp_scripts=None):
    if exp_scripts is None:
        exp_scripts = HERE.parent.parent.parent / "32266596_experiments" / "scripts"
    sys.path.insert(0, str(PIPE)); sys.path.insert(0, str(exp_scripts))
    from amlmm.bulk_predictor import BulkMutationPredictor
    import ps_data
    BP = BulkMutationPredictor.load(str(PIPE / "bulk_mutation_predictor.pkl"))
    cohorts = {"TCGA-LAML": (ps_data.tcga(), "beataml"), "32266596": (ps_data.c32266596(), "sc")}
    rows = []
    for name, ((X, Y), ref) in cohorts.items():
        size = {"beataml": 1e6, "sc": 1e4}[ref]                       # = ingest_patient.REF_LIBRARY_SIZE
        cp = X.div(X.sum(1), axis=0) * size
        for pid in cp.index:
            out = BP.predict(cp.loc[pid], ref=ref)
            for cat, r in out.items():
                g = gene_of(cat)
                if g in Y.columns and np.isfinite(Y.loc[pid, g]):
                    rows.append((name, pid, cat, g, r["probability"], int(Y.loc[pid, g])))
        print(name, "scored", len(cp), flush=True)
    D = pd.DataFrame(rows, columns=["cohort", "patient", "category", "gene", "percentile", "y"])
    cal = {}
    for cat, d in D.groupby("category"):
        if d.y.sum() < MIN_CARRIERS or d.y.sum() == len(d):
            continue
        auc_ext = float(roc_auc_score(d.y, d.percentile))
        if auc_ext < 0.60:
            continue
        m = LogisticRegression(C=1e6, max_iter=1000).fit(clip_logit(d.percentile).reshape(-1, 1), d.y)
        slope = float(m.coef_[0, 0])
        if slope <= 0:
            continue
        gran = "variant-level" if cat in ("FLT3_ITD", "FLT3_TKD_D835/I836") else "gene-level"
        cal[cat] = {"gene": d.gene.iloc[0], "a": round(slope, 5), "b": round(float(m.intercept_[0]), 5),
                    "n": int(len(d)), "carriers": int(d.y.sum()), "auroc": round(auc_ext, 4),
                    "label_granularity": gran}
    meta = {"fitted_on": "TCGA-LAML (151, bulk RNA-seq per million, ref beataml) + 32266596 (184, Rhapsody pseudobulk per 10,000, ref sc)",
            "model": "bulk_mutation_predictor.pkl (rank_z v2 shipped caller)",
            "label": "variant-level for FLT3_ITD (FLT3_TKD omitted if below external AUROC >= 0.60 gate); gene-level for other categories",
            "method": "Monotone Platt (a > 0, external AUROC >= 0.60): p = sigmoid(a * logit(percentile) + b)",
            "min_carriers": MIN_CARRIERS, "n_calibrated": len(cal)}
    json.dump({"meta": meta, "categories": cal}, open(HERE / "calibration.json", "w"), indent=1)
    print("calibrated %d of %d categories (monotone a > 0, external AUROC >= 0.60)" % (len(cal), D.category.nunique()))
    for k, v in sorted(cal.items(), key=lambda kv: -kv[1]["carriers"]):
        print("  %-28s carriers %3d/%3d  AUROC %.3f  (%s)" % (k, v["carriers"], v["n"], v["auroc"], v["label_granularity"]))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
