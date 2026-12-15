#!/usr/bin/env python3
"""Universal Clinical Regimen Response Layer (works across bulk RNA-seq, 10x scRNA, BD Rhapsody, h5ad).

Predicts in-vivo clinical outcomes directly trained on BeatAML2 + 32266596 + GSE106291 using
platform-invariant within-sample rank-probit features + LSC17 + differentiation axis + age.
"""
from __future__ import annotations
import os, sys, pickle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
MODEL = os.path.join(HERE, "clinical_response_model.pkl")

_CACHE = None


def available():
    return os.path.exists(MODEL)


def _load():
    global _CACHE
    if _CACHE is None:
        _CACHE = pickle.load(open(MODEL, "rb"))
    return _CACHE


def _align_rank(bundle, expr_series):
    from train_clinical_response import rank_probit_rows, curated_scores
    genes = bundle["genes"]
    ens2sym = bundle.get("ens2sym") or {}
    gpos = {g: i for i, g in enumerate(genes)}
    vals = expr_series.values if hasattr(expr_series, "values") else np.asarray(expr_series)
    keys = list(expr_series.index if hasattr(expr_series, "index") else range(len(vals)))
    vec = np.zeros(len(genes), dtype=np.float64)
    matched = 0
    for k, v in zip(keys, np.asarray(vals, float).ravel()):
        ks = str(k).split(".")[0] if str(k).startswith("ENSG") else str(k)
        j = gpos.get(ks)
        if j is None and ks in ens2sym:
            j = gpos.get(ens2sym[ks])
        if j is not None and np.isfinite(v):
            vec[j] = float(v); matched += 1
    R = rank_probit_rows(vec.reshape(1, -1))
    bio, _ = curated_scores(R, gpos)
    return R, bio, matched


def predict(expr_series, age=None):
    """Return universal clinical treatment-response & multi-cohort survival predictions."""
    if not available():
        return {"treatment_response": [], "multicohort_survival": None}
    b = _load()
    R, bio, matched = _align_rank(b, expr_series)
    cov = matched / max(1, len(b["genes"]))
    if cov < 0.50:
        reason = "only %.0f%% of the clinical response model's genes matched (need >=50%%)" % (100 * cov)
        return {
            "treatment_response": [{"name": "intensive_cr", "endpoint": "complete_remission",
                                    "applies_to": "intensive induction (7+3 / anthracycline + cytarabine)",
                                    "available": False, "reason": reason}],
            "multicohort_survival": {"available": False, "reason": reason},
        }

    # ---- Intensive induction CR ----
    ic = b["intensive_cr"]
    Z = np.clip((R - ic["mu_r"]) / ic["sd_r"], -5.0, 5.0)
    B = (bio - ic["mu_b"]) / ic["sd_b"]
    Xe = np.hstack([Z, B * 3.0])
    use_age = age is not None and np.isfinite(float(age))
    use_age_cr = use_age and (ic.get("mean_loco_auroc_expr_age", 0.0) > ic.get("mean_loco_auroc_expr", 0.0))
    m_e = ic["expr"]
    s_e = float(np.dot(Xe[0], m_e["coef"]) + m_e["intercept"])
    if use_age_cr:
        m = ic["expr_age"]
        af = (float(age) - m["age_mu"]) / m["age_sd"]
        if "stack" in m:
            we, wa, bs = m["stack"]
            s = float(we * s_e + wa * af + bs)
            prob = float(1.0 / (1.0 + np.exp(-s)))
        else:
            X = np.hstack([Xe, np.array([[af * 4.0]])])
            s = float(np.dot(X[0], m["coef"]) + m["intercept"])
            a, c = m["platt"]
            prob = float(1.0 / (1.0 + np.exp(-(a * s + c))))
        loco = ic["loco_expr_age"]
        mean_auc = ic["mean_loco_auroc_expr_age"]
        model_tag = "expression + LSC17 + age"
    else:
        m = m_e
        s = s_e
        a, c = m["platt"]
        prob = float(1.0 / (1.0 + np.exp(-(a * s + c))))
        loco = ic["loco_expr"]
        mean_auc = ic["mean_loco_auroc_expr"]
        model_tag = "expression + LSC17"
    pct = float(np.searchsorted(m["oof_ref"], s, side="right") / max(1, len(m["oof_ref"])))
    cr_rec = {
        "name": "intensive_cr",
        "endpoint": "complete_remission",
        "applies_to": "intensive induction (7+3 / cytarabine + anthracycline)",
        "available": True,
        "model": model_tag,
        "probability": round(prob, 3),
        "score_percentile": round(pct, 3),
        "base_rate": ic["base_rate"],
        "cohort": "universal (BeatAML2 + 32266596 + GSE106291)",
        "training_cohorts": b["training_cohorts"],
        "held_out": {"auroc": mean_auc, "mean_loco_auroc": mean_auc, "per_cohort": loco},
        "provenance": {"platform_invariant": True, "normalization": "within-sample rank-probit",
                       "genes_matched": int(matched), "gene_coverage": round(cov, 3),
                       "lsc17_coverage": b.get("lsc17_coverage")},
    }

    # ---- Multi-cohort Overall Survival ----
    osb = b["multicohort_os"]
    Zo = np.clip((R - osb["mu_r"]) / osb["sd_r"], -5.0, 5.0)
    Bo = (bio - osb["mu_b"]) / osb["sd_b"]
    Xoe = np.hstack([osb["pca"].transform(Zo), Bo * 2.0])
    if use_age:
        afo = (float(age) - osb["age_mu"]) / osb["age_sd"]
        Xo = np.hstack([Xoe, np.array([[afo * 3.0]])])
        cx = osb["cox_expr_age"]
        rref = osb["risk_ref_expr_age"]
        loco_os = osb["loco_expr_age"]
        mean_c = osb["mean_loco_c_expr_age"]
        os_tag = "expression + LSC17 + age"
    else:
        Xo = Xoe
        cx = osb["cox_expr"]
        rref = osb["risk_ref_expr"]
        loco_os = osb["loco_expr"]
        mean_c = osb["mean_loco_c_expr"]
        os_tag = "expression + LSC17"
    lp = float(cx.risk(Xo)[0])
    H = osb["horizons"]
    S = cx.survival(Xo, H)[0]
    q = float(np.searchsorted(rref, lp, side="right") / max(1, len(rref)))
    surv_rec = {
        "available": True,
        "cohort": "universal (BeatAML2 + 32266596 + GSE106291)",
        "endpoint": "overall_survival",
        "model": os_tag,
        "survival_probability": {"%gy" % h: round(float(sv), 3) for h, sv in zip(H, S)},
        "risk_percentile": round(q, 3),
        "risk_group": "low" if q < 1 / 3 else ("high" if q >= 2 / 3 else "intermediate"),
        "held_out_c_index": mean_c,
        "held_out": {"mean_loco_c_index": mean_c, "per_cohort": loco_os},
        "training_cohorts": b["training_cohorts"],
        "provenance": {"platform_invariant": True, "normalization": "within-sample rank-probit",
                       "genes_matched": int(matched), "gene_coverage": round(cov, 3)},
    }
    return {"treatment_response": [cr_rec], "multicohort_survival": surv_rec}
