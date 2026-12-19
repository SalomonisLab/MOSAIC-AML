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
        with open(MODEL, "rb") as _f:
            _CACHE = pickle.load(_f)
    return _CACHE


def _external_meta():
    """Read audited FIMM 4th-cohort & 3-cohort non-intensive validation metrics from deliverables JSON."""
    p = os.path.join(os.path.dirname(HERE), "deliverables", "nonintensive_multicohort_validation.json")
    try:
        import json as _json
        with open(p, encoding="utf-8") as _f:
            return _json.load(_f)
    except Exception:
        return {}


def _align_rank(bundle, expr_series):
    """Compute within-sample rank-probit STRICTLY over matched genes (never zero-filling missing
    genes before ranking, which would distort every expressed gene's rank!). Missing genes are set
    to cohort mean (0.0 in rank-probit space) AFTER ranking."""
    from amlmm.clinical_features import rank_probit_rows, curated_scores
    genes = bundle["genes"]
    ens2sym = bundle.get("ens2sym") or {}
    gpos = {g: i for i, g in enumerate(genes)}
    vals = expr_series.values if hasattr(expr_series, "values") else np.asarray(expr_series)
    keys = list(expr_series.index if hasattr(expr_series, "index") else range(len(vals)))
    vec = np.full(len(genes), np.nan, dtype=np.float64)
    matched = 0
    for k, v in zip(keys, np.asarray(vals, float).ravel()):
        ks = str(k).split(".")[0] if str(k).startswith("ENSG") else str(k)
        j = gpos.get(ks)
        if j is None and ks in ens2sym:
            j = gpos.get(ens2sym[ks])
        if j is not None and np.isfinite(v):
            if np.isnan(vec[j]):
                matched += 1
            vec[j] = float(v)
    present_idx = np.where(np.isfinite(vec))[0]
    R = np.zeros((1, len(genes)), dtype=np.float64)
    has_variance = bool(len(present_idx) > 1 and float(np.nanstd(vec[present_idx])) >= 1e-12)
    if has_variance:
        R[0, present_idx] = rank_probit_rows(vec[present_idx].reshape(1, -1))[0]
    bio, _ = curated_scores(R, gpos)
    return R, bio, matched, has_variance


def predict(expr_series, age=None):
    """Return universal clinical treatment-response (intensive + non-intensive CR) & multi-cohort OS."""
    if not available():
        return {"treatment_response": [], "multicohort_survival": None}
    b = _load()
    R, bio, matched, has_variance = _align_rank(b, expr_series)
    cov = matched / max(1, len(b["genes"]))
    if cov < 0.75 or not has_variance:
        reason = (
            "constant or all-zero expression matrix (zero variance across genes)"
            if not has_variance else
            "only %.0f%% of the clinical response model's genes matched (need >=75%%)" % (100 * cov)
        )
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
        age_note = None
    else:
        m = m_e
        s = s_e
        a, c = m["platt"]
        prob = float(1.0 / (1.0 + np.exp(-(a * s + c))))
        loco = ic["loco_expr"]
        mean_auc = ic["mean_loco_auroc_expr"]
        model_tag = "expression + LSC17"
        age_note = ("age was omitted from the intensive CR score because adding age degraded cross-cohort "
                    "LOCO AUROC on pre-selected intensive cohorts (0.673 vs 0.709); age IS used in survival."
                    if use_age else None)
    pct = float(np.searchsorted(m["oof_ref"], s, side="right") / max(1, len(m["oof_ref"])))
    ext_v = _external_meta()
    ni_ext = ext_v.get("non_intensive_cr") or {}
    ni_best = ni_ext.get("best_candidate") or {}
    ni_verified_loco = ni_best.get("mean_loco_auroc")
    ni_verified_pooled = ni_best.get("pooled_oof_auroc")
    ni_verified_brier = ni_best.get("pooled_oof_brier")
    ni_verified_n = ni_ext.get("new_n")
    cr_rec = {
        "name": "intensive_cr",
        "endpoint": "complete_remission",
        "applies_to": "intensive induction (7+3 / cytarabine + anthracycline)",
        "available": True,
        "model": model_tag,
        "age_used": bool(use_age_cr),
        "age_note": age_note,
        "probability": round(prob, 3),
        "score_percentile": round(pct, 3),
        "base_rate": ic["base_rate"],
        "cohort": "universal (BeatAML2 + 32266596 + GSE106291)",
        "training_cohorts": b["training_cohorts"],
        "held_out": {
            "auroc": mean_auc,
            "mean_loco_auroc": mean_auc,
            "per_cohort": loco,
        },
        "provenance": {"platform_invariant": True, "normalization": "within-sample rank-probit (matched genes)",
                       "genes_matched": int(matched), "gene_coverage": round(cov, 3),
                       "lsc17_coverage": b.get("lsc17_coverage")},
    }

    tr_list = [cr_rec]
    # ---- Non-intensive CR (HMA / Venetoclax / LDAC) — strict LOCO quality gate (>=0.60) ----
    nic = b.get("non_intensive_cr")
    if nic is not None and nic.get("expr"):
        # The quality gate is the cross-cohort (leave-one-cohort-out) AUROC, never the in-cohort CV AUROC: a missing
        # or zero LOCO value must NOT fall through (`a or b`) to cv_auroc 0.6374 and quietly un-abstain the model.
        ni_auc = nic.get("mean_loco_auroc_expr")
        ni_auc_missing = ni_auc is None
        if ni_auc_missing or float(ni_auc) < 0.60:
            v_str = (
                "verified 3-cohort n=%d BeatAML2 + FIMM + 32266596 mean LOCO=%.3f, pooled OOF AUROC=%.3f, Brier=%.3f"
                % (int(ni_verified_n), float(ni_verified_loco), float(ni_verified_pooled), float(ni_verified_brier))
                if (ni_verified_n and ni_verified_loco is not None and ni_verified_pooled is not None and ni_verified_brier is not None)
                else "multi-cohort non-intensive CR below reliability floor"
            )
            tr_list.append({
                "name": "non_intensive_cr",
                "endpoint": "complete_remission",
                "applies_to": "non-intensive induction (HMA / venetoclax / LDAC)",
                "available": False,
                "abstained": True,
                "reason": (("Abstained: the multi-cohort leave-one-cohort-out AUROC of the non-intensive CR model is missing "
                            "from the model file, so its cross-cohort quality cannot be verified (the in-cohort CV AUROC "
                            "is not accepted in its place; %s). Refusing to emit an unverified CR estimate." % v_str)
                           if ni_auc_missing else
                           ("Abstained: multi-cohort non-intensive CR LOCO AUROC is %.3f (%s; near/below chance due to "
                            "regimen heterogeneity between HMA monotherapy and VEN+AZA). Refusing to emit an unreliable CR estimate."
                            % (float(ni_auc), v_str))),
                "held_out": {
                    "auroc": ni_auc,
                    "verified_3cohort_loco_auroc": ni_verified_loco,
                    "verified_3cohort_pooled_oof_auroc": ni_verified_pooled,
                    "verified_3cohort_pooled_oof_brier": ni_verified_brier,
                    "n_verified": ni_verified_n,
                },
            })
        else:
            Zn = np.clip((R - nic["mu_r"]) / nic["sd_r"], -5.0, 5.0)
            Bn = (bio - nic["mu_b"]) / nic["sd_b"]
            Xn = np.hstack([Zn, Bn * 3.0])
            mn = nic["expr"]
            sn = float(np.dot(Xn[0], mn["coef"]) + mn["intercept"])
            an, cn = mn["platt"]
            pn = float(1.0 / (1.0 + np.exp(-(an * sn + cn))))
            q_n = float(np.searchsorted(mn["oof_ref"], sn, side="right") / max(1, len(mn["oof_ref"])))
            tr_list.append({
                "name": "non_intensive_cr",
                "endpoint": "complete_remission",
                "applies_to": "non-intensive induction (HMA / venetoclax / LDAC)",
                "available": True,
                "model": "expression + LSC17",
                "probability": round(pn, 3),
                "score_percentile": round(q_n, 3),
                "base_rate": nic["base_rate"],
                "n_train": nic["n_train"],
                "cohort": "multi-cohort (n=%d)" % nic["n_train"],
                "held_out": {"auroc": ni_auc, "cv_auroc": nic.get("cv_auroc"), "per_cohort": nic.get("loco_expr")},
            })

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
    return {"treatment_response": tr_list, "multicohort_survival": surv_rec}
