#!/usr/bin/env python3
"""The COMPASS-AML hook the patient pipeline calls: expression in, drug_report.json out.

Kept in its own module and behind a single try/except at the call site, because the drug layer is an
addition to an existing clinical-decision pipeline: a missing model file, an unbuilt score reference or
an odd input must degrade to "no drug report" and never take down the mutation panel.

  run_for_adata(adata, run_dir, ...)   single-cell -> per-cell-state pseudobulks -> Models A + B + C
  run_for_bulk(series, run_dir, ...)   one bulk expression vector -> Models A + C (no state layer)
"""
from __future__ import annotations
import os, json, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
MODEL = os.path.join(HERE, "drug_response_model.pkl")


def available():
    return os.path.exists(MODEL)


def _state_pseudobulks(adata):
    """Assign every cell to a reference marrow state, then sum RAW counts per state.

    Re-runs the cosine assignment rather than threading labels through the caller: it is a few seconds,
    and it keeps this hook a pure function of the AnnData so the drug layer can be run standalone on
    any sample the pipeline has already ingested."""
    import scipy.sparse as sp
    from amlmm import scrna
    ref = scrna.load_reference()
    labels, scores, n_shared = scrna.assign_cells(adata, ref)
    labels = np.asarray(labels)
    genes = [str(g) for g in adata.var_names]
    X = adata.X
    pre_log = scrna.is_pre_log_normalized(X)
    rows, ncells = {}, {}
    for st in pd.unique(labels):
        m = labels == st
        if m.sum() < 20:                      # too few cells for a usable pseudobulk
            continue
        sub = X[m]
        if pre_log:
            if sp.issparse(sub):
                sub_lin = sub.astype(np.float64).copy()
                sub_lin.data = np.expm1(np.clip(sub_lin.data, 0.0, 20.0))
                v = np.asarray(sub_lin.sum(axis=0)).ravel()
            else:
                v = np.expm1(np.clip(np.asarray(sub, dtype=np.float64), 0.0, 20.0)).sum(axis=0).ravel()
        else:
            v = np.asarray(sub.sum(axis=0)).ravel() if sp.issparse(sub) else np.asarray(sub).sum(axis=0).ravel()
        rows[str(st)] = v
        ncells[str(st)] = int(m.sum())
    if not rows:
        return None, None, {"n_shared_markers": int(n_shared), "mean_cosine": float(np.mean(scores)),
                            "pre_log_linearized": bool(pre_log)}
    return (pd.DataFrame(rows, index=genes).T, pd.Series(ncells),
            {"n_shared_markers": int(n_shared), "mean_cosine": float(np.mean(scores)),
             "n_states": len(rows), "n_cells_assigned": int(sum(ncells.values())),
             "pre_log_linearized": bool(pre_log)})


def _mutations_for_drug_layer(mut_preds, observed):
    """Feed the mutation layer's CALIBRATED posterior probabilities into Model A & Model C,
    tagged by provenance.

    Never passes raw uniform [0,1] cohort percentiles (mean 0.50), which would trigger genetic
    activation and resistance flags on ~50-98% of wild-type patients. Uses `calibrated_probability`
    when available and suppresses weak/abstained categories; observed genotypes are pinned to 1.0."""
    out = {}
    for p in (mut_preds or []):
        cat = p.get("category") or p.get("mutation")
        if not cat:
            continue
        conf = str(p.get("confidence") or "ok")
        cal_p = p.get("calibrated_probability")
        if cal_p is not None and not conf.startswith("abstain"):
            out[str(cat)] = float(cal_p)
        elif p.get("call") == "present" and not conf.startswith("abstain"):
            # Fallback only for legacy models without calibrated_probability
            out[str(cat)] = 0.5
        else:
            out[str(cat)] = 0.0
    for m in (observed or []):
        out[str(m)] = 1.0
    out["__observed__"] = [str(m) for m in (observed or [])]
    return out or None


def _write(rep, run_dir):
    import predict_drugs as PD
    os.makedirs(run_dir, exist_ok=True)
    j = os.path.join(run_dir, "drug_report.json")
    with open(j, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=str)
    with open(os.path.join(run_dir, "DRUG_REPORT.md"), "w", encoding="utf-8") as fh:
        fh.write(PD.markdown(rep))
    return j


def _summary(rep):
    """The compact block that goes into patient_report.json, so the decision board can show the top
    candidates with full empirical utility, OOF AUROC, mechanistic badges, contraindications, and
    skeptic challenges without loading the full drug report."""
    top = {}
    contraindicated_by_tier = {}
    def _fmt_row(r):
        return {"inhibitor": r["inhibitor"],
                "utility": r["utility"],
                "prob_sensitive": r["components"]["sensitivity"],
                "model_oof_auroc": r.get("model_oof_auroc"),
                "interaction_oof_auroc": r.get("interaction_oof_auroc"),
                "mechanistic_score": r["components"].get("mechanistic"),
                "mechanistic_flags": r.get("mechanistic_flags", 0),
                "contraindications": r.get("contraindications") or [],
                "n_challenges": len(r.get("challenges") or []),
                "challenges": [
                    ("%s: %s" % (c.get("challenge"), c.get("detail"))) if c.get("challenge") and c.get("detail")
                    else (c.get("challenge") or c.get("detail") or "")
                    for c in (r.get("challenges") or [])[:3]
                ]}

    for tier, blk in (rep.get("ranked") or {}).items():
        # Separate safe candidates from mechanistically contraindicated drugs BEFORE slicing [:6]
        # so contraindicated agents never evict safe options or headline a tier (Round 7 H1 / Round 6 H1).
        safe = [r for r in blk["ranked"] if not (r.get("contraindications") or [])]
        contra = [r for r in blk["ranked"] if (r.get("contraindications") or [])]
        top[tier] = [_fmt_row(r) for r in safe[:6]] + [_fmt_row(r) for r in contra]
        if contra:
            contraindicated_by_tier[tier] = [_fmt_row(r) for r in contra]
    ref_b = rep.get("reference_bundle")
    mb = rep.get("model_b") or {}
    return {"available": True, "n_drugs_modelled": rep.get("n_drugs_modelled"),
            "n_drugs_reported": rep.get("n_drugs_reported"), "n_abstained": rep.get("n_abstained"),
            "patient": rep.get("patient"), "top_by_tier": top,
            "contraindicated_by_tier": contraindicated_by_tier,
            "reference_bundle": ref_b,
            "mechanism_available": ref_b == "present",
            "model_b_calibrated": mb.get("state_ref_calibrated") if mb else None,
            "model_b_warning": mb.get("state_ref_warning") if mb else None,
            "ranking_policy": ("Ranked per clinical tier by empirical Model A (+ calibrated Model B coverage "
                               "when sc_state references are present), penalized by empirical uncertainty, OOD "
                               "distance, and age/prior-line infeasibility; Model C shown separately as "
                               "mechanistic/contraindication badges."),
            "caveat": ("predicted EX-VIVO sensitivity (COMPASS-AML 2.5 hybrid Ridge+TwoTower) co-trained on "
                       "BeatAML2 + 80% FIMM AML (Malani et al. 2022), evaluated on the sealed 20% FIMM holdout "
                       "(n=26) and unseen 3rd cohort Lee et al. 2018 (n=29 discovery + n=12 validation); "
                       "4 rankable AML-approved drugs after excluding ex-vivo-discordant Cytarabine/Azacytidine "
                       "and cross-assay-inverted Panobinostat. For trial matching or lab validation, not a treatment recommendation.")}


def run_for_adata(adata, run_dir, mut_preds=None, observed=None, clinical=None, full_bulk=None):
    import predict_drugs as PD
    if not available():
        return {"available": False, "reason": "drug_response_model.pkl not built "
                                              "(run train_drug_model.py + build_drug_score_refs.py)"}
    counts, ncells, qc = _state_pseudobulks(adata)
    # Build full all-cell bulk-equivalent so Model A never drops <20-cell states and still runs
    # even if no single cell state reaches the 20-cell Model B floor (Round 6 M2).
    if full_bulk is None:
        import ingest_patient as _IP
        full_bulk = _IP.bulk_equiv_from_adata(adata)
    if counts is None:
        rep = PD.run(bulk=full_bulk, mutations=_mutations_for_drug_layer(mut_preds, observed),
                     clinical=clinical)
        rep["input"] = {"kind": "single-cell (Model A whole-sample; no state reached 20-cell floor for Model B)", **qc}
        _write(rep, run_dir)
        s = _summary(rep)
        s["note"] = "no cell state reached the 20-cell floor for Model B; Model A scored on full all-cell pseudobulk"
        return s
    rep = PD.run(state_counts=counts, n_cells=ncells, bulk=full_bulk,
                 mutations=_mutations_for_drug_layer(mut_preds, observed), clinical=clinical)
    rep["input"] = {"kind": "single-cell", **qc}
    _write(rep, run_dir)
    return _summary(rep)


def run_for_bulk(series, run_dir, mut_preds=None, observed=None, clinical=None):
    import predict_drugs as PD
    if not available():
        return {"available": False, "reason": "drug_response_model.pkl not built"}
    rep = PD.run(bulk=series, mutations=_mutations_for_drug_layer(mut_preds, observed),
                 clinical=clinical)
    rep["input"] = {"kind": "bulk", "n_genes": int(len(series))}
    _write(rep, run_dir)
    s = _summary(rep)
    s["note"] = ("bulk input: cell-state coverage and escape-clone reasoning are unavailable, so the "
                 "utility score is computed from the terms that could be evaluated")
    return s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Run the COMPASS-AML drug layer for one already-ingested run.")
    ap.add_argument("--sample", required=True, help="10x dir / .h5 / .h5ad, or a bulk expression table")
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--bulk", action="store_true")
    a = ap.parse_args()
    if a.bulk:
        import ingest_patient as IP
        ser, col, scale = IP.parse_bulk_expression(a.sample)
        print(json.dumps(run_for_bulk(ser, a.run_dir), indent=1, default=str))
    else:
        import ingest_patient as IP
        adata, how = IP.load_query(a.sample)
        print(json.dumps(run_for_adata(adata, a.run_dir), indent=1, default=str))
