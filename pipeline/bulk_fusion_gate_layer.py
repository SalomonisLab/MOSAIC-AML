#!/usr/bin/env python3
"""Runtime inference for MOSAIC-AML's Bulk Fusion-Signature Caller & Bulk Healthy-Marrow Gate.

Loads:
  - `pipeline/bulk_fusion_caller.pkl` (~353 KB) — predicts canonical AML fusions & adverse karyotype
    (`t15_17` PML::RARA, `inv16` CBFB::MYH11, `t8_21` RUNX1::RUNX1T1, `kmt2a` KMT2Ar, `complex_or_del7`)
    purely from bulk RNA `rank_probit` transcriptional signatures. Always flagged as PREDICTED
    (requires confirmatory FISH / RT-PCR / karyotype).
  - `pipeline/bulk_control_gate.pkl` (~2.3 KB) — 3-zone cross-platform biological healthy-vs-AML
    control gate (`control` / `indeterminate` / `not_excluded`) for unsorted bulk bone marrow RNA.
"""
from __future__ import annotations

import os
import pickle
import numpy as np
import pandas as pd
from scipy.special import expit, ndtri

HERE = os.path.dirname(os.path.abspath(__file__))
FUSION_PKL = os.path.join(HERE, "bulk_fusion_caller.pkl")
GATE_PKL = os.path.join(HERE, "bulk_control_gate.pkl")

_FUSION_META = {
    "t15_17": {"label": "PML::RARA (t(15;17) APL)", "test": "PML::RARA FISH / RT-PCR — SAME DAY",
               "urgent": True, "threshold": 0.45},
    "inv16": {"label": "CBFB::MYH11 (inv(16))", "test": "CBFB::MYH11 FISH / RT-PCR",
              "urgent": False, "threshold": 0.50},
    "t8_21": {"label": "RUNX1::RUNX1T1 (t(8;21))", "test": "RUNX1::RUNX1T1 FISH / RT-PCR",
              "urgent": False, "threshold": 0.50},
    "kmt2a": {"label": "KMT2A rearrangement (11q23)", "test": "KMT2A break-apart FISH / fusion RNA panel",
              "urgent": False, "threshold": 0.50},
    "complex_or_del7": {"label": "Complex karyotype / -7 / del(7q)", "test": "Conventional karyotype + chr7 FISH",
                        "urgent": False, "threshold": 0.55},
}


def _rank_probit_1d(vals: np.ndarray) -> np.ndarray:
    row = np.nan_to_num(np.asarray(vals, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    g = len(row)
    if g == 0:
        return np.zeros(0, dtype=np.float32)
    order = np.argsort(row, kind="mergesort")
    ranks = np.empty(g, dtype=np.float64)
    ranks[order] = (np.arange(g, dtype=np.float64) + 0.5) / float(g)
    zmask = (row == row[order[0]])
    if zmask.sum() > 1:
        ranks[zmask] = (0.5 * zmask.sum()) / float(g)
    return ndtri(np.clip(ranks, 1e-4, 1.0 - 1e-4)).astype(np.float32)


def _series_map(ser: pd.Series) -> dict[str, float]:
    out = {}
    for k, v in ser.items():
        ks = str(k).strip()
        try:
            fv = float(v)
            if np.isfinite(fv):
                out[ks] = fv
                if ks.startswith("ENSG") and "." in ks:
                    out.setdefault(ks.split(".")[0], fv)
                out.setdefault(ks.upper(), fv)
        except (TypeError, ValueError):
            pass
    return out


def predict_bulk_fusions(ser: pd.Series, model_path: str = FUSION_PKL) -> dict:
    """Predict canonical AML cytogenetic fusion signatures from a bulk expression Series."""
    if not os.path.exists(model_path):
        return {"available": False, "reason": "bulk_fusion_caller.pkl not built"}
    with open(model_path, "rb") as f:
        pkg = pickle.load(f)
    smap = _series_map(ser)
    genes_ens = pkg["genes_ens"]
    genes_sym = pkg["genes_sym"]
    vals = np.zeros(len(genes_ens), dtype=np.float64)
    matched = 0
    for i, (ge, gs) in enumerate(zip(genes_ens, genes_sym)):
        v = smap.get(gs)
        if v is None:
            v = smap.get(ge)
        if v is None:
            v = smap.get(str(gs).upper())
        if v is not None:
            vals[i] = v
            matched += 1
    cov = matched / max(len(genes_ens), 1)
    if cov < 0.40:
        return {"available": False, "reason": f"low gene overlap for fusion caller ({cov:.0%}, need >=40%)"}
    rp = _rank_probit_1d(vals)

    preds = []
    for cat, m in pkg["models"].items():
        z = np.clip((rp - m["mu"]) / m["sd"], -5.0, 5.0)
        dec = float(np.dot(z, m["coef"]) + m["intercept"])
        prob = float(expit(m["platt_a"] * dec + m["platt_b"]))
        pct = float(np.searchsorted(m["oof_sorted"], dec, side="right") / max(len(m["oof_sorted"]), 1))
        meta = _FUSION_META.get(cat, {"label": cat, "test": "Karyotype + FISH", "urgent": False, "threshold": 0.50})
        called = prob >= meta["threshold"]
        preds.append({
            "fusion": cat,
            "label": meta["label"],
            "call": "present" if called else "absent",
            "calibrated_probability": round(prob, 4),
            "cohort_percentile": round(pct, 4),
            "cv_auroc": m.get("cv_auroc"),
            "external_fimm_auroc": (m.get("external_fimm") or {}).get("auroc"),
            "urgent_apl_screen": bool(called and meta["urgent"]),
            "confirmatory_test": meta["test"],
            "source": "bulk_rna_fusion_signature (predicted — confirm by FISH/RT-PCR)",
        })
    preds.sort(key=lambda r: -(r["calibrated_probability"] or 0.0))
    return {
        "available": True,
        "version": pkg.get("version"),
        "gene_overlap": round(cov, 3),
        "predictions": preds,
        "called_fusions": [p["fusion"] for p in preds if p["call"] == "present"],
        "suspected_apl": any(p["urgent_apl_screen"] for p in preds),
        "note": pkg.get("note"),
    }


def score_bulk_control_gate(ser: pd.Series, model_path: str = GATE_PKL) -> dict:
    """3-zone biological healthy-vs-AML control gate for bulk RNA uploads."""
    if not os.path.exists(model_path):
        return {"available": False, "reason": "bulk_control_gate.pkl not built"}
    with open(model_path, "rb") as f:
        pkg = pickle.load(f)
    # Compute rank_probit over ALL genes supplied in the bulk profile (exact match to training!)
    # Also map ENSG IDs -> HGNC symbols via bulk_fusion_caller / clinical_response_model if needed.
    ens2sym = {}
    if any(str(g).startswith("ENSG") for g in list(ser.index)[:50]):
        try:
            if os.path.exists(FUSION_PKL):
                fp = pickle.load(open(FUSION_PKL, "rb"))
                for ge, gs in zip(fp.get("genes_ens") or [], fp.get("genes_sym") or []):
                    if ge and gs:
                        ens2sym[str(ge).split(".")[0]] = str(gs)
            crm = os.path.join(HERE, "clinical_response_model.pkl")
            if os.path.exists(crm):
                import sys as _sys
                if HERE not in _sys.path:
                    _sys.path.insert(0, HERE)
                cp = pickle.load(open(crm, "rb"))
                for ge, gs in (cp.get("ens2sym") or {}).items():
                    ens2sym.setdefault(str(ge).split(".")[0], str(gs))
        except Exception:
            pass
    idx_names = [str(g).strip() for g in ser.index]
    rp_all = _rank_probit_1d(ser.values)
    rp_map = {}
    for g, v in zip(idx_names, rp_all):
        fv = float(v)
        rp_map[g] = fv
        rp_map.setdefault(g.upper(), fv)
        g0 = g.split(".")[0]
        if g0 in ens2sym:
            sym = ens2sym[g0]
            rp_map.setdefault(sym, fv)
            rp_map.setdefault(sym.upper(), fv)

    bio_sigs = pkg["bio_sigs"]
    sig_names = pkg["sig_names"]
    means = {}
    matched_sigs = 0
    for k in sig_names:
        vals = [rp_map[g] for g in bio_sigs[k] if g in rp_map]
        if not vals:
            vals = [rp_map[g.upper()] for g in bio_sigs[k] if g.upper() in rp_map]
        if vals:
            matched_sigs += 1
            means[k] = float(np.mean(vals))
        else:
            means[k] = 0.0
    if matched_sigs < 8:
        return {"available": False, "reason": f"insufficient marrow signature genes ({matched_sigs}/{len(sig_names)})"}

    feats = [means[k] for k in sig_names] + [
        means["blast_prim"] - means["mature_neut"],
        means["lsc17_core"] - means["mature_neut"],
        means["myeloblast"] - means["sec_granule"],
        means["hox_leuk"] - means["mature_neut"],
        means["prolif"] - means["mature_t_nk"],
        max(means["blast_prim"], means["myeloblast"]) - max(means["mature_neut"], means["mature_eryth"]),
    ]
    x = np.asarray(feats, dtype=np.float32)
    z = np.clip((x - pkg["mu"]) / pkg["sd"], -5.0, 5.0)
    dec = float(np.dot(z, pkg["coef"]) + pkg["intercept"])
    p_aml = float(expit(pkg["platt_a"] * dec + pkg["platt_b"]))

    t_ctrl = float(pkg["t_control"])
    t_aml = float(pkg["t_aml"])
    if p_aml < t_ctrl:
        call = "control"
        note = "Bulk RNA biological marrow signature resembles healthy unsorted bone marrow rather than overt AML; verify specimen before interpreting AML models."
    elif p_aml < t_aml:
        call = "indeterminate"
        note = "Bulk RNA falls in the indeterminate zone (could be low-blast AML, remission, MDS, or healthy marrow); confirm diagnosis clinically."
    else:
        call = "not_excluded"
        note = "Bulk RNA biological signature is consistent with AML blast expansion (note: purified healthy CD34+ cells can also score high)."

    # Progenitor-sorted warning (high normal HSC/CD34 + low mature neutrophil + low myeloblast/HOX)
    hsc_hi = means.get("blast_prim", 0.0) > 1.2 and means.get("mature_neut", 0.0) < -0.2 and means.get("hox_leuk", 0.0) < 0.2
    return {
        "available": True,
        "modality": "bulk_rna_bio_signatures",
        "call": call,
        "p_diseased": round(p_aml, 4),
        "thresholds": {"control_below": t_ctrl, "aml_above": t_aml},
        "cv_auroc": pkg.get("cv_auroc"),
        "external_gse114868_auroc": (pkg.get("external_gse114868") or {}).get("auroc"),
        "progenitor_enriched_warning": bool(hsc_hi),
        "signatures": {k: round(v, 3) for k, v in means.items()},
        "note": note,
    }
