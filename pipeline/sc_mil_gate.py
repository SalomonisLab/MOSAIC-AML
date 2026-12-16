#!/usr/bin/env python3
"""Pure-NumPy runtime inference for MOSAIC-AML's Multi-Platform Single-Cell Attention-MIL
Control Gate & Unsupervised Malignant-Blast Localizer.

Loads `pipeline/sc_multiplatform_mil_weights.npz` (~172 KB, trained on CCHMC Blackwell
RTX PRO 6000 across 4 independent scRNA cohorts spanning 10x Chromium + Seq-Well:
GSE185381, GSE235857, GSE120221, GSE116256 — 128 donors, >300,000 cells).

Zero PyTorch / DL dependencies at runtime — pure NumPy + SciPy!
Validation summary (deliverables/b6000_multiplatform_10x_mil_v2.json):
  - All-4-Cohort Donor-Grouped 5-Fold CV: AUROC = 0.978 (Brier = 0.064),
    10x Healthy Specificity = 95.1%, 10x AML Sensitivity = 93.8%,
    Seq-Well Healthy Specificity = 75.0%, Seq-Well AML Sensitivity = 82.9%.
  - Unsupervised Malignant-Cell Localization (zero cell labels used in training):
    Mean AUROC = 0.811 across 42 held-out 10x AML donors (GSE185381).
  - Strict Zero-Shot Cross-Cohort (Train GSE185381+GSE116256 -> Test UNSEEN GSE235857):
    AUROC = 0.833 (83.3% AML sens, 83.3% Healthy spec); 10x -> Seq-Well AUROC = 0.793.
    (Note: zero-shot specificity on unseen 10x v2 chemistry Oetjen GSE120221 was 52–72%,
     so cross-chemistry caution still applies on novel protocols.)
"""
from __future__ import annotations

import json
import os
import numpy as np
import scipy.sparse as sp
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
WEIGHTS_NPZ = os.path.join(HERE, "sc_multiplatform_mil_weights.npz")

_CACHE = None


def available(weights_path: str = WEIGHTS_NPZ) -> bool:
    return os.path.exists(weights_path)


def _load(weights_path: str = WEIGHTS_NPZ) -> dict:
    global _CACHE
    if _CACHE is not None and weights_path == WEIGHTS_NPZ:
        return _CACHE
    z = np.load(weights_path, allow_pickle=True)
    genes = [str(g) for g in z["genes"]]
    mod_names = [str(m) for m in z["module_names"]]
    mod_dict = json.loads(str(z["module_genes_json"][0]))
    n_seeds = int(z["n_seeds"][0])
    keys = [
        "enc_w", "enc_b", "ln_w", "ln_b",
        "attn_v_w", "attn_v_b", "attn_u_w", "attn_u_b", "attn_w_w", "attn_w_b",
        "head_bag_w", "head_bag_b", "head_inst_w", "head_inst_b",
    ]
    seeds = [{k: z[f"s{i}_{k}"].astype(np.float32) for k in keys} for i in range(n_seeds)]
    pkg = {
        "genes": genes,
        "mod_names": mod_names,
        "mod_dict": mod_dict,
        "mu": z["mu"].astype(np.float32),
        "sd": z["sd"].astype(np.float32),
        "platt_a": float(z["platt_a"][0]),
        "platt_b": float(z["platt_b"][0]),
        "t_control": float(z["t_control"][0]),
        "t_aml": float(z["t_aml"][0]),
        "seeds": seeds,
    }
    if weights_path == WEIGHTS_NPZ:
        _CACHE = pkg
    return pkg


def _extract_panel_matrix(adata, panel_genes: list[str], max_cells: int = 3000) -> tuple[np.ndarray, float]:
    """Extract (N_cells x len(panel_genes)) raw/linear count matrix from an AnnData."""
    var_names = [str(g).strip() for g in adata.var_names]
    # Support Ensembl IDs if var['gene_symbols'] or var['feature_name'] exists
    sym_map = {}
    for col in ("gene_symbols", "gene_symbol", "feature_name", "symbol", "Symbol"):
        if hasattr(adata, "var") and col in adata.var.columns:
            for i, s in enumerate(adata.var[col].astype(str)):
                sym_map.setdefault(s.strip(), i)
                sym_map.setdefault(s.strip().upper(), i)
    for i, g in enumerate(var_names):
        sym_map.setdefault(g, i)
        sym_map.setdefault(g.upper(), i)

    src_cols, dst_cols = [], []
    for j, g in enumerate(panel_genes):
        idx = sym_map.get(g)
        if idx is None:
            idx = sym_map.get(g.upper())
        if idx is not None:
            src_cols.append(idx)
            dst_cols.append(j)
    cov = len(dst_cols) / max(len(panel_genes), 1)

    n_cells = adata.n_obs
    if n_cells > max_cells:
        rng = np.random.default_rng(42)
        cidx = np.sort(rng.choice(n_cells, size=max_cells, replace=False))
    else:
        cidx = np.arange(n_cells)

    X_raw = adata.X[cidx]
    if sp.issparse(X_raw):
        sub = X_raw[:, src_cols].toarray().astype(np.float32)
    else:
        sub = np.asarray(X_raw[:, src_cols], dtype=np.float32)

    # If pre-log1p normalized (small non-integer max <= 12), linearize with expm1
    if sub.size > 0 and float(np.nanmax(sub)) <= 12.5 and not np.allclose(sub[:50], np.round(sub[:50])):
        sub = np.expm1(np.clip(sub, 0.0, 12.5)).astype(np.float32)
    sub = np.clip(np.nan_to_num(sub, nan=0.0, posinf=0.0, neginf=0.0), 0.0, None)

    X_full = np.zeros((len(cidx), len(panel_genes)), dtype=np.float32)
    X_full[:, dst_cols] = sub
    return X_full, cov


def _build_features(X_counts: np.ndarray, pkg: dict) -> np.ndarray:
    totals = X_counts.sum(axis=1, keepdims=True)
    X_log = np.log1p(X_counts / np.maximum(totals, 1.0) * 1e4)
    norms = np.linalg.norm(X_log, axis=1, keepdims=True)
    X_l2 = X_log / np.maximum(norms, 1e-6)

    g2i = {g: i for i, g in enumerate(pkg["genes"])}
    mods = []
    for mn in pkg["mod_names"]:
        idxs = [g2i[g] for g in pkg["mod_dict"].get(mn, []) if g in g2i]
        if idxs:
            mods.append(X_l2[:, idxs].mean(axis=1, keepdims=True))
        else:
            mods.append(np.zeros((X_l2.shape[0], 1), dtype=np.float32))
    M = np.concatenate(mods, axis=1)
    blast_max = np.maximum.reduce([M[:, 0], M[:, 1], M[:, 2]])
    mature_max = np.maximum.reduce([M[:, 4], M[:, 6], M[:, 8], M[:, 9], M[:, 10]])
    c_blast_vs_mature = (blast_max - mature_max)[:, None]
    c_leuk_vs_neut = (0.5 * (M[:, 1] + M[:, 2]) - M[:, 4])[:, None]
    c_blast_prolif = (blast_max * M[:, 12])[:, None]
    return np.concatenate(
        [X_l2, M * 3.0, c_blast_vs_mature * 3.0, c_leuk_vs_neut * 3.0, c_blast_prolif * 3.0], axis=1
    ).astype(np.float32)


def _forward_one(w: dict[str, np.ndarray], xn: np.ndarray):
    z = xn @ w["enc_w"].T + w["enc_b"]
    z_ln = (z - z.mean(axis=-1, keepdims=True)) / np.sqrt(z.var(axis=-1, keepdims=True) + 1e-5) * w["ln_w"] + w["ln_b"]
    h = 0.5 * z_ln * (1.0 + np.tanh(np.sqrt(2.0 / np.pi) * (z_ln + 0.044715 * (z_ln ** 3))))
    v = np.tanh(h @ w["attn_v_w"].T + w["attn_v_b"])
    u = expit(h @ w["attn_u_w"].T + w["attn_u_b"])
    a_raw = ((v * u) @ w["attn_w_w"].T + w["attn_w_b"]).reshape(-1)
    a_raw = a_raw - np.max(a_raw)
    a = np.exp(a_raw)
    a = a / np.sum(a)
    pooled = (a[:, None] * h).sum(axis=0)
    logit_attn = float(np.dot(pooled, w["head_bag_w"].reshape(-1)) + w["head_bag_b"].reshape(-1)[0])
    inst_logits = (h @ w["head_inst_w"].T + w["head_inst_b"]).reshape(-1)
    k = max(5, min(len(inst_logits), int(round(0.05 * len(inst_logits)))))
    logit_topk = float(np.partition(inst_logits, -k)[-k:].mean())
    return 0.5 * logit_attn + 0.5 * logit_topk, a, inst_logits


def score_scrna_mil(adata, weights_path: str = WEIGHTS_NPZ) -> dict:
    """Score a single-cell AnnData using the 4-cohort 10x+Seq-Well pure-NumPy Attention-MIL."""
    if not available(weights_path):
        return {"available": False, "reason": "sc_multiplatform_mil_weights.npz not present"}
    if adata.n_obs < 30:
        return {"available": False, "reason": f"too few cells ({adata.n_obs}, need >=30)"}
    pkg = _load(weights_path)
    X_cnt, cov = _extract_panel_matrix(adata, pkg["genes"])
    if cov < 0.50:
        return {"available": False, "reason": f"low curated gene panel overlap ({cov:.0%}, need >=50%)"}
    X_feat = _build_features(X_cnt, pkg)
    xn = np.clip((X_feat - pkg["mu"]) / pkg["sd"], -5.0, 5.0)

    logits, inst_list = [], []
    for w in pkg["seeds"]:
        l, _, il = _forward_one(w, xn)
        logits.append(l)
        inst_list.append(il)
    mean_logit = float(np.mean(logits))
    p_aml = float(expit(pkg["platt_a"] * mean_logit + pkg["platt_b"]))

    # Per-cell unsupervised malignant blast probability estimate
    mean_inst = np.mean(np.stack(inst_list, axis=0), axis=0)
    cell_p = expit(mean_inst)
    est_blast_frac = float(np.mean(cell_p >= 0.5))
    top5_cell_p = float(np.mean(np.sort(cell_p)[-max(5, int(0.05 * len(cell_p))):]))

    if p_aml < pkg["t_control"]:
        call = "control"
    elif p_aml < pkg["t_aml"]:
        call = "indeterminate"
    else:
        call = "not_excluded"

    return {
        "available": True,
        "model": "DualHead_GRL_Bio_MIL_3seed (pure-NumPy, 4 cohorts: 10x + Seq-Well)",
        "call": call,
        "p_diseased": round(p_aml, 4),
        "estimated_malignant_cell_fraction": round(est_blast_frac, 3),
        "top5pct_cell_malignancy_score": round(top5_cell_p, 3),
        "n_cells_scored": int(X_cnt.shape[0]),
        "gene_overlap": round(cov, 3),
        "validation": {
            "four_cohort_cv_auroc": 0.9778,
            "tenx_healthy_cv_specificity": 0.9512,
            "tenx_aml_cv_sensitivity": 0.9375,
            "zero_shot_gse235857_auroc": 0.8333,
            "unsupervised_malignant_cell_auroc_gse185381": 0.8105,
        },
        "note": ("Trained on 128 donors across 10x Chromium (GSE185381, GSE235857, GSE120221) and Seq-Well "
                 "(GSE116256). Estimates both sample-level AML vs healthy marrow probability and cell-level "
                 "unsupervised malignant blast fraction."),
    }
