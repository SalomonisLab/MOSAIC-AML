#!/usr/bin/env python3
"""Pure-NumPy runtime inference for MOSAIC-AML's Multi-Platform Single-Cell Attention-MIL
Control Gate & Malignant-Blast Localizer.

Loads `pipeline/sc_multiplatform_mil_weights.npz` (trained on CCHMC Blackwell RTX PRO 6000
across 4 independent scRNA cohorts spanning 10x Chromium v2/v3 + Seq-Well:
GSE185381, GSE235857, GSE120221, GSE116256 — 109 clean diagnosis/healthy donors after excluding
19 GSE116256 follow-up/remission specimens; advisory only, gate3_pass=False; the weights file is
version 5.0-bio-hybrid-mil-d0 and its metrics are in `deliverables/b6000_multiplatform_10x_mil_v5.json`).

Supports BOTH:
  - v4 (`4.0-bio-hybrid-mil`): ZERO-RAW-GENES Chemistry-Invariant Bio-Module + Lymphocyte
    Self-Calibration + Donor-Composition Hybrid MIL
  - v2 legacy (`DualHead_GRL_Bio_MIL_3seed`): backward compatibility if v2 weights are present

Zero PyTorch / DL dependencies at runtime — pure NumPy + SciPy!
"""
from __future__ import annotations

import json
import os
import pickle
import numpy as np
import scipy.sparse as sp
from scipy.special import expit
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
WEIGHTS_NPZ = os.path.join(HERE, "sc_multiplatform_mil_weights.npz")

_CACHE = None


def available(weights_path: str = WEIGHTS_NPZ) -> bool:
    return os.path.exists(weights_path)


def _load_ens2sym() -> dict[str, str]:
    ens2sym: dict[str, str] = {}
    for fname in ("bulk_fusion_caller.pkl", "clinical_response_model.pkl"):
        p = os.path.join(HERE, fname)
        if not os.path.exists(p):
            continue
        try:
            with open(p, "rb") as f:
                obj = pickle.load(f)
            if isinstance(obj, dict):
                for ge, gs in (obj.get("ens2sym") or {}).items():
                    if ge and gs:
                        ens2sym.setdefault(str(ge).split(".")[0], str(gs))
                for ge, gs in zip(obj.get("genes_ens") or [], obj.get("genes_sym") or []):
                    if ge and gs:
                        ens2sym.setdefault(str(ge).split(".")[0], str(gs))
        except Exception:
            pass
    return ens2sym


def _load_validation_summary(version: str) -> dict:
    """Load the audited JSON benchmark card from deliverables/ (never cherry-pick or omit zero-shot checks)."""
    candidates = (
        ["b6000_multiplatform_10x_mil_v5.json", "b6000_multiplatform_10x_mil_v4.json", "b6000_multiplatform_10x_mil_v2.json"]
        if (version.startswith("5.") or version.startswith("4.")) else
        ["b6000_multiplatform_10x_mil_v2.json", "b6000_multiplatform_10x_mil_v5.json"]
    )
    for fn in candidates:
        p = os.path.join(ROOT, "deliverables", fn)
        if os.path.exists(p):
            try:
                with open(p, encoding="utf-8") as f:
                    d = json.load(f)
                return {
                    "source_file": fn,
                    "gate3_pass": bool(d.get("gate3_pass", False)),
                    "zero_shot_unseen_10x": d.get("zero_shot_unseen_10x") or d.get("eval1_zero_shot_gse235857"),
                    "zero_shot_10x_to_seqwell": d.get("zero_shot_10x_to_seqwell_d0") or d.get("zero_shot_10x_to_seqwell") or d.get("eval2_zero_shot_10x_to_seqwell"),
                    "all_4_cohort_cv": d.get("all_4_cohort_cv") or d.get("eval3_all_4_cohorts_cv"),
                }
            except Exception:
                pass
    return {"gate3_pass": False}


def _load(weights_path: str = WEIGHTS_NPZ) -> dict:
    global _CACHE
    if _CACHE is not None and weights_path == WEIGHTS_NPZ:
        return _CACHE
    z = np.load(weights_path, allow_pickle=True)
    version = str(z["version"][0]) if "version" in z.files else "2.0-legacy"
    genes = [str(g) for g in z["genes"]]
    mod_names = [str(m) for m in z["module_names"]]
    mod_dict = json.loads(str(z["module_genes_json"][0]))
    n_seeds = int(z["n_seeds"][0])
    gate3_pass = bool(int(z["gate3_pass"][0])) if "gate3_pass" in z.files else False

    if version.startswith("5.") or version.startswith("4."):
        keys = [
            "c_ln_in_weight", "c_ln_in_bias",
            "c_fc1_weight", "c_fc1_bias", "c_ln1_weight", "c_ln1_bias",
            "attn_v_weight", "attn_v_bias", "attn_u_weight", "attn_u_bias",
            "attn_w_weight", "attn_w_bias", "head_attn_weight", "head_attn_bias",
            "head_cell_weight", "head_cell_bias",
            "b_fc1_weight", "b_fc1_bias", "b_ln1_weight", "b_ln1_bias",
            "head_bag_weight", "head_bag_bias",
        ]
        seeds = [{k: z[f"s{i}_{k}"].astype(np.float32) for k in keys} for i in range(n_seeds)]
        pkg = {
            "version": version,
            "genes": genes,
            "mod_names": mod_names,
            "mod_dict": mod_dict,
            "mu_s": z["mu_s"].astype(np.float32),
            "sd_s": z["sd_s"].astype(np.float32),
            "platt_a": float(z["platt_a"][0]),
            "platt_b": float(z["platt_b"][0]),
            "t_control": float(z["t_control"][0]),
            "t_aml": float(z["t_aml"][0]),
            "gate3_pass": gate3_pass,
            "seeds": seeds,
            "validation": _load_validation_summary(version),
        }
    else:
        keys = [
            "enc_w", "enc_b", "ln_w", "ln_b",
            "attn_v_w", "attn_v_b", "attn_u_w", "attn_u_b", "attn_w_w", "attn_w_b",
            "head_bag_w", "head_bag_b", "head_inst_w", "head_inst_b",
        ]
        seeds = [{k: z[f"s{i}_{k}"].astype(np.float32) for k in keys} for i in range(n_seeds)]
        pkg = {
            "version": version,
            "genes": genes,
            "mod_names": mod_names,
            "mod_dict": mod_dict,
            "mu": z["mu"].astype(np.float32),
            "sd": z["sd"].astype(np.float32),
            "platt_a": float(z["platt_a"][0]),
            "platt_b": float(z["platt_b"][0]),
            "t_control": float(z["t_control"][0]),
            "t_aml": float(z["t_aml"][0]),
            "gate3_pass": gate3_pass,
            "seeds": seeds,
            "validation": _load_validation_summary(version),
        }
    if weights_path == WEIGHTS_NPZ:
        _CACHE = pkg
    return pkg


def _linearize_if_prelog(sub: np.ndarray) -> np.ndarray:
    """Safely linearize pre-log-normalized scRNA matrices (handles ln(CP10k+1), ln(CPM+1),
    AND log2(CP10k+1) where max sits between 12.5 and 20 — fixing C6 max <= 12.5 bug!)."""
    if sub.size == 0:
        return sub
    nz = sub[sub > 0]
    if nz.size == 0:
        return sub
    mx = float(np.nanmax(nz))
    # Integer-valued matrices are raw UMI counts -> never exponentiate
    sample = nz[:min(5000, nz.size)]
    is_int_like = bool(np.allclose(sample, np.round(sample), atol=1e-4))
    if is_int_like:
        return sub
    # Non-integer floating-point matrix with log-like upper bound:
    # - ln(CP10k+1) or ln(CPM+1): max <= 14.5
    # - log2(CP10k+1) or log2(CPM+1): max <= 20.5 (base-2)
    if mx <= 14.5:
        return np.expm1(np.clip(sub, 0.0, 14.5)).astype(np.float32)
    if mx <= 20.5:
        # Distinguish log2-scaled normalized expression from linear TPM/CPM (linear CPM max >> 100)
        q99 = float(np.nanpercentile(nz, 99))
        if q99 <= 18.0:
            return np.maximum(np.power(2.0, np.clip(sub, 0.0, 20.5)) - 1.0, 0.0).astype(np.float32)
    return sub


def _extract_panel_matrix(adata, panel_genes: list[str], max_cells: int = 2500) -> tuple[np.ndarray, float]:
    """Extract (N_cells x len(panel_genes)) raw/linear count matrix from an AnnData (in-memory or backed)."""
    var_names = [str(g).strip() for g in adata.var_names]
    sym_map: dict[str, int] = {}
    for col in ("gene_symbols", "gene_symbol", "gene_name", "Gene", "feature_name", "symbol", "Symbol"):
        if hasattr(adata, "var") and col in adata.var.columns:
            for i, s in enumerate(adata.var[col].astype(str)):
                ss = s.strip()
                if ss and ss.lower() != "nan":
                    sym_map.setdefault(ss, i)
                    sym_map.setdefault(ss.upper(), i)
    for i, g in enumerate(var_names):
        sym_map.setdefault(g, i)
        sym_map.setdefault(g.upper(), i)

    # Ensembl ID fallback if var_names are ENSG... and no symbol column mapped them
    if any(g.startswith("ENSG") for g in var_names[:200]):
        ens2sym = _load_ens2sym()
        if ens2sym:
            for i, g in enumerate(var_names):
                g0 = g.split(".")[0]
                if g0 in ens2sym:
                    sym = ens2sym[g0]
                    sym_map.setdefault(sym, i)
                    sym_map.setdefault(sym.upper(), i)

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

    # Safe extraction for both in-memory sparse/dense AND HDF5-backed AnnData
    X_rows = adata.X[cidx]
    if sp.issparse(X_rows):
        sub = X_rows.tocsc()[:, src_cols].toarray().astype(np.float32)
    else:
        sub = np.asarray(X_rows, dtype=np.float32)[:, src_cols]

    sub = np.clip(np.nan_to_num(sub, nan=0.0, posinf=0.0, neginf=0.0), 0.0, None)
    sub = _linearize_if_prelog(sub)

    X_full = np.zeros((len(cidx), len(panel_genes)), dtype=np.float32)
    X_full[:, dst_cols] = sub
    return X_full, cov


def _ln_np(x: np.ndarray, w: np.ndarray, b: np.ndarray) -> np.ndarray:
    return (x - x.mean(axis=-1, keepdims=True)) / np.sqrt(x.var(axis=-1, keepdims=True) + 1e-5) * w + b


def _gelu_np(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + np.tanh(np.sqrt(2.0 / np.pi) * (x + 0.044715 * (x ** 3))))


def _build_features_v4(X_counts: np.ndarray, pkg: dict) -> tuple[np.ndarray, np.ndarray]:
    """Exact pure-NumPy match to b6000_multiplatform_10x_mil_v4/v5 (ZERO raw gene dims!).
    NOTE: `totals` is computed over the 232-gene curated panel followed by per-cell L2 normalization
    to match the exact preprocessing in b6000_multiplatform_10x_mil_v3/v5 training."""
    X = np.clip(np.asarray(X_counts, dtype=np.float32), 0.0, None)
    totals = X.sum(axis=1, keepdims=True)
    X_log = np.log1p(X / np.maximum(totals, 1.0) * 1e4)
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
    M = np.concatenate(mods, axis=1)  # (N, 15)

    # Internal Normal-Lymphocyte Self-Calibration
    lymph_score = np.maximum.reduce([M[:, 8], M[:, 9], M[:, 10]]) - np.maximum.reduce(
        [M[:, 0], M[:, 1], M[:, 2], M[:, 3], M[:, 4], M[:, 6]]
    )
    n = X_l2.shape[0]
    k_ref = max(10, min(80, int(round(0.10 * n))))
    ref_idx = np.argsort(lymph_score)[-k_ref:]
    if float(np.median(lymph_score[ref_idx])) > 0.02:
        ref_M = np.median(M[ref_idx], axis=0, keepdims=True)
    else:
        ref_M = np.median(M, axis=0, keepdims=True)
    M_rel = M - ref_M

    blast_max = np.maximum.reduce([M[:, 0], M[:, 1], M[:, 2]])
    mature_max = np.maximum.reduce([M[:, 4], M[:, 6], M[:, 8], M[:, 9], M[:, 10]])
    c_blast_vs_mature = (blast_max - mature_max)[:, None]
    c_lsc_vs_norm_hsc = (M[:, 1] - M[:, 0])[:, None]
    c_myelo_vs_neut = (0.5 * (M[:, 1] + M[:, 2]) - M[:, 4])[:, None]
    c_blast_prolif = (blast_max * M[:, 12])[:, None]
    X_bio = np.concatenate(
        [M * 3.0, M_rel * 3.0, c_blast_vs_mature * 3.0, c_lsc_vs_norm_hsc * 3.0, c_myelo_vs_neut * 3.0, c_blast_prolif * 3.0],
        axis=1,
    ).astype(np.float32)

    dom = np.argmax(M[:, :12], axis=1)
    comp_frac = np.bincount(dom, minlength=12).astype(np.float32) / max(n, 1)
    m_rel_mean = M_rel.mean(axis=0).astype(np.float32)
    eps = 0.015
    if pkg["version"].startswith("5."):
        pb_mean = X_l2.mean(axis=0).astype(np.float64)
        pb_rank = (rankdata(pb_mean) - 0.5) / max(len(pb_mean), 1)
        pb_mods = np.array(
            [float(pb_rank[[g2i[g] for g in pkg["mod_dict"].get(mn, []) if g in g2i]].mean())
             if [g2i[g] for g in pkg["mod_dict"].get(mn, []) if g in g2i] else 0.5
             for mn in pkg["mod_names"]],
            dtype=np.float32,
        )
        f_prim_blast = float(comp_frac[0] + comp_frac[1] + comp_frac[2])
        f_leuk_plus_mono = float(comp_frac[1] + comp_frac[2] + 0.5 * comp_frac[3])
        f_norm_hsc = float(comp_frac[0])
        f_neut = float(comp_frac[4])
        f_mature_all = float(comp_frac[4] + comp_frac[6] + comp_frac[8] + comp_frac[9] + comp_frac[10] + comp_frac[11])
        f_prolif_myel = float(((np.maximum(blast_max, M[:, 3]) > mature_max) & (M[:, 12] > 0.08)).mean())
        q90_bm = float(np.quantile(blast_max - mature_max, 0.90))
        q95_lsc_hsc = float(np.quantile(M[:, 1] - M[:, 0], 0.95))
        pb_aml_vs_mature = float((pb_mods[1] + pb_mods[2] + pb_mods[12]) / 3.0 - (pb_mods[4] + pb_mods[6] + pb_mods[8] + pb_mods[10]) / 4.0)
        p_nz = comp_frac[comp_frac > 0]
        entropy = float(-(p_nz * np.log(p_nz)).sum())
        ratios = np.array([
            np.log((f_prim_blast + eps) / (f_mature_all + eps)),
            np.log((f_leuk_plus_mono + eps) / (f_neut + eps)),
            np.log((f_leuk_plus_mono + eps) / (f_norm_hsc + eps)),
            f_prim_blast, f_mature_all, f_prolif_myel, q90_bm, q95_lsc_hsc, pb_aml_vs_mature, entropy,
        ], dtype=np.float32)
        S_bag = np.concatenate([comp_frac, m_rel_mean, pb_mods, ratios]).astype(np.float32)
    else:
        f_blast = float(comp_frac[0] + comp_frac[1] + comp_frac[2])
        f_leuk = float(comp_frac[1] + comp_frac[2])
        f_norm_hsc = float(comp_frac[0])
        f_mature_myel = float(comp_frac[4] + comp_frac[6])
        f_mature_all = float(comp_frac[4] + comp_frac[6] + comp_frac[8] + comp_frac[9] + comp_frac[10] + comp_frac[11])
        f_prolif_blast = float(((blast_max > mature_max) & (M[:, 12] > 0.08)).mean())
        q90_bm = float(np.quantile(blast_max - mature_max, 0.90))
        q95_lsc_hsc = float(np.quantile(M[:, 1] - M[:, 0], 0.95))
        q90_lsc_rel = float(np.quantile(M_rel[:, 1], 0.90))
        p_nz = comp_frac[comp_frac > 0]
        entropy = float(-(p_nz * np.log(p_nz)).sum())
        ratios = np.array([
            np.log((f_blast + eps) / (f_mature_all + eps)),
            np.log((f_leuk + eps) / (f_mature_myel + eps)),
            np.log((f_leuk + eps) / (f_norm_hsc + eps)),
            f_blast, f_mature_all, f_prolif_blast, q90_bm, q95_lsc_hsc, q90_lsc_rel, entropy,
        ], dtype=np.float32)
        S_bag = np.concatenate([comp_frac, m_rel_mean, ratios]).astype(np.float32)
    return X_bio, S_bag


def _forward_v4(w: dict[str, np.ndarray], x_bio: np.ndarray, s_bag_z: np.ndarray, top_frac: float = 0.04):
    h0 = _ln_np(x_bio, w["c_ln_in_weight"], w["c_ln_in_bias"])
    h = _gelu_np(_ln_np(h0 @ w["c_fc1_weight"].T + w["c_fc1_bias"], w["c_ln1_weight"], w["c_ln1_bias"]))
    v = np.tanh(h @ w["attn_v_weight"].T + w["attn_v_bias"])
    u = expit(h @ w["attn_u_weight"].T + w["attn_u_bias"])
    a_raw = ((v * u) @ w["attn_w_weight"].T + w["attn_w_bias"]).reshape(-1)
    a_raw = a_raw - np.max(a_raw)
    a = np.exp(a_raw)
    a = a / np.sum(a)
    pooled = (a[:, None] * h).sum(axis=0)
    l_attn = float(np.dot(pooled, w["head_attn_weight"].reshape(-1)) + w["head_attn_bias"].reshape(-1)[0])
    cell_l = (h @ w["head_cell_weight"].T + w["head_cell_bias"]).reshape(-1)
    p_cell = expit(cell_l)
    k = max(5, min(len(p_cell), int(round(top_frac * len(p_cell)))))
    top_p = float(np.partition(p_cell, -k)[-k:].mean())
    l_top = 5.0 * (0.70 * top_p + 0.30 * float(p_cell.mean()) - 0.35)
    hb = _gelu_np(_ln_np(s_bag_z @ w["b_fc1_weight"].T + w["b_fc1_bias"], w["b_ln1_weight"], w["b_ln1_bias"]))
    l_comp = float(np.dot(hb, w["head_bag_weight"].reshape(-1)) + w["head_bag_bias"].reshape(-1)[0])
    l_final = 0.30 * l_attn + 0.30 * l_top + 0.40 * l_comp
    return l_final, cell_l


def _build_features_v2(X_counts: np.ndarray, pkg: dict) -> np.ndarray:
    totals = X_counts.sum(axis=1, keepdims=True)
    X_log = np.log1p(X_counts / np.maximum(totals, 1.0) * 1e4)
    norms = np.linalg.norm(X_log, axis=1, keepdims=True)
    X_l2 = X_log / np.maximum(norms, 1e-6)
    g2i = {g: i for i, g in enumerate(pkg["genes"])}
    mods = []
    for mn in pkg["mod_names"]:
        idxs = [g2i[g] for g in pkg["mod_dict"].get(mn, []) if g in g2i]
        mods.append(X_l2[:, idxs].mean(axis=1, keepdims=True) if idxs else np.zeros((X_l2.shape[0], 1), dtype=np.float32))
    M = np.concatenate(mods, axis=1)
    blast_max = np.maximum.reduce([M[:, 0], M[:, 1], M[:, 2]])
    mature_max = np.maximum.reduce([M[:, 4], M[:, 6], M[:, 8], M[:, 9], M[:, 10]])
    c_blast_vs_mature = (blast_max - mature_max)[:, None]
    c_leuk_vs_neut = (0.5 * (M[:, 1] + M[:, 2]) - M[:, 4])[:, None]
    c_blast_prolif = (blast_max * M[:, 12])[:, None]
    return np.concatenate([X_l2, M * 3.0, c_blast_vs_mature * 3.0, c_leuk_vs_neut * 3.0, c_blast_prolif * 3.0], axis=1).astype(np.float32)


def _forward_v2(w: dict[str, np.ndarray], xn: np.ndarray):
    z = xn @ w["enc_w"].T + w["enc_b"]
    h = _gelu_np(_ln_np(z, w["ln_w"], w["ln_b"]))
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
    return 0.5 * logit_attn + 0.5 * logit_topk, inst_logits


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

    logits, inst_list = [], []
    if pkg["version"].startswith("5.") or pkg["version"].startswith("4."):
        X_bio, S_bag = _build_features_v4(X_cnt, pkg)
        s_z = np.clip((S_bag - pkg["mu_s"]) / pkg["sd_s"], -5.0, 5.0)
        tf = 0.05 if pkg["version"].startswith("5.") else 0.04
        for w in pkg["seeds"]:
            l, il = _forward_v4(w, X_bio, s_z, top_frac=tf)
            logits.append(l)
            inst_list.append(il)
        model_label = f"BioHybrid_MIL_{pkg['version']}_{len(pkg['seeds'])}seed (pure-NumPy, zero raw genes, 4 cohorts: 10x + Seq-Well)"
    else:
        X_feat = _build_features_v2(X_cnt, pkg)
        xn = np.clip((X_feat - pkg["mu"]) / pkg["sd"], -5.0, 5.0)
        for w in pkg["seeds"]:
            l, il = _forward_v2(w, xn)
            logits.append(l)
            inst_list.append(il)
        model_label = f"DualHead_GRL_Bio_MIL_{len(pkg['seeds'])}seed (pure-NumPy, 4 cohorts: 10x + Seq-Well)"

    mean_logit = float(np.mean(logits))
    p_aml = float(expit(pkg["platt_a"] * mean_logit + pkg["platt_b"]))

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

    val_meta = pkg.get("validation") or {}
    n_donors_clean = val_meta.get("n_donors") or val_meta.get("n_clean_donors") or (109 if str(pkg["version"]).startswith("5.") else 128)
    return {
        "available": True,
        "version": pkg["version"],
        "model": model_label,
        "gate3_pass": bool(pkg["gate3_pass"]),
        "call": call,
        "p_diseased": round(p_aml, 4),
        "estimated_malignant_cell_fraction": round(est_blast_frac, 3),
        "top5pct_cell_malignancy_score": round(top5_cell_p, 3),
        "n_cells_scored": int(X_cnt.shape[0]),
        "gene_overlap": round(cov, 3),
        "validation": val_meta,
        "note": (f"Trained on {int(n_donors_clean)} clean diagnosis/healthy donors across 10x Chromium "
                 "(GSE185381, GSE235857, GSE120221) and Seq-Well (GSE116256 D0+Healthy). Estimates both "
                 "sample-level AML vs healthy marrow probability and cell-level malignant blast fraction."
                 + ("" if pkg["gate3_pass"] else " Advisory mode (gate3_pass=False): cannot hard-suppress AML layers.")),
    }
