"""Phase D (bulk path, increment 1) — reference-based deconvolution of a bulk RNA-seq profile
into cell-state composition, the first input the per-patient panel needs for a NEW sample.

Why this exists: the altanalyze3 checkout has no turn-key bulk deconvolver (cellHarmony is
single-cell label-transfer), and the rna2* imputation models operate on per-cell-state
pseudobulks. So a bulk sample needs its cell-state FRACTIONS estimated. Standard approach:
a cell-state x gene signature built from the RNA atlas + non-negative least squares (NNLS).
Swap in CIBERSORTx / a curated signature later if preferred — `deconvolve` just needs a
signature DataFrame.

Validated by round-trip (`_bulk_validate.py`): sum an atlas sample's per-state pseudobulks into
a synthetic bulk, deconvolve, and confirm the recovered fractions track the known composition.
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

from .dataio import CELLSTATE_COL


def _cp10k(counts):
    """Linear counts-per-10k normalization (rows = obs, cols = genes)."""
    counts = np.asarray(counts, dtype=float)
    tot = counts.sum(axis=1, keepdims=True)
    tot[tot == 0] = 1.0
    return counts / tot * 1e4


def _load_rna(ctx):
    """Full (non-backed) RNA atlas load. Non-backed avoids the cluster anndata backed-CSR
    fancy-index segfault and is read once; the matrix is sparse counts."""
    cached = ctx.tables.get("_rna_adata")
    if cached is not None:
        return cached
    import anndata as ad
    a = ad.read_h5ad(ctx._modality_paths["RNA"])
    ctx.tables["_rna_adata"] = a
    return a


def cellstate_signature(ctx, min_pseudobulks=5, n_marker_genes=2000, adata=None):
    """Cell-state x gene CP10k signature from the RNA atlas pseudobulks (mean per state),
    restricted to the most cross-state-variable genes for a well-conditioned NNLS. Cached."""
    cached = ctx.tables.get("_cellstate_signature")
    if cached is not None:
        return cached
    a = adata if adata is not None else _load_rna(ctx)
    states = a.obs[CELLSTATE_COL].astype(str).values
    genes = [str(g) for g in a.var_names]
    X = a.X
    X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    cp = _cp10k(X).astype(np.float32)            # CP10k, float32 to halve peak memory
    del X
    # per-state mean via boolean masks (avoids materializing a 12k x 36k DataFrame)
    rows, kept = [], []
    for s in sorted(set(states)):
        m = (states == s)
        if m.sum() < min_pseudobulks:
            continue
        rows.append(cp[m].mean(axis=0))
        kept.append(s)
    sig = pd.DataFrame(np.vstack(rows), index=kept, columns=genes)
    markers = list(sig.var(axis=0).sort_values(ascending=False).head(n_marker_genes).index)
    sig = sig[markers]
    ctx.tables["_cellstate_signature"] = sig
    return sig


def deconvolve(bulk, signature):
    """bulk: Series gene->expression (raw counts or CP10k). signature: DataFrame state x gene.
    Returns Series state->fraction via NNLS on the shared genes (CP10k-scaled), summing to 1."""
    from scipy.optimize import nnls
    genes = [g for g in signature.columns if g in bulk.index]
    if not genes:
        return pd.Series(0.0, index=signature.index)
    S = signature[genes].to_numpy(dtype=float).T          # genes x states
    b = bulk.reindex(genes).fillna(0.0).to_numpy(dtype=float)
    if b.sum() > 0:
        b = b / b.sum() * 1e4                              # match the signature's CP10k scale
    x, _ = nnls(S, b)
    total = x.sum()
    if total == 0:
        return pd.Series(0.0, index=signature.index)
    return pd.Series(x / total, index=signature.index)


def synthetic_bulk(ctx, sample_key, adata=None):
    """Sum an atlas sample's per-cell-state RNA pseudobulks into a whole-sample 'bulk' profile
    (gene->summed counts) — used to round-trip-validate the deconvolution."""
    a = adata if adata is not None else _load_rna(ctx)
    pb = ctx.tables["pseudobulks"]
    rows = set(pb.index[pb["sample_key"] == sample_key])
    obs_names = a.obs_names.astype(str)
    mask = np.array([n in rows for n in obs_names])
    if not mask.any():
        return None
    X = a.X[mask]
    X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    return pd.Series(np.asarray(X).sum(axis=0).ravel(), index=[str(g) for g in a.var_names])


def deconvolve_to_composition(ctx, bulk, signature=None):
    """Public entry: bulk Series gene->counts -> cell-state fraction Series (a drop-in for the
    panel's `composition` row for a new sample)."""
    sig = signature if signature is not None else cellstate_signature(ctx)
    return deconvolve(bulk, sig)


# ---------------- Coarse 9-lineage bulk deconvolution + continuous stemness axis ----------------
# Replaces collinear 89-state NNLS (r ~ 0.18-0.22, 15% dominant match) with 9 orthogonal
# hematopoietic/AML lineages learned on within-sample rank-probit expression (platform-invariant).
COARSE_LINEAGES = [
    "HSC_MPP",
    "LMPP_GMP",
    "Promono_Granulocytic",
    "Monocytic",
    "DC",
    "Erythroid",
    "Megakaryocytic",
    "T_NK",
    "B_lineage",
]

_COARSE_PKL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "coarse_deconv.pkl")
_COARSE_CACHE = {}

_LSC17_W = {
    "DNMT3B": 0.0874, "ZBTB46": -0.0347, "NYNRIN": 0.00865, "ARHGAP22": -0.0138,
    "LAPTM4B": 0.00582, "MMRN1": 0.0258, "DPYSL3": 0.0284, "KIAA0125": 0.0196,
    "CDK6": -0.0704, "CPXM1": -0.0258, "SOCS2": 0.0271, "SMIM24": -0.0226,
    "EMP1": 0.0146, "NGFRAP1": 0.0465, "CD34": 0.0338, "AKR1C3": -0.0402, "GPR56": 0.0501,
}
_LSC17_ALIAS = {"KIAA0125": "FAM30A", "NGFRAP1": "BEX3", "GPR56": "ADGRG1"}


def _rank_probit_1d(vec):
    from scipy.stats import rankdata, norm
    a = np.nan_to_num(np.asarray(vec, float), nan=0.0, posinf=0.0, neginf=0.0)
    r = rankdata(a, method="average") / (len(a) + 1.0)
    return np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)


def deconvolve_coarse(bulk, model_path=_COARSE_PKL):
    """Deconvolve a single bulk (or pseudobulk) expression Series into 9 orthogonal AML/marrow
    lineages + continuous stemness/differentiation scores (LSC17, primitive-vs-monocytic axis,
    BCL2/MCL1 index). Platform-invariant via within-sample rank-probit normalization."""
    import pickle
    if not os.path.exists(model_path):
        return None
    m = _COARSE_CACHE.get(model_path)
    if m is None:
        m = pickle.load(open(model_path, "rb"))
        _COARSE_CACHE[model_path] = m
    genes = m["genes"]
    ens2sym = m.get("ens2sym") or {}
    gpos = {g: i for i, g in enumerate(genes)}
    vals = bulk.values if hasattr(bulk, "values") else np.asarray(bulk)
    keys = list(bulk.index if hasattr(bulk, "index") else range(len(vals)))
    vec = np.full(len(genes), np.nan, dtype=float)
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
    if matched < 0.70 * len(genes):
        return {"available": False, "reason": "too few matched genes (%d/%d; need >=70%%)" % (matched, len(genes))}
    # Compute rank-probit STRICTLY over matched genes (never zero-fill missing genes before ranking!)
    present_idx = np.where(np.isfinite(vec))[0]
    if float(np.std(vec[present_idx])) < 1e-12:
        return {"available": False, "reason": "constant or all-zero expression matrix (zero variance across genes)"}
    rp = np.zeros(len(genes), dtype=float)
    rp[present_idx] = _rank_probit_1d(vec[present_idx])
    z = np.clip((rp - m["mu"]) / m["sd"], -5.0, 5.0)
    raw = m["reg"].predict(z.reshape(1, -1))[0]
    frac = np.clip(raw, 0.0, None)
    s = float(frac.sum())
    if s > 0:
        frac = frac / s
    lineages = {nm: round(float(v), 4) for nm, v in zip(m["lineages"], frac)}
    dom = max(lineages, key=lineages.get)

    # Continuous primitive-vs-monocytic stemness axis (replaces brittle 3-class LSC RF)
    lsc17 = 0.0
    lsc_hits = 0
    for g, w in _LSC17_W.items():
        j = gpos.get(g) if g in gpos else gpos.get(_LSC17_ALIAS.get(g, ""))
        if j is not None and np.isfinite(vec[j]):
            lsc17 += w * float(rp[j]); lsc_hits += 1
    prim_frac = lineages.get("HSC_MPP", 0.0) + lineages.get("LMPP_GMP", 0.0)
    mono_frac = lineages.get("Monocytic", 0.0) + 0.5 * lineages.get("Promono_Granulocytic", 0.0)
    bcl2_j = gpos.get("BCL2")
    comp_j = [gpos[g] for g in ("MCL1", "BCL2L1", "BCL2A1") if g in gpos and np.isfinite(vec[gpos[g]])]
    bcl2_idx = (round(float(rp[bcl2_j] - np.mean(rp[comp_j])), 3)
                if (bcl2_j is not None and np.isfinite(vec[bcl2_j]) and comp_j) else None)
    per_lin = ((m.get("cv_metrics") or {}).get("per_lineage") or {})
    low_rel = [nm for nm, v in per_lin.items() if (v.get("pearson_r") or 1.0) < 0.60]

    return {
        "available": True,
        "lineages": lineages,
        "dominant_lineage": dom,
        "low_reliability_lineages": low_rel,
        "stemness": {
            "lsc17_rank_score": round(float(lsc17), 4),
            "lsc17_genes_matched": lsc_hits,
            "primitive_fraction": round(float(prim_frac), 4),
            "monocytic_fraction": round(float(mono_frac), 4),
            "primitive_minus_monocytic": round(float(prim_frac - mono_frac), 4),
            "bcl2_vs_mcl1_index": bcl2_idx,
        },
        "cv_validation": m.get("cv_metrics"),
        "validation_scope": "Single-cohort pseudobulk 5-fold CV (32266596, n=192) + external BeatAML bulk FAB M4/M5 transfer; not yet validated against matched bulk RNA + flow cytometry.",
        "genes_matched": int(matched),
    }
