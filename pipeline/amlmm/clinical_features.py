"""Platform-invariant clinical response features (rank-probit + LSC17 + primitive/monocytic axis).

Shared by both offline training (`train_clinical_response.py`) and packaged desktop runtime
(`clinical_response_layer.py`) so the bundled app never imports training scripts.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import norm, rankdata

# Full 17/17 Ng et al. (Nature 2016) LSC17 stemness signature
LSC17_GENES = [
    "DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3",
    "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34",
    "AKR1C3", "GPR56",
]
LSC17_ALIASES = {"KIAA0125": "FAM30A", "NGFRAP1": "BEX3", "GPR56": "ADGRG1"}
LSC17_WEIGHTS = {
    "DNMT3B": 0.0874, "ZBTB46": -0.0347, "NYNRIN": 0.00865, "ARHGAP22": -0.0138,
    "LAPTM4B": 0.00582, "MMRN1": 0.0258, "DPYSL3": 0.0284, "KIAA0125": 0.0196,
    "CDK6": -0.0704, "CPXM1": -0.0258, "SOCS2": 0.0271, "SMIM24": -0.0226,
    "EMP1": 0.0146, "NGFRAP1": 0.0465, "CD34": 0.0338, "AKR1C3": -0.0402, "GPR56": 0.0501,
}
PRIMITIVE_MARKERS = ["CD34", "PROM1", "HLF", "MECOM", "HOXA9", "HOXA10", "MEIS1", "MSI2", "KIT", "FLT3", "BCL2"]
MONOCYTIC_MARKERS = ["CD14", "LYZ", "S100A8", "S100A9", "S100A12", "FCN1", "VCAN", "CSF1R", "LILRB4", "MCL1", "BCL2A1"]


def rank_probit_rows(X):
    """Within-sample rank-normal transform (n_samples x n_genes), invariant to platform scaling."""
    A = np.nan_to_num(np.atleast_2d(np.asarray(X, float)), nan=0.0, posinf=0.0, neginf=0.0)
    G = A.shape[1]
    out = np.empty_like(A, dtype=np.float64)
    for i in range(A.shape[0]):
        r = rankdata(A[i], method="average") / (G + 1.0)
        out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    return out


def curated_scores(R, gpos):
    """Compute platform-invariant biological summary features from rank-probit matrix R."""
    n = R.shape[0]
    lsc = np.zeros(n)
    lsc_hits = 0
    for g, w in LSC17_WEIGHTS.items():
        j = gpos.get(g) if g in gpos else gpos.get(LSC17_ALIASES.get(g, ""))
        if j is not None:
            lsc += w * R[:, j]
            lsc_hits += 1
    prim_idx = [gpos[g] for g in PRIMITIVE_MARKERS if g in gpos]
    mono_idx = [gpos[g] for g in MONOCYTIC_MARKERS if g in gpos]
    prim = R[:, prim_idx].mean(1) if prim_idx else np.zeros(n)
    mono = R[:, mono_idx].mean(1) if mono_idx else np.zeros(n)
    bcl2_j = gpos.get("BCL2")
    comp_j = [gpos[g] for g in ("MCL1", "BCL2L1", "BCL2A1") if g in gpos]
    bcl2_ratio = (R[:, bcl2_j] - R[:, comp_j].mean(1)) if (bcl2_j is not None and comp_j) else np.zeros(n)
    return np.column_stack([lsc, prim, mono, prim - mono, bcl2_ratio]), lsc_hits
