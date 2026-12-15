#!/usr/bin/env python3
"""Train and 5-fold cross-validate the 9-lineage coarse bulk deconvolver on real paired
single-cell ground truth (32266596: 192 patients, 187,418 annotated single cells).

Replaces the collinear 89-state NNLS deconvolver (median r ~ 0.18-0.22, 15% dominant match)
with 9 orthogonal hematopoietic/AML lineages using within-sample rank-probit features so it
transfers across bulk RNA-seq and scRNA platforms at n=1.

Outputs:
  pipeline/coarse_deconv.pkl
  deliverables/coarse_deconv_validation.json
"""
import os, sys, json, time, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm, pearsonr, spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold
from amlmm.bulk import COARSE_LINEAGES

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DL = os.path.dirname(ROOT)
BULK_NPZ = os.path.join(DL, "32266596_experiments", "data", "32266596_bulk_equiv.npz")
CELL_META = os.path.join(DL, "32266596_cell_metadata.tsv")
OUT_PKL = os.path.join(HERE, "coarse_deconv.pkl")
OUT_JSON = os.path.join(ROOT, "deliverables", "coarse_deconv_validation.json")


def map_cluster(c):
    """Map 32266596 projected cell clusters onto 9 biologically orthogonal hematopoietic/AML lineages.
    NOTE: Match Promonocyte & Eosinophil into Promono_Granulocytic (NOT LMPP_GMP or mature Monocytic!)."""
    s = str(c)
    sl = s.lower()
    if "hsc" in sl or "mpp" in sl:
        return "HSC_MPP"
    if "lymphomyeloid" in sl or "lmpp" in sl or "gmp" in sl:
        return "LMPP_GMP"
    if "promonocyte" in sl or "promyelocyte" in sl or "myelocyte" in sl or "eosinophil" in sl or "neutrophil" in sl or "basophil" in sl:
        return "Promono_Granulocytic"
    if "monocyte" in sl or "macrophage" in sl:
        return "Monocytic"
    if "dendritic" in sl or "pdc" in sl or "cdc" in sl:
        return "DC"
    if "erythroid" in sl or "erythro" in sl:
        return "Erythroid"
    if "megakaryocyte" in sl:
        return "Megakaryocytic"
    if "t cell" in sl or "nk" in sl:
        return "T_NK"
    if "b cell" in sl or "plasma" in sl or "pre-b" in sl or "pro-b" in sl:
        return "B_lineage"
    return None


def rank_probit_rows(X):
    A = np.nan_to_num(np.atleast_2d(np.asarray(X, float)), nan=0.0, posinf=0.0, neginf=0.0)
    G = A.shape[1]
    out = np.empty_like(A, dtype=np.float64)
    for i in range(A.shape[0]):
        r = rankdata(A[i], method="average") / (G + 1.0)
        out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    return out


def main():
    t0 = time.time()
    cm = pd.read_csv(CELL_META, sep="\t", usecols=["RhapsodyID", "projected.cluster"])
    cm["lineage"] = cm["projected.cluster"].map(map_cluster)
    cm = cm.dropna(subset=["lineage"])
    counts = pd.crosstab(cm["RhapsodyID"].astype(str), cm["lineage"]).reindex(columns=COARSE_LINEAGES, fill_value=0)
    fracs = counts.div(counts.sum(axis=1).replace(0, 1), axis=0)

    z = np.load(BULK_NPZ, allow_pickle=True)
    pats = [str(p) for p in z["patients"]]
    genes_all = [str(g) for g in z["genes"]]
    cp10k = z["cp10k"].astype(np.float64)

    # Intersect with BeatAML/shipped gene universe so bulk uploads match cleanly
    bp_path = os.path.join(HERE, "bulk_mutation_predictor.pkl")
    ens2sym = {}
    ship_syms = None
    if os.path.exists(bp_path):
        bp = pickle.load(open(bp_path, "rb"))
        for sym, ens in (bp.sym2ens or {}).items():
            ens2sym.setdefault(str(ens), str(sym))
        ship_syms = set(bp.sym2ens.keys())

    # Align patients
    keep_rows = [i for i, p in enumerate(pats) if p in fracs.index]
    p_kept = [pats[i] for i in keep_rows]
    Y = fracs.loc[p_kept].values.astype(np.float64)
    X_full = cp10k[keep_rows]

    # Ensure LSC17 + BCL2 family + key lineage markers are retained
    must_syms = {"DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3",
                 "KIAA0125", "FAM30A", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1",
                 "BEX3", "CD34", "AKR1C3", "GPR56", "ADGRG1", "BCL2", "MCL1", "BCL2L1", "BCL2A1",
                 "CD14", "LYZ", "MPO", "ELANE", "CD3D", "CD3E", "NKG7", "MS4A1", "CD79A", "HBB", "PF4"}
    g_keep = [j for j, g in enumerate(genes_all) if (ship_syms is None or g in ship_syms)]
    X_sub = X_full[:, g_keep]
    g_sub = [genes_all[j] for j in g_keep]
    gpos_sub = {g: i for i, g in enumerate(g_sub)}

    def _sel_top(X_mat, k=3000):
        R_tmp = rank_probit_rows(X_mat)
        rv = R_tmp.var(0)
        ti = list(np.argsort(rv)[::-1][:min(k, X_mat.shape[1])])
        seen = set(ti)
        for s in sorted(must_syms):
            if s in gpos_sub and gpos_sub[s] not in seen:
                ti.append(gpos_sub[s]); seen.add(gpos_sub[s])
        return np.array(ti, dtype=int)

    # 5-fold honest out-of-fold CV: gene selection AND rank-probit universe happen strictly
    # inside each training fold, matching n=1 inference where rank-probit is computed ONLY on sel_genes!
    oof = np.zeros_like(Y)
    for tri, tei in KFold(5, shuffle=True, random_state=0).split(X_sub):
        fold_i = _sel_top(X_sub[tri], k=3000)
        R_tr = rank_probit_rows(X_sub[tri][:, fold_i])
        R_te = rank_probit_rows(X_sub[tei][:, fold_i])
        mu = R_tr.mean(0); sd = np.maximum(R_tr.std(0), 0.15)
        Ztr = np.clip((R_tr - mu) / sd, -5.0, 5.0)
        Zte = np.clip((R_te - mu) / sd, -5.0, 5.0)
        reg = RidgeCV(alphas=(10.0, 50.0, 200.0, 1000.0, 5000.0)).fit(Ztr, Y[tri])
        pred = np.clip(reg.predict(Zte), 0.0, None)
        s = pred.sum(axis=1, keepdims=True); s[s == 0] = 1.0
        oof[tei] = pred / s

    # Final deployed gene set: rank-probit strictly on `top_i` alone so train == n=1 inference!
    top_i = _sel_top(X_sub, k=3000)
    sel_genes = [g_sub[i] for i in top_i]
    R = rank_probit_rows(X_sub[:, top_i])

    # Per-sample correlation, per-lineage correlation, and dominant-lineage accuracy
    sample_r = [float(pearsonr(Y[i], oof[i])[0]) for i in range(len(Y)) if np.std(Y[i]) > 0 and np.std(oof[i]) > 0]
    sample_rho = [float(spearmanr(Y[i], oof[i]).statistic) for i in range(len(Y))]
    dom_acc = float(np.mean(np.argmax(Y, axis=1) == np.argmax(oof, axis=1)))
    per_lin = {}
    for j, nm in enumerate(COARSE_LINEAGES):
        r_p = float(pearsonr(Y[:, j], oof[:, j])[0]) if np.std(Y[:, j]) > 0 else np.nan
        r_s = float(spearmanr(Y[:, j], oof[:, j]).statistic) if np.std(Y[:, j]) > 0 else np.nan
        mae = float(np.mean(np.abs(Y[:, j] - oof[:, j])))
        per_lin[nm] = {"pearson_r": round(r_p, 4), "spearman_rho": round(r_s, 4), "mae": round(mae, 4)}

    cv_metrics = {
        "n_patients": int(len(Y)),
        "n_lineages": len(COARSE_LINEAGES),
        "median_sample_pearson_r": round(float(np.median(sample_r)), 4),
        "mean_sample_pearson_r": round(float(np.mean(sample_r)), 4),
        "median_sample_spearman_rho": round(float(np.median(sample_rho)), 4),
        "dominant_lineage_accuracy": round(dom_acc, 4),
        "mean_lineage_pearson_r": round(float(np.nanmean([v["pearson_r"] for v in per_lin.values()])), 4),
        "per_lineage": per_lin,
    }
    print(f"== Coarse 9-Lineage Deconvolution 5-fold CV (n={len(Y)} real scRNA patients) ==")
    print(f"  Median per-sample Pearson r  : {cv_metrics['median_sample_pearson_r']:.4f}  (vs legacy 89-state NNLS ~0.18-0.22)")
    print(f"  Dominant-lineage accuracy    : {cv_metrics['dominant_lineage_accuracy']:.4f}  (vs legacy 89-state NNLS 0.150)")
    print(f"  Mean across-lineage Pearson r: {cv_metrics['mean_lineage_pearson_r']:.4f}")
    for nm, v in per_lin.items():
        print(f"    {nm:22s}: r={v['pearson_r']:.3f}  rho={v['spearman_rho']:.3f}  MAE={v['mae']:.3f}")

    # Fit deployed model on all 192 patients
    mu = R.mean(0); sd = np.maximum(R.std(0), 0.15)
    Z = np.clip((R - mu) / sd, -5.0, 5.0)
    reg = RidgeCV(alphas=(10.0, 50.0, 200.0, 1000.0, 5000.0)).fit(Z, Y)
    bundle = {
        "version": "1.0",
        "trained": time.strftime("%Y-%m-%d %H:%M"),
        "genes": sel_genes,
        "ens2sym": ens2sym,
        "lineages": COARSE_LINEAGES,
        "mu": mu.astype(np.float32),
        "sd": sd.astype(np.float32),
        "reg": reg,
        "cv_metrics": cv_metrics,
    }
    pickle.dump(bundle, open(OUT_PKL, "wb"))
    json.dump(cv_metrics, open(OUT_JSON, "w"), indent=2)
    print(f"Wrote {OUT_PKL} ({os.path.getsize(OUT_PKL)/1e6:.2f} MB) + {OUT_JSON} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
