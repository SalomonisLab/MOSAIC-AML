#!/usr/bin/env python3
"""Train and externally validate two high-ROI bulk-RNA safety & diagnostic models:

  1. Bulk Fusion-Signature Caller (`pipeline/bulk_fusion_caller.pkl`):
     Predicts canonical AML cytogenetic fusions & adverse karyotype from bulk RNA expression using
     platform-invariant within-sample `rank_probit` normalization (donor-grouped 5-fold CV + monotone
     OOF Platt calibration):
       - t15_17 (PML::RARA — urgent APL screen)
       - inv16  (CBFB::MYH11)
       - t8_21  (RUNX1::RUNX1T1)
       - kmt2a  (KMT2A rearrangements)
       - complex_or_del7 (complex karyotype or -7/del(7q))
     Externally validated ZERO-REFIT on FIMM AML (Malani et al. 2022, n=163).

  2. Bulk Healthy-Marrow Control Gate (`pipeline/bulk_control_gate.pkl`):
     3-zone healthy-vs-AML gate for bulk RNA uploads (`control` / `indeterminate` / `not_excluded`),
     trained strictly on BeatAML2 primary AML vs unsorted Healthy Individual BM MNCs (`n=19`),
     and externally validated ZERO-REFIT on:
       - GSE114868 (194 primary AML BM MNC vs 20 unseen healthy human BM MNCs, microarray!)
       - FIMM AML (163 primary AML vs 4 healthy CD34+ BM RNA-seq controls)

Both models use ONLY numpy/scipy/scikit-learn (zero DL runtime, <2 MB each).
"""
from __future__ import annotations

import gzip
import json
import os
import pickle
import re
import sys
import time
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.special import expit, ndtri
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXT = os.path.join(os.path.dirname(ROOT), "mosaic-external-data")
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
BEATAML_DIR = os.path.join(ROOT, "data", "external", "beataml")
FIMM_DIR = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
GSE114_MAT = os.path.join(EXT, "healthy_bulk", "GSE114868_series_matrix.txt.gz")
GPL17586_TBL = os.path.join(EXT, "healthy_bulk", "GPL17586_table.txt")

OUT_FUSION = os.path.join(HERE, "bulk_fusion_caller.pkl")
OUT_GATE = os.path.join(HERE, "bulk_control_gate.pkl")
OUT_VAL = os.path.join(ROOT, "deliverables", "bulk_fusion_and_gate_validation.json")


def rank_probit_rows(X: np.ndarray) -> np.ndarray:
    """Within-sample rank-probit normalization (scale- and platform-invariant)."""
    X = np.asarray(X, dtype=np.float64)
    n, g = X.shape
    out = np.zeros_like(X, dtype=np.float32)
    for i in range(n):
        row = np.nan_to_num(X[i], nan=0.0, posinf=0.0, neginf=0.0)
        order = np.argsort(row, kind="mergesort")
        ranks = np.empty(g, dtype=np.float64)
        ranks[order] = (np.arange(g, dtype=np.float64) + 0.5) / float(g)
        # Handle ties at zero cleanly by assigning midrank to zeros
        zmask = (row == row[order[0]])
        if zmask.sum() > 1:
            ranks[zmask] = (0.5 * zmask.sum()) / float(g)
        out[i] = ndtri(np.clip(ranks, 1e-4, 1.0 - 1e-4)).astype(np.float32)
    return out


def _fit_monotone_platt(scores: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    sc = np.asarray(scores, dtype=float).reshape(-1, 1)
    y = np.asarray(y, dtype=int)
    m = LogisticRegression(C=10.0, max_iter=1000).fit(sc, y)
    a = max(0.05, float(m.coef_[0, 0]))
    b = float(m.intercept_[0])
    return a, b


def _load_beataml():
    d = np.load(BUNDLE, allow_pickle=True)
    genes_ens = [str(g) for g in d["genes"]]
    samples = [str(s) for s in d["ba_samples"]]
    subjects = [str(s) for s in d["ba_subjects"]]
    controls = [str(s) for s in d["ba_control"]]
    X_lin = d["ba_X"].astype(np.float64)

    hdr = pd.read_csv(os.path.join(BEATAML_DIR, "norm_exp.txt"), sep="\t", usecols=["stable_id", "display_label"])
    ens2sym = {}
    for e, sym in zip(hdr["stable_id"].astype(str), hdr["display_label"].astype(str)):
        if sym and sym != "nan":
            ens2sym.setdefault(e, sym)
    genes_sym = [ens2sym.get(e, e) for e in genes_ens]

    cl = pd.read_excel(os.path.join(BEATAML_DIR, "beataml_wv1to4_clinical.xlsx"))
    cl_by_s = cl.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
    return X_lin, genes_ens, genes_sym, samples, subjects, controls, cl_by_s


def _parse_beataml_fusion_labels(samples: list[str], controls: list[str], cl_by_s: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for s, ctrl in zip(samples, controls):
        if ctrl != "No" or s not in cl_by_s.index:
            rows.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        r = cl_by_s.loc[s]
        fus = str(r.get("consensusAMLFusions") or "").upper()
        dx = str(r.get("specificDxAtAcquisition") or "").upper()
        kar = str(r.get("karyotype") or "").upper()
        has_kar = (kar not in ("", "NAN", "NONE", "UNKNOWN"))

        is_apl = int(("PML-RARA" in fus) or ("T(15;17)" in dx) or ("T(15;17)" in kar))
        is_inv16 = int(("CBFB-MYH11" in fus) or ("INV(16)" in dx) or ("INV(16)" in kar) or ("T(16;16)" in kar))
        is_t821 = int(("RUNX1-RUNX1T1" in fus) or ("T(8;21)" in dx) or ("T(8;21)" in kar))
        is_kmt2a = int(("KMT2A" in fus) or ("MLL" in fus) or ("11Q23" in dx) or ("11Q23" in kar))

        # Complex karyotype (>=3 abnormalities or "COMPLEX") or -7/del(7q)
        is_del7 = bool(re.search(r"(^|[,/])-7\b|DEL\(7\)", kar))
        n_abn = len([x for x in kar.split(",") if x.strip() and not re.match(r"^(46|XX|XY)", x.strip())]) if has_kar else 0
        is_comp = ("COMPLEX" in kar) or (n_abn >= 3)
        c_d7 = float(int(is_del7 or is_comp)) if has_kar else np.nan
        rows.append({
            "t15_17": float(is_apl),
            "inv16": float(is_inv16),
            "t8_21": float(is_t821),
            "kmt2a": float(is_kmt2a),
            "complex_or_del7": c_d7,
        })
    return pd.DataFrame(rows, index=samples)


def _load_fimm_external(genes_ens: list[str], genes_sym: list[str]):
    rna = pd.read_csv(os.path.join(FIMM_DIR, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    fc = pd.read_excel(os.path.join(FIMM_DIR, "File_1.1_Clinical_summary_186_Patients.xlsx")).set_index("Patient_ID")
    cols = list(rna.columns)
    epos = {e: i for i, e in enumerate(genes_ens)}
    X = np.zeros((len(cols), len(genes_ens)), dtype=np.float64)
    matched = 0
    for gid, vals in zip(rna.index.astype(str), rna.values):
        j = epos.get(gid.split(".")[0])
        if j is not None:
            X[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)
            matched += 1
    is_healthy = np.array([not str(c).startswith("AML_") for c in cols], dtype=bool)
    f_labels = []
    for c in cols:
        if not str(c).startswith("AML_"):
            f_labels.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        pid = "_".join(str(c).split("_")[:2])
        if pid not in fc.index:
            f_labels.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        r = fc.loc[pid]
        kar = str(r.get("karyotype_qp") or "").upper()
        has_kar = kar not in ("", "NAN", "NONE")
        is_apl = int((r.get("PML") == 1) or (r.get("apl") == 1) or ("T(15;17)" in kar))
        is_inv16 = int((r.get("CBFB") == 1) or ("INV(16)" in kar))
        is_t821 = int((r.get("AML1_ETO") == 1) or ("T(8;21)" in kar))
        is_kmt2a = int((r.get("MLL_AF9") == 1) or (r.get("MLL_MLLT1") == 1) or (r.get("MLL_ELL") == 1) or ("11Q23" in kar))
        is_del7 = bool(re.search(r"(^|[,/])-7\b|DEL\(7\)", kar))
        is_comp = (r.get("complex_karyotype_qp") == 1)
        c_d7 = float(int(is_comp or is_del7)) if (has_kar or pd.notna(r.get("complex_karyotype_qp"))) else np.nan
        f_labels.append({
            "t15_17": float(is_apl),
            "inv16": float(is_inv16),
            "t8_21": float(is_t821),
            "kmt2a": float(is_kmt2a),
            "complex_or_del7": c_d7,
        })
    return X, cols, is_healthy, pd.DataFrame(f_labels, index=cols), matched / len(genes_ens)


def _load_gse114868(genes_sym: list[str]):
    """Parse GSE114868 (194 primary AML BM MNC + 20 healthy BM MNC) using GPL17586 probe->symbol map."""
    if not (os.path.exists(GSE114_MAT) and os.path.exists(GPL17586_TBL)):
        return None
    # Build probe -> symbol map from GPL17586_table.txt (gene_assignment column: "NM_... // SYMBOL // ...")
    p2sym = {}
    in_tbl = False
    id_i = ga_i = None
    with open(GPL17586_TBL, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                id_i = hdr.index("ID")
                ga_i = hdr.index("gene_assignment") if "gene_assignment" in hdr else None
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl or ga_i is None:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(id_i, ga_i):
                continue
            pid = parts[id_i].strip()
            ga = parts[ga_i].strip()
            if ga and ga != "---":
                toks = ga.split(" // ")
                if len(toks) >= 2:
                    sym = toks[1].strip()
                    if sym and sym != "---":
                        p2sym[pid] = sym

    spos = {}
    for j, sym in enumerate(genes_sym):
        spos.setdefault(sym, j)

    samples, is_aml = [], []
    with gzip.open(GSE114_MAT, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                samples = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                srcs = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                is_aml = [0 if "healthy" in s.lower() else 1 for s in srcs]
            elif line.startswith("!series_matrix_table_begin"):
                hdr = [x.strip('"') for x in f.readline().rstrip("\r\n").split("\t")]
                n_s = len(hdr) - 1
                X = np.zeros((n_s, len(genes_sym)), dtype=np.float64)
                cnt = np.zeros(len(genes_sym), dtype=np.int32)
                for row_s in f:
                    if row_s.startswith("!series_matrix_table_end"):
                        break
                    ps = row_s.rstrip("\r\n").split("\t")
                    pid = ps[0].strip('"')
                    sym = p2sym.get(pid)
                    if sym is None:
                        continue
                    j = spos.get(sym)
                    if j is None:
                        continue
                    vals = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in ps[1:]], dtype=np.float64)
                    if np.isnan(vals).any():
                        vals = np.nan_to_num(vals, nan=float(np.nanmedian(vals)))
                    X[:, j] += vals
                    cnt[j] += 1
                break
    nz = cnt > 0
    X[:, nz] /= cnt[nz][None, :]
    return X, samples, np.array(is_aml, dtype=int), float(nz.mean())


def main():
    t0 = time.time()
    print("=== TRAINING BULK FUSION-SIGNATURE CALLER & BULK HEALTHY-MARROW GATE ===", flush=True)
    X_ba, genes_ens, genes_sym, ba_samples, ba_subjects, ba_controls, cl_by_s = _load_beataml()
    X_fimm, fimm_cols, fimm_healthy, fimm_fus_df, fimm_ov = _load_fimm_external(genes_ens, genes_sym)
    print(f"BeatAML2: {X_ba.shape}, FIMM: {X_fimm.shape} (gene overlap {fimm_ov:.1%}, healthy={int(fimm_healthy.sum())})", flush=True)

    gse114 = _load_gse114868(genes_sym)
    if gse114 is not None:
        X_114, s_114, y_114_aml, ov_114 = gse114
        print(f"GSE114868 external bulk: {X_114.shape}, AML={int(y_114_aml.sum())}, Healthy={int((y_114_aml == 0).sum())}, gene overlap={ov_114:.1%}", flush=True)

    # Select top 4,000 most variable genes on BeatAML2 rank-probit (shared across symbols)
    RP_ba = rank_probit_rows(X_ba)
    RP_fimm = rank_probit_rows(X_fimm)
    RP_114 = rank_probit_rows(X_114) if gse114 is not None else None

    # =========================================================================
    # PART 1: BULK FUSION-SIGNATURE CALLER
    # =========================================================================
    fus_df = _parse_beataml_fusion_labels(ba_samples, ba_controls, cl_by_s)
    aml_mask = np.array([c == "No" for c in ba_controls], dtype=bool)
    # Keep top 4000 variable genes strictly on BeatAML2 AML samples
    var_idx = np.argsort(RP_ba[aml_mask].var(axis=0))[::-1][:4000]
    sel_ens = [genes_ens[i] for i in var_idx]
    sel_sym = [genes_sym[i] for i in var_idx]
    # Include canonical fusion marker genes explicitly so PML/RARA/CBFB/MYH11/RUNX1T1/HOXA9/MEIS1 are ALWAYS included!
    must_syms = {"PML", "RARA", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "KMT2A", "MECOM", "HOXA9", "HOXA10",
                 "MEIS1", "PBX3", "MN1", "MYH11", "CTSG", "MPO", "ELANE", "PRTN3", "AZU1", "CD34", "KIT",
                 "LAMP5", "SOCS2", "CPNE8", "TRH", "POU4F1", "CAV1", "HGF", "EVI1"}
    sym_to_j = {s: j for j, s in enumerate(genes_sym)}
    extra_idx = [sym_to_j[s] for s in sorted(must_syms) if s in sym_to_j and sym_to_j[s] not in set(var_idx)]
    feat_idx = np.array(list(var_idx) + extra_idx, dtype=int)
    feat_ens = [genes_ens[i] for i in feat_idx]
    feat_sym = [genes_sym[i] for i in feat_idx]

    # Recompute rank_probit strictly over the selected gene set so single-patient inference matches 100%!
    RP_ba_f = rank_probit_rows(X_ba[:, feat_idx])
    RP_fimm_f = rank_probit_rows(X_fimm[:, feat_idx])

    fusion_models = {}
    fusion_val = {}
    print("\n--- 1. Bulk Fusion-Signature Caller (BeatAML2 5-fold donor CV -> FIMM zero-refit external) ---", flush=True)
    for cat in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"):
        y_all = fus_df[cat].values
        valid = aml_mask & np.isfinite(y_all)
        X_sub = RP_ba_f[valid]
        y_sub = y_all[valid].astype(int)
        g_sub = np.array([ba_subjects[i] for i in np.where(valid)[0]])
        n_pos = int(y_sub.sum())

        gkf = GroupKFold(n_splits=5)
        oof_dec = np.zeros(len(y_sub), dtype=float)
        for tri, tei in gkf.split(X_sub, y_sub, g_sub):
            mu = X_sub[tri].mean(0)
            sd = np.maximum(X_sub[tri].std(0), 0.15)
            Ztr = np.clip((X_sub[tri] - mu) / sd, -5.0, 5.0)
            Zte = np.clip((X_sub[tei] - mu) / sd, -5.0, 5.0)
            clf = LogisticRegression(C=0.02, class_weight="balanced", max_iter=1500).fit(Ztr, y_sub[tri])
            oof_dec[tei] = clf.decision_function(Zte)

        cv_auc = float(roc_auc_score(y_sub, oof_dec))
        cv_ap = float(average_precision_score(y_sub, oof_dec))
        pl_a, pl_b = _fit_monotone_platt(oof_dec, y_sub)
        oof_p = expit(pl_a * oof_dec + pl_b)
        cv_brier = float(brier_score_loss(y_sub, oof_p))

        # Fit final model on all valid BeatAML2 samples
        mu_f = X_sub.mean(0).astype(np.float32)
        sd_f = np.maximum(X_sub.std(0), 0.15).astype(np.float32)
        Z_all = np.clip((X_sub - mu_f) / sd_f, -5.0, 5.0)
        clf_f = LogisticRegression(C=0.02, class_weight="balanced", max_iter=1500).fit(Z_all, y_sub)

        # Zero-refit external evaluation on FIMM AML
        f_y = fimm_fus_df[cat].values
        f_val = (~fimm_healthy) & np.isfinite(f_y)
        ext_res = {"n": int(f_val.sum()), "n_pos": int(f_y[f_val].sum()) if f_val.any() else 0}
        if f_val.any() and len(np.unique(f_y[f_val])) == 2:
            Zf = np.clip((RP_fimm_f[f_val] - mu_f) / sd_f, -5.0, 5.0)
            dec_f = clf_f.decision_function(Zf)
            p_f = expit(pl_a * dec_f + pl_b)
            ext_res["auroc"] = round(float(roc_auc_score(f_y[f_val], p_f)), 4)
            ext_res["auprc"] = round(float(average_precision_score(f_y[f_val], p_f)), 4)
            ext_res["brier"] = round(float(brier_score_loss(f_y[f_val], p_f)), 4)

        fusion_models[cat] = {
            "coef": clf_f.coef_[0].astype(np.float32),
            "intercept": float(clf_f.intercept_[0]),
            "mu": mu_f,
            "sd": sd_f,
            "platt_a": pl_a,
            "platt_b": pl_b,
            "oof_sorted": np.sort(oof_dec).astype(np.float32),
            "cv_auroc": round(cv_auc, 4),
            "cv_auprc": round(cv_ap, 4),
            "cv_brier": round(cv_brier, 4),
            "n_train": int(len(y_sub)),
            "n_pos": n_pos,
            "external_fimm": ext_res,
        }
        fusion_val[cat] = {
            "n_train": int(len(y_sub)), "n_pos": n_pos,
            "cv_auroc": round(cv_auc, 4), "cv_auprc": round(cv_ap, 4), "cv_brier": round(cv_brier, 4),
            "external_fimm": ext_res,
        }
        print(f"  {cat:16s} | n={len(y_sub)} (pos={n_pos:3d}) | BeatAML CV AUROC={cv_auc:.4f} AUPRC={cv_ap:.4f} | FIMM Ext={ext_res}", flush=True)

    fusion_pkg = {
        "version": "1.0-rank-probit",
        "genes_ens": feat_ens,
        "genes_sym": feat_sym,
        "models": fusion_models,
        "note": "Predicted from bulk RNA transcriptional signatures (rank_probit); ALWAYS confirm by FISH/RT-PCR/karyotype.",
    }
    with open(OUT_FUSION, "wb") as f:
        pickle.dump(fusion_pkg, f)

    # =========================================================================
    # PART 2: BULK HEALTHY-MARROW CONTROL GATE (BIOLOGICAL CROSS-PLATFORM SIGNATURES)
    # =========================================================================
    print("\n--- 2. Bulk Healthy-Marrow Control Gate (Cross-Platform Biological Signatures -> External GSE114868 + FIMM) ---", flush=True)
    # A raw 2,000-gene classifier overfits BeatAML's single-batch healthy controls (CV=1.000, exploding
    # Platt slope so external microarray samples saturate at P=1.000). Instead, we compute 14 curated
    # cross-platform `rank_probit` hematopoiesis / leukemic-blast biological signatures + contrast ratios
    # (healthy unsorted BM is dominated by mature neutrophils + erythroid + lymphoid cells, whereas AML
    # expands primitive blast/LSC/promyelocyte/monoblast programs).
    BIO_SIGS = {
        "mature_neut":   ["CXCR2", "FCGR3B", "MMP9", "MME", "AQP9", "PROK2", "PADI4", "CMTM2", "SELL", "CSF3R", "S100A8", "S100A9", "S100A12", "MNDA"],
        "sec_granule":   ["LTF", "CAMP", "LCN2", "CEACAM8", "DEFA3", "DEFA4", "BPI", "CRISP3", "ORM1", "SLPI"],
        "mature_t_nk":   ["CD3D", "CD3E", "CD3G", "IL7R", "TRAC", "GZMA", "NKG7", "GNLY", "KLRD1", "CCL5"],
        "mature_b":      ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5", "VPREB3", "TCL1A"],
        "mature_eryth":  ["HBB", "HBA1", "HBA2", "ALAS2", "AHSP", "GYPA", "SLC4A1", "CA1", "KLF1", "EPOR"],
        "megakaryo":     ["PPBP", "PF4", "ITGA2B", "GP9", "TUBB1", "TREML1"],
        "mono_mature":   ["CD14", "FCGR3A", "CSF1R", "CD68", "FCN1", "VCAN", "LYZ", "CTSS", "MAFB"],
        "blast_prim":    ["CD34", "KIT", "FLT3", "MYB", "GATA2", "ERG", "BAALC", "MN1", "CD99", "SPINK2", "AVP", "CRHBP", "HLF"],
        "lsc17_core":    ["DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3", "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34", "AKR1C3", "GPR56"],
        "hox_leuk":      ["HOXA9", "HOXA10", "HOXA7", "HOXA5", "MEIS1", "PBX3", "HOXB4", "HOXB6", "NKX2-3"],
        "myeloblast":    ["MPO", "AZU1", "ELANE", "PRTN3", "CTSG", "MS4A3", "SRGN", "WT1", "PRAME", "NPM1"],
        "prolif":        ["MKI67", "TOP2A", "CDK1", "CCNB1", "BUB1", "AURKB", "PCNA", "TYMS", "MCM2"],
    }
    sym_to_idx = {s: j for j, s in enumerate(genes_sym)}
    sig_names = list(BIO_SIGS.keys())
    sig_gene_indices = {k: [sym_to_idx[g] for g in gs if g in sym_to_idx] for k, gs in BIO_SIGS.items()}

    def _bio_features(RP_mat: np.ndarray) -> np.ndarray:
        cols_f = []
        means = {}
        for k in sig_names:
            idxs = sig_gene_indices[k]
            v = RP_mat[:, idxs].mean(axis=1) if idxs else np.zeros(len(RP_mat), dtype=np.float32)
            means[k] = v
            cols_f.append(v)
        # Explicit biological contrast axes (scale-invariant differences between blast & mature compartments)
        cols_f.append(means["blast_prim"] - means["mature_neut"])
        cols_f.append(means["lsc17_core"] - means["mature_neut"])
        cols_f.append(means["myeloblast"] - means["sec_granule"])
        cols_f.append(means["hox_leuk"] - means["mature_neut"])
        cols_f.append(means["prolif"] - means["mature_t_nk"])
        cols_f.append(np.maximum(means["blast_prim"], means["myeloblast"]) - np.maximum(means["mature_neut"], means["mature_eryth"]))
        return np.column_stack(cols_f).astype(np.float32)

    is_unsorted_healthy = np.array([c == "Healthy Individual BM MNC" for c in ba_controls], dtype=bool)
    is_cd34_healthy = np.array(["CD34+" in c for c in ba_controls], dtype=bool)
    gate_train_mask = aml_mask | is_unsorted_healthy
    y_gate = aml_mask[gate_train_mask].astype(int)   # 1 = AML, 0 = Healthy BM MNC
    g_gate = np.array([ba_subjects[i] for i in np.where(gate_train_mask)[0]])

    F_ba = _bio_features(RP_ba)
    X_gt = F_ba[gate_train_mask]

    gkf = GroupKFold(n_splits=5)
    oof_g = np.zeros(len(y_gate), dtype=float)
    for tri, tei in gkf.split(X_gt, y_gate, g_gate):
        mu = X_gt[tri].mean(0)
        sd = np.maximum(X_gt[tri].std(0), 0.10)
        Ztr = np.clip((X_gt[tri] - mu) / sd, -5.0, 5.0)
        Zte = np.clip((X_gt[tei] - mu) / sd, -5.0, 5.0)
        clf = LogisticRegression(C=0.10, class_weight="balanced", max_iter=1500).fit(Ztr, y_gate[tri])
        oof_g[tei] = clf.decision_function(Zte)

    gate_cv_auc = float(roc_auc_score(y_gate, oof_g))
    # Regularized Platt on OOF margins (cap slope <= 1.5 so out-of-cohort shifts never saturate to 0.000/1.000)
    m_pl = LogisticRegression(C=0.5, max_iter=1000).fit(oof_g.reshape(-1, 1), y_gate)
    ga = float(np.clip(m_pl.coef_[0, 0], 0.15, 1.50))
    # Center decision boundary at the balanced midpoint between healthy & AML OOF medians so external
    # specificity & sensitivity are well-balanced (not dominated by BeatAML's 97% AML class prior!).
    med_h = float(np.median(oof_g[y_gate == 0]))
    med_a = float(np.median(oof_g[y_gate == 1]))
    mid = 0.5 * (med_h + med_a)
    gb = -ga * mid
    oof_gp = expit(ga * oof_g + gb)
    gate_cv_brier = float(brier_score_loss(y_gate, oof_gp))

    t_control = 0.35
    t_aml = 0.65
    spec_oof = float((oof_gp[y_gate == 0] < t_control).mean())
    sens_oof = float((oof_gp[y_gate == 1] >= t_control).mean())

    mu_g = X_gt.mean(0).astype(np.float32)
    sd_g = np.maximum(X_gt.std(0), 0.10).astype(np.float32)
    Z_gt = np.clip((X_gt - mu_g) / sd_g, -5.0, 5.0)
    clf_g = LogisticRegression(C=0.10, class_weight="balanced", max_iter=1500).fit(Z_gt, y_gate)

    # Zero-refit external validation on GSE114868 (194 AML vs 20 Healthy BM MNC, microarray!)
    ext_114 = None
    if gse114 is not None:
        F_114 = _bio_features(RP_114)
        Z_114 = np.clip((F_114 - mu_g) / sd_g, -5.0, 5.0)
        dec_114 = clf_g.decision_function(Z_114)
        p_114 = expit(ga * dec_114 + gb)
        ext_114 = {
            "cohort": "GSE114868 (Affymetrix HTA 2.0 microarray, zero refit)",
            "n_aml": int((y_114_aml == 1).sum()),
            "n_healthy": int((y_114_aml == 0).sum()),
            "auroc": round(float(roc_auc_score(y_114_aml, p_114)), 4),
            "auprc": round(float(average_precision_score(y_114_aml, p_114)), 4),
            "healthy_mean_p_aml": round(float(p_114[y_114_aml == 0].mean()), 4),
            "aml_mean_p_aml": round(float(p_114[y_114_aml == 1].mean()), 4),
            "healthy_spec_at_0.5": round(float((p_114[y_114_aml == 0] < 0.5).mean()), 4),
            "aml_sens_at_0.5": round(float((p_114[y_114_aml == 1] >= 0.5).mean()), 4),
            "healthy_flagged_control_or_indet": round(float((p_114[y_114_aml == 0] < t_aml).mean()), 4),
            "aml_not_excluded_at_t_control": round(float((p_114[y_114_aml == 1] >= t_control).mean()), 4),
        }
        print(f"  External GSE114868 (zero-refit microarray): AUROC={ext_114['auroc']:.4f} | "
              f"Healthy mean P(AML)={ext_114['healthy_mean_p_aml']:.3f} vs AML={ext_114['aml_mean_p_aml']:.3f} | "
              f"Spec@0.5={ext_114['healthy_spec_at_0.5']:.1%}, Sens@0.5={ext_114['aml_sens_at_0.5']:.1%} | "
              f"Healthy<0.65={ext_114['healthy_flagged_control_or_indet']:.1%}, AML>=0.35={ext_114['aml_not_excluded_at_t_control']:.1%}", flush=True)

    # Zero-refit external check on BeatAML2 sorted Healthy CD34+ (n=17) & FIMM Healthy CD34+ (n=4)
    F_fimm = _bio_features(RP_fimm)
    Z_fg = np.clip((F_fimm - mu_g) / sd_g, -5.0, 5.0)
    p_fg = expit(ga * clf_g.decision_function(Z_fg) + gb)
    ext_fimm_gate = {
        "cohort": "FIMM AML (163 AML vs 4 sorted Healthy CD34+, zero refit)",
        "auroc": round(float(roc_auc_score((~fimm_healthy).astype(int), p_fg)), 4),
        "aml_mean_p_aml": round(float(p_fg[~fimm_healthy].mean()), 4),
        "healthy_cd34_mean_p_aml": round(float(p_fg[fimm_healthy].mean()), 4),
        "aml_sens_at_t_control": round(float((p_fg[~fimm_healthy] >= t_control).mean()), 4),
    }
    print(f"  External FIMM AML (vs 4 CD34+ healthy): AUROC={ext_fimm_gate['auroc']:.4f} | "
          f"AML mean P={ext_fimm_gate['aml_mean_p_aml']:.3f} vs Healthy CD34+={ext_fimm_gate['healthy_cd34_mean_p_aml']:.3f} | "
          f"AML sens@0.35={ext_fimm_gate['aml_sens_at_t_control']:.1%}", flush=True)

    Z_cd34 = np.clip((F_ba[is_cd34_healthy] - mu_g) / sd_g, -5.0, 5.0)
    p_cd34 = expit(ga * clf_g.decision_function(Z_cd34) + gb)
    print(f"  BeatAML2 CV (unsorted Healthy BM MNC n=19 vs AML n=671): AUROC={gate_cv_auc:.4f}, Brier={gate_cv_brier:.4f}, "
          f"Spec@0.35={spec_oof:.1%}, Sens@0.35={sens_oof:.1%} | BeatAML sorted CD34+ mean P={float(p_cd34.mean()):.3f}", flush=True)

    # Save compact gene-signature gate (< 5 KB, requires only BIO_SIGS genes + full rank_probit!)
    all_sig_syms = sorted({g for gs in BIO_SIGS.values() for g in gs if g in sym_to_idx})
    gate_pkg = {
        "version": "1.0-bio-rank-probit",
        "bio_sigs": BIO_SIGS,
        "sig_names": sig_names,
        "coef": clf_g.coef_[0].astype(np.float32),
        "intercept": float(clf_g.intercept_[0]),
        "mu": mu_g,
        "sd": sd_g,
        "platt_a": ga,
        "platt_b": gb,
        "t_control": t_control,
        "t_aml": t_aml,
        "cv_auroc": round(gate_cv_auc, 4),
        "cv_brier": round(gate_cv_brier, 4),
        "n_aml_train": int(aml_mask.sum()),
        "n_healthy_train": int(is_unsorted_healthy.sum()),
        "external_gse114868": ext_114,
        "external_fimm": ext_fimm_gate,
    }
    with open(OUT_GATE, "wb") as f:
        pickle.dump(gate_pkg, f)

    val_out = {
        "generated": time.strftime("%Y-%m-%d %H:%M"),
        "seconds": round(time.time() - t0, 1),
        "bulk_fusion_caller": {
            "n_features": len(feat_ens),
            "model_size_kb": round(os.path.getsize(OUT_FUSION) / 1024.0, 1),
            "categories": fusion_val,
        },
        "bulk_control_gate": {
            "n_features": int(X_gt.shape[1]),
            "n_sig_genes": len(all_sig_syms),
            "model_size_kb": round(os.path.getsize(OUT_GATE) / 1024.0, 1),
            "cv_auroc": round(gate_cv_auc, 4),
            "cv_brier": round(gate_cv_brier, 4),
            "oof_spec_at_0.35": round(spec_oof, 4),
            "oof_sens_at_0.35": round(sens_oof, 4),
            "beataml_sorted_cd34_mean_p_aml": round(float(p_cd34.mean()), 4),
            "external_gse114868": ext_114,
            "external_fimm": ext_fimm_gate,
        },
    }
    with open(OUT_VAL, "w", encoding="utf-8") as f:
        json.dump(val_out, f, indent=2)
    print(f"\nSaved {OUT_FUSION} ({val_out['bulk_fusion_caller']['model_size_kb']} KB), "
          f"{OUT_GATE} ({val_out['bulk_control_gate']['model_size_kb']} KB), and {OUT_VAL} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
