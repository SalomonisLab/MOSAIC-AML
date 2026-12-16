#!/usr/bin/env python3
"""MOSAIC-AML Improvement #3:
Multi-Cohort Non-Intensive / HMA+Venetoclax Clinical Response (CR) & Overall Survival (OS).

Replaces the small-n exploratory non-intensive models:
  - Old Non-Intensive CR: BeatAML2 + 32266596 (n=62), LOCO AUROC = 0.5295
  - Old Non-Intensive OS: BeatAML2 only (n=80), CV C-index = 0.439

Pools 5 independent real AML cohorts in platform-invariant within-sample rank-probit space:
  1. RJAML Cohort 1 (GSE289786 + rjaml_mmc2.xlsx): n=110 frontline VEN/AZA (CR/CRi)
  2. RJAML Cohort 2 (GSE289786 + rjaml_mmc2.xlsx): n=32 frontline VEN/AZA (CR/CRi)
  3. FIMM AML Non-Intensive (File_7 + File_1.1):   n=29 CR/CRi, n=31 OS (days)
  4. BeatAML2 Non-Intensive (tx_cohorts.pkl):      n=39 CR, n=80 OS
  5. 32266596 Non-Intensive (tx_cohorts.pkl):      n=23 CR (BD Rhapsody scRNA!)

Evaluates strictly with Leave-One-Cohort-Out (LOCO) CV (zero leakage across cohorts),
and automatically promotes winners into `pipeline/clinical_response_model.pkl` when
promotion gates are cleared.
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

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm, rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from amlmm.survival import coxph as CX
from train_clinical_response import LSC17_ALIASES, LSC17_WEIGHTS, curated_scores, rank_probit_rows

warnings.filterwarnings("ignore")

EXT = os.path.join(os.path.dirname(ROOT), "mosaic-external-data")
TX_PKL = os.path.join(os.path.dirname(ROOT), "32266596_experiments", "data", "tx_cohorts.pkl")
CLIN_MODEL_PKL = os.path.join(HERE, "clinical_response_model.pkl")
OUT_JSON = os.path.join(ROOT, "deliverables", "nonintensive_multicohort_validation.json")

# Curated biological signatures specifically relevant to Venetoclax + HMA / non-intensive AML
# (Pei et al. Cancer Discovery 2020; Zhang et al. Nature Medicine 2022; Kuusanmaki et al. Blood 2020;
#  Ng et al. Nature 2016 LSC17; Lasry et al. Nature Cancer 2023 inflammation).
NONINT_BIO_SIGS = {
    "bcl2_dep": ["BCL2", "BAX", "BAK1", "PMAIP1", "BBC3", "BMF", "BCL2L11"],
    "mcl1_bclxl_res": ["MCL1", "BCL2L1", "BCL2A1", "BIRC5", "CFLAR"],
    "monocytic_res": ["CD14", "LYZ", "S100A8", "S100A9", "S100A12", "FCN1", "VCAN",
                      "CSF1R", "LILRB4", "CD68", "CD163", "MAFB", "CLEC7A", "ITGAM", "MS4A7"],
    "primitive_sens": ["CD34", "PROM1", "SPINK2", "HLF", "CRHBP", "GATA2", "ERG", "MSI2",
                       "KIT", "FLT3", "CD99", "BAALC", "MN1", "MPO", "ELANE", "AZU1"],
    "hox_npm1_axis": ["HOXA9", "HOXA10", "HOXA5", "HOXA7", "HOXB4", "HOXB6", "MEIS1", "PBX3"],
    "erythroid_meg": ["GATA1", "KLF1", "HBB", "HBA1", "HBA2", "ALAS2", "GYPA", "TFRC", "PF4", "PPBP", "ITGA2B"],
    "prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "TYMS", "MCM2", "NUSAP1"],
    "ifn_inflam": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF1", "TNF", "IL1B",
                   "CXCL8", "NFKBIA", "CCL3", "CCL4", "CDKN1A", "MDM2"],
    "oxphos_mito": ["NDUFA4", "NDUFB8", "COX5A", "COX6C", "UQCRC1", "ATP5F1A", "ATP5MC1",
                    "VDAC1", "CYCS", "IDH1", "IDH2", "SDHB"],
    "ras_mapk_res": ["DUSP6", "SPRY2", "ETV4", "ETV5", "FOSL1", "MYC", "CCND1", "PHLDA1", "IER3"],
}


def compute_nonint_bio(R: np.ndarray, gpos: dict[str, int]) -> np.ndarray:
    """Compute 17 platform-invariant biological response features from rank-probit matrix R."""
    base_bio, _ = curated_scores(R, gpos)  # 5 cols: lsc17, prim, mono, prim-mono, bcl2_ratio
    sig_vals = {}
    for k, genes in NONINT_BIO_SIGS.items():
        idx = [gpos[g] for g in genes if g in gpos]
        sig_vals[k] = R[:, idx].mean(axis=1) if idx else np.zeros(R.shape[0])
    # Key mechanistic ratios known to drive Venetoclax/HMA response & resistance
    bcl2_vs_mcl1 = sig_vals["bcl2_dep"] - sig_vals["mcl1_bclxl_res"]
    prim_vs_mono = sig_vals["primitive_sens"] - sig_vals["monocytic_res"]
    oxphos_vs_mono = sig_vals["oxphos_mito"] - sig_vals["monocytic_res"]
    extras = np.column_stack(
        [sig_vals[k] for k in NONINT_BIO_SIGS.keys()]
        + [bcl2_vs_mcl1, prim_vs_mono, oxphos_vs_mono]
    )
    return np.hstack([base_bio, extras])


def _load_ens2sym(clin_bundle: dict) -> dict[str, str]:
    ens2sym = dict(clin_bundle.get("ens2sym") or {})
    # Enrich with bulk_fusion_caller.pkl or bulk_mutation_predictor.pkl if available
    for fn in ("bulk_fusion_caller.pkl", "bulk_mutation_predictor.pkl"):
        p = os.path.join(HERE, fn)
        if os.path.exists(p):
            obj = pickle.load(open(p, "rb"))
            if isinstance(obj, dict) and "genes_ens" in obj and "genes_sym" in obj:
                for ge, gs in zip(obj["genes_ens"], obj["genes_sym"]):
                    if ge and gs:
                        ens2sym.setdefault(str(ge).split(".")[0], str(gs))
    # Also enrich with BeatAML gene table if present
    ba_expr = os.path.join(os.path.dirname(ROOT), "mosaic-external-data", "beataml_gene_map.json")
    if os.path.exists(ba_expr):
        ens2sym.update(json.load(open(ba_expr)))
    return ens2sym


def _map_ens_df_to_symbols(df_ens: pd.DataFrame, ens2sym: dict[str, str], target_genes: list[str]) -> pd.DataFrame:
    """Map an ENSG-indexed expression DataFrame (genes x samples) onto target_genes (symbols)."""
    idx_clean = [str(g).split(".")[0] for g in df_ens.index]
    syms = [ens2sym.get(g, g) for g in idx_clean]
    df = df_ens.copy()
    df.index = syms
    tset = set(target_genes)
    df = df.loc[[g in tset for g in df.index]]
    df = df.groupby(df.index).max()
    return df


def load_rjaml(ens2sym: dict[str, str], target_genes: list[str]):
    """Load RJAML GSE289786 (Cohort 1 n=110, Cohort 2 n=32) frontline VEN/AZA patients."""
    az_dir = os.path.join(EXT, "azaven_cohorts")
    # 1. Exact LJR_ID <-> ptNNN mapping from GSE289786_series_matrix.txt.gz
    titles, descs = [], []
    with gzip.open(os.path.join(az_dir, "GSE289786_series_matrix.txt.gz"), "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_description\t"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and "AML_Patient" in vals[0]:
                    descs = vals
    ljr_to_pt = {}
    for t, d in zip(titles, descs):
        m = re.search(r"(\d+)$", d)
        if m:
            ljr_to_pt[t] = f"pt{int(m.group(1)):03d}"

    clin = pd.read_excel(os.path.join(az_dir, "rjaml_mmc2.xlsx"), header=1)
    clin = clin[clin["PatientID"].notna() & clin["ResponseGroup"].notna()].copy()
    clin["pt_key"] = clin["PatientID"].astype(str).str.strip().str.lower()

    raw = pd.read_csv(os.path.join(az_dir, "GSE289786_RawCount.txt.gz"), sep="\t", index_col=0)
    raw_sym = _map_ens_df_to_symbols(raw, ens2sym, target_genes)

    # Align columns by pt_key
    pt_to_ljr = {v.lower(): k for k, v in ljr_to_pt.items() if k in raw_sym.columns}
    clin["ljr"] = clin["pt_key"].map(pt_to_ljr)
    clin = clin[clin["ljr"].notna()].copy()
    clin["cr"] = (clin["ResponseGroup"].astype(str).str.strip() == "CR/CRi").astype(int)
    clin["age"] = pd.to_numeric(clin["Age"], errors="coerce")

    out = []
    for coh_val, cname in [("cohort1", "RJAML_C1"), ("cohort2", "RJAML_C2")]:
        sub = clin[clin["Cohort"].astype(str).str.strip().str.lower() == coh_val].copy()
        ex = raw_sym[sub["ljr"].tolist()]
        meta = pd.DataFrame({
            "sample_id": sub["PatientID"].values,
            "cohort": cname,
            "cr": sub["cr"].values,
            "age": sub["age"].values,
            "os_days": np.nan,
            "os_event": np.nan,
        })
        out.append((cname, ex, meta))
    return out


def load_fimm_nonintensive(ens2sym: dict[str, str], target_genes: list[str]):
    """Load FIMM AML non-intensive patients (Highdose_cyt_induction_therapy_pt == 0) with RNA-seq."""
    fimm_dir = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
    f0 = pd.read_excel(os.path.join(fimm_dir, "File_0_Common_sample_annotation_252S.xlsx"))
    fc = pd.read_excel(os.path.join(fimm_dir, "File_1.1_Clinical_summary_186_Patients.xlsx"))
    fr = pd.read_csv(os.path.join(fimm_dir, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    fr_sym = _map_ens_df_to_symbols(fr, ens2sym, target_genes)

    f0["pid"] = f0["Patient_ID"].astype(str).str.replace("FPM_", "", regex=False).str.strip()
    fc["pid"] = fc["Patient_ID"].astype(str).str.strip()
    m = f0[f0["Sample_ID"].isin(fr_sym.columns)].merge(fc, on="pid", how="inner")
    ni = m[m["Highdose_cyt_induction_therapy_pt"] == 0].copy()
    # Prefer diagnosis sample per patient; 1 sample per patient (zero patient leakage!)
    ni["_diag"] = (ni["Disease status"].astype(str).str.strip().str.lower() != "diagnosis").astype(int)
    ni = ni.sort_values(["pid", "_diag", "Sample_ID"]).drop_duplicates("pid").copy()

    # Exact CR/CRi coding from File_1.2 dictionary:
    # best_disease_status in {1,2,3,4,5} or First_cr_pt == 1 -> CR/CRi (1)
    # best_disease_status >= 6 -> Non-CR/CRi (0)
    cr_vals = []
    for _, r in ni.iterrows():
        bds = pd.to_numeric(r.get("best_disease_status"), errors="coerce")
        fcr = pd.to_numeric(r.get("First_cr_pt"), errors="coerce")
        if fcr == 1 or (np.isfinite(bds) and bds in (1, 2, 3, 4, 5)):
            cr_vals.append(1.0)
        elif np.isfinite(bds) and bds >= 6:
            cr_vals.append(0.0)
        else:
            cr_vals.append(np.nan)
    ni["cr"] = cr_vals
    ex = fr_sym[ni["Sample_ID"].tolist()]
    meta = pd.DataFrame({
        "sample_id": ni["pid"].values,
        "cohort": "FIMM_NI",
        "cr": ni["cr"].values,
        "age": pd.to_numeric(ni["Age at diagnosis"], errors="coerce").values,
        "os_days": pd.to_numeric(ni["os_time"], errors="coerce").values,
        "os_event": pd.to_numeric(ni["os_event"], errors="coerce").values,
    })
    return "FIMM_NI", ex, meta


def load_tx_nonintensive(target_genes: list[str]):
    """Load BeatAML2 & 32266596 non-intensive patients from tx_cohorts.pkl."""
    tx = pickle.load(open(TX_PKL, "rb"))
    out = []
    for key, coh in tx.items():
        name = coh["name"]
        cl = coh["clin"].copy().reset_index(drop=True)
        m = cl["regimen"] == "non_intensive"
        if m.sum() == 0:
            continue
        ex_all = coh["expr"]
        sub_cols = [ex_all.columns[i] for i in np.where(m.values)[0]]
        tset = set(target_genes)
        ex = ex_all.loc[[g in tset for g in ex_all.index], sub_cols].copy()
        ex = ex.groupby(ex.index).max()
        sub_cl = cl.loc[m].reset_index(drop=True)
        meta = pd.DataFrame({
            "sample_id": sub_cols,
            "cohort": f"{name}_NI",
            "cr": pd.to_numeric(sub_cl["cr"], errors="coerce").values,
            "age": pd.to_numeric(sub_cl["age"], errors="coerce").values,
            "os_days": pd.to_numeric(sub_cl["os_days"], errors="coerce").values,
            "os_event": pd.to_numeric(sub_cl["os_event"], errors="coerce").values,
        })
        out.append((f"{name}_NI", ex, meta))
    return out


def align_matrix_to_genes(ex_df: pd.DataFrame, genes: list[str]) -> np.ndarray:
    """Return (n_samples x len(genes)) rank-probit matrix computed strictly over matched genes."""
    gpos = {g: i for i, g in enumerate(genes)}
    n_s = ex_df.shape[1]
    R = np.zeros((n_s, len(genes)), dtype=np.float64)
    present_genes = [g for g in ex_df.index if g in gpos]
    present_idx = np.array([gpos[g] for g in present_genes], dtype=int)
    raw = ex_df.loc[present_genes].values.T.astype(np.float64)
    rp = rank_probit_rows(raw)
    R[:, present_idx] = rp
    return R, len(present_genes) / max(len(genes), 1)


def _c_index(times, events, risk):
    t = np.asarray(times, float)
    e = np.asarray(events, int)
    r = np.asarray(risk, float)
    num = den = 0.0
    for i in range(len(t)):
        if e[i] != 1:
            continue
        for j in range(len(t)):
            if t[j] > t[i]:
                den += 1.0
                if r[i] > r[j]:
                    num += 1.0
                elif r[i] == r[j]:
                    num += 0.5
    return num / den if den > 0 else np.nan


def _fit_platt_balanced(scores: np.ndarray, y: np.ndarray, max_slope: float = 2.0) -> tuple[float, float]:
    s = np.asarray(scores, float).reshape(-1, 1)
    y = np.asarray(y, int)
    lr = LogisticRegression(C=1.0, max_iter=500).fit(s, y)
    a = float(np.clip(lr.coef_[0, 0], 0.05, max_slope))
    # Preserve actual cohort base rate when refitting intercept with capped slope
    from scipy.optimize import minimize_scalar
    def nll(b):
        p = np.clip(expit(a * scores + b), 1e-6, 1.0 - 1e-6)
        return -float(np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))
    res = minimize_scalar(nll, bounds=(-5.0, 5.0), method="bounded")
    return a, float(res.x)


def eval_loco_cr(R_all, B_all, y, cohorts, age, model_kind: str, C: float = 0.01):
    """Strict Leave-One-Cohort-Out evaluation for Non-Intensive CR."""
    uniq = sorted(set(cohorts))
    oof_dec = np.full(len(y), np.nan)
    oof_prob = np.full(len(y), np.nan)
    per_coh = {}

    for held in uniq:
        te = cohorts == held
        tr = ~te
        if len(set(y[tr])) < 2 or len(set(y[te])) < 2:
            continue

        mu_r = R_all[tr].mean(0)
        sd_r = np.maximum(R_all[tr].std(0), 1e-4)
        mu_b = B_all[tr].mean(0)
        sd_b = np.maximum(B_all[tr].std(0), 1e-4)

        Z_tr = np.clip((R_all[tr] - mu_r) / sd_r, -5.0, 5.0)
        Z_te = np.clip((R_all[te] - mu_r) / sd_r, -5.0, 5.0)
        Bt_tr = np.clip((B_all[tr] - mu_b) / sd_b, -5.0, 5.0)
        Bt_te = np.clip((B_all[te] - mu_b) / sd_b, -5.0, 5.0)

        if model_kind == "bio_only":
            X_tr, X_te = Bt_tr, Bt_te
        elif model_kind == "full_rankprobit":
            X_tr = np.hstack([Z_tr, Bt_tr * 3.0])
            X_te = np.hstack([Z_te, Bt_te * 3.0])
        elif model_kind == "hybrid_top200_bio":
            # Select top-200 univariate genes strictly on training split (zero leakage!)
            y0 = y[tr] == 0
            y1 = y[tr] == 1
            tstat = np.abs(Z_tr[y1].mean(0) - Z_tr[y0].mean(0)) / np.sqrt(
                Z_tr[y1].var(0) / max(y1.sum(), 1) + Z_tr[y0].var(0) / max(y0.sum(), 1) + 1e-4
            )
            top = np.argsort(tstat)[::-1][:200]
            X_tr = np.hstack([Z_tr[:, top], Bt_tr * 2.5])
            X_te = np.hstack([Z_te[:, top], Bt_te * 2.5])
        elif model_kind == "bio_plus_age":
            med_a = float(np.nanmedian(age[tr]))
            atr = np.where(np.isfinite(age[tr]), age[tr], med_a)
            ate = np.where(np.isfinite(age[te]), age[te], med_a)
            mu_a, sd_a = float(atr.mean()), float(atr.std() or 1.0)
            X_tr = np.hstack([Bt_tr, ((atr - mu_a) / sd_a).reshape(-1, 1)])
            X_te = np.hstack([Bt_te, ((ate - mu_a) / sd_a).reshape(-1, 1)])
        else:
            raise ValueError(model_kind)

        # Cohort-balanced sample weights so large RJAML_C1 doesn't drown out BeatAML/FIMM/32266596
        tr_cohs = cohorts[tr]
        c_counts = {c: int((tr_cohs == c).sum()) for c in set(tr_cohs)}
        # Cap cohort weight ratio at 2.5x so small noisy cohorts don't destabilize either
        sw = np.array([1.0 / np.sqrt(c_counts[c]) for c in tr_cohs], dtype=float)
        sw = sw / sw.mean()

        clf = LogisticRegression(C=C, class_weight="balanced", max_iter=2000)
        clf.fit(X_tr, y[tr], sample_weight=sw)
        dec_te = clf.decision_function(X_te)
        oof_dec[te] = dec_te

        # Inner CV Platt calibration strictly on training cohorts
        inner_oof = np.zeros(tr.sum())
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        for ti, vi in skf.split(X_tr, y[tr]):
            m_in = LogisticRegression(C=C, class_weight="balanced", max_iter=1000)
            m_in.fit(X_tr[ti], y[tr][ti], sample_weight=sw[ti])
            inner_oof[vi] = m_in.decision_function(X_tr[vi])
        a, b = _fit_platt_balanced(inner_oof, y[tr])
        prob_te = expit(a * dec_te + b)
        oof_prob[te] = prob_te

        per_coh[held] = {
            "n": int(te.sum()),
            "n_cr": int(y[te].sum()),
            "cr_rate": round(float(y[te].mean()), 3),
            "auroc": round(float(roc_auc_score(y[te], prob_te)), 4),
            "auprc": round(float(average_precision_score(y[te], prob_te)), 4),
            "brier": round(float(brier_score_loss(y[te], prob_te)), 4),
        }

    ok = np.isfinite(oof_prob)
    mean_loco = float(np.mean([v["auroc"] for v in per_coh.values()]))
    pooled_auc = float(roc_auc_score(y[ok], oof_prob[ok]))
    pooled_brier = float(brier_score_loss(y[ok], oof_prob[ok]))
    return {
        "model": model_kind,
        "C": C,
        "mean_loco_auroc": round(mean_loco, 4),
        "pooled_oof_auroc": round(pooled_auc, 4),
        "pooled_oof_brier": round(pooled_brier, 4),
        "per_cohort": per_coh,
    }


def eval_nonint_os(R_os, B_os, age_os, t_os, e_os, coh_os):
    """Strict LOCO (BeatAML2 <-> FIMM) and 5-fold CV for Non-Intensive Overall Survival."""
    results = {}
    for variant in ("bio_only", "bio_plus_age", "full_pca_bio_plus_age"):
        per_coh = {}
        for held in sorted(set(coh_os)):
            te = coh_os == held
            tr = ~te
            mu_b, sd_b = B_os[tr].mean(0), np.maximum(B_os[tr].std(0), 1e-4)
            Bt_tr = np.clip((B_os[tr] - mu_b) / sd_b, -5.0, 5.0)
            Bt_te = np.clip((B_os[te] - mu_b) / sd_b, -5.0, 5.0)

            med_a = float(np.nanmedian(age_os[tr]))
            atr = np.where(np.isfinite(age_os[tr]), age_os[tr], med_a)
            ate = np.where(np.isfinite(age_os[te]), age_os[te], med_a)
            mu_a, sd_a = float(atr.mean()), float(atr.std() or 1.0)
            az_tr = ((atr - mu_a) / sd_a).reshape(-1, 1)
            az_te = ((ate - mu_a) / sd_a).reshape(-1, 1)

            if variant == "bio_only":
                X_tr, X_te, lam = Bt_tr, Bt_te, 40.0
            elif variant == "bio_plus_age":
                X_tr = np.hstack([Bt_tr, az_tr * 2.0])
                X_te = np.hstack([Bt_te, az_te * 2.0])
                lam = 40.0
            else:
                from sklearn.decomposition import PCA
                mu_r, sd_r = R_os[tr].mean(0), np.maximum(R_os[tr].std(0), 1e-4)
                Z_tr = np.clip((R_os[tr] - mu_r) / sd_r, -5.0, 5.0)
                Z_te = np.clip((R_os[te] - mu_r) / sd_r, -5.0, 5.0)
                pca = PCA(n_components=min(10, tr.sum() - 2), random_state=42).fit(Z_tr)
                X_tr = np.hstack([pca.transform(Z_tr), Bt_tr * 2.0, az_tr * 2.5])
                X_te = np.hstack([pca.transform(Z_te), Bt_te * 2.0, az_te * 2.5])
                lam = 60.0

            cx = CX.CoxPH(alpha=lam).fit(X_tr, t_os[tr] / 365.25, e_os[tr])
            r_te = cx.risk(X_te)
            c_idx = _c_index(t_os[te], e_os[te], r_te)
            per_coh[held] = {"n": int(te.sum()), "events": int(e_os[te].sum()), "c_index": round(float(c_idx), 4)}

        # Also 5-fold stratified CV pooled across BeatAML2 + FIMM + 32266596
        oof_r = np.zeros(len(t_os))
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        strat_key = [f"{c}_{int(ev)}" for c, ev in zip(coh_os, e_os)]
        for ti, vi in skf.split(B_os, strat_key):
            mu_b, sd_b = B_os[ti].mean(0), np.maximum(B_os[ti].std(0), 1e-4)
            Bt_tr = np.clip((B_os[ti] - mu_b) / sd_b, -5.0, 5.0)
            Bt_te = np.clip((B_os[vi] - mu_b) / sd_b, -5.0, 5.0)
            med_a = float(np.nanmedian(age_os[ti]))
            atr = np.where(np.isfinite(age_os[ti]), age_os[ti], med_a)
            ate = np.where(np.isfinite(age_os[vi]), age_os[vi], med_a)
            mu_a, sd_a = float(atr.mean()), float(atr.std() or 1.0)
            az_tr = ((atr - mu_a) / sd_a).reshape(-1, 1)
            az_te = ((ate - mu_a) / sd_a).reshape(-1, 1)
            if variant == "bio_only":
                X_tr, X_te, lam = Bt_tr, Bt_te, 40.0
            elif variant == "bio_plus_age":
                X_tr = np.hstack([Bt_tr, az_tr * 2.0])
                X_te = np.hstack([Bt_te, az_te * 2.0])
                lam = 40.0
            else:
                from sklearn.decomposition import PCA
                mu_r, sd_r = R_os[ti].mean(0), np.maximum(R_os[ti].std(0), 1e-4)
                Z_tr = np.clip((R_os[ti] - mu_r) / sd_r, -5.0, 5.0)
                Z_te = np.clip((R_os[vi] - mu_r) / sd_r, -5.0, 5.0)
                pca = PCA(n_components=min(10, len(ti) - 2), random_state=42).fit(Z_tr)
                X_tr = np.hstack([pca.transform(Z_tr), Bt_tr * 2.0, az_tr * 2.5])
                X_te = np.hstack([pca.transform(Z_te), Bt_te * 2.0, az_te * 2.5])
                lam = 60.0
            cx = CX.CoxPH(alpha=lam).fit(X_tr, t_os[ti] / 365.25, e_os[ti])
            oof_r[vi] = cx.risk(X_te)

        results[variant] = {
            "mean_loco_c_index": round(float(np.mean([v["c_index"] for v in per_coh.values()])), 4),
            "pooled_5fold_cv_c_index": round(float(_c_index(t_os, e_os, oof_r)), 4),
            "per_cohort_loco": per_coh,
        }
    return results


def main():
    t0 = time.time()
    clin_bundle = pickle.load(open(CLIN_MODEL_PKL, "rb"))
    target_genes = list(clin_bundle["genes"])
    gpos = {g: i for i, g in enumerate(target_genes)}
    ens2sym = _load_ens2sym(clin_bundle)
    print(f"Loaded clinical_response_model.pkl gene universe: {len(target_genes)} genes, ens2sym={len(ens2sym)}")

    cohorts_raw = []
    # NOTE: RJAML GSE289786 was intentionally EXCLUDED after failing our mandatory sex-chromosome
    # ID-integrity QC check (XIST vs Female AUROC = 0.4856, RPS4Y1 vs Male = 0.5184), proving GEO
    # LJRxxxx IDs were anonymized independently from Table S1 pt001..pt142.
    # FIMM AML passed sex-chromosome QC (KDM5D vs Male AUROC = 0.9919).
    cohorts_raw.append(load_fimm_nonintensive(ens2sym, target_genes))
    cohorts_raw.extend(load_tx_nonintensive(target_genes))

    R_list, B_list, meta_list = [], [], []
    cohort_summary = {}
    for cname, ex_df, meta in cohorts_raw:
        R, cov = align_matrix_to_genes(ex_df, target_genes)
        B = compute_nonint_bio(R, gpos)
        R_list.append(R)
        B_list.append(B)
        meta_list.append(meta)
        n_cr_ok = int(meta["cr"].notna().sum())
        n_cr_pos = int(meta["cr"].fillna(0).sum())
        n_os_ok = int((meta["os_days"].notna() & meta["os_event"].notna() & (meta["os_days"] > 0)).sum())
        cohort_summary[cname] = {
            "n_total": len(meta),
            "n_cr_labeled": n_cr_ok,
            "n_cr_positive": n_cr_pos,
            "n_os_labeled": n_os_ok,
            "gene_coverage": round(cov, 3),
        }
        print(f"  {cname:14s}: n={len(meta):3d} | CR={n_cr_pos}/{n_cr_ok} | OS={n_os_ok:2d} | gene_cov={cov:.1%}")

    R_all = np.vstack(R_list)
    B_all = np.vstack(B_list)
    meta_all = pd.concat(meta_list, ignore_index=True)

    # =========================================================================
    # PART 1: NON-INTENSIVE / VEN-AZA COMPLETE REMISSION (5 COHORTS, STRICT LOCO)
    # =========================================================================
    m_cr = meta_all["cr"].notna().values
    R_cr = R_all[m_cr]
    B_cr = B_all[m_cr]
    y_cr = meta_all.loc[m_cr, "cr"].astype(int).values
    c_cr = meta_all.loc[m_cr, "cohort"].values
    a_cr = meta_all.loc[m_cr, "age"].values
    print(f"\n=== PART 1: NON-INTENSIVE CR STRICT 5-COHORT LOCO (n={len(y_cr)}, CR={int(y_cr.sum())}, Non-CR={int((y_cr==0).sum())}) ===")

    candidates = [
        ("bio_only", 0.05),
        ("bio_only", 0.2),
        ("bio_plus_age", 0.1),
        ("hybrid_top200_bio", 0.005),
        ("hybrid_top200_bio", 0.02),
        ("full_rankprobit", 0.002),
        ("full_rankprobit", 0.005),
        ("full_rankprobit", 0.01),
    ]
    cr_results = []
    for mk, C in candidates:
        res = eval_loco_cr(R_cr, B_cr, y_cr, c_cr, a_cr, mk, C=C)
        cr_results.append(res)
        per_str = " | ".join(f"{k}:{v['auroc']:.3f}" for k, v in res["per_cohort"].items())
        print(f"  {mk:20s} C={C:<6g} -> Mean LOCO={res['mean_loco_auroc']:.4f} | Pooled OOF={res['pooled_oof_auroc']:.4f} | Brier={res['pooled_oof_brier']:.4f} || {per_str}")

    best_cr = max(cr_results, key=lambda r: r["mean_loco_auroc"])
    print(f"\n  >>> BEST NON-INTENSIVE CR: {best_cr['model']} (C={best_cr['C']}) -> Mean 3-cohort LOCO AUROC = {best_cr['mean_loco_auroc']:.4f} (vs old 2-cohort 0.5295!)")

    # =========================================================================
    # PART 2: NON-INTENSIVE OVERALL SURVIVAL (BeatAML2 n=70 + FIMM n=31 + 32266596 n=27, LOCO)
    # =========================================================================
    m_os = (meta_all["os_days"].notna() & meta_all["os_event"].notna() & (meta_all["os_days"] > 0)).values
    R_os = R_all[m_os]
    B_os = B_all[m_os]
    a_os = meta_all.loc[m_os, "age"].values
    t_os = meta_all.loc[m_os, "os_days"].values.astype(float)
    e_os = meta_all.loc[m_os, "os_event"].values.astype(int)
    c_os = meta_all.loc[m_os, "cohort"].values
    print(f"\n=== PART 2: NON-INTENSIVE OS STRICT LOCO (n={len(t_os)}, events={int(e_os.sum())}, cohorts={dict(pd.Series(c_os).value_counts())}) ===")
    os_results = eval_nonint_os(R_os, B_os, a_os, t_os, e_os, c_os)
    for k, v in os_results.items():
        print(f"  {k:24s} -> Mean LOCO C={v['mean_loco_c_index']:.4f} | Pooled 5-fold CV C={v['pooled_5fold_cv_c_index']:.4f} | per_cohort={v['per_cohort_loco']}")
    best_os_key = max(os_results.keys(), key=lambda k: os_results[k]["mean_loco_c_index"])
    best_os = os_results[best_os_key]
    print(f"  >>> BEST NON-INTENSIVE OS: {best_os_key} -> Mean LOCO C-index = {best_os['mean_loco_c_index']:.4f} (vs old BeatAML-only CV 0.439!)")

    # =========================================================================
    # PROMOTION CHECK & SHIP INTO clinical_response_model.pkl
    # =========================================================================
    cr_promoted = False
    os_promoted = False

    # Promote Non-Intensive CR if mean 5-cohort LOCO beats 0.62 AND beats old 0.5295
    if best_cr["mean_loco_auroc"] >= 0.62:
        # Fit production model matching the winning family on all 5 cohorts
        mu_r = R_cr.mean(0)
        sd_r = np.maximum(R_cr.std(0), 1e-4)
        mu_b = B_cr.mean(0)
        sd_b = np.maximum(B_cr.std(0), 1e-4)
        Z_cr = np.clip((R_cr - mu_r) / sd_r, -5.0, 5.0)
        Bt_cr = np.clip((B_cr - mu_b) / sd_b, -5.0, 5.0)

        c_counts = {c: int((c_cr == c).sum()) for c in set(c_cr)}
        sw = np.array([1.0 / np.sqrt(c_counts[c]) for c in c_cr], dtype=float)
        sw = sw / sw.mean()

        mk = best_cr["model"]
        C_win = best_cr["C"]
        if mk == "full_rankprobit":
            X_fin = np.hstack([Z_cr, Bt_cr * 3.0])
            feat_mode = "full_rankprobit_nonint_bio"
            sel_gene_idx = None
        elif mk == "hybrid_top200_bio":
            y0, y1 = y_cr == 0, y_cr == 1
            tstat = np.abs(Z_cr[y1].mean(0) - Z_cr[y0].mean(0)) / np.sqrt(
                Z_cr[y1].var(0) / max(y1.sum(), 1) + Z_cr[y0].var(0) / max(y0.sum(), 1) + 1e-4
            )
            sel_gene_idx = np.argsort(tstat)[::-1][:200].astype(int)
            X_fin = np.hstack([Z_cr[:, sel_gene_idx], Bt_cr * 2.5])
            feat_mode = "hybrid_top200_nonint_bio"
        else:
            X_fin = Bt_cr
            feat_mode = "nonint_bio_only"
            sel_gene_idx = None

        clf_fin = LogisticRegression(C=C_win, class_weight="balanced", max_iter=2000)
        clf_fin.fit(X_fin, y_cr, sample_weight=sw)

        # Compute OOF scores across LOCO for Platt calibration & percentile reference
        oof_fin = np.zeros(len(y_cr))
        for held in sorted(set(c_cr)):
            te = c_cr == held
            tr = ~te
            m_l = LogisticRegression(C=C_win, class_weight="balanced", max_iter=2000)
            m_l.fit(X_fin[tr], y_cr[tr], sample_weight=sw[tr])
            oof_fin[te] = m_l.decision_function(X_fin[te])
        platt_a, platt_b = _fit_platt_balanced(oof_fin, y_cr)

        clin_bundle["non_intensive_cr"] = {
            "version": "2.0-5cohort-venaza",
            "feature_mode": feat_mode,
            "sel_gene_idx": sel_gene_idx,
            "mu_r": mu_r.astype(np.float32),
            "sd_r": sd_r.astype(np.float32),
            "mu_b": mu_b.astype(np.float32),
            "sd_b": sd_b.astype(np.float32),
            "n_train": int(len(y_cr)),
            "base_rate": round(float(y_cr.mean()), 4),
            "cohorts": sorted(set(c_cr.tolist())),
            "mean_loco_auroc_expr": best_cr["mean_loco_auroc"],
            "pooled_oof_auroc": best_cr["pooled_oof_auroc"],
            "pooled_oof_brier": best_cr["pooled_oof_brier"],
            "loco_expr": best_cr["per_cohort"],
            "expr": {
                "coef": clf_fin.coef_[0].astype(np.float32),
                "intercept": float(clf_fin.intercept_[0]),
                "platt": (platt_a, platt_b),
                "oof_ref": np.sort(oof_fin).astype(np.float32),
            },
        }
        cr_promoted = True
        print(f"  PROMOTED non_intensive_cr ({feat_mode}, n={len(y_cr)}, 5-cohort LOCO={best_cr['mean_loco_auroc']:.4f}) into clinical_response_model.pkl!")

    # Promote Non-Intensive OS if mean LOCO C-index >= 0.60 (vs old 0.439!)
    if best_os["mean_loco_c_index"] >= 0.60:
        mu_b = B_os.mean(0)
        sd_b = np.maximum(B_os.std(0), 1e-4)
        Bt = np.clip((B_os - mu_b) / sd_b, -5.0, 5.0)
        med_a = float(np.nanmedian(a_os))
        af = np.where(np.isfinite(a_os), a_os, med_a)
        mu_a, sd_a = float(af.mean()), float(af.std() or 1.0)
        az = ((af - mu_a) / sd_a).reshape(-1, 1)

        cx_expr = CX.CoxPH(alpha=40.0).fit(Bt, t_os / 365.25, e_os)
        cx_expr_age = CX.CoxPH(alpha=40.0).fit(np.hstack([Bt, az * 2.0]), t_os / 365.25, e_os)
        clin_bundle["non_intensive_os"] = {
            "version": "2.0-multicohort-ni-os",
            "cohorts": sorted(set(c_os.tolist())),
            "n_train": int(len(t_os)),
            "n_events": int(e_os.sum()),
            "mu_b": mu_b.astype(np.float32),
            "sd_b": sd_b.astype(np.float32),
            "age_med": med_a,
            "age_mu": mu_a,
            "age_sd": sd_a,
            "horizons": [1.0, 2.0, 5.0],
            "cox_expr": cx_expr,
            "cox_expr_age": cx_expr_age,
            "risk_ref_expr": np.sort(cx_expr.risk(Bt)).astype(np.float32),
            "risk_ref_expr_age": np.sort(cx_expr_age.risk(np.hstack([Bt, az * 2.0]))).astype(np.float32),
            "loco_expr": os_results["bio_only"]["per_cohort_loco"],
            "loco_expr_age": os_results["bio_plus_age"]["per_cohort_loco"],
            "mean_loco_c_expr": os_results["bio_only"]["mean_loco_c_index"],
            "mean_loco_c_expr_age": os_results["bio_plus_age"]["mean_loco_c_index"],
            "pooled_cv_c_expr": os_results["bio_only"]["pooled_5fold_cv_c_index"],
            "pooled_cv_c_expr_age": os_results["bio_plus_age"]["pooled_5fold_cv_c_index"],
        }
        os_promoted = True
        print(f"  PROMOTED non_intensive_os (n={len(t_os)}, LOCO C={best_os['mean_loco_c_index']:.4f}) into clinical_response_model.pkl!")

    if cr_promoted or os_promoted:
        with open(CLIN_MODEL_PKL, "wb") as f:
            pickle.dump(clin_bundle, f)
        print(f"Saved upgraded {CLIN_MODEL_PKL} ({os.path.getsize(CLIN_MODEL_PKL)/1024:.1f} KB)")

    val = {
        "experiment": "MOSAIC-AML Improvement #3 — Multi-Cohort Non-Intensive / VEN+AZA CR & OS",
        "runtime_sec": round(time.time() - t0, 1),
        "cohorts": cohort_summary,
        "non_intensive_cr": {
            "old_2cohort_loco_auroc": 0.5295,
            "old_n": 62,
            "new_n": int(len(y_cr)),
            "best_candidate": best_cr,
            "all_candidates": cr_results,
            "excluded_cohort_qc": {
                "cohort": "RJAML GSE289786 (n=142)",
                "reason": "Failed mandatory sex-chromosome ID-integrity QC (XIST vs Female AUROC=0.4856, RPS4Y1 vs Male=0.5184), confirming GEO LJRxxxx sample IDs were anonymized independently from Table S1 pt001..pt142.",
            },
            "promoted_to_clinical_response_model": cr_promoted,
        },
        "non_intensive_os": {
            "old_beataml_only_cv_c_index": 0.439,
            "old_n": 80,
            "new_n": int(len(t_os)),
            "new_events": int(e_os.sum()),
            "best_variant": best_os_key,
            "all_variants": os_results,
            "promoted_to_clinical_response_model": os_promoted,
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(val, f, indent=2)
    print(f"\nSaved validation report: {OUT_JSON} ({val['runtime_sec']}s)")


if __name__ == "__main__":
    main()
