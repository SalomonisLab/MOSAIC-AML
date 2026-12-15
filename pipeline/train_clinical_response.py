#!/usr/bin/env python3
"""Train and strictly Leave-One-Cohort-Out (LOCO) validate the universal Clinical Regimen
Response Layer across BeatAML2 (bulk), GSE106291 (bulk AMLCG), and 32266596 (BD Rhapsody scRNA).

Why this exists:
  72-hour ex-vivo viability assays (COMPASS-AML) cannot predict clinical Complete Remission (CR)
  to intensive 7+3 chemotherapy (Cytarabine CR AUROC = 0.436) or HMAs (Azacitidine holdout = 0.521).
  This layer learns in-vivo clinical CR and overall survival directly from multi-cohort treated AML
  patients using 100% platform-invariant within-sample rank-probit features + curated AML stemness
  signatures (LSC17, primitive-vs-monocytic axis, BCL2 dependency) + age.

  Because features are rank-normalised WITHIN each patient at n=1, the exact same frozen model
  works universally on bulk RNA-seq, 10x Chromium scRNA-seq, and BD Rhapsody scRNA-seq without
  requiring a target-cohort reference or hardcoded cohort adapter.

Outputs:
  pipeline/clinical_response_model.pkl
  deliverables/clinical_response_validation.json
"""
import os, sys, json, time, pickle, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from amlmm.survival import coxph as CX

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TX_PKL = os.path.join(os.path.dirname(ROOT), "32266596_experiments", "data", "tx_cohorts.pkl")
OUT_PKL = os.path.join(HERE, "clinical_response_model.pkl")
OUT_JSON = os.path.join(ROOT, "deliverables", "clinical_response_validation.json")

# Full 17/17 Ng et al. (Nature 2016) LSC17 stemness signature
LSC17_GENES = [
    "DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3",
    "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34",
    "AKR1C3", "GPR56",
]
# Aliases for updated HGNC symbols (KIAA0125->FAM30A, NGFRAP1->BEX3, GPR56->ADGRG1)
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
    # LSC17 weighted score (handles HGNC aliases)
    lsc = np.zeros(n)
    lsc_hits = 0
    for g, w in LSC17_WEIGHTS.items():
        j = gpos.get(g) if g in gpos else gpos.get(LSC17_ALIASES.get(g, ""))
        if j is not None:
            lsc += w * R[:, j]; lsc_hits += 1
    prim_idx = [gpos[g] for g in PRIMITIVE_MARKERS if g in gpos]
    mono_idx = [gpos[g] for g in MONOCYTIC_MARKERS if g in gpos]
    prim = R[:, prim_idx].mean(1) if prim_idx else np.zeros(n)
    mono = R[:, mono_idx].mean(1) if mono_idx else np.zeros(n)
    bcl2_j = gpos.get("BCL2")
    comp_j = [gpos[g] for g in ("MCL1", "BCL2L1", "BCL2A1") if g in gpos]
    bcl2_ratio = (R[:, bcl2_j] - R[:, comp_j].mean(1)) if (bcl2_j is not None and comp_j) else np.zeros(n)
    return np.column_stack([lsc, prim, mono, prim - mono, bcl2_ratio]), lsc_hits


def _fit_logreg_platt(X_tr, y_tr, cohorts_tr, C=0.01):
    """Fit L2 logistic model + monotone Platt calibration using LOCO OOF scores when >=2 cohorts."""
    clf = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(X_tr, y_tr)
    # OOF scores by cohort (or stratified CV if single cohort) for Platt calibration
    uniq_c = sorted(set(cohorts_tr))
    oof = np.full(len(y_tr), np.nan)
    if len(uniq_c) >= 2:
        for coh in uniq_c:
            te = (cohorts_tr == coh)
            tr = ~te
            if len(set(y_tr[tr])) == 2 and te.sum() > 0:
                m = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(X_tr[tr], y_tr[tr])
                oof[te] = m.decision_function(X_tr[te])
    else:
        from sklearn.model_selection import StratifiedKFold
        for tri, tei in StratifiedKFold(5, shuffle=True, random_state=0).split(X_tr, y_tr):
            m = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(X_tr[tri], y_tr[tri])
            oof[tei] = m.decision_function(X_tr[tei])
    ok = np.isfinite(oof)
    platt = LogisticRegression(C=1e6, max_iter=1000).fit(oof[ok].reshape(-1, 1), y_tr[ok])
    a = max(1e-4, float(platt.coef_[0][0]))
    b = float(platt.intercept_[0])
    return clf, (a, b), np.sort(oof[ok])


def _select_genes(X_raw_tr, shared_genes, gpos, k=3000):
    """Select top-k variable genes on rank-probit of X_raw_tr ONLY + union curated AML markers."""
    R_tmp = rank_probit_rows(X_raw_tr)
    raw_v = R_tmp.var(0)
    top_idx = list(np.argsort(raw_v)[::-1][:min(k, X_raw_tr.shape[1])])
    must = set()
    for g in (list(LSC17_GENES) + list(LSC17_ALIASES.values()) + PRIMITIVE_MARKERS
              + MONOCYTIC_MARKERS + ["BCL2L1", "TP53", "NPM1", "DNMT3A", "IDH1", "IDH2",
                                     "CEBPA", "RUNX1", "SRSF2", "ASXL1"]):
        if g in gpos:
            must.add(gpos[g])
    seen = set(top_idx)
    for j in sorted(must):
        if j not in seen:
            top_idx.append(j); seen.add(j)
    sel_idx = np.array(top_idx, dtype=int)
    sel_genes = [shared_genes[j] for j in sel_idx]
    return sel_idx, sel_genes, {g: i for i, g in enumerate(sel_genes)}


def _fit_age_stacker(X_tr_e, age_tr, y_tr, cohorts_tr, C=0.005):
    """Fit 2-parameter OOF stacker combining expression logit + standardised age so age
    never overwhelms expression under L2 regularisation."""
    uniq_c = sorted(set(cohorts_tr))
    oof_e = np.full(len(y_tr), np.nan)
    if len(uniq_c) >= 2:
        for coh in uniq_c:
            te = (cohorts_tr == coh); tr = ~te
            if len(set(y_tr[tr])) == 2 and te.sum() > 0:
                m = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(X_tr_e[tr], y_tr[tr])
                oof_e[te] = m.decision_function(X_tr_e[te])
    else:
        from sklearn.model_selection import StratifiedKFold
        for tri, tei in StratifiedKFold(5, shuffle=True, random_state=0).split(X_tr_e, y_tr):
            m = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(X_tr_e[tri], y_tr[tri])
            oof_e[tei] = m.decision_function(X_tr_e[tei])
    age_med = float(np.nanmedian(age_tr))
    a_fill = np.where(np.isfinite(age_tr), age_tr, age_med)
    age_mu, age_sd = float(a_fill.mean()), float(a_fill.std() or 1.0)
    az = (a_fill - age_mu) / age_sd
    ok = np.isfinite(oof_e)
    S = np.column_stack([oof_e[ok], az[ok]])
    # Moderately regularised 2-feature logistic stacker directly produces calibrated log-odds
    st = LogisticRegression(C=1.0, max_iter=1000).fit(S, y_tr[ok])
    w_expr = max(1e-4, float(st.coef_[0][0]))
    w_age = float(st.coef_[0][1])
    b_st = float(st.intercept_[0])
    oof_comb = w_expr * oof_e[ok] + w_age * az[ok] + b_st
    return (w_expr, w_age, b_st), (age_med, age_mu, age_sd), np.sort(oof_comb)


def main():
    t0 = time.time()
    tx = pickle.load(open(TX_PKL, "rb"))

    # Find shared gene symbols across ALL 3 cohorts (BeatAML2, 32266596, GSE106291)
    gene_sets = [set(map(str, coh["expr"].index)) for coh in tx.values()]
    shared_genes = sorted(set.intersection(*gene_sets))
    gpos = {g: i for i, g in enumerate(shared_genes)}
    print(f"Shared genes across 3 cohorts (BeatAML2 + 32266596 + GSE106291): {len(shared_genes)}")

    # Assemble RAW expression matrices + clinical tables (rank-probit is ALWAYS computed on the
    # exact selected gene universe so training and n=1 inference have 100% distribution parity!).
    blocks = []
    for key, coh in tx.items():
        name = coh["name"]
        ex = coh["expr"].loc[shared_genes].values.T.astype(np.float64)   # samples x shared_genes
        cl = coh["clin"].copy().reset_index(drop=True)
        cl["cohort"] = name
        blocks.append((name, ex, cl))
        print(f"  {name:12s}: n={len(cl):3d}, CR known={int(cl['cr'].notna().sum()):3d}, "
              f"intensive={int((cl['regimen']=='intensive').sum()):3d}, "
              f"non_intensive={int((cl['regimen']=='non_intensive').sum()):3d}, "
              f"OS known={int((cl['os_days'].notna() & cl['os_event'].notna()).sum()):3d}")

    X_raw_all = np.vstack([b[1] for b in blocks])
    cl_all = pd.concat([b[2] for b in blocks], ignore_index=True)

    # ---------------- 1. Intensive Induction CR — strict Leave-One-Cohort-Out (LOCO) CV ----------------
    # Gene selection, rank-probit universe, standardisation, and Platt/age stacking all happen
    # STRICTLY inside each LOCO training split (zero leakage into the held-out cohort).
    m_int = (cl_all["regimen"] == "intensive") & cl_all["cr"].notna()
    idx_int = np.where(m_int.values)[0]
    y_int = cl_all.loc[m_int, "cr"].astype(int).values
    c_int = cl_all.loc[m_int, "cohort"].values
    age_int = pd.to_numeric(cl_all.loc[m_int, "age"], errors="coerce").values

    loco_cr_expr = {}
    loco_cr_expr_age = {}
    for held in sorted(set(c_int)):
        te = (c_int == held)
        tr = ~te
        f_idx, f_genes, f_gpos = _select_genes(X_raw_all[idx_int[tr]], shared_genes, gpos, k=3000)
        # Rank-probit strictly on the exact `f_idx` selected universe (matches n=1 inference!)
        R_tr = rank_probit_rows(X_raw_all[idx_int[tr]][:, f_idx])
        R_te = rank_probit_rows(X_raw_all[idx_int[te]][:, f_idx])
        bio_tr, _ = curated_scores(R_tr, f_gpos)
        bio_te, _ = curated_scores(R_te, f_gpos)

        mu_r, sd_r = R_tr.mean(0), np.maximum(R_tr.std(0), 0.15)
        Ztr = np.clip((R_tr - mu_r) / sd_r, -5, 5)
        Zte = np.clip((R_te - mu_r) / sd_r, -5, 5)
        mu_b, sd_b = bio_tr.mean(0), np.maximum(bio_tr.std(0), 0.15)
        Btr = (bio_tr - mu_b) / sd_b
        Bte = (bio_te - mu_b) / sd_b

        Xtr_e = np.hstack([Ztr, Btr * 3.0])
        Xte_e = np.hstack([Zte, Bte * 3.0])
        clf_e, (ae, be), _ = _fit_logreg_platt(Xtr_e, y_int[tr], c_int[tr], C=0.005)
        s_te = clf_e.decision_function(Xte_e)
        pe = 1.0 / (1.0 + np.exp(-(ae * s_te + be)))
        loco_cr_expr[held] = {
            "n": int(te.sum()), "n_cr": int(y_int[te].sum()),
            "auroc": round(float(roc_auc_score(y_int[te], pe)), 4),
            "auprc": round(float(average_precision_score(y_int[te], pe)), 4),
            "brier": round(float(brier_score_loss(y_int[te], pe)), 4),
        }

        # Clean 2-parameter OOF stacker: expression logit + age (never lets age drown expression)
        (we, wa, bs), (age_med, a_mu, a_sd), _ = _fit_age_stacker(Xtr_e, age_int[tr], y_int[tr], c_int[tr], C=0.005)
        a_te = np.where(np.isfinite(age_int[te]), age_int[te], age_med)
        az_te = (a_te - a_mu) / a_sd
        pa = 1.0 / (1.0 + np.exp(-(we * s_te + wa * az_te + bs)))
        loco_cr_expr_age[held] = {
            "n": int(te.sum()), "n_cr": int(y_int[te].sum()),
            "auroc": round(float(roc_auc_score(y_int[te], pa)), 4),
            "auprc": round(float(average_precision_score(y_int[te], pa)), 4),
            "brier": round(float(brier_score_loss(y_int[te], pa)), 4),
        }

    mean_loco_e = round(float(np.mean([v["auroc"] for v in loco_cr_expr.values()])), 4)
    mean_loco_a = round(float(np.mean([v["auroc"] for v in loco_cr_expr_age.values()])), 4)
    print("\n== Intensive Induction CR — Strict Leave-One-Cohort-Out (LOCO) CV ==")
    for coh in sorted(loco_cr_expr):
        e_v, a_v = loco_cr_expr[coh], loco_cr_expr_age[coh]
        print(f"  Held-out {coh:12s} (n={e_v['n']:3d}, CR={e_v['n_cr']:3d}) | expr AUROC={e_v['auroc']:.4f} Brier={e_v['brier']:.4f} | expr+age AUROC={a_v['auroc']:.4f} Brier={a_v['brier']:.4f}")
    print(f"  Mean LOCO AUROC: expr={mean_loco_e:.4f} | expr+age={mean_loco_a:.4f}  (vs COMPASS ex-vivo Cytarabine 0.4355!)")

    # Select final deployed gene universe across all 3 cohorts and compute rank-probit strictly on it
    sel_idx, sel_genes, sel_gpos = _select_genes(X_raw_all, shared_genes, gpos, k=3000)
    R_sel = rank_probit_rows(X_raw_all[:, sel_idx])
    bio_all, lsc_hits = curated_scores(R_sel, sel_gpos)
    print(f"Selected {len(sel_genes)} platform-invariant genes (LSC17 coverage: {lsc_hits}/17)")

    # Fit final deployed Intensive CR models on ALL 3 cohorts
    mu_r = R_sel[idx_int].mean(0); sd_r = np.maximum(R_sel[idx_int].std(0), 0.15)
    Z_int = np.clip((R_sel[idx_int] - mu_r) / sd_r, -5, 5)
    mu_b = bio_all[idx_int].mean(0); sd_b = np.maximum(bio_all[idx_int].std(0), 0.15)
    B_int = (bio_all[idx_int] - mu_b) / sd_b
    X_int_e = np.hstack([Z_int, B_int * 3.0])
    clf_int_e, platt_int_e, ref_int_e = _fit_logreg_platt(X_int_e, y_int, c_int, C=0.005)
    stack_int_a, (age_med_int, age_mu_int, age_sd_int), ref_int_a = _fit_age_stacker(
        X_int_e, age_int, y_int, c_int, C=0.005)

    # ---------------- 1b. Non-Intensive Regimen CR (BeatAML2 + 32266596, real frontline HMA/Ven/LDAC) ----------------
    m_ni = (cl_all["regimen"] == "non_intensive") & cl_all["cr"].notna()
    idx_ni = np.where(m_ni.values)[0]
    y_ni = cl_all.loc[m_ni, "cr"].astype(int).values
    c_ni = cl_all.loc[m_ni, "cohort"].values
    age_ni = pd.to_numeric(cl_all.loc[m_ni, "age"], errors="coerce").values
    nonint_bundle = None
    if len(idx_ni) >= 30 and len(set(y_ni)) == 2:
        from sklearn.model_selection import StratifiedKFold
        loco_ni = {}
        for held in sorted(set(c_ni)):
            te = (c_ni == held); tr = ~te
            if len(set(y_ni[tr])) < 2 or len(set(y_ni[te])) < 2:
                continue
            f_i, f_g, f_gp = _select_genes(X_raw_all[idx_ni[tr]], shared_genes, gpos, k=3000)
            R_tr_n = rank_probit_rows(X_raw_all[idx_ni[tr]][:, f_i])
            R_te_n = rank_probit_rows(X_raw_all[idx_ni[te]][:, f_i])
            b_tr_n, _ = curated_scores(R_tr_n, f_gp)
            b_te_n, _ = curated_scores(R_te_n, f_gp)
            mr, sr = R_tr_n.mean(0), np.maximum(R_tr_n.std(0), 0.15)
            mb, sb = b_tr_n.mean(0), np.maximum(b_tr_n.std(0), 0.15)
            Xtr_n = np.hstack([np.clip((R_tr_n - mr) / sr, -5, 5), (b_tr_n - mb) / sb * 3.0])
            Xte_n = np.hstack([np.clip((R_te_n - mr) / sr, -5, 5), (b_te_n - mb) / sb * 3.0])
            clf_n = LogisticRegression(C=0.005, class_weight="balanced", max_iter=2000).fit(Xtr_n, y_ni[tr])
            sn = clf_n.decision_function(Xte_n)
            loco_ni[held] = {"n": int(te.sum()), "n_cr": int(y_ni[te].sum()),
                             "auroc": round(float(roc_auc_score(y_ni[te], sn)), 4)}
        # Pooled 5-fold stratified CV on all non-intensive patients
        oof_ni = np.full(len(y_ni), np.nan)
        for tri, tei in StratifiedKFold(5, shuffle=True, random_state=0).split(idx_ni, y_ni):
            f_i, f_g, f_gp = _select_genes(X_raw_all[idx_ni[tri]], shared_genes, gpos, k=3000)
            R_tr_n = rank_probit_rows(X_raw_all[idx_ni[tri]][:, f_i])
            R_te_n = rank_probit_rows(X_raw_all[idx_ni[tei]][:, f_i])
            b_tr_n, _ = curated_scores(R_tr_n, f_gp); b_te_n, _ = curated_scores(R_te_n, f_gp)
            mr, sr = R_tr_n.mean(0), np.maximum(R_tr_n.std(0), 0.15)
            mb, sb = b_tr_n.mean(0), np.maximum(b_tr_n.std(0), 0.15)
            Xtr_n = np.hstack([np.clip((R_tr_n - mr) / sr, -5, 5), (b_tr_n - mb) / sb * 3.0])
            Xte_n = np.hstack([np.clip((R_te_n - mr) / sr, -5, 5), (b_te_n - mb) / sb * 3.0])
            oof_ni[tei] = LogisticRegression(C=0.005, class_weight="balanced", max_iter=2000).fit(Xtr_n, y_ni[tri]).decision_function(Xte_n)
        cv_ni_auc = round(float(roc_auc_score(y_ni, oof_ni)), 4)
        mean_loco_ni = round(float(np.mean([v["auroc"] for v in loco_ni.values()])), 4) if loco_ni else cv_ni_auc
        print(f"\n== Non-Intensive CR (BeatAML2 + 32266596, n={len(y_ni)}, CR={int(y_ni.sum())}) ==")
        print(f"  5-fold CV AUROC={cv_ni_auc:.4f} | LOCO per-cohort={loco_ni}")
        # Deployed non-intensive model on shared `sel_genes` universe
        mu_rn = R_sel[idx_ni].mean(0); sd_rn = np.maximum(R_sel[idx_ni].std(0), 0.15)
        Z_ni = np.clip((R_sel[idx_ni] - mu_rn) / sd_rn, -5, 5)
        mu_bn = bio_all[idx_ni].mean(0); sd_bn = np.maximum(bio_all[idx_ni].std(0), 0.15)
        B_ni = (bio_all[idx_ni] - mu_bn) / sd_bn
        X_ni = np.hstack([Z_ni, B_ni * 3.0])
        clf_ni_f, platt_ni_f, ref_ni_f = _fit_logreg_platt(X_ni, y_ni, c_ni, C=0.005)
        nonint_bundle = {
            "mu_r": mu_rn.astype(np.float32), "sd_r": sd_rn.astype(np.float32),
            "mu_b": mu_bn.astype(np.float32), "sd_b": sd_bn.astype(np.float32),
            "expr": {"coef": clf_ni_f.coef_[0].astype(np.float32), "intercept": float(clf_ni_f.intercept_[0]),
                     "platt": platt_ni_f, "oof_ref": ref_ni_f.astype(np.float32)},
            "base_rate": round(float(y_ni.mean()), 4),
            "n_train": int(len(y_ni)), "n_cr": int(y_ni.sum()),
            "cv_auroc": cv_ni_auc, "loco_expr": loco_ni, "mean_loco_auroc_expr": mean_loco_ni,
        }

    # ---------------- 2. Multi-Cohort Overall Survival (LOCO CV across BeatAML2 + 32266596 + GSE106291) ----------------
    m_os = cl_all["os_days"].notna() & cl_all["os_event"].notna() & (pd.to_numeric(cl_all["os_days"], errors="coerce") >= 0)
    idx_os = np.where(m_os.values)[0]
    t_os = pd.to_numeric(cl_all.loc[m_os, "os_days"], errors="coerce").values / 365.25
    e_os = pd.to_numeric(cl_all.loc[m_os, "os_event"], errors="coerce").astype(int).values
    c_os = cl_all.loc[m_os, "cohort"].values
    age_os = pd.to_numeric(cl_all.loc[m_os, "age"], errors="coerce").values

    loco_os_expr = {}
    loco_os_expr_age = {}
    from sklearn.decomposition import PCA
    for held in sorted(set(c_os)):
        te = (c_os == held); tr = ~te
        f_idx, f_genes, f_gpos = _select_genes(X_raw_all[idx_os[tr]], shared_genes, gpos, k=3000)
        R_tr = rank_probit_rows(X_raw_all[idx_os[tr]][:, f_idx])
        R_te = rank_probit_rows(X_raw_all[idx_os[te]][:, f_idx])
        bio_tr, _ = curated_scores(R_tr, f_gpos)
        bio_te, _ = curated_scores(R_te, f_gpos)

        mu_ro, sd_ro = R_tr.mean(0), np.maximum(R_tr.std(0), 0.15)
        Ztr = np.clip((R_tr - mu_ro) / sd_ro, -5, 5)
        Zte = np.clip((R_te - mu_ro) / sd_ro, -5, 5)
        mu_bo, sd_bo = bio_tr.mean(0), np.maximum(bio_tr.std(0), 0.15)
        Btr = (bio_tr - mu_bo) / sd_bo
        Bte = (bio_te - mu_bo) / sd_bo
        pca_o = PCA(n_components=40, random_state=0).fit(Ztr)
        Xtr_oe = np.hstack([pca_o.transform(Ztr), Btr * 2.0])
        Xte_oe = np.hstack([pca_o.transform(Zte), Bte * 2.0])
        cx_e = CX.CoxPH(alpha=0.5).fit(Xtr_oe, t_os[tr], e_os[tr])
        r_e = cx_e.risk(Xte_oe)
        loco_os_expr[held] = {"n": int(te.sum()), "events": int(e_os[te].sum()),
                              "c_index": round(float(CX.c_index(t_os[te], e_os[te], r_e)), 4)}

        am = float(np.nanmedian(age_os[tr]))
        atr = np.where(np.isfinite(age_os[tr]), age_os[tr], am)
        ate = np.where(np.isfinite(age_os[te]), age_os[te], am)
        amu, asd = float(atr.mean()), float(atr.std() or 1.0)
        Xtr_oa = np.hstack([Xtr_oe, ((atr - amu) / asd).reshape(-1, 1) * 3.0])
        Xte_oa = np.hstack([Xte_oe, ((ate - amu) / asd).reshape(-1, 1) * 3.0])
        cx_a = CX.CoxPH(alpha=0.5).fit(Xtr_oa, t_os[tr], e_os[tr])
        r_a = cx_a.risk(Xte_oa)
        loco_os_expr_age[held] = {"n": int(te.sum()), "events": int(e_os[te].sum()),
                                  "c_index": round(float(CX.c_index(t_os[te], e_os[te], r_a)), 4)}

    mean_os_e = round(float(np.mean([v["c_index"] for v in loco_os_expr.values()])), 4)
    mean_os_a = round(float(np.mean([v["c_index"] for v in loco_os_expr_age.values()])), 4)
    print("\n== Multi-Cohort Overall Survival — Strict LOCO CV ==")
    for coh in sorted(loco_os_expr):
        print(f"  Held-out {coh:12s} (n={loco_os_expr[coh]['n']:3d}, deaths={loco_os_expr[coh]['events']:3d}) | "
              f"expr C={loco_os_expr[coh]['c_index']:.4f} | expr+age C={loco_os_expr_age[coh]['c_index']:.4f}")
    print(f"  Mean LOCO C-index: expr={mean_os_e:.4f} | expr+age={mean_os_a:.4f}")

    # Fit deployed Multi-Cohort OS models on ALL 3 cohorts
    mu_ro = R_sel[idx_os].mean(0); sd_ro = np.maximum(R_sel[idx_os].std(0), 0.15)
    Z_os = np.clip((R_sel[idx_os] - mu_ro) / sd_ro, -5, 5)
    mu_bo = bio_all[idx_os].mean(0); sd_bo = np.maximum(bio_all[idx_os].std(0), 0.15)
    B_os = (bio_all[idx_os] - mu_bo) / sd_bo
    pca_os = PCA(n_components=40, random_state=0).fit(Z_os)
    X_os_e = np.hstack([pca_os.transform(Z_os), B_os * 2.0])
    cx_os_e = CX.CoxPH(alpha=0.5).fit(X_os_e, t_os, e_os)
    am_os = float(np.nanmedian(age_os))
    af_os = np.where(np.isfinite(age_os), age_os, am_os)
    amu_os, asd_os = float(af_os.mean()), float(af_os.std() or 1.0)
    X_os_a = np.hstack([X_os_e, ((af_os - amu_os) / asd_os).reshape(-1, 1) * 3.0])
    cx_os_a = CX.CoxPH(alpha=0.5).fit(X_os_a, t_os, e_os)

    # ---------------- Save compact model bundle + validation JSON ----------------
    ens2sym = {}
    bp_path = os.path.join(HERE, "bulk_mutation_predictor.pkl")
    if os.path.exists(bp_path):
        try:
            bp = pickle.load(open(bp_path, "rb"))
            for sym, ens in (bp.sym2ens or {}).items():
                ens2sym.setdefault(str(ens), str(sym))
        except Exception:
            pass

    bundle = {
        "version": "1.1",
        "trained": time.strftime("%Y-%m-%d %H:%M"),
        "genes": sel_genes,
        "ens2sym": ens2sym,
        "lsc17_coverage": lsc_hits,
        "training_cohorts": ["BeatAML2", "32266596", "GSE106291"],
        "intensive_cr": {
            "mu_r": mu_r.astype(np.float32), "sd_r": sd_r.astype(np.float32),
            "mu_b": mu_b.astype(np.float32), "sd_b": sd_b.astype(np.float32),
            "expr": {"coef": clf_int_e.coef_[0].astype(np.float32), "intercept": float(clf_int_e.intercept_[0]),
                     "platt": platt_int_e, "oof_ref": ref_int_e.astype(np.float32)},
            "expr_age": {"stack": stack_int_a, "oof_ref": ref_int_a.astype(np.float32),
                         "age_med": age_med_int, "age_mu": age_mu_int, "age_sd": age_sd_int},
            "base_rate": round(float(y_int.mean()), 4),
            "n_train": int(len(y_int)), "n_cr": int(y_int.sum()),
            "loco_expr": loco_cr_expr, "loco_expr_age": loco_cr_expr_age,
            "mean_loco_auroc_expr": mean_loco_e, "mean_loco_auroc_expr_age": mean_loco_a,
        },
        "non_intensive_cr": nonint_bundle,
        "multicohort_os": {
            "mu_r": mu_ro.astype(np.float32), "sd_r": sd_ro.astype(np.float32),
            "mu_b": mu_bo.astype(np.float32), "sd_b": sd_bo.astype(np.float32),
            "pca": pca_os,
            "cox_expr": cx_os_e, "risk_ref_expr": np.sort(cx_os_e.risk(X_os_e)).astype(np.float32),
            "cox_expr_age": cx_os_a, "risk_ref_expr_age": np.sort(cx_os_a.risk(X_os_a)).astype(np.float32),
            "age_med": am_os, "age_mu": amu_os, "age_sd": asd_os,
            "horizons": [1.0, 2.0, 5.0],
            "n_train": int(len(t_os)), "events_train": int(e_os.sum()),
            "loco_expr": loco_os_expr, "loco_expr_age": loco_os_expr_age,
            "mean_loco_c_expr": mean_os_e, "mean_loco_c_expr_age": mean_os_a,
        },
    }
    pickle.dump(bundle, open(OUT_PKL, "wb"))
    val = {
        "generated": bundle["trained"],
        "n_genes": len(sel_genes),
        "lsc17_coverage": lsc_hits,
        "training_cohorts": bundle["training_cohorts"],
        "intensive_cr": {
            "n_train": bundle["intensive_cr"]["n_train"], "n_cr": bundle["intensive_cr"]["n_cr"],
            "base_rate": bundle["intensive_cr"]["base_rate"],
            "loco_expr": loco_cr_expr, "loco_expr_age": loco_cr_expr_age,
            "mean_loco_auroc_expr": mean_loco_e, "mean_loco_auroc_expr_age": mean_loco_a,
        },
        "non_intensive_cr": (None if nonint_bundle is None else {
            "n_train": nonint_bundle["n_train"], "n_cr": nonint_bundle["n_cr"],
            "base_rate": nonint_bundle["base_rate"], "cv_auroc": nonint_bundle["cv_auroc"],
            "loco_expr": nonint_bundle["loco_expr"], "mean_loco_auroc_expr": nonint_bundle["mean_loco_auroc_expr"],
        }),
        "multicohort_os": {
            "n_train": bundle["multicohort_os"]["n_train"], "events_train": bundle["multicohort_os"]["events_train"],
            "loco_expr": loco_os_expr, "loco_expr_age": loco_os_expr_age,
            "mean_loco_c_expr": mean_os_e, "mean_loco_c_expr_age": mean_os_a,
        },
    }
    json.dump(val, open(OUT_JSON, "w"), indent=2)
    print(f"\nWrote {OUT_PKL} ({os.path.getsize(OUT_PKL)/1e6:.2f} MB) + {OUT_JSON} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
