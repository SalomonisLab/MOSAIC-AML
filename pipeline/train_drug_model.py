#!/usr/bin/env python3
"""Train and honestly evaluate COMPASS-AML Model A on the BeatAML2 ex-vivo inhibitor screen.

Split discipline, in order of how easy each is to get wrong:

  1. **Patients, never specimens.** 34 BeatAML subjects contributed >1 drug-tested specimen. Splitting
     on specimens would put a patient's diagnosis sample in train and their relapse sample in test.
  2. **A sealed hold-out of >=15% of PATIENTS**, drawn once with a fixed seed and never touched by any
     fitting, feature selection, threshold or calibration step.
  3. **Everything refits inside every fold** -- the cohort z-reference, the PCA, the clinical
     imputation medians, the within-drug normalisation constants and the sensitive/resistant tail
     cut-points. Normalising AUC against the whole cohort before splitting is the subtle leak that
     makes ex-vivo response models look better than they are.

  python train_drug_model.py [--folds 5] [--holdout 0.15] [--blocks rna,state,mut,clin]
      -> pipeline/drug_response_model.pkl
      -> deliverables/drug_model_card.json  (per-drug OOF + sealed-hold-out metrics)
"""
import os, sys, json, time, pickle, argparse, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from scipy.stats import spearmanr

from amlmm.drug import data as D, model as M, features as F, targets as TG

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
NORM_EXP = os.path.join(ROOT, "data", "external", "beataml", "norm_exp.txt")
OUTP = os.path.join(HERE, "drug_response_model.pkl")
CARD = os.path.join(ROOT, "deliverables", "drug_model_card.json")


def sym2ens_map(genes):
    hdr = pd.read_csv(NORM_EXP, sep="\t", usecols=["stable_id", "display_label"])
    s = {}
    gs = set(genes)
    for e, y in zip(hdr["stable_id"].astype(str), hdr["display_label"].astype(str)):
        if e in gs:
            s.setdefault(y, e)
    return s


def build_space(X_lin_all, train_rows, meta_all, mut_all, n_pc, var_genes, genes, norm_mode="rank_z"):
    """Fit a FeatureSpace on `train_rows` only, then transform every specimen with it."""
    fs = F.FeatureSpace(genes, n_pc=n_pc, var_genes=var_genes, norm_mode=norm_mode)
    fs.add_reference("beataml", X_lin_all[train_rows])          # reference = TRAIN specimens only
    Z = fs.z(X_lin_all, "beataml")
    fs.fit(Z[train_rows], meta_all.iloc[train_rows], mut_all.iloc[train_rows])
    return fs, Z


def interaction_metrics(long_df, pred):
    """Evaluate on the patient-demeaned (interaction-only) target: removes the non-specific
    patient main effect so we measure genuine drug-specific selectivity."""
    df = long_df[["specimen", "inhibitor", "sens"]].copy()
    df["pred"] = pred.values
    df = df.dropna(subset=["sens", "pred"])
    if len(df) < 100:
        return {}
    pm_y = df.groupby("specimen")["sens"].transform("mean")
    pm_p = df.groupby("specimen")["pred"].transform("mean")
    df["sens_int"] = df["sens"] - pm_y
    df["pred_int"] = df["pred"] - pm_p
    out = {}
    for drug, g in df.groupby("inhibitor"):
        if len(g) < 20 or g["sens_int"].std() == 0:
            continue
        r = spearmanr(g["sens_int"], g["pred_int"])
        rec = {"n": int(len(g)), "spearman": round(float(r.statistic), 4)}
        lo, hi = g["sens_int"].quantile(0.20), g["sens_int"].quantile(0.80)
        tail = g[(g["sens_int"] <= lo) | (g["sens_int"] >= hi)]
        yy = (tail["sens_int"] >= hi).astype(int).values
        if len(tail) >= 10 and len(set(yy)) == 2:
            rec["auroc"] = round(float(roc_auc_score(yy, tail["pred_int"].values)), 4)
        out[drug] = rec
    return out


def _build_drug_chem(drugs):
    """Build (X_drug, drug_index) Morgan+physchem+family matrix for hybrid Two-Tower training."""
    try:
        import torch  # noqa: F401
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors, rdFingerprintGenerator
        RDLogger.DisableLog("rdApp.*")
        sys.path.insert(0, os.path.join(HERE, "nn_bakeoff"))
        from fetch_drug_smiles import fetch_smiles_map
    except Exception:
        return None
    cache_p = os.path.join(os.path.dirname(ROOT), "mosaic-external-data", "beataml_smiles_cache.json")
    smiles = fetch_smiles_map(drugs, cache_p)
    mfg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    ann = TG.annotation()
    fams = sorted({str(v.get("family", "other")) for v in ann.values()} | {"other"})
    fidx = {f: i for i, f in enumerate(fams)}
    fps = np.zeros((len(drugs), 1024), dtype=np.float32)
    phy = np.zeros((len(drugs), 6), dtype=np.float32)
    fam = np.zeros((len(drugs), len(fams)), dtype=np.float32)
    has_smi = np.zeros((len(drugs), 1), dtype=np.float32)
    for i, dr in enumerate(drugs):
        smi = smiles.get(dr)
        if smi:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                fps[i] = mfg.GetFingerprintAsNumPy(mol).astype(np.float32)
                phy[i] = np.array([
                    Descriptors.MolWt(mol) / 500.0,
                    Descriptors.MolLogP(mol) / 5.0,
                    Descriptors.TPSA(mol) / 150.0,
                    Descriptors.NumHDonors(mol) / 5.0,
                    Descriptors.NumHAcceptors(mol) / 10.0,
                    Descriptors.NumRotatableBonds(mol) / 10.0,
                ], dtype=np.float32)
                has_smi[i, 0] = 1.0
        fam[i, fidx.get(str(ann.get(dr, {}).get("family", "other")), fidx["other"])] = 1.0
    X_drug = np.hstack([fps, np.clip(phy, -5.0, 5.0), fam, has_smi]).astype(np.float32)
    return X_drug, {dr: i for i, dr in enumerate(drugs)}


def _eval_fimm_external(mod, drugs, genes, mut_cols, sym2ens):
    """Zero-refit external validation on FIMM AML (Malani et al. 2022, Zenodo 7370747)."""
    import re
    fimm_dir = os.path.join(os.path.dirname(ROOT), "mosaic-external-data", "fimm_aml",
                            "Functional_Precision_Medicine_Tumor_Board_AML")
    if not os.path.isdir(fimm_dir):
        return None
    try:
        rna_df = pd.read_csv(os.path.join(fimm_dir, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
        sdss_df = pd.read_excel(os.path.join(fimm_dir, "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx"))
        mut_df = pd.read_excel(os.path.join(fimm_dir, "File_6_Binary_mutation_225S_57G.xlsx"), index_col=0)
    except Exception:
        return None

    def _dk(s):
        return re.sub(r"[^a-z0-9]+", "", re.sub(r"\s*\([^)]*\)", "", str(s or "")).strip().lower())

    shared = sorted({c for c in rna_df.columns if str(c).startswith("AML_")} &
                    {c for c in sdss_df.columns if str(c).startswith("AML_")})
    if len(shared) < 20:
        return None
    gpos = {g: i for i, g in enumerate(genes)}
    X_lin = np.zeros((len(shared), len(genes)), dtype=np.float64)
    rna_sub = rna_df[shared]
    matched_g = 0
    for gid, vals in zip(rna_sub.index.astype(str), rna_sub.values):
        j = gpos.get(gid.split(".")[0])
        if j is not None:
            X_lin[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)
            matched_g += 1

    # Deep copy feature space so we don't pollute shipped `mod.fs.refs` with an external test ref
    fs_ext = pickle.loads(pickle.dumps(mod.fs))
    fs_ext.add_reference("fimm_ext", X_lin)
    Z_ext = fs_ext.z(X_lin, "fimm_ext")

    _PRIMARY_VAR = {
        "FLT3": "FLT3_ITD", "NPM1": "NPM1_exon12_frameshift", "DNMT3A": "DNMT3A_R882",
        "IDH2": "IDH2_R140", "IDH1": "IDH1_R132", "CEBPA": "CEBPA_bZIP",
        "TP53": "TP53_hotspot_DBD", "KIT": "KIT_D816", "NRAS": "NRAS_G12",
        "KRAS": "KRAS_G12", "RUNX1": "RUNX1_LOF", "WT1": "WT1_LOF",
        "SF3B1": "SF3B1_K700", "U2AF1": "U2AF1_S34",
    }
    mut_ext = pd.DataFrame(np.nan, index=shared, columns=mut_cols)
    mg = {str(g).upper(): g for g in mut_df.index}
    for col in mut_cols:
        cu = str(col).upper()
        bg = cu.split("_")[0]
        if bg in mg:
            # Map gene-level binary WES calls ONLY to exact gene column or single primary allele
            # (never broadcast 1.0 across mutually exclusive alleles like FLT3_ITD + FLT3_TKD).
            if "_" in cu and cu != _PRIMARY_VAR.get(bg, "").upper():
                continue
            sr = mut_df.loc[mg[bg]]
            for s in shared:
                if s in sr.index:
                    v = pd.to_numeric(sr[s], errors="coerce")
                    if np.isfinite(v):
                        mut_ext.loc[s, col] = float(v)
    meta_ext = pd.DataFrame({"specimen": shared})
    Xp_ext, _, _ = fs_ext.transform(Z_ext, meta=meta_ext, mut=mut_ext, blocks=mod.blocks)
    row_ext = {s: i for i, s in enumerate(shared)}

    ba_map = {_dk(dr): dr for dr in drugs}
    for k, v in [("abt199", "Venetoclax"), ("ac220", "Quizartinib (AC220)"), ("pkc412", "Midostaurin"),
                 ("asp2215", "Gilteritinib"), ("gsk1120212", "Trametinib (GSK1120212)"),
                 ("azd6244", "Selumetinib (AZD6244)"), ("plx4720", "Vemurafenib (PLX-4720)"),
                 ("mln8237", "Alisertib (MLN8237)"), ("abt263", "Navitoclax (ABT-263)"),
                 ("bms354825", "Dasatinib"), ("sti571", "Imatinib")]:
        if v in drugs:
            ba_map.setdefault(k, v)

    rows = []
    for _, r in sdss_df.iterrows():
        ba_dr = ba_map.get(_dk(r.get("Drug_name")))
        if not ba_dr:
            continue
        for s in shared:
            v = pd.to_numeric(r.get(s), errors="coerce")
            if np.isfinite(v):
                rows.append({"specimen": s, "subject": "_".join(s.split("_")[:2]), "inhibitor": ba_dr, "sdss": float(v)})
    fl = pd.DataFrame(rows)
    fl["sens"] = np.nan; fl["y_sens"] = np.nan
    for dr, idxs in fl.groupby("inhibitor").groups.items():
        vals = fl.loc[idxs, "sdss"].values
        if len(vals) >= 20 and np.nanstd(vals) > 1e-6:
            fl.loc[idxs, "sens"] = (vals - np.nanmean(vals)) / np.nanstd(vals)
            lo, hi = np.nanquantile(vals, 0.20), np.nanquantile(vals, 0.80)
            ys = np.full(len(vals), np.nan); ys[vals <= lo] = 0.0; ys[vals >= hi] = 1.0
            fl.loc[idxs, "y_sens"] = ys
    fl = fl.dropna(subset=["sens"]).reset_index(drop=True)

    # Temporarily swap targets on a shallow copy so shipped mod._tgt stays BeatAML-only
    old_tgt = getattr(mod, "_tgt", None)
    mod.prepare_targets(Z_ext, sym2ens)
    pred_ext = mod.predict_rows(fl, Xp_ext, row_ext)
    if old_tgt is not None:
        mod._tgt = old_tgt

    per_d = {dr: metrics(sub, pred_ext.loc[sub.index]) for dr, sub in fl.groupby("inhibitor")}
    inter_d = interaction_metrics(fl, pred_ext)
    sp = [v["spearman"] for v in per_d.values() if "spearman" in v]
    au = [v["auroc"] for v in per_d.values() if "auroc" in v]
    isp = [v["spearman"] for v in inter_d.values() if "spearman" in v]
    iau = [v["auroc"] for v in inter_d.values() if "auroc" in v]
    dfp = fl[["specimen", "subject", "sens"]].copy(); dfp["pred"] = pred_ext.values
    psp = [float(spearmanr(g["sens"], g["pred"]).statistic) for _, g in dfp.groupby("specimen")
           if len(g) >= 15 and g["sens"].std() > 0 and g["pred"].std() > 0]
    psp = [x for x in psp if np.isfinite(x)]

    # Subject-clustered bootstrap 95% CIs (respects longitudinal specimens from the same donor)
    subj_list = sorted(fl["subject"].unique())
    rng_b = np.random.RandomState(42)
    boot_au, boot_psp = [], []
    spec_to_r = {}
    for spec, g in dfp.groupby("specimen"):
        if len(g) >= 15 and g["sens"].std() > 0 and g["pred"].std() > 0:
            rv = float(spearmanr(g["sens"], g["pred"]).statistic)
            if np.isfinite(rv):
                spec_to_r[spec] = rv
    subj_specs = dfp.groupby("subject")["specimen"].unique().to_dict()
    fl_with_p = fl.copy(); fl_with_p["pred"] = pred_ext.values
    by_subj = {s: g for s, g in fl_with_p.groupby("subject")}
    for _ in range(300):
        draw = rng_b.choice(subj_list, size=len(subj_list), replace=True)
        rs_b = [spec_to_r[sp_id] for su in draw for sp_id in subj_specs.get(su, ()) if sp_id in spec_to_r]
        if rs_b:
            boot_psp.append(float(np.mean(rs_b)))
        bdf = pd.concat([by_subj[su] for su in draw], ignore_index=True)
        aus_b = []
        for _, g in bdf.groupby("inhibitor"):
            k = g["y_sens"].notna()
            if int(k.sum()) >= 10 and g.loc[k, "y_sens"].nunique() == 2:
                aus_b.append(float(roc_auc_score(g.loc[k, "y_sens"].astype(int).values, g.loc[k, "pred"].values)))
        if aus_b:
            boot_au.append(float(np.mean(aus_b)))

    highlighted = {dr: {"clinical_tier": TG.get(dr)["clinical_tier"],
                        "auroc": per_d[dr].get("auroc"), "spearman": per_d[dr].get("spearman"),
                        "inter_auroc": inter_d.get(dr, {}).get("auroc"),
                        "inter_spearman": inter_d.get(dr, {}).get("spearman")}
                   for dr in ("Venetoclax", "Midostaurin", "Quizartinib (AC220)", "Sorafenib", "Dasatinib", "Cytarabine")
                   if dr in per_d}
    return {
        "cohort": "FIMM AML (Malani et al., Cancer Discovery 2022, Zenodo 7370747)",
        "refit": "zero_model_refit_cohort_rank_z_only",
        "normalization_note": "Cohort-level rank_z uses FIMM's own gene-rank reference; zero model weights or calibrators are refit. Gene-level WES calls map only to primary alleles (no mutually exclusive allele broadcast).",
        "n_samples": len(shared),
        "n_subjects": len(subj_list),
        "gene_overlap_fraction": round(matched_g / len(genes), 4),
        "n_drugs_scored": len(per_d),
        "n_pairs": int(len(fl)),
        "mean_spearman": round(float(np.mean(sp)), 4) if sp else None,
        "mean_auroc": round(float(np.mean(au)), 4) if au else None,
        "mean_auroc_ci95_subject_boot": [round(float(np.percentile(boot_au, 2.5)), 4),
                                         round(float(np.percentile(boot_au, 97.5)), 4)] if boot_au else None,
        "interaction_mean_spearman": round(float(np.mean(isp)), 4) if isp else None,
        "interaction_mean_auroc": round(float(np.mean(iau)), 4) if iau else None,
        "patient_mean_spearman": round(float(np.mean(psp)), 4) if psp else None,
        "patient_mean_spearman_ci95_subject_boot": [round(float(np.percentile(boot_psp, 2.5)), 4),
                                                    round(float(np.percentile(boot_psp, 97.5)), 4)] if boot_psp else None,
        "highlighted_clinical_drugs": highlighted,
    }


def fit_predict(long_tr, long_te, Z, row_of, drugs, fs, sym2ens, blocks, meta_all, mut_all, tail,
                drug_chem=None, tt_weight=0.50, tt_seeds=(0, 1, 2)):
    """One (train -> test) pass: normalise on train, build features, fit, predict test rows."""
    norm = M.fit_norm(long_tr, np.ones(len(long_tr), bool), tail=tail)
    ltr = M.apply_norm(long_tr, norm)
    lte = M.apply_norm(long_te, norm)
    Xp, _, sl = fs.transform(Z, meta=meta_all, mut=mut_all, blocks=blocks)
    mod = M.DrugResponseModel(fs).prepare_targets(Z, sym2ens)
    mod.norm = norm
    mod.sym2ens = sym2ens
    mod.fit(ltr, Xp, row_of, drugs, sl, drug_chem=drug_chem, tt_weight=tt_weight, tt_seeds=tt_seeds)
    return mod, ltr, lte, mod.predict_rows(lte, Xp, row_of), Xp


def metrics(sub, pred):
    """Continuous + tail-classification metrics for one drug."""
    m = pred.notna()
    y = sub.loc[m, "sens"].astype(float)
    p = pred[m].astype(float)
    out = {"n": int(m.sum())}
    if len(y) >= 10 and y.std() > 0:
        r = spearmanr(y, p)
        out["spearman"] = round(float(r.statistic), 4)
        out["spearman_p"] = float(r.pvalue)
        out["rmse_z"] = round(float(np.sqrt(np.mean((y - p) ** 2))), 4)
    ym = sub.loc[m, "y_sens"]
    k = ym.notna()
    if int(k.sum()) >= 10 and ym[k].nunique() == 2:
        yy = ym[k].astype(int).values
        pp = p[k.values].values
        out["n_tail"] = int(k.sum()); out["n_sensitive"] = int(yy.sum())
        out["auroc"] = round(float(roc_auc_score(yy, pp)), 4)
        out["auprc"] = round(float(average_precision_score(yy, pp)), 4)
        out["auprc_baseline"] = round(float(yy.mean()), 4)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--holdout", type=float, default=0.15)
    ap.add_argument("--tail", type=float, default=0.20)
    ap.add_argument("--n-pc", type=int, default=100)
    ap.add_argument("--var-genes", type=int, default=4000)
    ap.add_argument("--blocks", default="rna,state,mut,clin")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--norm-mode", default="rank_z", choices=["clog", "rank_z"])
    ap.add_argument("--no-hybrid-nn", action="store_true", help="Disable 50/50 Two-Tower NN hybrid")
    ap.add_argument("--no-co-train-fimm", action="store_true",
                    help="Disable BeatAML2 + FIMM AML multi-cohort co-training (COMPASS-AML 2.5)")
    ap.add_argument("--tt-weight", type=float, default=0.50)
    ap.add_argument("--tag", default="")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    blocks = [b for b in a.blocks.split(",") if b]
    t0 = time.time()

    d = np.load(BUNDLE, allow_pickle=True)
    genes = [str(g) for g in d["genes"]]
    ba_samples = [str(s) for s in d["ba_samples"]]
    X_lin = d["ba_X"].astype(np.float64)
    mut_all = pd.DataFrame(d["ba_L"].astype(float), index=ba_samples,
                           columns=[str(c) for c in d["drivers"]])
    row_of = {s: i for i, s in enumerate(ba_samples)}
    sym2ens = sym2ens_map(genes)

    long = D.load(specimens=ba_samples, tail=a.tail)
    summ = D.drug_summary(long)
    elig = D.eligible_drugs(summ)
    drugs = sorted(elig.loc[elig["tier"].isin(["primary", "wave_conditional"]), "inhibitor"])
    long = long[long["inhibitor"].isin(drugs)].reset_index(drop=True)

    meta_all = (long.drop_duplicates("specimen").set_index("specimen")
                .reindex(ba_samples).reset_index())

    subs = np.array(sorted(long["subject"].unique()))
    rng = np.random.RandomState(a.seed)
    perm = rng.permutation(len(subs))
    n_hold = int(round(a.holdout * len(subs)))
    hold_subs = set(subs[perm[:n_hold]])
    train_subs = set(subs[perm[n_hold:]])
    is_hold = long["subject"].isin(hold_subs)

    drug_chem = None if a.no_hybrid_nn else _build_drug_chem(drugs)
    print("COMPASS-AML Model A  |  blocks=%s  |  hybrid_twotower=%s" % (",".join(blocks), bool(drug_chem is not None)))
    print("  drugs %d | specimens %d | subjects %d | measurements %d"
          % (len(drugs), long["specimen"].nunique(), len(subs), len(long)))
    print("  sealed hold-out: %d subjects (%.1f%%), %d specimens, %d measurements"
          % (len(hold_subs), 100.0 * len(hold_subs) / len(subs),
             long.loc[is_hold, "specimen"].nunique(), int(is_hold.sum())))

    # Optional multi-cohort co-training: load FIMM AML train partition (80% of FIMM subjects;
    # 20% FIMM subjects stay strictly sealed for holdout evaluation alongside Lee et al. 2018!)
    fimm_co = None
    if not a.no_co_train_fimm:
        try:
            sys.path.insert(0, os.path.join(HERE, "nn_bakeoff"))
            import compass_multicohort_bakeoff as CMB
            if os.path.isdir(CMB.FIMM_DIR):
                X_fi, meta_fi, mut_fi, long_fi = CMB.load_fimm_cohort(genes, list(mut_all.columns), drugs)
                subjs_fi = sorted(meta_fi["subject"].unique())
                rng_f = np.random.RandomState(123)
                n_ho_fi = max(1, int(round(0.20 * len(subjs_fi))))
                ho_subjs_fi = set(rng_f.choice(subjs_fi, size=n_ho_fi, replace=False))
                tr_fi_rows = np.where(~meta_fi["subject"].isin(ho_subjs_fi).values)[0]
                ho_fi_rows = np.where(meta_fi["subject"].isin(ho_subjs_fi).values)[0]
                tr_specs_fi = set(meta_fi.iloc[tr_fi_rows]["specimen"])
                ho_specs_fi = set(meta_fi.iloc[ho_fi_rows]["specimen"])
                lfi_tr = long_fi[long_fi["specimen"].isin(tr_specs_fi)].copy()
                lfi_tr["sens"] = np.nan; lfi_tr["y_sens"] = np.nan
                for dr, idxs in lfi_tr.groupby("inhibitor").groups.items():
                    vals = lfi_tr.loc[idxs, "sdss"].values
                    if len(vals) >= 15 and np.nanstd(vals) > 1e-6:
                        med = float(np.nanmedian(vals))
                        iqr = float(np.nanpercentile(vals, 75) - np.nanpercentile(vals, 25))
                        sc = iqr / 1.349 if iqr > 1e-4 else float(np.nanstd(vals))
                        lfi_tr.loc[idxs, "sens"] = np.clip((vals - med) / max(sc, 1e-4), -4.0, 4.0)
                        lo, hi = np.nanquantile(vals, a.tail), np.nanquantile(vals, 1.0 - a.tail)
                        ys = np.full(len(vals), np.nan); ys[vals <= lo] = 0.0; ys[vals >= hi] = 1.0
                        lfi_tr.loc[idxs, "y_sens"] = ys
                lfi_tr = lfi_tr.dropna(subset=["sens"]).reset_index(drop=True)
                lfi_ho = long_fi[long_fi["specimen"].isin(ho_specs_fi)].copy()
                lfi_ho["raw_sens"] = lfi_ho["sdss"]
                meta_fi_tr_al = pd.DataFrame(index=range(len(tr_fi_rows)), columns=meta_all.columns)
                meta_fi_tr_al["specimen"] = meta_fi.iloc[tr_fi_rows]["specimen"].values
                meta_fi_tr_al["subject"] = meta_fi.iloc[tr_fi_rows]["subject"].values
                # Prevent FIMM clinical NaNs from acting as a cohort-ID proxy via *_missing == 1.0:
                # populate numeric clinical columns with BeatAML TRAINING-ONLY medians (never including
                # the 15% sealed holdout — fixes Round 4 M2 leakage).
                tr_ba_rows = sorted({row_of[s] for s in long.loc[~is_hold, "specimen"].unique() if s in row_of})
                meta_ba_tr = meta_all.iloc[tr_ba_rows]
                for col_c in meta_all.columns:
                    if col_c in ("specimen", "subject"):
                        continue
                    s_num = pd.to_numeric(meta_ba_tr[col_c], errors="coerce")
                    if s_num.notna().sum() >= 20:
                        meta_fi_tr_al[col_c] = float(s_num.median())
                    else:
                        modes = meta_ba_tr[col_c].dropna().mode()
                        if len(modes):
                            meta_fi_tr_al[col_c] = modes.iloc[0]
                fimm_co = {
                    "X_tr": X_fi[tr_fi_rows], "meta_tr": meta_fi_tr_al,
                    "mut_tr": mut_fi.iloc[tr_fi_rows].reset_index(drop=True),
                    "long_tr": lfi_tr[["specimen", "subject", "inhibitor", "sens", "y_sens"]],
                    "X_ho": X_fi[ho_fi_rows], "meta_ho": meta_fi.iloc[ho_fi_rows].reset_index(drop=True),
                    "mut_ho": mut_fi.iloc[ho_fi_rows].reset_index(drop=True), "long_ho": lfi_ho,
                    "n_tr_subj": len(subjs_fi) - n_ho_fi, "n_ho_subj": n_ho_fi,
                }
                print("  multi-cohort co-training: +FIMM AML train %d specimens (%d subj, %d pairs); %d FIMM subj sealed"
                      % (len(tr_fi_rows), fimm_co["n_tr_subj"], len(lfi_tr), fimm_co["n_ho_subj"]), flush=True)
        except Exception as _e:
            print("  WARN FIMM co-training unavailable (%s); continuing BeatAML2-only" % _e, flush=True)

    def _fit_predict_co(f_tr, f_te, rows_tr):
        norm = M.fit_norm(f_tr, np.ones(len(f_tr), bool), tail=a.tail)
        ltr_ba = M.apply_norm(f_tr, norm)
        lte_ba = M.apply_norm(f_te, norm)
        if fimm_co is None:
            fs, Z = build_space(X_lin, rows_tr, meta_all, mut_all, a.n_pc, a.var_genes, genes, norm_mode=a.norm_mode)
            Xp, _, sl = fs.transform(Z, meta=meta_all, mut=mut_all, blocks=blocks)
            mod = M.DrugResponseModel(fs).prepare_targets(Z, sym2ens)
            mod.norm = norm; mod.sym2ens = sym2ens
            mod.fit(ltr_ba, Xp, row_of, drugs, sl, drug_chem=drug_chem, tt_weight=a.tt_weight, tt_seeds=(0, 1, 2))
            return mod, fs, Z, ltr_ba, lte_ba, mod.predict_rows(lte_ba, Xp, row_of)
        fs = F.FeatureSpace(genes, n_pc=a.n_pc, var_genes=a.var_genes, norm_mode=a.norm_mode)
        fs.add_reference("beataml", X_lin[rows_tr])
        fs.add_reference("fimm", fimm_co["X_tr"])
        Z_ba_all = fs.z(X_lin, "beataml")
        Z_fi_tr = fs.z(fimm_co["X_tr"], "fimm")
        Z_comb = np.vstack([Z_ba_all[rows_tr], Z_fi_tr])
        meta_comb = pd.concat([meta_all.iloc[rows_tr].reset_index(drop=True), fimm_co["meta_tr"]], ignore_index=True)
        mut_comb = pd.concat([mut_all.iloc[rows_tr].reset_index(drop=True), fimm_co["mut_tr"]], ignore_index=True)
        fs.fit(Z_comb, meta_comb, mut_comb)
        Xp_comb, _, sl = fs.transform(Z_comb, meta=meta_comb, mut=mut_comb, blocks=blocks)
        row_comb = {s: i for i, s in enumerate(meta_comb["specimen"].values)}
        ltr_comb = pd.concat([
            ltr_ba[["specimen", "subject", "inhibitor", "sens", "y_sens"]],
            fimm_co["long_tr"],
        ], ignore_index=True)
        mod = M.DrugResponseModel(fs).prepare_targets(Z_comb, sym2ens)
        mod.norm = norm; mod.sym2ens = sym2ens
        mod.fit(ltr_comb, Xp_comb, row_comb, drugs, sl, drug_chem=drug_chem, tt_weight=a.tt_weight, tt_seeds=(0, 1, 2))
        Xp_ba_all, _, _ = fs.transform(Z_ba_all, meta=meta_all, mut=mut_all, blocks=blocks)
        mod.prepare_targets(Z_ba_all, sym2ens)
        pred_te = mod.predict_rows(lte_ba, Xp_ba_all, row_of)
        return mod, fs, Z_ba_all, ltr_ba, lte_ba, pred_te

    # ---------------- donor-grouped CV inside the training partition ----------------
    tr_long = long[~is_hold].reset_index(drop=True)
    oof = pd.Series(np.nan, index=tr_long.index, dtype=float)
    oof_y = pd.Series(np.nan, index=tr_long.index, dtype=float)
    oof_sens = pd.Series(np.nan, index=tr_long.index, dtype=float)
    gkf = GroupKFold(n_splits=a.folds)
    for k, (tri, tei) in enumerate(gkf.split(tr_long, groups=tr_long["subject"].values)):
        f_tr, f_te = tr_long.iloc[tri], tr_long.iloc[tei]
        rows_tr = sorted({row_of[s] for s in f_tr["specimen"]})
        mod, fs, Z, ltr, lte, pred = _fit_predict_co(f_tr, f_te, rows_tr)
        oof.iloc[tei] = pred.values
        oof_y.iloc[tei] = lte["y_sens"].values
        oof_sens.iloc[tei] = lte["sens"].values
        if not a.quiet:
            print("   fold %d/%d  train %d BeatAML%s specimens  test %d rows  (%.0fs)"
                  % (k + 1, a.folds, len(rows_tr), "+FIMM" if fimm_co else "", len(f_te), time.time() - t0), flush=True)
    tr_long["y_sens"], tr_long["sens"] = oof_y, oof_sens

    # ---------------- deployed model: all training subjects ----------------
    rows_tr = sorted({row_of[s] for s in tr_long["specimen"]})
    ho_long = long[is_hold].reset_index(drop=True)
    mod, fs, Z, ltr_full, lho, pred_ho = _fit_predict_co(tr_long, ho_long, rows_tr)
    mod.fit_calibration(tr_long, oof)                      # calibrate on OOF, never on the hold-out
    # Use OOF scores for beataml score_ref so percentiles match OOF Platt calibration (zero in-sample shift).
    mod.set_score_reference(tr_long, oof, name="beataml")
    mod.attach_neighbours(Z[rows_tr], [ba_samples[i] for i in rows_tr], ltr_full)
    # Build single-cell expression & score references (including the 50% MF blend via predict_matrix)
    sc_X = d["sc_X"].astype(np.float64) if "sc_X" in d.files else None
    if sc_X is not None and len(sc_X) >= 20:
        Zsc = fs.add_reference("sc", sc_X)
        sc_mat = mod.predict_matrix(Zsc, drugs=drugs)
        mod.add_score_reference("sc_sample", {dr: sc_mat[dr].values for dr in sc_mat.columns})
        # NOTE: True single-cell state-level pseudobulk expression matrix is not bundled locally;
        # do NOT masquerade sc_sample as a distinct sc_state reference — statemodel falls back to sc_sample transparently.
        Psc = fs.pca.transform(Zsc[:, fs.sel])
        mod.nn["sc_mu"] = Psc.mean(0)
        mod.nn["sc_sd"] = np.where(Psc.std(0) == 0, 1.0, Psc.std(0))
        mod.nn["ood_ref_sc"] = np.sqrt((((Psc - mod.nn["sc_mu"]) / mod.nn["sc_sd"]) ** 2).mean(1))
    # Embed compact Model C refs & curve QC summaries strictly from TRAINING rows (zero holdout leakage!).
    mod.blocks = blocks
    mod.sym2ens = sym2ens
    mod.holdout_subjects = sorted(hold_subs)
    mod.drugs = drugs
    mod.attach_mechanism_refs({"beataml": X_lin[rows_tr], "sc": sc_X}, curves=tr_long)

    # ---------------- metrics (both total and interaction-only) ----------------
    oof_inter = interaction_metrics(tr_long, oof)
    ho_inter = interaction_metrics(lho, pred_ho)
    per = {}
    for drug in drugs:
        s_oof = tr_long[tr_long["inhibitor"] == drug]
        s_ho = lho[lho["inhibitor"] == drug]
        per[drug] = {"oof": metrics(s_oof, oof.loc[s_oof.index]),
                     "holdout": metrics(s_ho, pred_ho.loc[s_ho.index]),
                     "oof_interaction": oof_inter.get(drug, {}),
                     "holdout_interaction": ho_inter.get(drug, {}),
                     "annotation": {k: v for k, v in TG.get(drug).items()
                                    if k in ("family", "family_group", "clinical_tier", "exposure",
                                             "targets", "mechanism", "analogue")},
                     "tier": elig.loc[elig["inhibitor"] == drug, "tier"].iloc[0]}

    def agg(key, metric):
        v = [per[d][key].get(metric) for d in drugs if per[d][key].get(metric) is not None]
        return (round(float(np.mean(v)), 4), len(v)) if v else (None, 0)

    card = {
        "version": M.DrugResponseModel.VERSION,
        "trained": time.strftime("%Y-%m-%d %H:%M"),
        "norm_mode": a.norm_mode,
        "blocks": blocks, "folds": a.folds, "tail": a.tail, "seed": a.seed,
        "n_drugs": len(drugs), "n_specimens": int(long["specimen"].nunique()),
        "n_subjects": int(len(subs)), "n_measurements": int(len(long)),
        "holdout": {"subjects": len(hold_subs), "specimens": int(long.loc[is_hold, "specimen"].nunique()),
                    "measurements": int(is_hold.sum()), "fraction_subjects": round(len(hold_subs) / len(subs), 3)},
        "qc": {"rows_before": long.attrs.get("n_rows_before_qc"),
               "dropped_by_flag": long.attrs.get("qc_dropped_by_flag")},
        "summary": {
            "oof_mean_spearman": agg("oof", "spearman"), "oof_mean_auroc": agg("oof", "auroc"),
            "oof_mean_auprc": agg("oof", "auprc"),
            "oof_interaction_spearman": agg("oof_interaction", "spearman"),
            "oof_interaction_auroc": agg("oof_interaction", "auroc"),
            "holdout_mean_spearman": agg("holdout", "spearman"),
            "holdout_mean_auroc": agg("holdout", "auroc"),
            "holdout_mean_auprc": agg("holdout", "auprc"),
            "holdout_interaction_spearman": agg("holdout_interaction", "spearman"),
            "holdout_interaction_auroc": agg("holdout_interaction", "auroc"),
        },
        "per_drug": per,
        "model": mod.meta,
    }
    # Compute same-family concordance strictly on training rows (zero holdout leakage) and label honestly
    # (measures within-family correlation, NOT an upper bound / theoretical noise ceiling on accuracy).
    rel = D.drug_reliability(tr_long)
    mod.reliability = dict(zip(rel["inhibitor"], rel["reliability"]))
    mod.reliability_tier = dict(zip(rel["inhibitor"], rel["reliability_tier"]))
    card["same_family_concordance"] = rel.round(4).where(rel.notna(), None).to_dict("records")
    card["same_family_concordance_summary"] = rel["reliability_tier"].value_counts().to_dict()
    card["same_family_concordance_note"] = (
        "Within-mechanism-family correlation on training specimens only; NOT a theoretical noise ceiling "
        "(unique-mechanism agents like Venetoclax, Dasatinib, Panobinostat routinely exceed it)."
    )
    mod.oof_metrics = {d: per[d]["oof"] for d in drugs}
    mod.oof_interaction_metrics = oof_inter
    mod.holdout_metrics = {d: per[d]["holdout"] for d in drugs}
    mod.drug_tier = {d: per[d]["tier"] for d in drugs}

    def _clean_json(obj):
        if isinstance(obj, dict):
            return {k: _clean_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_clean_json(v) for v in obj]
        if isinstance(obj, (float, np.floating)):
            return None if not np.isfinite(obj) else float(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        return obj

    # External zero-refit validation:
    # - When co-trained on FIMM (80% FIMM subjects), evaluate ONLY on the 20% SEALED FIMM subject
    #   holdout + the 100% unseen 3rd primary AML cohort Lee et al. 2018 (NEVER evaluate on FIMM train!).
    # - When BeatAML2-only, evaluate on full FIMM AML.
    if fimm_co is not None:
        card["co_training"] = {
            "enabled": True,
            "cohorts": ["BeatAML2 (OHSU)", "FIMM AML (80% train subjects)"],
            "fimm_train_subjects": fimm_co["n_tr_subj"],
            "fimm_sealed_holdout_subjects": fimm_co["n_ho_subj"],
            "fimm_train_pairs": int(len(fimm_co["long_tr"])),
        }
        try:
            sys.path.insert(0, os.path.join(HERE, "nn_bakeoff"))
            import compass_multicohort_bakeoff as CMB
            # Report BOTH strict TRUE n=1 zero-refit (frozen training reference; matches desktop n=1!)
            # AND transductive cohort-z-matched evaluation (fixes Round 4 C7).
            fimm_ho_n1 = CMB.eval_on_cohort(
                mod, fimm_co["X_ho"], fimm_co["meta_ho"], fimm_co["mut_ho"], fimm_co["long_ho"],
                sym2ens, ref_name="fimm_ho_eval", min_n=10, tail_q=0.25, use_frozen_ref="fimm",
            )
            fimm_ho_res = CMB.eval_on_cohort(
                mod, fimm_co["X_ho"], fimm_co["meta_ho"], fimm_co["mut_ho"], fimm_co["long_ho"],
                sym2ens, ref_name="fimm_ho_eval", min_n=10, tail_q=0.25, use_frozen_ref=None,
            )
            fimm_ho_n1["cohort"] = "FIMM AML Sealed Subject Holdout (20% unseen subjects — TRUE n=1 zero-refit using frozen FIMM train ref)"
            fimm_ho_n1["transductive_cohort_z_matched"] = fimm_ho_res
            card["fimm_sealed_holdout_validation"] = fimm_ho_n1
            print("  sealed FIMM holdout (TRUE n=1 zero-refit): n=%d, %d drugs, r=%s, AUROC=%s, IntR=%s"
                  % (fimm_ho_n1["n_samples"], fimm_ho_n1["n_drugs_scored"], fimm_ho_n1["mean_spearman"],
                     fimm_ho_n1["mean_auroc"], fimm_ho_n1["interaction_mean_spearman"]), flush=True)
            if os.path.isdir(CMB.LEE_DIR):
                lee = CMB.load_lee2018(genes, sym2ens, list(mut_all.columns), drugs)
                lee_disc_n1 = CMB.eval_on_cohort(mod, lee["disc"]["X"], lee["disc"]["meta"], lee["disc"]["mut"],
                                                 lee["disc"]["long"], sym2ens, ref_name="lee_disc", min_n=15, tail_q=0.25,
                                                 use_frozen_ref="beataml")
                lee_val_n1 = CMB.eval_on_cohort(mod, lee["val"]["X"], lee["val"]["meta"], lee["val"]["mut"],
                                                lee["val"]["long"], sym2ens, ref_name="lee_val", min_n=8, tail_q=0.25,
                                                use_frozen_ref="beataml")
                lee_disc_tr = CMB.eval_on_cohort(mod, lee["disc"]["X"], lee["disc"]["meta"], lee["disc"]["mut"],
                                                 lee["disc"]["long"], sym2ens, ref_name="lee_disc", min_n=15, tail_q=0.25,
                                                 use_frozen_ref=None)
                lee_val_tr = CMB.eval_on_cohort(mod, lee["val"]["X"], lee["val"]["meta"], lee["val"]["mut"],
                                                lee["val"]["long"], sym2ens, ref_name="lee_val", min_n=8, tail_q=0.25,
                                                use_frozen_ref=None)
                lee_disc_n1["transductive_cohort_z_matched"] = lee_disc_tr
                lee_val_n1["transductive_cohort_z_matched"] = lee_val_tr
                card["external_cohort_validation"] = {
                    "cohort": "Lee et al. 2018 (Nature Communications) — unseen 3rd primary AML cohort (PRIMARY: TRUE n=1 frozen BeatAML ref; transductive cohort-z also reported)",
                    "discovery_microarray_n29": lee_disc_n1,
                    "validation_rnaseq_n12": lee_val_n1,
                }
                print("  external Lee 2018 (TRUE n=1 frozen ref): Disc r=%s AUROC=%s IntR=%s | Val(RNA-seq) r=%s AUROC=%s IntR=%s"
                      % (lee_disc_n1["mean_spearman"], lee_disc_n1["mean_auroc"], lee_disc_n1["interaction_mean_spearman"],
                         lee_val_n1["mean_spearman"], lee_val_n1["mean_auroc"], lee_val_n1["interaction_mean_spearman"]), flush=True)
        except Exception as _e:
            print("  WARN sealed FIMM / Lee 2018 eval skipped: %s" % _e, flush=True)
    else:
        fimm_ext = _eval_fimm_external(mod, drugs, genes, list(mut_all.columns), sym2ens)
        if fimm_ext:
            card["external_cohort_validation"] = fimm_ext
            print("  external FIMM AML (zero-refit): n=%d samples, %d drugs, AUROC=%s, IntAUROC=%s, PatSp=%s"
                  % (fimm_ext["n_samples"], fimm_ext["n_drugs_scored"], fimm_ext["mean_auroc"],
                     fimm_ext["interaction_mean_auroc"], fimm_ext["patient_mean_spearman"]), flush=True)

    tagged = CARD if not a.tag else CARD.replace(".json", "_%s.json" % a.tag)
    json.dump(_clean_json(card), open(tagged, "w"), indent=1, allow_nan=False)
    if not a.tag:
        with open(OUTP, "wb") as f:
            pickle.dump(mod, f)
        # Write deliverables/drug_model_validation.json 100% FROM SCRATCH on this rank_z model
        # (NEVER patch 4 keys into an old file — eliminates Frankenstein contradictions!).
        try:
            from sklearn.metrics import roc_auc_score
            val_path = os.path.join(ROOT, "deliverables", "drug_model_validation.json")
            # 1. Per-drug OOF table directly matching drug_model_card.json
            per_drug_rows = []
            for dr_r in drugs:
                o = per[dr_r]["oof"]
                h = per[dr_r]["holdout"]
                oi = per[dr_r]["oof_interaction"]
                per_drug_rows.append({
                    "inhibitor": dr_r,
                    "clinical_tier": per[dr_r]["annotation"]["clinical_tier"],
                    "n_oof": o.get("n"), "oof_spearman": o.get("spearman"),
                    "oof_spearman_p": o.get("spearman_p"), "oof_auroc": o.get("auroc"),
                    "oof_auprc": o.get("auprc"),
                    "oof_interaction_spearman": oi.get("spearman"), "oof_interaction_auroc": oi.get("auroc"),
                    "n_holdout": h.get("n"), "holdout_spearman": h.get("spearman"),
                    "holdout_auroc": h.get("auroc"),
                })
            oof_sp = [r["oof_spearman"] for r in per_drug_rows if r["oof_spearman"] is not None]
            oof_p = [r["oof_spearman_p"] for r in per_drug_rows if r["oof_spearman_p"] is not None]
            oof_au = [r["oof_auroc"] for r in per_drug_rows if r["oof_auroc"] is not None]
            ho_sp = [r["holdout_spearman"] for r in per_drug_rows if r["holdout_spearman"] is not None]
            ho_au = [r["holdout_auroc"] for r in per_drug_rows if r["holdout_auroc"] is not None]

            # 2. Sealed-holdout symmetric abstention curve using EXACTLY |predicted_percentile - 0.5|
            #    (matching predict_drugs._apply_coverage and utility.uncertainty — keeps BOTH decisive
            #    sensitive and decisive resistant calls while abstaining on ambiguous mid-cohort calls).
            def _build_abstention(df_eval, pred_eval):
                pcts, probs, y_tail, y_top20 = [], [], [], []
                for idx_r, row_r in df_eval.iterrows():
                    sv = row_r.get("sens")
                    sc_v = pred_eval.get(idx_r)
                    if pd.isna(sv) or pd.isna(sc_v):
                        continue
                    dr_r = row_r["inhibitor"]
                    pct_r = mod.score_percentile(dr_r, float(sc_v), "beataml")
                    pr_r = mod.calibrated(dr_r, float(sc_v), "beataml")
                    if pct_r is None or pr_r is None:
                        continue
                    pcts.append(float(pct_r))
                    probs.append(float(pr_r))
                    ys_raw = row_r.get("y_sens")
                    y_tail.append(np.nan if pd.isna(ys_raw) else int(ys_raw))
                    y_top20.append(1 if ys_raw == 1 else 0)
                pcts = np.asarray(pcts, float)
                probs = np.asarray(probs, float)
                y_tail = np.asarray(y_tail, float)
                y_top20 = np.asarray(y_top20, int)
                conf = np.abs(pcts - 0.5)
                order = np.argsort(conf)[::-1]
                curve = []
                for cov in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2):
                    k = max(20, int(round(cov * len(order))))
                    sel = order[:k]
                    q_s, p_s, yt_s, y20_s = pcts[sel], probs[sel], y_tail[sel], y_top20[sel]
                    m_tail = np.isfinite(yt_s)
                    if m_tail.sum() >= 10 and len(np.unique(yt_s[m_tail])) == 2:
                        yt_v = yt_s[m_tail].astype(int)
                        q_v = q_s[m_tail]
                        tail_err = float(((q_v >= 0.5).astype(int) != yt_v).mean())
                        tail_auc = float(roc_auc_score(yt_v, q_v))
                    else:
                        tail_err, tail_auc = None, None
                    full_auc = float(roc_auc_score(y20_s, p_s)) if len(np.unique(y20_s)) == 2 else None
                    brier = float(np.mean((p_s - y20_s) ** 2))
                    curve.append({
                        "coverage": cov, "n": int(k), "n_tail": int(m_tail.sum()),
                        "error_rate": None if tail_err is None else round(tail_err, 4),
                        "auroc": None if tail_auc is None else round(tail_auc, 4),
                        "full_cohort_auroc": None if full_auc is None else round(full_auc, 4),
                        "full_cohort_brier": round(brier, 4),
                    })
                return curve, len(y_top20)

            ab_curve, n_ho_calls = _build_abstention(lho, pred_ho)
            ab_curve_oof, n_oof_calls = _build_abstention(tr_long, oof)

            # 3. Within-patient ranking Spearman on OOF & sealed holdout
            from scipy.stats import spearmanr as _sp
            def _pat_spearman(df_sub, pred_s):
                rs = []
                for _, grp in df_sub.groupby("specimen"):
                    m = grp["sens"].notna() & pred_s.loc[grp.index].notna()
                    if m.sum() >= 10:
                        r = _sp(grp.loc[m, "sens"].values, pred_s.loc[grp.index][m].values).statistic
                        if np.isfinite(r):
                            rs.append(float(r))
                return round(float(np.mean(rs)), 4) if rs else None, len(rs)
            p_sp_oof, n_p_oof = _pat_spearman(tr_long, oof)
            p_sp_ho, n_p_ho = _pat_spearman(lho, pred_ho)

            val_obj = {
                "generated": time.strftime("%Y-%m-%d %H:%M"),
                "norm_mode": a.norm_mode,
                "calibration_basis": "full-cohort OOF Platt P(top-20% sensitive)",
                "n_drugs": len(drugs),
                "n_specimens_total": int(long["specimen"].nunique()),
                "n_subjects_total": int(len(subs)),
                "n_measurements_total": int(len(long)),
                "external_cohort_validation": card.get("external_cohort_validation"),
                "fimm_sealed_holdout_validation": card.get("fimm_sealed_holdout_validation"),
                "co_training": card.get("co_training"),
                "external_cohort_note": (
                    "Co-trained on BeatAML2 + 80% FIMM AML; evaluated zero-refit on sealed 20% FIMM subject holdout and unseen 3rd primary AML cohort Lee et al. 2018 (Nature Communications)."
                    if fimm_co is not None else (
                        "Externally validated zero-refit on FIMM AML (Malani et al., Cancer Discovery 2022)."
                        if card.get("external_cohort_validation") else
                        "All metrics below are BeatAML2-internal (donor-grouped OOF and 15% sealed hold-out)."
                    )
                ),
                "per_drug": {
                    "n_drugs_scored": len(per_drug_rows),
                    "oof_mean_spearman": round(float(np.mean(oof_sp)), 4),
                    "oof_median_spearman": round(float(np.median(oof_sp)), 4),
                    "oof_frac_spearman_p_lt_0.05": round(float(np.mean([p < 0.05 for p in oof_p])), 4),
                    "oof_mean_auroc": round(float(np.mean(oof_au)), 4),
                    "holdout_mean_spearman": round(float(np.mean(ho_sp)), 4),
                    "holdout_mean_auroc": round(float(np.mean(ho_au)), 4),
                    "table": per_drug_rows,
                },
                "per_patient": {
                    "oof_mean_spearman": p_sp_oof, "oof_n_specimens": n_p_oof,
                    "holdout_mean_spearman": p_sp_ho, "holdout_n_specimens": n_p_ho,
                },
                "abstention_basis": "sealed holdout, confidence = |predicted_percentile - 0.50| (symmetric extremeness matching predict_drugs.py)",
                "abstention": ab_curve,
                "abstention_oof": ab_curve_oof,
            }
            json.dump(_clean_json(val_obj), open(val_path, "w"), indent=1, allow_nan=False)
            print("  wrote fresh %s (%d holdout / %d OOF calls, pat_sp_ho=%s)" % (val_path, n_ho_calls, n_oof_calls, p_sp_ho))
        except Exception as ex:
            print("  WARNING: failed to write drug_model_validation.json: %s" % ex)

    print("\n== summary (%d drugs) ==" % len(drugs))
    for k, v in card["summary"].items():
        print("  %-26s %s   (n drugs = %s)" % (k, v[0], v[1]))
    top = sorted(drugs, key=lambda d: -(per[d]["oof"].get("auroc") or 0))[:12]
    print("\n%-26s %6s %6s %6s | %6s %6s   %s" % ("drug", "sp_oof", "auc_oof", "n", "sp_ho", "auc_ho", "tier"))
    for dd in top:
        o, h = per[dd]["oof"], per[dd]["holdout"]
        print("%-26s %6s %6s %6s | %6s %6s   %s"
              % (dd[:26], o.get("spearman"), o.get("auroc"), o.get("n"),
                 h.get("spearman"), h.get("auroc"), per[dd]["annotation"]["clinical_tier"]))
    print("\nwrote %s%s  (%.0fs)" % (tagged, "" if a.tag else " + drug_response_model.pkl", time.time() - t0))


if __name__ == "__main__":
    main()
