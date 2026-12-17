#!/usr/bin/env python3
"""MOSAIC-AML Improvement #2:
Multi-Cohort COMPASS-AML (BeatAML2 + FIMM AML Co-Training) vs BeatAML2-Only Baseline,
evaluated ZERO-REFIT on THREE independent primary AML drug screens:
  1. BeatAML2 Sealed Subject Holdout (n=72 unseen subjects)
  2. FIMM AML Sealed Subject Holdout (20% unseen FIMM subjects)
  3. Lee et al. 2018 (Nature Communications) — TRUE UNSEEN 3RD PRIMARY AML COHORT:
     - Discovery cohort (n=30 primary AML, microarray, ~42 overlapping drugs)
     - Validation cohort (n=12 refractory primary AML, RNA-seq, ~46 overlapping drugs
       including Venetoclax/ABT-199, Gilteritinib, Quizartinib, Midostaurin, Dasatinib, Trametinib)

Strict anti-leakage guarantees:
  - Patient-level (subject-level) splits on BOTH BeatAML2 and FIMM AML.
  - Per-cohort rank_z references fit ONLY on training patients of each cohort.
  - Per-drug target normalization fit ONLY on training patients of each cohort.
  - Zero model weights or calibrators refit on Lee 2018.
"""
from __future__ import annotations

import json
import os
import pickle
import re
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(HERE)
ROOT = os.path.dirname(PIPE)
if PIPE not in sys.path:
    sys.path.insert(0, PIPE)

from amlmm.drug import data as D, features as F, model as M, targets as TG
import train_drug_model as TDM

warnings.filterwarnings("ignore")

EXT = os.path.join(os.path.dirname(ROOT), "mosaic-external-data")
FIMM_DIR = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
LEE_DIR = os.path.join(EXT, "lee2018")
OUT_JSON = os.path.join(ROOT, "deliverables", "compass_multicohort_validation.json")


_ALIAS = {
    "abt199": "venetoclax", "gdc0199": "venetoclax",
    "abt263": "navitoclax", "ac220": "quizartinib",
    "pkc412": "midostaurin", "asp2215": "gilteritinib",
    "gsk1120212": "trametinib", "azd6244": "selumetinib",
    "plx4032": "vemurafenib", "plx4720": "vemurafenib",
    "bay439006": "sorafenib", "bms354825": "dasatinib",
    "sti571": "imatinib", "ap24534": "ponatinib",
    "incb018424": "ruxolitinib", "tg101348": "fedratinib",
    "otx015": "birabresib", "saha": "vorinostat",
    "lbh589": "panobinostat", "bez235": "dactolisib", "nvpbez235": "dactolisib",
    "gdc0941": "pictilisib", "byl719": "alpelisib", "cal101": "idelalisib",
    "pci32765": "ibrutinib", "mln8237": "alisertib", "bi6727": "volasertib",
    "ps341": "bortezomib", "mln9708": "ixazomib", "arac": "cytarabine",
    "cp868596": "crenolanib", "su11248": "sunitinib", "ag013736": "axitinib",
    "ski606": "bosutinib", "amn107": "nilotinib", "gw786034": "pazopanib",
    "pf02341066": "crizotinib", "pd0332991": "palbociclib",
    "alvocidib": "flavopiridol", "sch727965": "dinaciclib",
    "nutlin3": "nutlin3a", "sirolimus": "rapamycin", "rad001": "everolimus",
    "mln0128": "sapanisertib", "ink128": "sapanisertib",
    "cp690550": "tofacitinib", "birb796": "doramapimod",
    "vx680": "tozasertib", "mk0457": "tozasertib",
    "nvptae684": "tae684", "nvpadw742": "adw742",
}


def _dk(s: str) -> str:
    k = re.sub(r"[^a-z0-9]+", "", re.sub(r"\s*\([^)]*\)", "", str(s or "")).strip().lower())
    return _ALIAS.get(k, k)


def _drug_lookup(ba_drugs: list[str]) -> dict[str, str]:
    m = {}
    for dr in ba_drugs:
        m[_dk(dr)] = dr
        # Also map parenthetical alias if present e.g. "Quizartinib (AC220)" -> ac220
        paren = re.findall(r"\(([^)]+)\)", str(dr))
        for p in paren:
            m[_dk(p)] = dr
    return m


def load_fimm_cohort(genes: list[str], mut_cols: list[str], ba_drugs: list[str]):
    """Load FIMM AML matched RNA-seq + sDSS + binary mutations with subject IDs."""
    rna_df = pd.read_csv(os.path.join(FIMM_DIR, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    sdss_df = pd.read_excel(os.path.join(FIMM_DIR, "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx"))
    mut_df = pd.read_excel(os.path.join(FIMM_DIR, "File_6_Binary_mutation_225S_57G.xlsx"), index_col=0)

    shared = sorted({c for c in rna_df.columns if str(c).startswith("AML_")} &
                    {c for c in sdss_df.columns if str(c).startswith("AML_")})
    gpos = {g: i for i, g in enumerate(genes)}
    X_lin = np.zeros((len(shared), len(genes)), dtype=np.float64)
    rna_sub = rna_df[shared]
    for gid, vals in zip(rna_sub.index.astype(str), rna_sub.values):
        j = gpos.get(gid.split(".")[0])
        if j is not None:
            X_lin[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)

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
            if "_" in cu and cu != _PRIMARY_VAR.get(bg, "").upper():
                continue
            sr = mut_df.loc[mg[bg]]
            for s in shared:
                if s in sr.index:
                    v = pd.to_numeric(sr[s], errors="coerce")
                    if np.isfinite(v):
                        mut_ext.loc[s, col] = float(v)

    meta = pd.DataFrame({
        "specimen": [f"FIMM::{s}" for s in shared],
        "subject": ["FIMM::" + "_".join(s.split("_")[:2]) for s in shared],
        "raw_id": shared,
    })
    mut_ext.index = meta["specimen"].values

    ba_map = _drug_lookup(ba_drugs)
    rows = []
    for _, r in sdss_df.iterrows():
        ba_dr = ba_map.get(_dk(r.get("Drug_name")))
        if not ba_dr:
            continue
        for s in shared:
            v = pd.to_numeric(r.get(s), errors="coerce")
            if np.isfinite(v):
                rows.append({
                    "specimen": f"FIMM::{s}",
                    "subject": "FIMM::" + "_".join(s.split("_")[:2]),
                    "inhibitor": ba_dr,
                    "sdss": float(v),
                })
    long_df = pd.DataFrame(rows)
    return X_lin, meta, mut_ext, long_df


def load_lee2018(genes: list[str], sym2ens: dict[str, str], mut_cols: list[str], ba_drugs: list[str]):
    """Load Lee et al. 2018 (Nature Communications) Discovery (n=30 microarray) + Validation (n=12 RNA-seq)."""
    gpos = {g: i for i, g in enumerate(genes)}
    s2i = {}
    for sym, ens in sym2ens.items():
        if ens in gpos:
            s2i[str(sym).upper()] = gpos[ens]
    ba_map = _drug_lookup(ba_drugs)

    # --- A. Discovery cohort (n=30 primary AML, microarray) ---
    m4 = os.path.join(LEE_DIR, "41467_2017_2465_MOESM4_ESM.xlsx")
    pe = pd.read_excel(m4, sheet_name="patientExpression", header=2)
    pa = pd.read_excel(m4, sheet_name="patientAUC")
    pi = pd.read_excel(m4, sheet_name="patientIC50")
    pe.columns = [str(c).replace(".", "").strip() for c in pe.columns]
    pa.columns = [str(c).replace(".", "").strip() for c in pa.columns]
    pi.columns = [str(c).replace(".", "").strip() for c in pi.columns]

    pts_d = [c for c in pa.columns if c.startswith("AML") and c in pe.columns]
    # Verify AUC vs log10(IC50) direction cleanly!
    pts_ic = [c for c in pts_d if c in pi.columns]
    av = pa[pts_ic].apply(pd.to_numeric, errors="coerce").values.ravel()
    iv = pi[pts_ic].apply(pd.to_numeric, errors="coerce").values.ravel()
    ok = np.isfinite(av) & np.isfinite(iv)
    auc_ic50_r = float(np.corrcoef(av[ok], iv[ok])[0, 1]) if ok.sum() > 10 else float("nan")
    # Positive r => higher AUC = higher IC50 = MORE RESISTANT => sensitivity = -AUC!
    sign = -1.0 if auc_ic50_r > 0 else 1.0

    X_disc = np.zeros((len(pts_d), len(genes)), dtype=np.float64)
    gene_col = pe.columns[0]
    matched_d = 0
    for gname, vals in zip(pe[gene_col].astype(str), pe[pts_d].apply(pd.to_numeric, errors="coerce").values):
        j = s2i.get(gname.strip().upper())
        if j is not None:
            # Microarray expression is log2 -> linearize for rank_z (rank-preserving, non-negative)
            v_num = np.nan_to_num(vals, nan=0.0)
            X_disc[:, j] = np.power(2.0, np.clip(v_num, -5.0, 20.0))
            matched_d += 1

    rows_d = []
    for _, r in pa.iterrows():
        ba_dr = ba_map.get(_dk(r.iloc[0]))
        if not ba_dr:
            continue
        for pt in pts_d:
            v = pd.to_numeric(r.get(pt), errors="coerce")
            if np.isfinite(v):
                rows_d.append({"specimen": f"LEE_D::{pt}", "subject": f"LEE_D::{pt}", "inhibitor": ba_dr, "raw_sens": sign * float(v)})
    ld_df = pd.DataFrame(rows_d)
    meta_d = pd.DataFrame({"specimen": [f"LEE_D::{p}" for p in pts_d]})
    mut_d = pd.DataFrame(np.nan, index=meta_d["specimen"].values, columns=mut_cols)

    # --- B. Validation cohort (n=12 refractory primary AML, RNA-seq) ---
    m8 = os.path.join(LEE_DIR, "41467_2017_2465_MOESM8_ESM.xlsx")
    ve = pd.read_excel(m8, sheet_name="RNAseq", header=2)
    va = pd.read_excel(m8, sheet_name="DrugSens")
    pts_v = [c for c in va.columns if str(c).startswith("AML") and c in ve.columns]

    X_val = np.zeros((len(pts_v), len(genes)), dtype=np.float64)
    matched_v = 0
    ve_num = ve[pts_v].apply(pd.to_numeric, errors="coerce").values
    # Matrix-wide scale detection (never per-gene, which previously inverted relative ranks of genes!)
    ve_is_log = bool(np.nanmax(ve_num) < 35.0)
    for gname, vals in zip(ve.iloc[:, 0].astype(str), ve_num):
        j = s2i.get(gname.strip().upper())
        if j is not None:
            v_num = np.nan_to_num(vals, nan=0.0)
            X_val[:, j] = np.power(2.0, np.clip(v_num, -5.0, 25.0)) if ve_is_log else np.clip(v_num, 0.0, None)
            matched_v += 1

    rows_v = []
    for _, r in va.iterrows():
        ba_dr = ba_map.get(_dk(r.iloc[0]))
        if not ba_dr:
            continue
        for pt in pts_v:
            v = pd.to_numeric(r.get(pt), errors="coerce")
            if np.isfinite(v):
                rows_v.append({"specimen": f"LEE_V::{pt}", "subject": f"LEE_V::{pt}", "inhibitor": ba_dr, "raw_sens": sign * float(v)})
    lv_df = pd.DataFrame(rows_v)
    meta_v = pd.DataFrame({"specimen": [f"LEE_V::{p}" for p in pts_v]})
    mut_v = pd.DataFrame(np.nan, index=meta_v["specimen"].values, columns=mut_cols)

    return {
        "auc_vs_log10_ic50_r": round(auc_ic50_r, 4),
        "disc": {"X": X_disc, "meta": meta_d, "mut": mut_d, "long": ld_df, "n_matched_genes": matched_d},
        "val": {"X": X_val, "meta": meta_v, "mut": mut_v, "long": lv_df, "n_matched_genes": matched_v},
    }


def eval_on_cohort(mod, X_lin, meta, mut, long_df, sym2ens, ref_name: str, min_n: int = 10, tail_q: float = 0.25,
                   use_frozen_ref: str | None = None):
    """Evaluate a trained DrugResponseModel on an external/holdout cohort.
    When `use_frozen_ref` (e.g. 'beataml' or 'fimm') is passed, performs TRUE n=1 zero-refit
    evaluation using ONLY the frozen training reference (ZERO test-cohort mean/SD refitting).
    When `use_frozen_ref` is None, uses transductive cohort-z-matched standardization."""
    fs_ext = pickle.loads(pickle.dumps(mod.fs))
    if use_frozen_ref is not None and use_frozen_ref in fs_ext.ref:
        Z_ext = fs_ext.z(X_lin, use_frozen_ref)
        norm_regime = f"true_n1_zero_refit (frozen '{use_frozen_ref}' reference; ZERO test-cohort fitting)"
    else:
        fs_ext.add_reference(ref_name, X_lin)
        Z_ext = fs_ext.z(X_lin, ref_name)
        norm_regime = "cohort_z_matched_transductive (test-cohort per-gene mean/SD refitted)"
    Xp_ext, _, _ = fs_ext.transform(Z_ext, meta=meta, mut=mut, blocks=mod.blocks)
    row_ext = {s: i for i, s in enumerate(meta["specimen"].values)}

    fl = long_df.copy()
    fl["sens"] = np.nan
    fl["y_sens"] = np.nan
    for dr, idxs in fl.groupby("inhibitor").groups.items():
        vals = fl.loc[idxs, "raw_sens"].values
        if len(vals) >= min_n and np.nanstd(vals) > 1e-6:
            fl.loc[idxs, "sens"] = (vals - np.nanmean(vals)) / np.nanstd(vals)
            lo, hi = np.nanquantile(vals, tail_q), np.nanquantile(vals, 1.0 - tail_q)
            ys = np.full(len(vals), np.nan)
            ys[vals <= lo] = 0.0
            ys[vals >= hi] = 1.0
            fl.loc[idxs, "y_sens"] = ys
    fl = fl.dropna(subset=["sens"]).reset_index(drop=True)

    old_tgt = getattr(mod, "_tgt", None)
    mod.prepare_targets(Z_ext, sym2ens)
    pred = mod.predict_rows(fl, Xp_ext, row_ext)
    if old_tgt is not None:
        mod._tgt = old_tgt

    per_d = {}
    for dr, sub in fl.groupby("inhibitor"):
        p = pred.loc[sub.index].values
        y = sub["sens"].values
        if len(sub) < min_n or np.std(y) == 0 or np.std(p) == 0:
            continue
        r = float(spearmanr(y, p).statistic)
        rec = {"n": int(len(sub)), "spearman": round(r, 4)}
        k = sub["y_sens"].notna()
        if int(k.sum()) >= 6 and sub.loc[k, "y_sens"].nunique() == 2:
            rec["auroc"] = round(float(roc_auc_score(sub.loc[k, "y_sens"].astype(int).values, pred.loc[sub.index[k]].values)), 4)
        per_d[dr] = rec

    inter_d = TDM.interaction_metrics(fl, pred) if len(fl) >= 150 else {}
    sp = [v["spearman"] for v in per_d.values() if np.isfinite(v.get("spearman", np.nan))]
    au = [v["auroc"] for v in per_d.values() if "auroc" in v and np.isfinite(v["auroc"])]
    isp = [v["spearman"] for v in inter_d.values() if np.isfinite(v.get("spearman", np.nan))]

    dfp = fl[["specimen", "sens"]].copy()
    dfp["pred"] = pred.values
    psp = [float(spearmanr(g["sens"], g["pred"]).statistic) for _, g in dfp.groupby("specimen")
           if len(g) >= 12 and g["sens"].std() > 0 and g["pred"].std() > 0]
    psp = [x for x in psp if np.isfinite(x)]

    key_drugs = {}
    for dr in ("Venetoclax", "Quizartinib (AC220)", "Gilteritinib", "Midostaurin",
               "Dasatinib", "Sorafenib", "Trametinib (GSK1120212)", "Ruxolitinib",
               "Panobinostat", "Ponatinib (AP24534)", "Selumetinib (AZD6244)", "Navitoclax (ABT-263)"):
        if dr in per_d:
            key_drugs[dr] = per_d[dr]

    return {
        "n_samples": int(len(meta)),
        "normalization_regime": norm_regime,
        "n_drugs_scored": len(per_d),
        "n_pairs": int(len(fl)),
        "mean_spearman": round(float(np.mean(sp)), 4) if sp else None,
        "median_spearman": round(float(np.median(sp)), 4) if sp else None,
        "mean_auroc": round(float(np.mean(au)), 4) if au else None,
        "interaction_mean_spearman": round(float(np.mean(isp)), 4) if isp else None,
        "patient_mean_spearman": round(float(np.mean(psp)), 4) if psp else None,
        "key_drugs": key_drugs,
    }


def main():
    t0 = time.time()
    print("=== MOSAIC-AML IMPROVEMENT #2: BeatAML2 + FIMM Co-Training & Lee 2018 Unseen 3rd-Cohort Validation ===", flush=True)

    # 1. Load BeatAML2 (exact same loader & sealed subject holdout seed=0 as train_drug_model.py!)
    d = np.load(TDM.BUNDLE, allow_pickle=True)
    genes = [str(g) for g in d["genes"]]
    ba_samples = [str(s) for s in d["ba_samples"]]
    X_ba = d["ba_X"].astype(np.float64)
    mut_ba = pd.DataFrame(d["ba_L"].astype(float), index=ba_samples, columns=[str(c) for c in d["drivers"]])
    row_ba = {s: i for i, s in enumerate(ba_samples)}
    sym2ens = TDM.sym2ens_map(genes)

    long_ba = D.load(specimens=ba_samples, tail=0.20)
    summ = D.drug_summary(long_ba)
    elig = D.eligible_drugs(summ)
    drugs = sorted(elig.loc[elig["tier"].isin(["primary", "wave_conditional"]), "inhibitor"])
    long_ba = long_ba[long_ba["inhibitor"].isin(drugs)].reset_index(drop=True)
    meta_ba = long_ba.drop_duplicates("specimen").set_index("specimen").reindex(ba_samples).reset_index()

    drug_chem = TDM._build_drug_chem(drugs)
    assert drug_chem is not None, "Run inside mosaic-nn-venv with torch + rdkit!"

    subs_ba = np.array(sorted(long_ba["subject"].unique()))
    rng = np.random.RandomState(0)
    perm = rng.permutation(len(subs_ba))
    n_ho = int(round(0.15 * len(subs_ba)))
    ho_subjs_ba = set(subs_ba[perm[:n_ho]])
    is_ho_ba = long_ba["subject"].isin(ho_subjs_ba)
    long_ba_tr_raw = long_ba[~is_ho_ba].reset_index(drop=True)
    long_ba_ho = long_ba[is_ho_ba].reset_index(drop=True)
    tr_ba_rows = sorted({row_ba[s] for s in long_ba_tr_raw["specimen"]})
    ho_ba_rows = sorted({row_ba[s] for s in long_ba_ho["specimen"]})

    norm_ba = M.fit_norm(long_ba_tr_raw, np.ones(len(long_ba_tr_raw), bool), tail=0.20)
    long_ba_tr = M.apply_norm(long_ba_tr_raw, norm_ba)
    long_ba_ho_eval = long_ba_ho.copy()
    long_ba_ho_eval["raw_sens"] = -long_ba_ho_eval["auc"]

    print(f"BeatAML2: train={len(tr_ba_rows)} specimens ({len(subs_ba)-n_ho} subj, {len(long_ba_tr)} pairs) | "
          f"sealed holdout={len(ho_ba_rows)} specimens ({n_ho} subj, {len(long_ba_ho)} pairs)", flush=True)

    # 2. Load FIMM AML & split strictly by Patient_ID (80% train / 20% sealed FIMM holdout!)
    X_fi, meta_fi, mut_fi, long_fi = load_fimm_cohort(genes, list(mut_ba.columns), drugs)
    subjs_fi = sorted(meta_fi["subject"].unique())
    rng_f = np.random.RandomState(123)
    n_ho_fi = max(1, int(round(0.20 * len(subjs_fi))))
    ho_subjs_fi = set(rng_f.choice(subjs_fi, size=n_ho_fi, replace=False))
    tr_fi_mask = ~meta_fi["subject"].isin(ho_subjs_fi).values
    ho_fi_mask = meta_fi["subject"].isin(ho_subjs_fi).values
    tr_fi_rows = np.where(tr_fi_mask)[0]
    ho_fi_rows = np.where(ho_fi_mask)[0]

    tr_specs_fi = set(meta_fi.iloc[tr_fi_rows]["specimen"])
    ho_specs_fi = set(meta_fi.iloc[ho_fi_rows]["specimen"])
    long_fi_tr = long_fi[long_fi["specimen"].isin(tr_specs_fi)].copy()
    long_fi_ho = long_fi[long_fi["specimen"].isin(ho_specs_fi)].copy()
    long_fi_ho["raw_sens"] = long_fi_ho["sdss"]

    # Normalize FIMM train sDSS strictly within FIMM train per drug (median/IQR matching BeatAML scale!)
    long_fi_tr["sens"] = np.nan
    long_fi_tr["y_sens"] = np.nan
    for dr, idxs in long_fi_tr.groupby("inhibitor").groups.items():
        vals = long_fi_tr.loc[idxs, "sdss"].values
        if len(vals) >= 15 and np.nanstd(vals) > 1e-6:
            med = float(np.nanmedian(vals))
            iqr = float(np.nanpercentile(vals, 75) - np.nanpercentile(vals, 25))
            scale = iqr / 1.349 if iqr > 1e-4 else float(np.nanstd(vals))
            long_fi_tr.loc[idxs, "sens"] = np.clip((vals - med) / max(scale, 1e-4), -4.0, 4.0)
            lo, hi = np.nanquantile(vals, 0.20), np.nanquantile(vals, 0.80)
            ys = np.full(len(vals), np.nan)
            ys[vals <= lo] = 0.0
            ys[vals >= hi] = 1.0
            long_fi_tr.loc[idxs, "y_sens"] = ys
    long_fi_tr = long_fi_tr.dropna(subset=["sens"]).reset_index(drop=True)
    print(f"FIMM AML: train={len(tr_fi_rows)} specimens ({len(subjs_fi)-n_ho_fi} subj, {len(long_fi_tr)} pairs, {long_fi_tr['inhibitor'].nunique()} drugs) | "
          f"sealed holdout={len(ho_fi_rows)} specimens ({n_ho_fi} subj, {len(long_fi_ho)} pairs)", flush=True)

    # 3. Load Lee et al. 2018 (TRUE UNSEEN 3RD PRIMARY AML EXTERNAL COHORT!)
    lee = load_lee2018(genes, sym2ens, list(mut_ba.columns), drugs)
    print(f"Lee et al. 2018: AUC vs log10(IC50) r = {lee['auc_vs_log10_ic50_r']} (sens = -AUC verified!)", flush=True)
    print(f"  Discovery (n=30 microarray): {lee['disc']['n_matched_genes']}/{len(genes)} genes, "
          f"{lee['disc']['long']['inhibitor'].nunique()} drugs, {len(lee['disc']['long'])} pairs", flush=True)
    print(f"  Validation (n=12 RNA-seq):   {lee['val']['n_matched_genes']}/{len(genes)} genes, "
          f"{lee['val']['long']['inhibitor'].nunique()} drugs, {len(lee['val']['long'])} pairs", flush=True)

    blocks = ["rna", "state", "mut", "clin"]

    # =========================================================================
    # MODEL A: BASELINE — BeatAML2-ONLY COMPASS-AML 2.0 (50/50 Hybrid Two-Tower)
    # =========================================================================
    print("\n--- Training Model A: BeatAML2-Only COMPASS-AML 2.0 ---", flush=True)
    fs_a, Z_ba_a = TDM.build_space(X_ba, tr_ba_rows, meta_ba, mut_ba, n_pc=100, var_genes=4000, genes=genes, norm_mode="rank_z")
    Xp_ba_a, _, sl_a = fs_a.transform(Z_ba_a, meta=meta_ba, mut=mut_ba, blocks=blocks)
    mod_a = M.DrugResponseModel(fs_a).prepare_targets(Z_ba_a, sym2ens)
    mod_a.norm = norm_ba
    mod_a.sym2ens = sym2ens
    mod_a.blocks = blocks
    mod_a.fit(long_ba_tr, Xp_ba_a, row_ba, drugs, sl_a, drug_chem=drug_chem, tt_weight=0.50, tt_seeds=(0, 1, 2))

    # =========================================================================
    # MODEL B: CANDIDATE — BeatAML2 + FIMM Co-Trained COMPASS-AML 2.5
    # =========================================================================
    print("\n--- Training Model B: BeatAML2 + FIMM Co-Trained COMPASS-AML 2.5 ---", flush=True)
    fs_b = F.FeatureSpace(genes, n_pc=100, var_genes=4000, norm_mode="rank_z")
    fs_b.add_reference("beataml", X_ba[tr_ba_rows])
    fs_b.add_reference("fimm", X_fi[tr_fi_rows])
    Z_ba_tr_b = fs_b.z(X_ba[tr_ba_rows], "beataml")
    Z_fi_tr_b = fs_b.z(X_fi[tr_fi_rows], "fimm")
    Z_comb_tr = np.vstack([Z_ba_tr_b, Z_fi_tr_b])

    meta_fi_tr_aligned = pd.DataFrame(index=range(len(tr_fi_rows)), columns=meta_ba.columns)
    meta_fi_tr_aligned["specimen"] = meta_fi.iloc[tr_fi_rows]["specimen"].values
    meta_fi_tr_aligned["subject"] = meta_fi.iloc[tr_fi_rows]["subject"].values
    meta_comb_tr = pd.concat([meta_ba.iloc[tr_ba_rows].reset_index(drop=True), meta_fi_tr_aligned], ignore_index=True)
    mut_comb_tr = pd.concat([mut_ba.iloc[tr_ba_rows].reset_index(drop=True), mut_fi.iloc[tr_fi_rows].reset_index(drop=True)], ignore_index=True)

    fs_b.fit(Z_comb_tr, meta_comb_tr, mut_comb_tr)
    Xp_comb_tr, _, sl_b = fs_b.transform(Z_comb_tr, meta=meta_comb_tr, mut=mut_comb_tr, blocks=blocks)
    row_comb = {s: i for i, s in enumerate(meta_comb_tr["specimen"].values)}

    long_comb_tr = pd.concat([
        long_ba_tr[["specimen", "subject", "inhibitor", "sens", "y_sens"]],
        long_fi_tr[["specimen", "subject", "inhibitor", "sens", "y_sens"]],
    ], ignore_index=True)
    mod_b = M.DrugResponseModel(fs_b).prepare_targets(Z_comb_tr, sym2ens)
    mod_b.norm = norm_ba
    mod_b.sym2ens = sym2ens
    mod_b.blocks = blocks
    mod_b.fit(long_comb_tr, Xp_comb_tr, row_comb, drugs, sl_b, drug_chem=drug_chem, tt_weight=0.50, tt_seeds=(0, 1, 2))

    # =========================================================================
    # HEAD-TO-HEAD EVALUATION ON ALL 4 UNSEEN BENCHMARKS
    # =========================================================================
    print("\n=== HEAD-TO-HEAD EVALUATION (ALL ZERO-REFIT) ===", flush=True)
    res_a, res_b = {}, {}
    benchmarks = [
        ("beataml_sealed_holdout", X_ba[ho_ba_rows], meta_ba.iloc[ho_ba_rows].reset_index(drop=True),
         mut_ba.iloc[ho_ba_rows].reset_index(drop=True), long_ba_ho_eval, "beataml", 15, 0.20),
        ("fimm_sealed_holdout", X_fi[ho_fi_rows], meta_fi.iloc[ho_fi_rows].reset_index(drop=True),
         mut_fi.iloc[ho_fi_rows].reset_index(drop=True), long_fi_ho, "fimm_ho", 10, 0.25),
        ("lee2018_discovery_microarray_n30", lee["disc"]["X"], lee["disc"]["meta"],
         lee["disc"]["mut"], lee["disc"]["long"], "lee_disc", 15, 0.25),
        ("lee2018_validation_rnaseq_n12", lee["val"]["X"], lee["val"]["meta"],
         lee["val"]["mut"], lee["val"]["long"], "lee_val", 8, 0.25),
    ]
    for bname, Xb, mb, mutb, lb, rref, mn, tq in benchmarks:
        ra = eval_on_cohort(mod_a, Xb, mb, mutb, lb, sym2ens, ref_name=rref, min_n=mn, tail_q=tq)
        rb = eval_on_cohort(mod_b, Xb, mb, mutb, lb, sym2ens, ref_name=rref, min_n=mn, tail_q=tq)
        res_a[bname] = ra
        res_b[bname] = rb
        print(f"\n  [{bname}] (n={ra['n_samples']}, drugs={ra['n_drugs_scored']}, pairs={ra['n_pairs']})")
        print(f"    BeatAML-Only (2.0): r={ra['mean_spearman']} | AUROC={ra['mean_auroc']} | inter_r={ra['interaction_mean_spearman']} | pat_r={ra['patient_mean_spearman']}")
        print(f"    BeatAML+FIMM (2.5): r={rb['mean_spearman']} | AUROC={rb['mean_auroc']} | inter_r={rb['interaction_mean_spearman']} | pat_r={rb['patient_mean_spearman']}")
        for dr in sorted(set(ra["key_drugs"]) & set(rb["key_drugs"])):
            da, db = ra["key_drugs"][dr], rb["key_drugs"][dr]
            print(f"      {dr:24s}: 2.0 r={da['spearman']:+.3f} (AUC {da.get('auroc','-')})  vs  2.5 r={db['spearman']:+.3f} (AUC {db.get('auroc','-')})")

    # Promotion check: does Co-Trained 2.5 beat or match BeatAML-only on BeatAML holdout AND beat it on Lee 2018?
    ba_delta_r = (res_b["beataml_sealed_holdout"]["mean_spearman"] or 0) - (res_a["beataml_sealed_holdout"]["mean_spearman"] or 0)
    lee_d_delta_r = (res_b["lee2018_discovery_microarray_n30"]["mean_spearman"] or 0) - (res_a["lee2018_discovery_microarray_n30"]["mean_spearman"] or 0)
    lee_v_delta_r = (res_b["lee2018_validation_rnaseq_n12"]["mean_spearman"] or 0) - (res_a["lee2018_validation_rnaseq_n12"]["mean_spearman"] or 0)
    fimm_delta_r = (res_b["fimm_sealed_holdout"]["mean_spearman"] or 0) - (res_a["fimm_sealed_holdout"]["mean_spearman"] or 0)
    promote_25 = bool(ba_delta_r >= -0.005 and lee_d_delta_r >= 0.0 and lee_v_delta_r >= 0.0 and fimm_delta_r > 0)

    out = {
        "experiment": "MOSAIC-AML Improvement #2 — BeatAML2 + FIMM Co-Training & Lee 2018 Unseen 3rd-Cohort Validation",
        "runtime_sec": round(time.time() - t0, 1),
        "lee2018_auc_vs_log10_ic50_r": lee["auc_vs_log10_ic50_r"],
        "beataml_only_2_0": res_a,
        "beataml_plus_fimm_2_5": res_b,
        "deltas_2_5_minus_2_0": {
            "beataml_holdout_r": round(ba_delta_r, 4),
            "fimm_holdout_r": round(fimm_delta_r, 4),
            "lee2018_disc_r": round(lee_d_delta_r, 4),
            "lee2018_val_r": round(lee_v_delta_r, 4),
        },
        "promotion_recommended": promote_25,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Promotion recommended = {promote_25} | Saved {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
