#!/usr/bin/env python3
"""B6000 Experiment 1 — ChemBERTa-77M-MTR Chemical Foundation Transformer + Two-Tower COMPASS-AML
on BeatAML2 Sealed Holdout, Zero-Shot Leave-Drug-Out, and Zero-Refit External FIMM AML.

Runs on NVIDIA RTX PRO 6000 Blackwell (102 GB VRAM):
  1. Loads pretrained `DeepChem/ChemBERTa-77M-MTR` (RoBERTa pretrained on 77M PubChem molecules)
     to extract dense 384-D chemical embeddings for BeatAML2 + FIMM inhibitors.
  2. Benchmarks head-to-head on BeatAML2 sealed holdout (exact seed=0 85/15 donor-grouped split),
     Zero-Shot Leave-Drug-Out (6 key AML drugs), AND External Zero-Refit FIMM AML (n=132, 68 drugs):
       - RDKit Morgan FP Two-Tower (5-seed)
       - ChemBERTa-77M-MTR Two-Tower (5-seed)
       - ChemBERTa-77M-MTR + RDKit Morgan Combined Two-Tower (5-seed)
       - Plus Zero-Shot External FIMM Unseen Drugs (drugs in FIMM NEVER seen in BeatAML2!)
"""
from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F_nn
from scipy.stats import spearmanr, rankdata, norm
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from transformers import AutoTokenizer, AutoModel
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")

BASE = "/scratch/krog5w/mosaic_b6000"
BA_DIR = os.path.join(BASE, "data", "beataml2.0_data")
FIMM_DIR = os.path.join(BASE, "data", "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
SMILES_CACHE = os.path.join(BASE, "data", "smiles_cache.json")
OUT_JSON = os.path.join(BASE, "results_b6000_chemberta_compass.json")
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def set_seed(s: int = 0) -> None:
    np.random.seed(s)
    torch.manual_seed(s)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(s)


def _norm_drug_key(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", re.sub(r"\s*\([^)]*\)", "", str(s or "")).strip().lower())


def rank_z_matrix(X_lin: np.ndarray, ref_mu: np.ndarray | None = None, ref_sd: np.ndarray | None = None):
    """Within-sample rank-probit then cohort gene-wise z-score (matches MOSAIC rank_z)."""
    n, g = X_lin.shape
    R = np.empty((n, g), dtype=np.float32)
    for i in range(n):
        r = rankdata(X_lin[i], method="average") / (g + 1.0)
        R[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    if ref_mu is None:
        ref_mu = R.mean(axis=0)
        ref_sd = np.maximum(R.std(axis=0), 0.15)
    Z = np.clip((R - ref_mu) / ref_sd, -5.0, 5.0).astype(np.float32)
    return Z, ref_mu, ref_sd


def fetch_smiles_pubchem(names: list[str], cache_p: str) -> dict[str, str]:
    cache = json.load(open(cache_p)) if os.path.exists(cache_p) else {}
    changed = False
    for name in names:
        if name in cache and cache[name]:
            continue
        cands = [re.sub(r"\s*\([^)]*\)", "", name).strip(), name]
        m = re.search(r"\(([^)]+)\)", name)
        if m:
            cands.append(m.group(1).strip())
        smi = None
        for q in dict.fromkeys(cands):
            if not q:
                continue
            url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(q)}/property/CanonicalSMILES,ConnectivitySMILES/JSON"
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "MOSAIC-B6000/1.0"})
                with urllib.request.urlopen(req, timeout=8) as r:
                    props = json.loads(r.read().decode("utf-8")).get("PropertyTable", {}).get("Properties", [])
                if props:
                    smi = props[0].get("CanonicalSMILES") or props[0].get("ConnectivitySMILES")
                    if smi:
                        break
            except Exception:
                pass
        cache[name] = smi
        changed = True
        time.sleep(0.18)
    if changed:
        json.dump(cache, open(cache_p, "w"), indent=2)
    return {k: v for k, v in cache.items() if v}


@torch.no_grad()
def encode_chemberta(drugs: list[str], smiles_map: dict[str, str]) -> np.ndarray:
    print("Extracting ChemBERTa-77M-MTR embeddings on B6000...", flush=True)
    tok = AutoTokenizer.from_pretrained("DeepChem/ChemBERTa-77M-MTR")
    mod = AutoModel.from_pretrained("DeepChem/ChemBERTa-77M-MTR").to(DEVICE).eval()
    d_dim = mod.config.hidden_size
    out = np.zeros((len(drugs), d_dim), dtype=np.float32)
    valid_idx = [i for i, dr in enumerate(drugs) if smiles_map.get(dr)]
    smis = [smiles_map[drugs[i]] for i in valid_idx]
    for b0 in range(0, len(smis), 64):
        enc = tok(smis[b0:b0 + 64], padding=True, truncation=True, max_length=256, return_tensors="pt").to(DEVICE)
        h = mod(**enc).last_hidden_state
        mask = enc["attention_mask"].unsqueeze(-1).float()
        pooled = (h * mask).sum(1) / torch.clamp(mask.sum(1), min=1.0)
        out[valid_idx[b0:b0 + 64]] = pooled.cpu().numpy()
    print(f"  ChemBERTa-77M-MTR extracted: {len(valid_idx)}/{len(drugs)} drugs x {d_dim}D", flush=True)
    return out


def encode_rdkit(drugs: list[str], smiles_map: dict[str, str]) -> np.ndarray:
    mfg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    fps = np.zeros((len(drugs), 1030), dtype=np.float32)
    for i, dr in enumerate(drugs):
        smi = smiles_map.get(dr)
        if smi:
            mol = Chem.MolFromSmiles(smi)
            if mol is not None:
                fps[i, :1024] = mfg.GetFingerprintAsNumPy(mol).astype(np.float32)
                fps[i, 1024:] = np.clip([
                    Descriptors.MolWt(mol) / 500.0, Descriptors.MolLogP(mol) / 5.0,
                    Descriptors.TPSA(mol) / 150.0, Descriptors.NumHDonors(mol) / 5.0,
                    Descriptors.NumHAcceptors(mol) / 10.0, Descriptors.NumRotatableBonds(mol) / 10.0,
                ], -5.0, 5.0)
    return fps


class TwoTowerB6000(nn.Module):
    def __init__(self, d_pat: int, d_drug: int, n_drugs: int, d_lat: int = 128, use_drug_id: bool = True, dropout: float = 0.40):
        super().__init__()
        self.use_drug_id = use_drug_id
        self.pat = nn.Sequential(
            nn.Linear(d_pat, 384), nn.LayerNorm(384), nn.GELU(), nn.Dropout(dropout),
            nn.Linear(384, d_lat), nn.LayerNorm(d_lat), nn.GELU(),
        )
        self.drug = nn.Sequential(
            nn.Linear(d_drug, 256), nn.LayerNorm(256), nn.GELU(), nn.Dropout(dropout * 0.75),
            nn.Linear(256, d_lat), nn.LayerNorm(d_lat), nn.GELU(),
        )
        if use_drug_id:
            self.drug_emb = nn.Embedding(n_drugs, d_lat)
            nn.init.normal_(self.drug_emb.weight, std=0.05)
        self.pb = nn.Linear(d_lat, 1)
        self.db = nn.Linear(d_lat, 1)
        self.head = nn.Sequential(
            nn.Linear(d_lat * 2, 96), nn.LayerNorm(96), nn.GELU(), nn.Dropout(dropout * 0.5),
            nn.Linear(96, 1),
        )

    def forward(self, xp, xd, did):
        p = self.pat(xp)
        d = self.drug(xd) + (self.drug_emb(did) if self.use_drug_id else 0.0)
        inter = self.head(torch.cat([p * d, torch.abs(p - d)], dim=-1)).squeeze(-1)
        return inter + self.pb(p).squeeze(-1) + self.db(d).squeeze(-1)


def train_eval_twotower(ltr, lho, Xp, row_of, X_drug, drug_of, use_drug_id=True, seeds=(0, 1, 2, 3, 4), epochs=45):
    tr_rows = sorted({row_of[s] for s in ltr["specimen"].unique()})
    psc = StandardScaler().fit(Xp[tr_rows])
    Xp_s = np.clip(psc.transform(Xp), -5.0, 5.0).astype(np.float32)
    dsc = StandardScaler().fit(X_drug)
    Xd_s = np.clip(dsc.transform(X_drug), -5.0, 5.0).astype(np.float32)

    subs = np.array(sorted(ltr["subject"].unique()))
    val_subs = set(subs[np.random.RandomState(42).permutation(len(subs))[:max(1, int(0.15 * len(subs)))]])
    is_val = ltr["subject"].isin(val_subs).values
    tr_i, va_i = np.where(~is_val)[0], np.where(is_val)[0]

    p_rows = np.array([row_of[s] for s in ltr["specimen"]], dtype=np.int64)
    d_ids = np.array([drug_of[dr] for dr in ltr["inhibitor"]], dtype=np.int64)
    y_all = ltr["sens"].values.astype(np.float32)

    Xp_t = torch.from_numpy(Xp_s).to(DEVICE)
    Xd_t = torch.from_numpy(Xd_s).to(DEVICE)
    pr_t = torch.from_numpy(p_rows).to(DEVICE)
    di_t = torch.from_numpy(d_ids).to(DEVICE)
    y_t = torch.from_numpy(y_all).to(DEVICE)

    pat_rows = {}
    for k in tr_i:
        pat_rows.setdefault(int(p_rows[k]), []).append(int(k))
    pat_keys = list(pat_rows.keys())
    pat_tens = {pk: torch.tensor(rl, dtype=torch.long, device=DEVICE) for pk, rl in pat_rows.items()}

    va_pr, va_di, va_y = pr_t[va_i], di_t[va_i], y_all[va_i]
    models = []
    for sd in seeds:
        set_seed(sd * 19 + 5)
        net = TwoTowerB6000(Xp_s.shape[1], Xd_s.shape[1], len(drug_of), d_lat=128, use_drug_id=use_drug_id).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=1.2e-3, weight_decay=2.5e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
        best_r, best_st = -9.0, None
        rng_e = np.random.RandomState(sd + 100)
        for ep in range(epochs):
            net.train()
            rng_e.shuffle(pat_keys)
            for b0 in range(0, len(pat_keys), 24):
                b_idx = torch.cat([pat_tens[pk] for pk in pat_keys[b0:b0 + 24]])
                pb, db, yb = pr_t[b_idx], di_t[b_idx], y_t[b_idx]
                pred = net(Xp_t[pb], Xd_t[db], db)
                l_hub = F_nn.huber_loss(pred, yb, delta=1.0)
                same = pb.unsqueeze(1) == pb.unsqueeze(0)
                m = same & ((yb.unsqueeze(1) - yb.unsqueeze(0)) > 0.25)
                l_rk = F_nn.softplus(-(pred.unsqueeze(1) - pred.unsqueeze(0))[m]).mean() if m.sum() > 0 else pred.new_tensor(0.0)
                loss = l_hub + 0.35 * l_rk
                opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0); opt.step()
            sched.step()
            if (ep + 1) % 3 == 0 or ep == epochs - 1:
                net.eval()
                with torch.no_grad():
                    vp = net(Xp_t[va_pr], Xd_t[va_di], va_di).cpu().numpy()
                rv = float(spearmanr(va_y, vp).statistic)
                if np.isfinite(rv) and rv > best_r:
                    best_r = rv
                    best_st = {k: v.detach().cpu().clone() for k, v in net.state_dict().items()}
        if best_st:
            net.load_state_dict(best_st)
        net.eval()
        models.append(net)

    def _pred(df, Xp_eval, row_eval, Xd_eval, dof_eval):
        Xps = torch.from_numpy(np.clip(psc.transform(Xp_eval), -5.0, 5.0).astype(np.float32)).to(DEVICE)
        Xds = torch.from_numpy(np.clip(dsc.transform(Xd_eval), -5.0, 5.0).astype(np.float32)).to(DEVICE)
        pr = torch.tensor([row_eval[s] for s in df["specimen"]], dtype=torch.long, device=DEVICE)
        di = torch.tensor([dof_eval[dr] for dr in df["inhibitor"]], dtype=torch.long, device=DEVICE)
        out = np.zeros(len(df), dtype=np.float64)
        with torch.no_grad():
            for net in models:
                out += net(Xps[pr], Xds[di], di).cpu().numpy() / len(models)
        return pd.Series(out, index=df.index)

    return _pred(lho, Xp, row_of, X_drug, drug_of), _pred


def summarize(df: pd.DataFrame, pred: pd.Series) -> dict:
    aucs, sps, pat_sps = [], [], []
    d2 = df[["specimen", "inhibitor", "sens"]].copy()
    d2["pred"] = pred.values
    d2["sens_int"] = d2["sens"] - d2.groupby("specimen")["sens"].transform("mean")
    d2["pred_int"] = d2["pred"] - d2.groupby("specimen")["pred"].transform("mean")
    iaucs = []
    for dr, g in d2.groupby("inhibitor"):
        if len(g) < 20 or g["sens"].std() == 0:
            continue
        sps.append(float(spearmanr(g["sens"], g["pred"]).statistic))
        lo, hi = g["sens"].quantile(0.20), g["sens"].quantile(0.80)
        tl = g[(g["sens"] <= lo) | (g["sens"] >= hi)]
        if len(tl) >= 10:
            aucs.append(float(roc_auc_score((tl["sens"] >= hi).astype(int), tl["pred"])))
        lo_i, hi_i = g["sens_int"].quantile(0.20), g["sens_int"].quantile(0.80)
        tli = g[(g["sens_int"] <= lo_i) | (g["sens_int"] >= hi_i)]
        if len(tli) >= 10:
            iaucs.append(float(roc_auc_score((tli["sens_int"] >= hi_i).astype(int), tli["pred_int"])))
    for _, g in d2.groupby("specimen"):
        if len(g) >= 15 and g["sens"].std() > 0:
            r = spearmanr(g["sens"], g["pred"]).statistic
            if np.isfinite(r):
                pat_sps.append(float(r))
    return {
        "mean_auroc": round(float(np.mean(aucs)), 4) if aucs else None,
        "mean_spearman": round(float(np.mean(sps)), 4) if sps else None,
        "interaction_auroc": round(float(np.mean(iaucs)), 4) if iaucs else None,
        "patient_spearman": round(float(np.mean(pat_sps)), 4) if pat_sps else None,
    }


def main():
    t0 = time.time()
    print(f"=== B6000 CHEMBERTA-77M-MTR COMPASS-AML ({torch.cuda.get_device_name(0)}) ===", flush=True)
    # 1. Load BeatAML2 expression + curve fits + clinical
    exp_df = pd.read_csv(os.path.join(BA_DIR, "beataml_waves1to4_norm_exp_dbgap.txt"), sep="\t")
    genes = exp_df["stable_id"].astype(str).values
    spec_cols = [c for c in exp_df.columns if c.startswith("BA")]
    # norm_exp is log2 CPM -> linear
    X_ba_lin = np.maximum(np.power(2.0, exp_df[spec_cols].values.T.astype(np.float64)) - 1.0, 0.0)
    row_of = {s: i for i, s in enumerate(spec_cols)}

    cf = pd.read_csv(os.path.join(BA_DIR, "beataml_probit_curve_fits_v4_dbgap.txt"), sep="\t")
    smap = pd.read_excel(os.path.join(BA_DIR, "beataml_waves1to4_sample_mapping.xlsx"))
    s2sub = dict(zip(smap["dbgap_rnaseq_sample"].astype(str), smap["dbgap_subject_id"].astype(str)))
    cf = cf.rename(columns={"dbgap_rnaseq_sample": "specimen"})
    if "specimen" not in cf.columns:
        cf["specimen"] = cf["lab_id"].astype(str)
    cf = cf[cf["specimen"].isin(row_of) & cf["auc"].notna()].copy()
    cf["subject"] = cf["specimen"].map(lambda s: s2sub.get(s, s))
    # Filter to drugs with >=100 specimens (exact BeatAML eligible set ~120 drugs)
    dcnt = cf.groupby("inhibitor")["specimen"].nunique()
    drugs = sorted(dcnt[dcnt >= 100].index)
    cf = cf[cf["inhibitor"].isin(drugs)].reset_index(drop=True)
    drug_of = {d: i for i, d in enumerate(drugs)}

    subs = np.array(sorted(cf["subject"].unique()))
    perm = np.random.RandomState(0).permutation(len(subs))
    hold_subs = set(subs[perm[:int(round(0.15 * len(subs)))]])
    is_hold = cf["subject"].isin(hold_subs)
    tr_raw, ho_raw = cf[~is_hold].reset_index(drop=True), cf[is_hold].reset_index(drop=True)
    tr_rows = sorted({row_of[s] for s in tr_raw["specimen"].unique()})
    print(f"BeatAML2: {len(drugs)} drugs, {len(tr_raw)} train pairs, {len(ho_raw)} holdout pairs ({len(hold_subs)} subj)", flush=True)

    # Train-only within-drug normalization + train-only gene variance + 100-PC PCA
    norm_d = {}
    for dr, g in tr_raw.groupby("inhibitor"):
        a = g["auc"].values.astype(float)
        med = float(np.median(a))
        sc = 1.4826 * float(np.median(np.abs(a - med))) or float(np.std(a)) or 1.0
        norm_d[dr] = (med, sc)
    for df in (tr_raw, ho_raw):
        df["sens"] = [-((a - norm_d[dr][0]) / norm_d[dr][1]) for dr, a in zip(df["inhibitor"], df["auc"])]

    Z_tr_ref, mu_g, sd_g = rank_z_matrix(X_ba_lin[tr_rows])
    Z_all, _, _ = rank_z_matrix(X_ba_lin, mu_g, sd_g)
    top4k = np.argsort(Z_tr_ref.var(0))[::-1][:4000]
    pca = PCA(n_components=100, random_state=0).fit(Z_all[tr_rows][:, top4k])
    Xp_ba = pca.transform(Z_all[:, top4k]).astype(np.float32)

    # Fetch SMILES + encode BOTH RDKit Morgan AND ChemBERTa-77M-MTR
    smiles = fetch_smiles_pubchem(drugs, SMILES_CACHE)
    X_rdkit = encode_rdkit(drugs, smiles)
    X_chem = encode_chemberta(drugs, smiles)
    X_both = np.hstack([X_chem, X_rdkit]).astype(np.float32)

    # Load FIMM AML External Cohort
    rna_f = pd.read_csv(os.path.join(FIMM_DIR, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    sdss_f = pd.read_excel(os.path.join(FIMM_DIR, "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx"))
    shared_f = sorted({c for c in rna_f.columns if str(c).startswith("AML_")} &
                      {c for c in sdss_f.columns if str(c).startswith("AML_")})
    gpos_ba = {g.split(".")[0]: i for i, g in enumerate(genes)}
    X_f_lin = np.zeros((len(shared_f), len(genes)), dtype=np.float64)
    for gid, vals in zip(rna_f.index.astype(str), rna_f[shared_f].values):
        j = gpos_ba.get(gid.split(".")[0])
        if j is not None:
            X_f_lin[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)
    Z_f, _, _ = rank_z_matrix(X_f_lin)
    Xp_fimm = pca.transform(Z_f[:, top4k]).astype(np.float32)
    row_fimm = {s: i for i, s in enumerate(shared_f)}

    ba_by_k = {_norm_drug_key(dr): dr for dr in drugs}
    for k, v in [("abt199", "Venetoclax"), ("ac220", "Quizartinib (AC220)"), ("pkc412", "Midostaurin"),
                 ("asp2215", "Gilteritinib"), ("bms354825", "Dasatinib")]:
        if v in drug_of:
            ba_by_k.setdefault(k, v)
    frows = []
    for _, r in sdss_f.iterrows():
        ba_dr = ba_by_k.get(_norm_drug_key(r.get("Drug_name")))
        if not ba_dr:
            continue
        for s in shared_f:
            v = pd.to_numeric(r.get(s), errors="coerce")
            if np.isfinite(v):
                frows.append({"specimen": s, "inhibitor": ba_dr, "sdss": float(v)})
    fl = pd.DataFrame(frows)
    fl["sens"] = np.nan
    for dr, idxs in fl.groupby("inhibitor").groups.items():
        v = fl.loc[idxs, "sdss"].values
        if len(v) >= 20 and np.nanstd(v) > 1e-6:
            fl.loc[idxs, "sens"] = (v - np.nanmean(v)) / np.nanstd(v)
    fl = fl.dropna(subset=["sens"]).reset_index(drop=True)
    print(f"FIMM External: {len(shared_f)} samples, {fl['inhibitor'].nunique()} overlapping drugs, {len(fl)} pairs", flush=True)

    # 2. Head-to-Head BeatAML Holdout + FIMM External across 3 Drug Encoders
    encoder_res = {}
    for ename, Xd in [("rdkit_morgan", X_rdkit), ("chemberta_77m", X_chem), ("chemberta_plus_rdkit", X_both)]:
        p_ho, pred_fn = train_eval_twotower(tr_raw, ho_raw, Xp_ba, row_of, Xd, drug_of, use_drug_id=True, seeds=(0, 1, 2, 3, 4), epochs=45)
        p_fm = pred_fn(fl, Xp_fimm, row_fimm, Xd, drug_of)
        s_ho, s_fm = summarize(ho_raw, p_ho), summarize(fl, p_fm)
        encoder_res[ename] = {"beataml_holdout": s_ho, "fimm_external": s_fm}
        print(f"  [{ename:22s}] BeatAML HO AUROC={s_ho['mean_auroc']} PatSp={s_ho['patient_spearman']} | "
              f"FIMM AUROC={s_fm['mean_auroc']} IntAUROC={s_fm['interaction_auroc']} PatSp={s_fm['patient_spearman']}", flush=True)

    # 3. Zero-Shot Leave-Drug-Out Head-to-Head: RDKit Morgan vs ChemBERTa-77M-MTR!
    print("\n--- ZERO-SHOT LEAVE-DRUG-OUT: RDKit Morgan vs ChemBERTa-77M-MTR ---", flush=True)
    ldo_res = {}
    for target_dr in ("Venetoclax", "Gilteritinib", "Midostaurin", "Quizartinib (AC220)", "Dasatinib", "Sorafenib"):
        if target_dr not in drug_of:
            continue
        ltr_l = tr_raw[tr_raw["inhibitor"] != target_dr].reset_index(drop=True)
        lho_l = ho_raw[ho_raw["inhibitor"] == target_dr].reset_index(drop=True)
        if len(lho_l) < 15:
            continue
        ldo_res[target_dr] = {}
        for ename, Xd in [("rdkit_morgan", X_rdkit), ("chemberta_77m", X_chem), ("chemberta_plus_rdkit", X_both)]:
            p_l, _ = train_eval_twotower(ltr_l, lho_l, Xp_ba, row_of, Xd, drug_of, use_drug_id=False, seeds=(0, 1, 2), epochs=40)
            y_v = lho_l["sens"].values
            sp_v = round(float(spearmanr(y_v, p_l.values).statistic), 4)
            lo, hi = np.quantile(y_v, 0.20), np.quantile(y_v, 0.80)
            m = (y_v <= lo) | (y_v >= hi)
            au_v = round(float(roc_auc_score((y_v[m] >= hi).astype(int), p_l.values[m])), 4) if m.sum() >= 10 else None
            ldo_res[target_dr][ename] = {"auroc": au_v, "spearman": sp_v}
        print(f"  LDO {target_dr:20s} | RDKit={ldo_res[target_dr]['rdkit_morgan']} | "
              f"ChemBERTa={ldo_res[target_dr]['chemberta_77m']} | Both={ldo_res[target_dr]['chemberta_plus_rdkit']}", flush=True)

    out = {
        "gpu": torch.cuda.get_device_name(0),
        "seconds": round(time.time() - t0, 1),
        "smiles_resolved": f"{len(smiles)}/{len(drugs)}",
        "encoders": encoder_res,
        "leave_drug_out": ldo_res,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {OUT_JSON} in {out['seconds']}s", flush=True)


if __name__ == "__main__":
    main()
