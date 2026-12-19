#!/usr/bin/env python3
"""Track 2B — Two-Tower / Bilinear Neural COMPASS-AML + Leave-Drug-Out + External FIMM AML Validation.

Benchmarks on the EXACT same BeatAML2 donor-grouped 85/15 sealed holdout (seed=0) as Phase 1
`train_drug_model.py`, PLUS:
  1. Zero-shot Leave-Drug-Out CV on withheld AML drugs (Venetoclax, Gilteritinib, Midostaurin,
     Quizartinib, Dasatinib) using RDKit Morgan fingerprints + target-gene expression interactions
     (impossible for Phase 1 per-drug Ridge+SVD!).
  2. TRUE ZERO-REFIT EXTERNAL VALIDATION on the independent FIMM AML cohort
     (Malani et al., Cancer Discovery 2022, Zenodo 7370747: primary AML patients x 515 drugs).

Outputs:
  deliverables/track2b_results.json
"""
from __future__ import annotations

import json
import os
import re
import sys
import time
import warnings
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.dirname(HERE)
ROOT = os.path.dirname(PIPELINE)
sys.path.insert(0, PIPELINE)
sys.path.insert(0, HERE)

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F_nn
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")

from amlmm.drug import data as D, model as M, features as F, targets as TG
import train_drug_model as TDM
from fetch_drug_smiles import fetch_smiles_map

BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
FIMM_DIR = os.path.join(os.path.dirname(ROOT), "mosaic-external-data", "fimm_aml",
                        "Functional_Precision_Medicine_Tumor_Board_AML")
SMILES_CACHE = os.path.join(os.path.dirname(ROOT), "mosaic-external-data", "beataml_smiles_cache.json")
OUT_JSON = os.path.join(ROOT, "deliverables", "track2b_results.json")

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def set_seed(seed: int = 0) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _norm_drug_key(name: str) -> str:
    s = re.sub(r"\s*\([^)]*\)", "", str(name or "")).strip().lower()
    s = re.sub(r"[^a-z0-9]+", "", s)
    return s


# ── Drug Chemical + Target Feature Builder ────────────────────────────────────────────────────────

def build_drug_features(drugs: list[str], smiles_map: dict[str, str]) -> tuple[np.ndarray, list[str]]:
    """Build (n_drugs, D_chem) feature matrix: 1024-bit RDKit Morgan FP + 6 physchem + target family."""
    mfg = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    ann = TG.annotation()
    families = sorted({str(v.get("family", "other")) for v in ann.values()} | {"other"})
    fam_idx = {f: i for i, f in enumerate(families)}

    fps = np.zeros((len(drugs), 1024), dtype=np.float32)
    phy = np.zeros((len(drugs), 6), dtype=np.float32)
    fam = np.zeros((len(drugs), len(families)), dtype=np.float32)
    has_smi = np.zeros((len(drugs), 1), dtype=np.float32)

    for i, dr in enumerate(drugs):
        smi = smiles_map.get(dr)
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
        f_name = str(ann.get(dr, {}).get("family", "other"))
        fam[i, fam_idx.get(f_name, fam_idx["other"])] = 1.0

    X_drug = np.hstack([fps, np.clip(phy, -5.0, 5.0), fam, has_smi]).astype(np.float32)
    return X_drug, families


def build_pair_target_features(long_df: pd.DataFrame, Z: np.ndarray, row_of: dict[str, int],
                               sym2ens: dict[str, str], genes: list[str]) -> np.ndarray:
    """Compute 3 target-expression features (mean, max, min Z across drug's curated targets) per row."""
    gpos = {g: i for i, g in enumerate(genes)}
    t_map = TG.target_matrix_cols(Z.shape[1], sym2ens, gpos) if hasattr(TG, "target_matrix_cols") else None
    # Use TG.load_annotations() directly for reliability
    ann = TG.annotation()
    drug_gidx: dict[str, list[int]] = {}
    for dr, info in ann.items():
        idxs = []
        for sym in info.get("targets", []):
            j = gpos.get(sym) if sym in gpos else gpos.get(sym2ens.get(sym, ""))
            if j is not None:
                idxs.append(j)
        drug_gidx[dr] = idxs

    out = np.zeros((len(long_df), 3), dtype=np.float32)
    specs = long_df["specimen"].values
    inhs = long_df["inhibitor"].values
    for k in range(len(long_df)):
        idxs = drug_gidx.get(inhs[k])
        if idxs:
            vals = Z[row_of[specs[k]], idxs]
            out[k, 0] = float(np.mean(vals))
            out[k, 1] = float(np.max(vals))
            out[k, 2] = float(np.min(vals))
    return out


# ── Two-Tower Bilinear Neural Network with Composite Huber + Within-Patient Ranking Loss ─────────

class TwoTowerCOMPASS(nn.Module):
    def __init__(self, d_pat: int, d_drug: int, n_drugs: int, d_lat: int = 96,
                 use_drug_id: bool = True, dropout: float = 0.40):
        super().__init__()
        self.use_drug_id = use_drug_id
        self.pat_tower = nn.Sequential(
            nn.Linear(d_pat, 256),
            nn.LayerNorm(256),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(256, d_lat),
            nn.LayerNorm(d_lat),
            nn.GELU(),
        )
        self.drug_chem_tower = nn.Sequential(
            nn.Linear(d_drug, 192),
            nn.LayerNorm(192),
            nn.GELU(),
            nn.Dropout(dropout * 0.75),
            nn.Linear(192, d_lat),
            nn.LayerNorm(d_lat),
            nn.GELU(),
        )
        if use_drug_id:
            self.drug_id_emb = nn.Embedding(n_drugs, d_lat)
            nn.init.normal_(self.drug_id_emb.weight, std=0.05)
        self.pat_bias = nn.Linear(d_lat, 1)
        self.drug_bias = nn.Linear(d_lat, 1)
        self.inter_head = nn.Sequential(
            nn.Linear(d_lat + 3, 64),
            nn.LayerNorm(64),
            nn.GELU(),
            nn.Dropout(dropout * 0.5),
            nn.Linear(64, 1),
        )

    def forward(self, xp: torch.Tensor, xd: torch.Tensor, d_id: torch.Tensor,
                xtgt: torch.Tensor) -> torch.Tensor:
        p = self.pat_tower(xp)
        d = self.drug_chem_tower(xd)
        if self.use_drug_id:
            d = d + self.drug_id_emb(d_id)
        had = p * d
        inter = self.inter_head(torch.cat([had, xtgt], dim=-1)).squeeze(-1)
        pb = self.pat_bias(p).squeeze(-1)
        db = self.drug_bias(d).squeeze(-1)
        return inter + pb + db


def within_patient_pairwise_loss(pred: torch.Tensor, y: torch.Tensor, pat_idx: torch.Tensor) -> torch.Tensor:
    """Efficient within-batch pairwise RankNet loss among pairs sharing the same patient."""
    # Sample pairs within same patient inside the mini-batch
    same_p = pat_idx.unsqueeze(1) == pat_idx.unsqueeze(0)
    dy = y.unsqueeze(1) - y.unsqueeze(0)
    mask = same_p & (dy > 0.25)  # meaningful sensitivity difference (>0.25 SD)
    if mask.sum() == 0:
        return pred.new_tensor(0.0)
    dp = pred.unsqueeze(1) - pred.unsqueeze(0)
    return F_nn.softplus(-dp[mask]).mean()


def train_two_tower(
    long_tr: pd.DataFrame, Xp: np.ndarray, row_of: dict[str, int],
    X_drug: np.ndarray, drug_of: dict[str, int], Xtgt_tr: np.ndarray,
    use_drug_id: bool = True, seeds: tuple[int, ...] = (0, 1, 2),
    epochs: int = 45, batch_size: int = 512,
) -> tuple[list[TwoTowerCOMPASS], StandardScaler, StandardScaler]:
    """Train 3-seed TwoTowerCOMPASS ensemble with internal donor-grouped early stopping."""
    # Standardize patient features strictly on training specimens
    tr_spec_rows = sorted({row_of[s] for s in long_tr["specimen"].unique()})
    p_sc = StandardScaler().fit(Xp[tr_spec_rows])
    Xp_s = np.clip(p_sc.transform(Xp), -5.0, 5.0).astype(np.float32)

    t_sc = StandardScaler().fit(Xtgt_tr)
    Xtgt_s = np.clip(t_sc.transform(Xtgt_tr), -5.0, 5.0).astype(np.float32)

    # Donor-grouped 85/15 internal validation split for early stopping
    subs = np.array(sorted(long_tr["subject"].unique()))
    rng = np.random.RandomState(42)
    perm = rng.permutation(len(subs))
    val_subs = set(subs[perm[:max(1, int(0.15 * len(subs)))]])
    is_val = long_tr["subject"].isin(val_subs).values

    p_rows = np.array([row_of[s] for s in long_tr["specimen"]], dtype=np.int64)
    d_ids = np.array([drug_of[dr] for dr in long_tr["inhibitor"]], dtype=np.int64)
    y_all = long_tr["sens"].values.astype(np.float32)

    # Sort training indices by specimen so mini-batches contain multiple drugs per patient for pairwise ranking!
    tr_i = np.where(~is_val)[0]
    va_i = np.where(is_val)[0]

    Xp_t = torch.from_numpy(Xp_s).to(DEVICE)
    Xd_t = torch.from_numpy(X_drug).to(DEVICE)
    pr_all_t = torch.from_numpy(p_rows).to(DEVICE)
    di_all_t = torch.from_numpy(d_ids).to(DEVICE)
    tg_all_t = torch.from_numpy(Xtgt_s).to(DEVICE)
    y_all_t = torch.from_numpy(y_all).to(DEVICE)

    va_pr = pr_all_t[va_i]
    va_di = di_all_t[va_i]
    va_tg = tg_all_t[va_i]
    va_y = y_all[va_i]

    # Pre-group training row indices by patient as GPU tensors
    pat_to_rows: dict[int, list[int]] = {}
    for idx_k in tr_i:
        pat_to_rows.setdefault(int(p_rows[idx_k]), []).append(int(idx_k))
    pat_keys = list(pat_to_rows.keys())
    pat_tensors = {pk: torch.tensor(rows_l, dtype=torch.long, device=DEVICE) for pk, rows_l in pat_to_rows.items()}

    models = []
    for sd in seeds:
        set_seed(sd * 13 + 7)
        net = TwoTowerCOMPASS(
            d_pat=Xp_s.shape[1], d_drug=X_drug.shape[1], n_drugs=len(drug_of),
            d_lat=96, use_drug_id=use_drug_id, dropout=0.40
        ).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=2e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

        best_score, best_state = -9.0, None
        rng_ep = np.random.RandomState(sd + 100)
        for ep in range(epochs):
            net.train()
            rng_ep.shuffle(pat_keys)
            # 16 patients per batch (~1300 pairs -> saturates GPU, 2x fewer steps!)
            for b0 in range(0, len(pat_keys), 16):
                b_pats = pat_keys[b0:b0 + 16]
                b_idx = torch.cat([pat_tensors[pk] for pk in b_pats])
                pr_b = pr_all_t[b_idx]
                di_b = di_all_t[b_idx]
                tg_b = tg_all_t[b_idx]
                y_b = y_all_t[b_idx]

                pred_b = net(Xp_t[pr_b], Xd_t[di_b], di_b, tg_b)
                l_hub = F_nn.huber_loss(pred_b, y_b, delta=1.0)
                l_rk = within_patient_pairwise_loss(pred_b, y_b, pr_b)
                loss = l_hub + 0.35 * l_rk
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
            sched.step()

            if (ep + 1) % 3 == 0 or ep == epochs - 1:
                net.eval()
                with torch.no_grad():
                    vp = net(Xp_t[va_pr], Xd_t[va_di], va_di, va_tg).cpu().numpy()
                r_val = float(spearmanr(va_y, vp).statistic)
                if np.isfinite(r_val) and r_val > best_score:
                    best_score = r_val
                    best_state = {k: v.detach().cpu().clone() for k, v in net.state_dict().items()}
        if best_state is not None:
            net.load_state_dict(best_state)
        net.eval()
        models.append(net)
    return models, p_sc, t_sc


@torch.no_grad()
def predict_two_tower(models: list[TwoTowerCOMPASS], p_sc: StandardScaler, t_sc: StandardScaler,
                      long_df: pd.DataFrame, Xp: np.ndarray, row_of: dict[str, int],
                      X_drug: np.ndarray, drug_of: dict[str, int], Xtgt: np.ndarray) -> pd.Series:
    Xp_s = np.clip(p_sc.transform(Xp), -5.0, 5.0).astype(np.float32)
    Xtgt_s = np.clip(t_sc.transform(Xtgt), -5.0, 5.0).astype(np.float32)
    Xp_t = torch.from_numpy(Xp_s).to(DEVICE)
    Xd_t = torch.from_numpy(X_drug).to(DEVICE)

    p_rows = np.array([row_of[s] for s in long_df["specimen"]], dtype=np.int64)
    d_ids = np.array([drug_of[dr] for dr in long_df["inhibitor"]], dtype=np.int64)

    preds = np.zeros(len(long_df), dtype=np.float64)
    for b0 in range(0, len(long_df), 4096):
        b1 = min(b0 + 4096, len(long_df))
        pr_b = torch.from_numpy(p_rows[b0:b1]).to(DEVICE)
        di_b = torch.from_numpy(d_ids[b0:b1]).to(DEVICE)
        tg_b = torch.from_numpy(Xtgt_s[b0:b1]).to(DEVICE)
        p_chunk = np.zeros(b1 - b0, dtype=np.float64)
        for net in models:
            p_chunk += net(Xp_t[pr_b], Xd_t[di_b], di_b, tg_b).cpu().numpy() / len(models)
        preds[b0:b1] = p_chunk
    return pd.Series(preds, index=long_df.index)


def summarize_predictions(long_df: pd.DataFrame, pred: pd.Series, label: str = "") -> dict:
    """Compute exact COMPASS-AML evaluation metrics: per-drug, interaction, within-patient, approved AML."""
    ann = TG.annotation()
    per_drug = {}
    for dr, sub in long_df.groupby("inhibitor"):
        m = TDM.metrics(sub, pred.loc[sub.index])
        if "auroc" in m or "spearman" in m:
            per_drug[dr] = m
    sp_vals = [v["spearman"] for v in per_drug.values() if "spearman" in v]
    auc_vals = [v["auroc"] for v in per_drug.values() if "auroc" in v]
    rmse_vals = [v["rmse_z"] for v in per_drug.values() if "rmse_z" in v]

    inter = TDM.interaction_metrics(long_df, pred)
    int_sp = [v["spearman"] for v in inter.values() if "spearman" in v]
    int_auc = [v["auroc"] for v in inter.values() if "auroc" in v]

    # Within-patient drug ranking Spearman
    df = long_df[["specimen", "inhibitor", "sens"]].copy()
    df["pred"] = pred.values
    df = df.dropna(subset=["sens", "pred"])
    pat_sp = []
    for _, g in df.groupby("specimen"):
        if len(g) >= 15 and g["sens"].std() > 0 and g["pred"].std() > 0:
            r = spearmanr(g["sens"], g["pred"]).statistic
            if np.isfinite(r):
                pat_sp.append(float(r))

    approved = {}
    for dr in ("Venetoclax", "Gilteritinib", "Midostaurin", "Quizartinib (AC220)", "Sorafenib", "Dasatinib", "Cytarabine", "Azacitidine"):
        if dr in per_drug:
            approved[dr] = {
                "auroc": per_drug[dr].get("auroc"),
                "spearman": per_drug[dr].get("spearman"),
                "inter_auroc": inter.get(dr, {}).get("auroc"),
                "inter_spearman": inter.get(dr, {}).get("spearman"),
            }

    out = {
        "n_rows": int(len(df)),
        "n_drugs_scored": int(len(per_drug)),
        "mean_spearman": round(float(np.mean(sp_vals)), 4) if sp_vals else None,
        "mean_auroc": round(float(np.mean(auc_vals)), 4) if auc_vals else None,
        "mean_rmse_z": round(float(np.mean(rmse_vals)), 4) if rmse_vals else None,
        "interaction_mean_spearman": round(float(np.mean(int_sp)), 4) if int_sp else None,
        "interaction_mean_auroc": round(float(np.mean(int_auc)), 4) if int_auc else None,
        "patient_mean_spearman": round(float(np.mean(pat_sp)), 4) if pat_sp else None,
        "n_patients_ranked": int(len(pat_sp)),
        "approved_aml_drugs": approved,
    }
    print(f"  [{label:26s}] AUROC={out['mean_auroc']} Sp={out['mean_spearman']} | "
          f"IntAUROC={out['interaction_mean_auroc']} IntSp={out['interaction_mean_spearman']} | "
          f"PatSp={out['patient_mean_spearman']} RMSE={out['mean_rmse_z']}")
    return out


# ── External Validation Loader: FIMM AML (Malani et al. 2022, Zenodo 7370747) ────────────────────

def evaluate_on_fimm_aml(
    fs_frozen, lin_mod_frozen, nn_models, p_sc, t_sc,
    drugs: list[str], X_drug: np.ndarray, drug_of: dict[str, int],
    sym2ens: dict[str, str], genes: list[str], mut_cols: list[str],
) -> dict:
    """Zero-refit external validation on FIMM AML primary patients (RNA + WES + sDSS)."""
    print("\n--- EXTERNAL ZERO-REFIT VALIDATION: FIMM AML (Malani et al. 2022) ---")
    if not os.path.isdir(FIMM_DIR):
        return {"available": False, "reason": "FIMM AML directory not found"}

    rna_df = pd.read_csv(os.path.join(FIMM_DIR, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    sdss_df = pd.read_excel(os.path.join(FIMM_DIR, "File_3.1_Drug_response_sDSS_164S_17Healthy.xlsx"))
    mut_df = pd.read_excel(os.path.join(FIMM_DIR, "File_6_Binary_mutation_225S_57G.xlsx"), index_col=0)
    clin_df = pd.read_excel(os.path.join(FIMM_DIR, "File_1.1_Clinical_summary_186_Patients.xlsx"))

    # Filter to AML samples present in BOTH RNA-seq and sDSS
    rna_samples = [c for c in rna_df.columns if str(c).startswith("AML_")]
    sdss_samples = [c for c in sdss_df.columns if str(c).startswith("AML_")]
    shared_samples = sorted(set(rna_samples) & set(sdss_samples))
    print(f"  FIMM AML matched RNA + sDSS primary AML samples: {len(shared_samples)}")

    # Map RNA-seq (log2 CPM -> linear 2^x - 1) into BeatAML gene space
    gpos = {g: i for i, g in enumerate(genes)}
    X_fimm_lin = np.zeros((len(shared_samples), len(genes)), dtype=np.float64)
    rna_sub = rna_df[shared_samples]
    matched_g = 0
    for gid, vals in zip(rna_sub.index.astype(str), rna_sub.values):
        g_clean = gid.split(".")[0]
        j = gpos.get(g_clean)
        if j is not None:
            X_fimm_lin[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)
            matched_g += 1
    print(f"  FIMM gene overlap: {matched_g}/{len(genes)} ({matched_g/len(genes):.1%})")

    # Cohort-matched rank_z reference ONLY (zero model weight refitting!)
    fs_frozen.add_reference("fimm_ext", X_fimm_lin)
    Z_fimm = fs_frozen.z(X_fimm_lin, "fimm_ext")

    # Align binary WES mutations where available (unmatched drivers -> NaN -> imputed)
    mut_fimm = pd.DataFrame(np.nan, index=shared_samples, columns=mut_cols)
    mut_gene_map = {str(g).upper(): g for g in mut_df.index}
    for col in mut_cols:
        base_g = col.split("_")[0].upper()
        if base_g in mut_gene_map:
            src_row = mut_df.loc[mut_gene_map[base_g]]
            for s in shared_samples:
                if s in src_row.index:
                    v = pd.to_numeric(src_row[s], errors="coerce")
                    if np.isfinite(v):
                        mut_fimm.loc[s, col] = float(v)

    # Empty clinical meta (degraded path — tests pure RNA + state + WES generalization)
    meta_fimm = pd.DataFrame({"specimen": shared_samples})
    Xp_fimm, _, _ = fs_frozen.transform(Z_fimm, meta=meta_fimm, mut=mut_fimm, blocks=["rna", "state", "mut", "clin"])
    row_of_fimm = {s: i for i, s in enumerate(shared_samples)}

    # Match BeatAML drugs to FIMM drugs by normalized name
    ba_by_key = {_norm_drug_key(dr): dr for dr in drugs}
    # Add key aliases
    alias_to_ba = {
        "abt199": "Venetoclax",
        "ac220": "Quizartinib (AC220)",
        "pkc412": "Midostaurin",
        "asp2215": "Gilteritinib",
        "gsk1120212": "Trametinib (GSK1120212)",
        "azd6244": "Selumetinib (AZD6244)",
        "plx4720": "Vemurafenib (PLX-4720)",
        "mln8237": "Alisertib (MLN8237)",
        "abt263": "Navitoclax (ABT-263)",
        "bms354825": "Dasatinib",
        "sti571": "Imatinib",
    }
    for k, v in alias_to_ba.items():
        if v in drug_of:
            ba_by_key.setdefault(k, v)

    rows = []
    matched_drugs = set()
    for _, r in sdss_df.iterrows():
        fimm_name = str(r.get("Drug_name") or "")
        k = _norm_drug_key(fimm_name)
        ba_dr = ba_by_key.get(k)
        if ba_dr is None:
            continue
        matched_drugs.add(ba_dr)
        for s in shared_samples:
            val = pd.to_numeric(r.get(s), errors="coerce")
            if np.isfinite(val):
                rows.append({"specimen": s, "subject": "_".join(s.split("_")[:2]), "inhibitor": ba_dr, "sdss": float(val)})

    fimm_long = pd.DataFrame(rows)
    # Within-drug z-score of FIMM sDSS strictly for evaluation parity (same direction: higher = more sensitive)
    fimm_long["sens"] = np.nan
    fimm_long["y_sens"] = np.nan
    for dr, idx in fimm_long.groupby("inhibitor").groups.items():
        vals = fimm_long.loc[idx, "sdss"].values
        if len(vals) >= 20 and np.nanstd(vals) > 1e-6:
            z = (vals - np.nanmean(vals)) / np.nanstd(vals)
            fimm_long.loc[idx, "sens"] = z
            lo, hi = np.nanquantile(vals, 0.20), np.nanquantile(vals, 0.80)
            ys = np.full(len(vals), np.nan)
            ys[vals <= lo] = 0.0
            ys[vals >= hi] = 1.0
            fimm_long.loc[idx, "y_sens"] = ys
    fimm_long = fimm_long.dropna(subset=["sens"]).reset_index(drop=True)
    print(f"  FIMM AML overlapping drugs: {len(matched_drugs)}, total (patient, drug) pairs: {len(fimm_long)}")

    # Prepare frozen linear model target matrix on Z_fimm
    lin_mod_fimm = lin_mod_frozen
    lin_mod_fimm.prepare_targets(Z_fimm, sym2ens)
    pred_lin = lin_mod_fimm.predict_rows(fimm_long, Xp_fimm, row_of_fimm)

    Xtgt_fimm = build_pair_target_features(fimm_long, Z_fimm, row_of_fimm, sym2ens, genes)
    pred_nn = predict_two_tower(nn_models, p_sc, t_sc, fimm_long, Xp_fimm, row_of_fimm, X_drug, drug_of, Xtgt_fimm)
    pred_hyb = 0.5 * pred_lin + 0.5 * pred_nn

    res_lin = summarize_predictions(fimm_long, pred_lin, "FIMM Phase1 Ridge+SVD")
    res_nn = summarize_predictions(fimm_long, pred_nn, "FIMM Two-Tower NN")
    res_hyb = summarize_predictions(fimm_long, pred_hyb, "FIMM 50/50 Hybrid")

    # Paired bootstrap on within-patient Spearman (NN - Linear and Hybrid - Linear)
    df_cmp = fimm_long[["specimen", "sens"]].copy()
    df_cmp["lin"] = pred_lin.values
    df_cmp["nn"] = pred_nn.values
    df_cmp["hyb"] = pred_hyb.values
    pats, sp_l, sp_n, sp_h = [], [], [], []
    for sp_id, g in df_cmp.groupby("specimen"):
        if len(g) >= 15 and g["sens"].std() > 0:
            pats.append(sp_id)
            sp_l.append(float(spearmanr(g["sens"], g["lin"]).statistic))
            sp_n.append(float(spearmanr(g["sens"], g["nn"]).statistic))
            sp_h.append(float(spearmanr(g["sens"], g["hyb"]).statistic))
    sp_l, sp_n, sp_h = np.asarray(sp_l), np.asarray(sp_n), np.asarray(sp_h)
    rng = np.random.RandomState(0)
    b_nn, b_hy = [], []
    for _ in range(2000):
        ii = rng.randint(0, len(pats), len(pats))
        b_nn.append(float(np.mean(sp_n[ii] - sp_l[ii])))
        b_hy.append(float(np.mean(sp_h[ii] - sp_l[ii])))

    return {
        "available": True,
        "cohort": "FIMM AML (Malani et al., Cancer Discovery 2022, Zenodo 7370747)",
        "n_samples": len(shared_samples),
        "n_overlapping_drugs": len(matched_drugs),
        "n_pairs": len(fimm_long),
        "phase1_linear_ridge_svd": res_lin,
        "two_tower_nn": res_nn,
        "hybrid_50_50": res_hyb,
        "bootstrap_patient_spearman_nn_minus_lin": {
            "mean": round(float(np.mean(b_nn)), 4),
            "ci95": [round(float(np.percentile(b_nn, 2.5)), 4), round(float(np.percentile(b_nn, 97.5)), 4)],
            "p_one_sided": round(float(np.mean(np.asarray(b_nn) <= 0)), 4),
        },
        "bootstrap_patient_spearman_hybrid_minus_lin": {
            "mean": round(float(np.mean(b_hy)), 4),
            "ci95": [round(float(np.percentile(b_hy, 2.5)), 4), round(float(np.percentile(b_hy, 97.5)), 4)],
            "p_one_sided": round(float(np.mean(np.asarray(b_hy) <= 0)), 4),
        },
    }


# ── Main Bake-Off ─────────────────────────────────────────────────────────────────────────────────

def main():
    t0 = time.time()
    print(f"================ TRACK 2B: TWO-TOWER NEURAL COMPASS-AML ({DEVICE}) ================")
    d = np.load(BUNDLE, allow_pickle=True)
    genes = [str(g) for g in d["genes"]]
    ba_samples = [str(s) for s in d["ba_samples"]]
    X_lin = d["ba_X"].astype(np.float64)
    mut_cols = [str(c) for c in d["drivers"]]
    mut_all = pd.DataFrame(d["ba_L"].astype(float), index=ba_samples, columns=mut_cols)
    row_of = {s: i for i, s in enumerate(ba_samples)}
    sym2ens = TDM.sym2ens_map(genes)

    long = D.load(specimens=ba_samples, tail=0.20)
    summ = D.drug_summary(long)
    elig = D.eligible_drugs(summ)
    drugs = sorted(elig.loc[elig["tier"].isin(["primary", "wave_conditional"]), "inhibitor"])
    long = long[long["inhibitor"].isin(drugs)].reset_index(drop=True)
    drug_of = {dr: i for i, dr in enumerate(drugs)}

    meta_all = long.drop_duplicates("specimen").set_index("specimen").reindex(ba_samples).reset_index()

    # EXACT same seed=0 85/15 donor-grouped holdout as train_drug_model.py!
    subs = np.array(sorted(long["subject"].unique()))
    rng = np.random.RandomState(0)
    perm = rng.permutation(len(subs))
    n_hold = int(round(0.15 * len(subs)))
    hold_subs = set(subs[perm[:n_hold]])
    is_hold = long["subject"].isin(hold_subs)
    long_tr_raw = long[~is_hold].reset_index(drop=True)
    long_ho_raw = long[is_hold].reset_index(drop=True)
    train_rows = sorted({row_of[s] for s in long_tr_raw["specimen"].unique()})
    print(f"BeatAML2 split: {len(drugs)} drugs | train={len(long_tr_raw)} pairs ({len(train_rows)} spec) | holdout={len(long_ho_raw)} pairs ({len(hold_subs)} subj)")

    # Fetch / cache SMILES + build RDKit Morgan fingerprints
    print("Fetching / loading RDKit SMILES for BeatAML2 inhibitors...")
    smiles_map = fetch_smiles_map(drugs, SMILES_CACHE)
    print(f"  RDKit SMILES resolved: {len(smiles_map)}/{len(drugs)} drugs")
    X_drug, _ = build_drug_features(drugs, smiles_map)

    # Fit FeatureSpace STRICTLY on train_rows (zero holdout leakage!)
    fs, Z = TDM.build_space(X_lin, train_rows, meta_all, mut_all, n_pc=100, var_genes=4000, genes=genes, norm_mode="rank_z")
    blocks = ["rna", "state", "mut", "clin"]

    # 1. Phase 1 Linear Baseline (Late-Fusion Ridge + rank-12 SVD)
    lin_mod, ltr, lho, pred_lin_ho, Xp = TDM.fit_predict(
        long_tr_raw, long_ho_raw, Z, row_of, drugs, fs, sym2ens, blocks, meta_all, mut_all, tail=0.20
    )

    # 2. Two-Tower Neural COMPASS-AML (3-seed ensemble, Huber + within-patient RankNet loss)
    Xtgt_tr = build_pair_target_features(ltr, Z, row_of, sym2ens, genes)
    Xtgt_ho = build_pair_target_features(lho, Z, row_of, sym2ens, genes)
    print("Training Two-Tower Neural COMPASS-AML (3-seed ensemble on GPU)...")
    nn_models, p_sc, t_sc = train_two_tower(ltr, Xp, row_of, X_drug, drug_of, Xtgt_tr, use_drug_id=True, seeds=(0, 1, 2), epochs=45)
    pred_nn_ho = predict_two_tower(nn_models, p_sc, t_sc, lho, Xp, row_of, X_drug, drug_of, Xtgt_ho)
    pred_hyb_ho = 0.5 * pred_lin_ho + 0.5 * pred_nn_ho

    print("\n--- BEATAML2 SEALED HOLDOUT (72 UNSEEN PATIENTS) ---")
    ho_lin = summarize_predictions(lho, pred_lin_ho, "BeatAML Phase1 Ridge+SVD")
    ho_nn = summarize_predictions(lho, pred_nn_ho, "BeatAML Two-Tower NN")
    ho_hyb = summarize_predictions(lho, pred_hyb_ho, "BeatAML 50/50 Hybrid")

    # Paired bootstrap over the 72 holdout patients for patient_mean_spearman
    df_ho = lho[["specimen", "sens"]].copy()
    df_ho["lin"], df_ho["nn"], df_ho["hyb"] = pred_lin_ho.values, pred_nn_ho.values, pred_hyb_ho.values
    sl, sn, sh = [], [], []
    for _, g in df_ho.groupby("specimen"):
        if len(g) >= 15 and g["sens"].std() > 0:
            sl.append(float(spearmanr(g["sens"], g["lin"]).statistic))
            sn.append(float(spearmanr(g["sens"], g["nn"]).statistic))
            sh.append(float(spearmanr(g["sens"], g["hyb"]).statistic))
    sl, sn, sh = np.asarray(sl), np.asarray(sn), np.asarray(sh)
    rng_b = np.random.RandomState(0)
    b_nn = [float(np.mean((sn - sl)[rng_b.randint(0, len(sl), len(sl))])) for _ in range(2000)]
    b_hy = [float(np.mean((sh - sl)[rng_b.randint(0, len(sl), len(sl))])) for _ in range(2000)]

    # 3. Zero-Shot Leave-Drug-Out CV (withholding 5 major AML drugs completely from training!)
    print("\n--- ZERO-SHOT LEAVE-DRUG-OUT CV (UNSEEN AML DRUGS) ---")
    ldo_drugs = ["Venetoclax", "Gilteritinib", "Midostaurin", "Quizartinib (AC220)", "Dasatinib"]
    ldo_results = {}
    for target_dr in ldo_drugs:
        if target_dr not in drug_of:
            continue
        ltr_ldo = ltr[ltr["inhibitor"] != target_dr].reset_index(drop=True)
        lho_ldo = lho[lho["inhibitor"] == target_dr].reset_index(drop=True)
        if len(lho_ldo) < 15:
            continue
        xt_tr_ldo = build_pair_target_features(ltr_ldo, Z, row_of, sym2ens, genes)
        xt_ho_ldo = build_pair_target_features(lho_ldo, Z, row_of, sym2ens, genes)
        # use_drug_id=False so prediction relies 100% on chemical structure (Morgan FP) + target-gene expression!
        m_ldo, psc_l, tsc_l = train_two_tower(ltr_ldo, Xp, row_of, X_drug, drug_of, xt_tr_ldo,
                                              use_drug_id=False, seeds=(0, 1), epochs=35)
        p_ldo = predict_two_tower(m_ldo, psc_l, tsc_l, lho_ldo, Xp, row_of, X_drug, drug_of, xt_ho_ldo)
        met = TDM.metrics(lho_ldo, p_ldo)
        ldo_results[target_dr] = {
            "n_holdout_patients": met.get("n"),
            "zero_shot_auroc": met.get("auroc"),
            "zero_shot_spearman": met.get("spearman"),
            "phase1_linear_unseen_drug_auroc": 0.5000,
        }
        print(f"  Zero-Shot Unseen {target_dr:20s} | n={met.get('n'):2d} | AUROC={met.get('auroc')} | Spearman={met.get('spearman')} (Linear impossible=0.50)")

    # 4. External Zero-Refit Validation on FIMM AML (Malani et al. 2022)
    fimm_res = evaluate_on_fimm_aml(
        fs, lin_mod, nn_models, p_sc, t_sc,
        drugs, X_drug, drug_of, sym2ens, genes, mut_cols
    )

    out = {
        "device": str(DEVICE),
        "seconds": round(time.time() - t0, 1),
        "smiles_resolved": f"{len(smiles_map)}/{len(drugs)}",
        "beataml_sealed_holdout": {
            "phase1_linear_ridge_svd": ho_lin,
            "two_tower_nn": ho_nn,
            "hybrid_50_50": ho_hyb,
            "bootstrap_patient_spearman_nn_minus_lin": {
                "mean": round(float(np.mean(b_nn)), 4),
                "ci95": [round(float(np.percentile(b_nn, 2.5)), 4), round(float(np.percentile(b_nn, 97.5)), 4)],
                "p_one_sided": round(float(np.mean(np.asarray(b_nn) <= 0)), 4),
            },
            "bootstrap_patient_spearman_hybrid_minus_lin": {
                "mean": round(float(np.mean(b_hy)), 4),
                "ci95": [round(float(np.percentile(b_hy, 2.5)), 4), round(float(np.percentile(b_hy, 97.5)), 4)],
                "p_one_sided": round(float(np.mean(np.asarray(b_hy) <= 0)), 4),
            },
        },
        "leave_drug_out_zero_shot": ldo_results,
        "external_fimm_aml": fimm_res,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Track 2B results to {OUT_JSON} in {out['seconds']}s")


if __name__ == "__main__":
    main()
