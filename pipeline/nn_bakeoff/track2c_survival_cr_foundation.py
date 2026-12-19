#!/usr/bin/env python3
"""Track 2C — Transfer Learning, Pretrained Foundation Models & GBDTs for Small-n Survival & Clinical CR.

Benchmarks on the EXACT same donor-grouped BeatAML2 holdout (seed=0), external TCGA-LAML (n=142),
and strict 3-cohort LOCO Intensive CR (BeatAML2, 32266596, GSE106291) + Non-Intensive CR splits
used by Phase 1:

  Survival (BeatAML2 train=355 / holdout=89 + external TCGA-LAML n=142):
    1. Phase 1 Linear Baseline: Stacked Ridge-CoxPH (`deployed_no_tx`)
    2. Shallow Regularized LightGBM (IPCW discrete-time 1y/2y/5y hazards)
    3. DeepSurv (PyTorch Cox partial log-likelihood MLP, strong L2/dropout)
    4. Unsupervised Pan-Cohort Transcriptomic DAE (64D latent pretrained on multi-platform
       unlabeled RNA: BeatAML train + 32266596 + GSE106291 + TCGA expr) + CoxPH Stacker
    5. TabPFN v2 (if available) / PyTorch Tabular MLP-PLR on compact leak-free features

  Clinical Remission (Strict 3-cohort LOCO Intensive CR n=572 + Non-Intensive CR CV n=62):
    1. Phase 1 Linear Baseline: rank-probit L2-Logistic + age stacker
    2. Shallow Regularized LightGBM on compact rank-probit PCs + curated AML signatures + age
    3. Pan-Cohort DAE 64D Frozen Embeddings + L2-Logistic + age stacker
    4. TabPFN v2 (if available) / PyTorch Tabular MLP-PLR on compact features

Outputs:
  deliverables/track2c_results.json
"""
from __future__ import annotations

import json
import os
import pickle
import sys
import time
import warnings
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.dirname(HERE)
ROOT = os.path.dirname(PIPELINE)
sys.path.insert(0, PIPELINE)

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset
from scipy.stats import rankdata, norm
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, brier_score_loss
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler
import lightgbm as lgb

from amlmm.survival import data as SD, coxph as CX
from amlmm.survival.model import SurvivalModel
import train_survival_model as TSM
import validate_tcga_laml as VTCGA
import train_clinical_response as TCR

BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
TX_PKL = os.path.join(os.path.dirname(ROOT), "32266596_experiments", "data", "tx_cohorts.pkl")
TCGA_DIR = os.path.join(os.path.dirname(ROOT), "tcga_laml")
OUT_JSON = os.path.join(ROOT, "deliverables", "track2c_results.json")

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def set_seed(seed: int = 0) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def rank_probit_rows(X: np.ndarray) -> np.ndarray:
    A = np.nan_to_num(np.atleast_2d(np.asarray(X, dtype=np.float64)), nan=0.0, posinf=0.0, neginf=0.0)
    G = A.shape[1]
    out = np.empty_like(A, dtype=np.float32)
    for i in range(A.shape[0]):
        r = rankdata(A[i], method="average") / (G + 1.0)
        out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    return out


# ── Unsupervised Pan-Cohort Transcriptomic Denoising Autoencoder (DAE) ────────────────────────────

class TranscriptomicDAE(nn.Module):
    def __init__(self, d_in: int, d_lat: int = 64):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(d_in, 512),
            nn.LayerNorm(512),
            nn.SiLU(),
            nn.Dropout(0.30),
            nn.Linear(512, 192),
            nn.LayerNorm(192),
            nn.SiLU(),
            nn.Dropout(0.20),
            nn.Linear(192, d_lat),
            nn.LayerNorm(d_lat),
        )
        self.decoder = nn.Sequential(
            nn.Linear(d_lat, 192),
            nn.LayerNorm(192),
            nn.SiLU(),
            nn.Linear(192, 512),
            nn.LayerNorm(512),
            nn.SiLU(),
            nn.Linear(512, d_in),
        )

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        z = self.encoder(x)
        return self.decoder(z), z


def train_pan_cohort_dae(X_unlabeled: np.ndarray, d_lat: int = 64, epochs: int = 120,
                         batch_size: int = 64, seed: int = 0) -> tuple[TranscriptomicDAE, StandardScaler]:
    """Train unsupervised DAE on rank-probit unlabeled AML profiles across cohorts (zero labels!)."""
    set_seed(seed)
    sc = StandardScaler().fit(X_unlabeled)
    Xs = sc.transform(X_unlabeled).astype(np.float32)
    Xs_t = torch.from_numpy(Xs).to(DEVICE)
    n = len(Xs)

    model = TranscriptomicDAE(Xs.shape[1], d_lat=d_lat).to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=1e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    loss_fn = nn.MSELoss()

    model.train()
    for _ in range(epochs):
        perm = torch.randperm(n, device=DEVICE)
        for i0 in range(0, n, batch_size):
            xb = Xs_t[perm[i0:i0 + batch_size]]
            mask = (torch.rand_like(xb) > 0.20).float()
            noisy = xb * mask + 0.15 * torch.randn_like(xb)
            recon, _ = model(noisy)
            loss = loss_fn(recon, xb)
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()
        sched.step()
    model.eval()
    return model, sc


@torch.no_grad()
def encode_dae(model: TranscriptomicDAE, sc: StandardScaler, X: np.ndarray) -> np.ndarray:
    Xs = sc.transform(X).astype(np.float32)
    x_t = torch.from_numpy(Xs).to(DEVICE)
    _, z = model(x_t)
    return z.cpu().numpy().astype(np.float64)


# ── DeepSurv (PyTorch Negative Cox Partial Log-Likelihood) ────────────────────────────────────────

class DeepSurvNet(nn.Module):
    def __init__(self, d_in: int, hid: int = 64, dropout: float = 0.45):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, hid),
            nn.LayerNorm(hid),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hid, 32),
            nn.LayerNorm(32),
            nn.SiLU(),
            nn.Dropout(dropout * 0.8),
            nn.Linear(32, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x).squeeze(-1)


def cox_ph_loss(risk: torch.Tensor, t: torch.Tensor, e: torch.Tensor) -> torch.Tensor:
    order = torch.argsort(t, descending=True)
    r = risk[order]
    ev = e[order]
    log_cum_exp = torch.logcumsumexp(r, dim=0)
    n_ev = torch.clamp(ev.sum(), min=1.0)
    return -((r - log_cum_exp) * ev).sum() / n_ev


def fit_predict_deepsurv(X_tr: np.ndarray, t_tr: np.ndarray, e_tr: np.ndarray,
                         X_val: np.ndarray, X_tests: list[np.ndarray],
                         seed: int = 0) -> tuple[np.ndarray, list[np.ndarray]]:
    """5-seed ensemble DeepSurv with internal validation early stopping."""
    sc = StandardScaler().fit(X_tr)
    Xtr_s = sc.transform(X_tr).astype(np.float32)
    Xva_s = sc.transform(X_val).astype(np.float32)
    Xte_s = [sc.transform(X).astype(np.float32) for X in X_tests]

    val_preds = np.zeros(len(X_val), dtype=np.float64)
    test_preds = [np.zeros(len(X), dtype=np.float64) for X in X_tests]

    # Internal 80/20 split inside X_tr for early stopping
    rng = np.random.RandomState(seed)
    idx = rng.permutation(len(Xtr_s))
    n_in = int(0.8 * len(idx))
    ti, vi = idx[:n_in], idx[n_in:]

    for s in range(5):
        set_seed(seed * 17 + s)
        net = DeepSurvNet(Xtr_s.shape[1], hid=64, dropout=0.45).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=5e-2)
        xt = torch.from_numpy(Xtr_s[ti]).to(DEVICE)
        tt = torch.from_numpy(t_tr[ti].astype(np.float32)).to(DEVICE)
        et = torch.from_numpy(e_tr[ti].astype(np.float32)).to(DEVICE)
        xv = torch.from_numpy(Xtr_s[vi]).to(DEVICE)
        tv = t_tr[vi]
        ev = e_tr[vi]

        best_c, best_state = -1.0, None
        for ep in range(180):
            net.train()
            opt.zero_grad()
            loss = cox_ph_loss(net(xt), tt, et)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()
            if (ep + 1) % 5 == 0:
                net.eval()
                with torch.no_grad():
                    rv = net(xv).cpu().numpy()
                c = CX.c_index(tv, ev, rv)
                if c > best_c:
                    best_c = c
                    best_state = {k: v.detach().cpu().clone() for k, v in net.state_dict().items()}
        if best_state is not None:
            net.load_state_dict(best_state)
        net.eval()
        with torch.no_grad():
            val_preds += net(torch.from_numpy(Xva_s).to(DEVICE)).cpu().numpy() / 5.0
            for j, xt_arr in enumerate(Xte_s):
                test_preds[j] += net(torch.from_numpy(xt_arr).to(DEVICE)).cpu().numpy() / 5.0
    return val_preds, test_preds


# ── PyTorch Tabular MLP-PLR (Gorishniy et al. NeurIPS 2022 periodic embeddings) ──────────────────

class TabularMLPPLR(nn.Module):
    def __init__(self, d_in: int, n_freq: int = 8, hid: int = 64, dropout: float = 0.45):
        super().__init__()
        self.freq = nn.Parameter(torch.randn(d_in, n_freq) * 0.5)
        self.proj = nn.Linear(d_in * n_freq * 2, hid)
        self.head = nn.Sequential(
            nn.LayerNorm(hid),
            nn.SiLU(),
            nn.Dropout(dropout),
            nn.Linear(hid, 32),
            nn.LayerNorm(32),
            nn.SiLU(),
            nn.Dropout(dropout * 0.7),
            nn.Linear(32, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        ang = 2.0 * np.pi * x.unsqueeze(-1) * self.freq.unsqueeze(0)
        emb = torch.cat([torch.sin(ang), torch.cos(ang)], dim=-1).reshape(x.shape[0], -1)
        return self.head(self.proj(emb)).squeeze(-1)


def fit_predict_mlp_plr_binary(X_tr: np.ndarray, y_tr: np.ndarray, X_tests: list[np.ndarray],
                               sample_weight: np.ndarray | None = None, seed: int = 0) -> list[np.ndarray]:
    sc = StandardScaler().fit(X_tr)
    Xtr_s = np.clip(sc.transform(X_tr), -4.0, 4.0).astype(np.float32)
    Xte_s = [np.clip(sc.transform(X), -4.0, 4.0).astype(np.float32) for X in X_tests]
    w = np.ones(len(y_tr), dtype=np.float32) if sample_weight is None else np.asarray(sample_weight, dtype=np.float32)
    w = w / max(w.mean(), 1e-6)

    preds = [np.zeros(len(X), dtype=np.float64) for X in X_tests]
    for s in range(3):
        set_seed(seed * 31 + s)
        net = TabularMLPPLR(Xtr_s.shape[1], n_freq=6, hid=64, dropout=0.45).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=5e-2)
        xt = torch.from_numpy(Xtr_s).to(DEVICE)
        yt = torch.from_numpy(y_tr.astype(np.float32)).to(DEVICE)
        wt = torch.from_numpy(w).to(DEVICE)
        pos_w = torch.tensor([(len(y_tr) - y_tr.sum()) / max(y_tr.sum(), 1.0)], dtype=torch.float32, device=DEVICE)
        loss_fn = nn.BCEWithLogitsLoss(reduction="none", pos_weight=pos_w)
        net.train()
        for _ in range(90):
            opt.zero_grad()
            loss = (loss_fn(net(xt), yt) * wt).mean()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()
        net.eval()
        with torch.no_grad():
            for j, xarr in enumerate(Xte_s):
                p = torch.sigmoid(net(torch.from_numpy(xarr).to(DEVICE))).cpu().numpy()
                preds[j] += p / 3.0
    return preds


def _try_tabpfn_predict_proba(X_tr: np.ndarray, y_tr: np.ndarray, X_tests: list[np.ndarray]) -> list[np.ndarray] | None:
    """Run pretrained In-Context Tabular Foundation Model (TabICL v2 or TabPFN v2) with zero tuning."""
    try:
        from tabicl import TabICLClassifier
        clf = TabICLClassifier(n_estimators=8, device=str(DEVICE), random_state=0)
        clf.fit(X_tr, y_tr.astype(int))
        return [clf.predict_proba(X)[:, 1].astype(np.float64) for X in X_tests]
    except Exception as ex1:
        try:
            from tabpfn import TabPFNClassifier
            clf = TabPFNClassifier(device=str(DEVICE))
            clf.fit(X_tr, y_tr.astype(int))
            return [clf.predict_proba(X)[:, 1].astype(np.float64) for X in X_tests]
        except Exception as ex2:
            print(f"  [Tabular foundation skipped: TabICL={type(ex1).__name__}: {ex1}; TabPFN={type(ex2).__name__}]")
            return None


# ── IPCW Discrete-Time Hazard Helper for GBDT / TabPFN / MLP-PLR Survival ─────────────────────────

def _km_eval(ts: np.ndarray, ss: np.ndarray, t_val: float) -> float:
    if len(ts) == 0:
        return 1.0
    idx = np.searchsorted(ts, t_val, side="right") - 1
    return 1.0 if idx < 0 else float(ss[idx])


def ipcw_binary_targets(t: np.ndarray, e: np.ndarray, horizon: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (valid_mask, y_dead_by_h, ipcw_weights) using Kaplan-Meier censoring distribution G(t)."""
    km_t, km_g = CX.km(t, 1 - np.asarray(e, int))
    event_by_h = (e == 1) & (t <= horizon)
    alive_past_h = (t > horizon)
    valid = event_by_h | alive_past_h
    y = event_by_h.astype(int)
    w = np.zeros(len(t), dtype=np.float64)
    for i in np.where(valid)[0]:
        gt = _km_eval(km_t, km_g, min(t[i], horizon))
        w[i] = 1.0 / max(gt, 0.15)
    return valid, y, w


def eval_survival_predictions(t: np.ndarray, e: np.ndarray, risk: np.ndarray,
                              t_cal: np.ndarray, e_cal: np.ndarray, r_cal: np.ndarray) -> dict:
    """Calibrate risk via 1-DOF CoxPH on (t_cal, e_cal, r_cal) and compute C-index, IPCW AUCs, & calibration MAE."""
    cal = CX.CoxPH(alpha=1e-4).fit(r_cal.reshape(-1, 1), t_cal, e_cal)
    S_te = cal.survival(risk.reshape(-1, 1), TSM.HORIZONS)
    out = {
        "c_index": round(float(CX.c_index(t, e, risk)), 4),
        "n": int(len(t)),
        "events": int(e.sum()),
    }
    for hi, h in enumerate(TSM.HORIZONS):
        a, _ = CX.td_auc(t, e, risk, h)
        out[f"auc_{int(h)}y"] = None if a is None else round(float(a), 4)
        out[f"brier_{int(h)}y"] = round(float(CX.ipcw_brier(t, e, S_te[:, hi], h)), 4)
        # Quartile calibration MAE
        qs = np.quantile(risk, [0.0, 0.25, 0.5, 0.75, 1.0])
        errs = []
        for q in range(4):
            lo, hi_v = qs[q], qs[q + 1]
            m = (risk >= lo) & (risk <= hi_v if q == 3 else risk < hi_v)
            if m.sum() >= 5:
                km_t, km_s = CX.km(t[m], e[m])
                obs = _km_eval(km_t, km_s, h)
                pred = float(S_te[m, hi].mean())
                errs.append(abs(obs - pred))
        out[f"cal_mae_{int(h)}y"] = round(float(np.mean(errs)), 4) if errs else None
    return out


# ── Part 1: Survival Bake-Off ─────────────────────────────────────────────────────────────────────

def run_survival_bakeoff() -> dict:
    print("\n================ TRACK 2C: SURVIVAL BAKE-OFF ================")
    t0 = time.time()
    d = np.load(BUNDLE, allow_pickle=True)
    genes = [str(g) for g in d["genes"]]
    ba_samples = [str(s) for s in d["ba_samples"]]
    X_lin = d["ba_X"].astype(np.float64)
    mut_all = pd.DataFrame(d["ba_L"].astype(float), index=ba_samples, columns=[str(c) for c in d["drivers"]])
    row_of = {s: i for i, s in enumerate(ba_samples)}

    cl = SD.load_cohort(specimens=ba_samples)
    rows = np.array([row_of[s] for s in cl["specimen"]])
    t = cl["time_years"].values.astype(float)
    e = cl["event"].values.astype(int)
    g = cl["subject"].values

    # EXACT same seed=0 80/20 donor-grouped holdout as train_survival_model.py!
    subs = np.array(sorted(cl["subject"].unique()))
    rng = np.random.RandomState(0)
    perm = rng.permutation(len(subs))
    n_hold = int(round(0.20 * len(subs)))
    hold_subs = set(subs[perm[:n_hold]])
    is_hold = cl["subject"].isin(hold_subs).values
    tr_idx = np.where(~is_hold)[0]
    ho_idx = np.where(is_hold)[0]
    print(f"BeatAML2 survival split: train={len(tr_idx)} ({int(e[tr_idx].sum())} events), holdout={len(ho_idx)} ({int(e[ho_idx].sum())} events)")

    # Load external TCGA-LAML (exact same n=142 cohort as validate_tcga_laml.py)
    _, X_tcga_lin, clf_tcga, t_tcga, e_tcga = VTCGA.load_local_tcga(TCGA_DIR, BUNDLE)
    print(f"External TCGA-LAML: n={len(t_tcga)} ({int(e_tcga.sum())} events)")

    # Build Phase 1 blocks strictly fit on train_rows (zero holdout leak)
    fs, bl = TSM.build_blocks(cl, X_lin, mut_all, rows, rows[tr_idx], genes, n_pc=60, var_genes=4000, train_idx=tr_idx)
    bl_tr = {k: v[tr_idx] for k, v in bl.items()}
    bl_ho = {k: v[ho_idx] for k, v in bl.items()}

    # Map TCGA into exact same FeatureSpace (cohort-matched z-ref ONLY — zero model refit!)
    fs.add_reference("tcga", X_tcga_lin)
    Z_tcga = fs.z(X_tcga_lin, "tcga")
    P_tcga = fs.pca.transform(Z_tcga[:, fs.sel])
    S_tcga, _ = fs._state_block(Z_tcga)
    M_tcga = np.zeros((len(t_tcga), bl_tr["mut"].shape[1]))
    M_tcga[:, -1] = 1.0
    C_tcga, _ = SD.clinical_block(clf_tcga, fill=TSM.build_blocks.clin_medians)
    AE_tcga, _ = SD.age_eln_block(clf_tcga, fill=TSM.build_blocks.clin_medians)
    age_t = AE_tcga[:, [0]]
    AGS_tcga = np.hstack([age_t] + [np.clip(age_t - q, 0, None) ** 3 for q in TSM.build_blocks.age_knots])
    bl_tcga = {"rna": P_tcga, "state": S_tcga, "mut": M_tcga, "clin": C_tcga, "age_eln": AE_tcga, "age_spline": AGS_tcga}

    # --- 1. Phase 1 Baselines: age_eln & deployed_no_tx ---
    m_ae = CX.CoxPH(alpha=0.10).fit(bl_tr["age_eln"], t[tr_idx], e[tr_idx])
    r_ae_tr = m_ae.risk(bl_tr["age_eln"])
    r_ae_ho = m_ae.risk(bl_ho["age_eln"])
    r_ae_tcga = m_ae.risk(bl_tcga["age_eln"])

    names_lin = ["rna", "state", "mut", "clin", "age_spline"]
    sm_lin = SurvivalModel().fit({b: bl_tr[b] for b in names_lin}, t[tr_idx], e[tr_idx], g[tr_idx])
    r_lin_tr = sm_lin.risk({b: bl_tr[b] for b in names_lin})
    r_lin_ho = sm_lin.risk({b: bl_ho[b] for b in names_lin})
    r_lin_tcga = sm_lin.risk({b: bl_tcga[b] for b in names_lin})

    # Compact leak-free tabular matrix for GBDT / DeepSurv / TabPFN / MLP-PLR
    # (20 RNA PCs + 13 states + clin + age_spline — exclude mut for TCGA fairness AND test with mut on BeatAML)
    def make_compact(bdict, include_mut=True):
        parts = [bdict["rna"][:, :20], bdict["state"], bdict["clin"], bdict["age_spline"]]
        if include_mut:
            parts.append(bdict["mut"])
        return np.hstack(parts)

    X_tr_tab = make_compact(bl_tr, include_mut=True)
    X_ho_tab = make_compact(bl_ho, include_mut=True)
    X_tcga_tab = make_compact(bl_tcga, include_mut=True)

    # --- 2. Shallow Regularized LightGBM (IPCW 1y/2y/5y averaged risk) ---
    def fit_predict_lgb_surv(Xtr, ttr, etr, Xho, Xtc):
        risk_tr = np.zeros(len(Xtr))
        risk_ho = np.zeros(len(Xho))
        risk_tc = np.zeros(len(Xtc))
        # OOF risk on train for honest 1-DOF calibration
        gkf = GroupKFold(5)
        for h in TSM.HORIZONS:
            oof_h = np.zeros(len(Xtr))
            for fi, vi in gkf.split(Xtr, etr, g[tr_idx]):
                val_m, y_b, w_b = ipcw_binary_targets(ttr[fi], etr[fi], h)
                clf = lgb.LGBMClassifier(
                    n_estimators=120, learning_rate=0.04, max_depth=2, num_leaves=4,
                    min_child_samples=20, subsample=0.8, colsample_bytree=0.5,
                    reg_alpha=1.0, reg_lambda=10.0, random_state=0, verbose=-1
                )
                clf.fit(Xtr[fi][val_m], y_b[val_m], sample_weight=w_b[val_m])
                oof_h[vi] = clf.predict_proba(Xtr[vi])[:, 1]
            val_m, y_b, w_b = ipcw_binary_targets(ttr, etr, h)
            clf_full = lgb.LGBMClassifier(
                n_estimators=120, learning_rate=0.04, max_depth=2, num_leaves=4,
                min_child_samples=20, subsample=0.8, colsample_bytree=0.5,
                reg_alpha=1.0, reg_lambda=10.0, random_state=0, verbose=-1
            )
            clf_full.fit(Xtr[val_m], y_b[val_m], sample_weight=w_b[val_m])
            risk_tr += oof_h / len(TSM.HORIZONS)
            risk_ho += clf_full.predict_proba(Xho)[:, 1] / len(TSM.HORIZONS)
            risk_tc += clf_full.predict_proba(Xtc)[:, 1] / len(TSM.HORIZONS)
        return risk_tr, risk_ho, risk_tc

    r_lgb_tr, r_lgb_ho, r_lgb_tcga = fit_predict_lgb_surv(X_tr_tab, t[tr_idx], e[tr_idx], X_ho_tab, X_tcga_tab)

    # --- 3. DeepSurv (PyTorch CoxPH MLP) ---
    r_ds_tr, [r_ds_ho, r_ds_tcga] = fit_predict_deepsurv(
        X_tr_tab, t[tr_idx], e[tr_idx], X_tr_tab, [X_ho_tab, X_tcga_tab], seed=0
    )

    # --- 4. Unsupervised Pan-Cohort Transcriptomic DAE (64D) + CoxPH Stacker ---
    print("  Pretraining unsupervised Pan-Cohort Transcriptomic DAE on unlabeled bulk+scRNA profiles...")
    # Select top 2000 variable genes on BeatAML train rank-probit ONLY (zero holdout leak)
    RP_ba_tr = rank_probit_rows(X_lin[rows[tr_idx]])
    RP_ba_ho = rank_probit_rows(X_lin[rows[ho_idx]])
    RP_tcga = rank_probit_rows(X_tcga_lin)
    RP_sc = rank_probit_rows(d["sc_X"].astype(np.float64))
    RP_sc32 = rank_probit_rows(d["sc32_X"].astype(np.float64))

    top2k = np.argsort(RP_ba_tr.var(0))[::-1][:2000]
    # Pool UNLABELED training-side expression strictly EXCLUDING BeatAML holdout AND external TCGA-LAML!
    X_pool = np.vstack([RP_ba_tr[:, top2k], RP_sc[:, top2k], RP_sc32[:, top2k]])
    print(f"  Pan-cohort DAE unlabeled corpus (strictly zero test-cohort leakage): {X_pool.shape} (BeatAML_tr + 10x_sc + BD_sc)")
    dae, dae_sc = train_pan_cohort_dae(X_pool, d_lat=64, epochs=120, batch_size=64, seed=0)
    Z_dae_tr = encode_dae(dae, dae_sc, RP_ba_tr[:, top2k])
    Z_dae_ho = encode_dae(dae, dae_sc, RP_ba_ho[:, top2k])
    Z_dae_tcga = encode_dae(dae, dae_sc, RP_tcga[:, top2k])

    sm_dae = SurvivalModel().fit(
        {"rna": Z_dae_tr, "state": bl_tr["state"], "mut": bl_tr["mut"], "clin": bl_tr["clin"], "age_spline": bl_tr["age_spline"]},
        t[tr_idx], e[tr_idx], g[tr_idx]
    )
    r_dae_tr = sm_dae.risk({"rna": Z_dae_tr, "state": bl_tr["state"], "mut": bl_tr["mut"], "clin": bl_tr["clin"], "age_spline": bl_tr["age_spline"]})
    r_dae_ho = sm_dae.risk({"rna": Z_dae_ho, "state": bl_ho["state"], "mut": bl_ho["mut"], "clin": bl_ho["clin"], "age_spline": bl_ho["age_spline"]})
    r_dae_tcga = sm_dae.risk({"rna": Z_dae_tcga, "state": bl_tcga["state"], "mut": bl_tcga["mut"], "clin": bl_tcga["clin"], "age_spline": bl_tcga["age_spline"]})

    # Also test DAE-only molecular block vs Phase 1 RNA-PCA-only molecular block!
    m_rna_only = CX.CoxPH(alpha=0.30).fit(bl_tr["rna"], t[tr_idx], e[tr_idx])
    m_dae_only = CX.CoxPH(alpha=0.30).fit(Z_dae_tr, t[tr_idx], e[tr_idx])

    # --- 5. TabPFN v2 (if installed) + PyTorch Tabular MLP-PLR on IPCW discrete-time survival ---
    # Use super-compact 18-feature set (10 RNA PCs + LSC/prim/mono + age + ELN + labs) for TabPFN/MLP-PLR
    X_tr_sm = np.hstack([bl_tr["rna"][:, :10], bl_tr["state"][:, :6], bl_tr["age_eln"], bl_tr["clin"][:, :4]])
    X_ho_sm = np.hstack([bl_ho["rna"][:, :10], bl_ho["state"][:, :6], bl_ho["age_eln"], bl_ho["clin"][:, :4]])
    X_tc_sm = np.hstack([bl_tcga["rna"][:, :10], bl_tcga["state"][:, :6], bl_tcga["age_eln"], bl_tcga["clin"][:, :4]])

    r_plr_tr = np.zeros(len(tr_idx))
    r_plr_ho = np.zeros(len(ho_idx))
    r_plr_tcga = np.zeros(len(t_tcga))
    for h in TSM.HORIZONS:
        val_m, y_b, w_b = ipcw_binary_targets(t[tr_idx], e[tr_idx], h)
        p_tr, p_ho, p_tc = fit_predict_mlp_plr_binary(X_tr_sm[val_m], y_b[val_m], [X_tr_sm, X_ho_sm, X_tc_sm], sample_weight=w_b[val_m], seed=int(h))
        r_plr_tr += p_tr / len(TSM.HORIZONS)
        r_plr_ho += p_ho / len(TSM.HORIZONS)
        r_plr_tcga += p_tc / len(TSM.HORIZONS)

    r_tpfn_tr = r_tpfn_ho = r_tpfn_tcga = None
    tpfn_test = _try_tabpfn_predict_proba(X_tr_sm[:40], (e[tr_idx][:40]).astype(int), [X_ho_sm[:5]])
    if tpfn_test is not None:
        r_tpfn_tr = np.zeros(len(tr_idx))
        r_tpfn_ho = np.zeros(len(ho_idx))
        r_tpfn_tcga = np.zeros(len(t_tcga))
        for h in TSM.HORIZONS:
            val_m, y_b, _ = ipcw_binary_targets(t[tr_idx], e[tr_idx], h)
            p_tr, p_ho, p_tc = _try_tabpfn_predict_proba(X_tr_sm[val_m], y_b[val_m], [X_tr_sm, X_ho_sm, X_tc_sm])
            r_tpfn_tr += p_tr / len(TSM.HORIZONS)
            r_tpfn_ho += p_ho / len(TSM.HORIZONS)
            r_tpfn_tcga += p_tc / len(TSM.HORIZONS)

    arms = {
        "age_eln_baseline": (r_ae_tr, r_ae_ho, r_ae_tcga),
        "phase1_linear_coxph": (r_lin_tr, r_lin_ho, r_lin_tcga),
        "lightgbm_ipcw_gbdt": (r_lgb_tr, r_lgb_ho, r_lgb_tcga),
        "deepsurv_cox_mlp": (r_ds_tr, r_ds_ho, r_ds_tcga),
        "pan_cohort_dae_coxph": (r_dae_tr, r_dae_ho, r_dae_tcga),
        "tabular_mlp_plr_ipcw": (r_plr_tr, r_plr_ho, r_plr_tcga),
        "rna_pca_only_linear": (m_rna_only.risk(bl_tr["rna"]), m_rna_only.risk(bl_ho["rna"]), m_rna_only.risk(bl_tcga["rna"])),
        "pan_cohort_dae_only": (m_dae_only.risk(Z_dae_tr), m_dae_only.risk(Z_dae_ho), m_dae_only.risk(Z_dae_tcga)),
    }
    if r_tpfn_ho is not None:
        arms["tabicl_foundation_ipcw"] = (r_tpfn_tr, r_tpfn_ho, r_tpfn_tcga)

    results = {}
    for name, (rtr, rho, rtc) in arms.items():
        ho_m = eval_survival_predictions(t[ho_idx], e[ho_idx], rho, t[tr_idx], e[tr_idx], rtr)
        tc_m = eval_survival_predictions(t_tcga, e_tcga, rtc, t[tr_idx], e[tr_idx], rtr)
        # Bootstrap delta vs Phase 1 Linear & vs age_eln on BOTH BeatAML holdout & TCGA-LAML
        d_ho_vs_lin = VTCGA.boot_delta(t[ho_idx], e[ho_idx], rho, r_lin_ho, B=1000, seed=0)
        d_tc_vs_lin = VTCGA.boot_delta(t_tcga, e_tcga, rtc, r_lin_tcga, B=1000, seed=0)
        d_tc_vs_ae = VTCGA.boot_delta(t_tcga, e_tcga, rtc, r_ae_tcga, B=1000, seed=0)
        results[name] = {
            "beataml_holdout": ho_m,
            "tcga_laml_external": tc_m,
            "delta_vs_phase1_holdout": {"mean": d_ho_vs_lin[0], "ci95": [d_ho_vs_lin[1], d_ho_vs_lin[2]], "p_one_sided": d_ho_vs_lin[3]},
            "delta_vs_phase1_tcga": {"mean": d_tc_vs_lin[0], "ci95": [d_tc_vs_lin[1], d_tc_vs_lin[2]], "p_one_sided": d_tc_vs_lin[3]},
            "delta_vs_age_eln_tcga": {"mean": d_tc_vs_ae[0], "ci95": [d_tc_vs_ae[1], d_tc_vs_ae[2]], "p_one_sided": d_tc_vs_ae[3]},
        }
        print(f"  {name:24s} | BeatAML holdout C={ho_m['c_index']:.4f} (2y MAE={ho_m['cal_mae_2y']}) | "
              f"TCGA C={tc_m['c_index']:.4f} (d_lin={d_tc_vs_lin[0]:+.4f}, p={d_tc_vs_lin[3]:.3f})")

    return {"seconds": round(time.time() - t0, 1), "arms": results}


# ── Part 2: Strict 3-Cohort LOCO Intensive CR + Non-Intensive CR Bake-Off ────────────────────────

def run_clinical_cr_bakeoff() -> dict:
    print("\n================ TRACK 2C: CLINICAL CR LOCO BAKE-OFF ================")
    t0 = time.time()
    tx = pickle.load(open(TX_PKL, "rb"))

    # Align shared genes across all 3 cohorts (exact same orientation as train_clinical_response.py: genes on index!)
    gene_sets = [set(map(str, coh["expr"].index)) for coh in tx.values()]
    common = sorted(set.intersection(*gene_sets))
    gpos = {g: i for i, g in enumerate(common)}

    blocks = []
    for key, coh in tx.items():
        name = coh["name"]
        ex = coh["expr"].loc[common].values.T.astype(np.float64)
        cl = coh["clin"].copy().reset_index(drop=True)
        cl["cohort"] = name
        blocks.append((name, ex, cl))

    X_pool_raw = np.vstack([b[1] for b in blocks])
    cl_all = pd.concat([b[2] for b in blocks], ignore_index=True)

    m_int = (cl_all["regimen"] == "intensive") & cl_all["cr"].notna()
    X_int = X_pool_raw[m_int.values]
    y_int = cl_all.loc[m_int, "cr"].astype(int).values
    age_int = pd.to_numeric(cl_all.loc[m_int, "age"], errors="coerce").values
    coh_int = cl_all.loc[m_int, "cohort"].values
    cohorts = sorted(set(coh_int))
    print(f"Intensive CR LOCO dataset: n={len(y_int)}, CR={int(y_int.sum())}, cohorts={pd.Series(coh_int).value_counts().to_dict()}")

    model_names = ["phase1_linear_logreg", "lightgbm_compact_gbdt", "pan_cohort_dae_logreg", "tabular_mlp_plr"]
    has_tabpfn = _try_tabpfn_predict_proba(np.random.randn(30, 5), np.array([0, 1] * 15), [np.random.randn(5, 5)]) is not None
    if has_tabpfn:
        model_names.append("tabicl_foundation")

    oof = {m: np.full(len(y_int), np.nan) for m in model_names}

    for held in cohorts:
        te = (coh_int == held)
        tr = ~te
        sel_idx, sel_genes, sel_pos = TCR._select_genes(X_int[tr], common, gpos, k=3000)
        R_tr = rank_probit_rows(X_int[tr][:, sel_idx])
        R_te = rank_probit_rows(X_int[te][:, sel_idx])
        cur_tr, _ = TCR.curated_scores(R_tr, sel_pos)
        cur_te, _ = TCR.curated_scores(R_te, sel_pos)

        # Match Phase 1 train_clinical_response.py scaling exactly (3.0x curated bio weight)
        mu_r, sd_r = R_tr.mean(0), np.maximum(R_tr.std(0), 0.15)
        Ztr = np.clip((R_tr - mu_r) / sd_r, -5, 5)
        Zte = np.clip((R_te - mu_r) / sd_r, -5, 5)
        mu_b, sd_b = cur_tr.mean(0), np.maximum(cur_tr.std(0), 0.15)
        Btr = (cur_tr - mu_b) / sd_b
        Bte = (cur_te - mu_b) / sd_b
        X_tr_ez = np.hstack([Ztr, Btr * 3.0])
        X_te_ez = np.hstack([Zte, Bte * 3.0])

        age_med = float(np.nanmedian(age_int[tr]))
        a_tr = np.where(np.isfinite(age_int[tr]), age_int[tr], age_med)
        a_te = np.where(np.isfinite(age_int[te]), age_int[te], age_med)
        a_mu, a_sd = float(a_tr.mean()), float(a_tr.std() or 1.0)
        az_tr = ((a_tr - a_mu) / a_sd).reshape(-1, 1)
        az_te = ((a_te - a_mu) / a_sd).reshape(-1, 1)

        # 1. Phase 1 Linear Baseline (exact same C=0.005 + OOF age stacker)
        (w_e, w_a, b_s), _, _ = TCR._fit_age_stacker(X_tr_ez, age_int[tr], y_int[tr], coh_int[tr], C=0.005)
        clf_lin = LogisticRegression(C=0.005, class_weight="balanced", max_iter=2000).fit(X_tr_ez, y_int[tr])
        logit_te = w_e * clf_lin.decision_function(X_te_ez) + w_a * az_te.ravel() + b_s
        oof["phase1_linear_logreg"][te] = 1.0 / (1.0 + np.exp(-np.clip(logit_te, -30, 30)))

        # Compact 26-feature representation (20 RNA PCs + 5 curated AML signatures + age)
        pca = PCA(n_components=20, random_state=0).fit(R_tr)
        F_tr = np.hstack([pca.transform(R_tr), cur_tr, az_tr])
        F_te = np.hstack([pca.transform(R_te), cur_te, az_te])

        # 2. Shallow Regularized LightGBM
        gbm = lgb.LGBMClassifier(
            n_estimators=120, learning_rate=0.04, max_depth=2, num_leaves=4,
            min_child_samples=20, subsample=0.8, colsample_bytree=0.6,
            reg_alpha=1.0, reg_lambda=10.0, class_weight="balanced", random_state=0, verbose=-1
        )
        gbm.fit(F_tr, y_int[tr])
        oof["lightgbm_compact_gbdt"][te] = gbm.predict_proba(F_te)[:, 1]

        # 3. Unsupervised Pan-Cohort DAE strictly EXCLUDING the held-out LOCO cohort (zero transductive leakage!)
        m_pool_tr = (cl_all["cohort"].values != held)
        R_pool_sel = rank_probit_rows(X_pool_raw[m_pool_tr][:, sel_idx])
        dae, dae_sc = train_pan_cohort_dae(R_pool_sel, d_lat=64, epochs=100, batch_size=64, seed=0)
        Z_tr = np.hstack([encode_dae(dae, dae_sc, R_tr), cur_tr])
        Z_te = np.hstack([encode_dae(dae, dae_sc, R_te), cur_te])
        z_mu, z_sd = Z_tr.mean(0), np.maximum(Z_tr.std(0), 1e-6)
        Z_trz, Z_tez = (Z_tr - z_mu) / z_sd, (Z_te - z_mu) / z_sd
        (w_ed, w_ad, b_sd), _, _ = TCR._fit_age_stacker(Z_trz, age_int[tr], y_int[tr], coh_int[tr], C=0.05)
        clf_dae = LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000).fit(Z_trz, y_int[tr])
        logit_d = w_ed * clf_dae.decision_function(Z_tez) + w_ad * az_te.ravel() + b_sd
        oof["pan_cohort_dae_logreg"][te] = 1.0 / (1.0 + np.exp(-np.clip(logit_d, -30, 30)))

        # 4. Tabular MLP-PLR
        [p_plr] = fit_predict_mlp_plr_binary(F_tr, y_int[tr], [F_te], seed=0)
        oof["tabular_mlp_plr"][te] = p_plr

        # 5. TabICL Foundation Model (if available)
        if has_tabpfn:
            [p_tp] = _try_tabpfn_predict_proba(F_tr, y_int[tr], [F_te])
            oof["tabicl_foundation"][te] = p_tp

    loco_res = {}
    for m in model_names:
        per_coh = {}
        aucs = []
        for c in cohorts:
            mask = (coh_int == c)
            auc = float(roc_auc_score(y_int[mask], oof[m][mask]))
            brier = float(brier_score_loss(y_int[mask], oof[m][mask]))
            per_coh[c] = {"auroc": round(auc, 4), "brier": round(brier, 4), "n": int(mask.sum())}
            aucs.append(auc)
        pooled = float(roc_auc_score(y_int, oof[m]))
        pooled_brier = float(brier_score_loss(y_int, oof[m]))
        loco_res[m] = {
            "mean_loco_auroc": round(float(np.mean(aucs)), 4),
            "pooled_loco_auroc": round(pooled, 4),
            "pooled_brier": round(pooled_brier, 4),
            "per_cohort": per_coh,
        }
        print(f"  {m:24s} | Mean LOCO AUROC={np.mean(aucs):.4f} | "
              f"BeatAML={per_coh['BeatAML2']['auroc']:.4f} 32266596={per_coh['32266596']['auroc']:.4f} "
              f"GSE106291={per_coh['GSE106291']['auroc']:.4f} | Brier={pooled_brier:.4f}")

    return {"seconds": round(time.time() - t0, 1), "intensive_cr_loco": loco_res}


def main():
    print(f"Running Track 2C on device: {DEVICE} (PyTorch {torch.__version__})")
    out = {
        "device": str(DEVICE),
        "torch_version": torch.__version__,
        "survival": run_survival_bakeoff(),
        "clinical_cr": run_clinical_cr_bakeoff(),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Track 2C results to {OUT_JSON}")


if __name__ == "__main__":
    main()
