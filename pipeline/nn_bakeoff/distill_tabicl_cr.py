#!/usr/bin/env python3
"""Step 3a — Strict Leak-Free Knowledge Distillation of TabICLv2 Intensive CR Teacher into <100 KB Pure-NumPy Student.

Protocol (100% zero leakage into held-out cohort):
  For each held-out cohort `held` in {BeatAML2, 32266596, GSE106291}:
    1. Fit gene selection, 20-PC PCA, curated AML scores, and age standardization STRICTLY on training cohorts `tr`.
    2. Fit TabICLv2 teacher strictly on `(F_tr, y_tr)`.
    3. Generate `N_aug = 3000` Mixup + local-Gaussian synthetic training profiles strictly inside `tr`
       (never touching `te`!) and query the `tr`-fitted TabICLv2 teacher for soft logit targets `z_teacher`.
    4. Train lightweight pure-NumPy student models (`< 50 KB` weights, zero PyTorch at inference):
         - Student A: Pure-NumPy 2-layer Residual MLP (`26 -> 48 -> 24 -> 1`, LayerNorm + GELU) matching teacher logits + hard labels
         - Student B: Polynomial/RBF Kernel Ridge Regression matching teacher logits (closed-form, deterministic!)
    5. Evaluate strictly on untouched held-out cohort `te` (AUROC, Brier) against Phase 1 Linear & TabICLv2 teacher!

Outputs:
  deliverables/tabicl_cr_distillation.json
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
from scipy.special import erf, expit
from sklearn.decomposition import PCA
from sklearn.kernel_ridge import KernelRidge
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, brier_score_loss
from sklearn.preprocessing import StandardScaler
from tabicl import TabICLClassifier

import train_clinical_response as TCR

TX_PKL = os.path.join(os.path.dirname(ROOT), "32266596_experiments", "data", "tx_cohorts.pkl")
OUT_JSON = os.path.join(ROOT, "deliverables", "tabicl_cr_distillation.json")
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def _logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(p, 1e-4, 1.0 - 1e-4)
    return np.log(p / (1.0 - p))


class TinyStudentMLP(nn.Module):
    def __init__(self, d_in: int, h1: int = 48, h2: int = 24):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d_in, h1),
            nn.LayerNorm(h1),
            nn.GELU(),
            nn.Dropout(0.15),
            nn.Linear(h1, h2),
            nn.LayerNorm(h2),
            nn.GELU(),
            nn.Linear(h2, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x).squeeze(-1)


def _gelu_np(x: np.ndarray) -> np.ndarray:
    return 0.5 * x * (1.0 + erf(x / np.sqrt(2.0)))


def _ln_np(x: np.ndarray, w: np.ndarray, b: np.ndarray, eps: float = 1e-5) -> np.ndarray:
    mu = x.mean(axis=-1, keepdims=True)
    var = ((x - mu) ** 2).mean(axis=-1, keepdims=True)
    return w * (x - mu) / np.sqrt(var + eps) + b


def forward_student_numpy(sd: dict[str, np.ndarray], X: np.ndarray) -> np.ndarray:
    h = X @ sd["net.0.weight"].T + sd["net.0.bias"]
    h = _gelu_np(_ln_np(h, sd["net.1.weight"], sd["net.1.bias"]))
    h = h @ sd["net.4.weight"].T + sd["net.4.bias"]
    h = _gelu_np(_ln_np(h, sd["net.5.weight"], sd["net.5.bias"]))
    logits = (h @ sd["net.7.weight"].T + sd["net.7.bias"]).ravel()
    return expit(np.clip(logits, -30.0, 30.0))


def synthesize_mixup_manifold(F_tr: np.ndarray, n_syn: int = 3000, seed: int = 0) -> np.ndarray:
    """Create unlabeled synthetic query points strictly inside the training feature manifold."""
    rng = np.random.RandomState(seed)
    n = len(F_tr)
    i1 = rng.randint(0, n, size=n_syn)
    i2 = rng.randint(0, n, size=n_syn)
    lam = rng.beta(0.6, 0.6, size=(n_syn, 1))
    sd = np.maximum(F_tr.std(axis=0, keepdims=True), 1e-3)
    noise = rng.normal(0.0, 0.15, size=(n_syn, F_tr.shape[1])) * sd
    return (lam * F_tr[i1] + (1.0 - lam) * F_tr[i2] + noise).astype(np.float32)


def train_student_mlp_ensemble(F_tr: np.ndarray, y_tr: np.ndarray, F_syn: np.ndarray,
                               z_syn: np.ndarray, z_tr: np.ndarray, F_te: np.ndarray,
                               seeds: tuple[int, ...] = (0, 1, 2, 3, 4)) -> tuple[np.ndarray, list[dict[str, np.ndarray]], StandardScaler]:
    sc = StandardScaler().fit(F_tr)
    Xtr = np.clip(sc.transform(F_tr), -5.0, 5.0).astype(np.float32)
    Xsy = np.clip(sc.transform(F_syn), -5.0, 5.0).astype(np.float32)
    Xte = np.clip(sc.transform(F_te), -5.0, 5.0).astype(np.float32)

    X_dist = np.vstack([Xtr, Xsy])
    z_dist = np.concatenate([z_tr, z_syn]).astype(np.float32)

    X_dist_t = torch.from_numpy(X_dist).to(DEVICE)
    z_dist_t = torch.from_numpy(z_dist).to(DEVICE)
    Xtr_t = torch.from_numpy(Xtr).to(DEVICE)
    ytr_t = torch.from_numpy(y_tr.astype(np.float32)).to(DEVICE)
    n_d = len(X_dist)

    preds = np.zeros(len(Xte), dtype=np.float64)
    exported = []
    for s in seeds:
        np.random.seed(s * 17 + 3)
        torch.manual_seed(s * 17 + 3)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(s * 17 + 3)
        net = TinyStudentMLP(Xtr.shape[1], h1=48, h2=24).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=2e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=80)
        mse = nn.MSELoss()
        bce = nn.BCEWithLogitsLoss()
        net.train()
        for _ in range(80):
            perm = torch.randperm(n_d, device=DEVICE)
            for i0 in range(0, n_d, 256):
                idx = perm[i0:i0 + 256]
                loss_kd = mse(net(X_dist_t[idx]), z_dist_t[idx])
                loss_hard = bce(net(Xtr_t), ytr_t)
                loss = 0.80 * loss_kd + 0.20 * loss_hard
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
            sched.step()
        net.eval()
        sd_np = {k: v.detach().cpu().numpy().astype(np.float32) for k, v in net.state_dict().items()}
        exported.append(sd_np)
        preds += forward_student_numpy(sd_np, Xte) / len(seeds)
    return preds, exported, sc


def main():
    t0 = time.time()
    print(f"================ STEP 3A: TABICLv2 -> PURE-NUMPY CR DISTILLATION ({DEVICE}) ================", flush=True)
    tx = pickle.load(open(TX_PKL, "rb"))
    gene_sets = [set(map(str, coh["expr"].index)) for coh in tx.values()]
    common = sorted(set.intersection(*gene_sets))
    gpos = {g: i for i, g in enumerate(common)}

    blocks = []
    for _, coh in tx.items():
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

    oof = {
        "phase1_linear": np.full(len(y_int), np.nan),
        "tabicl_teacher": np.full(len(y_int), np.nan),
        "student_mlp_kd": np.full(len(y_int), np.nan),
        "student_krr_kd": np.full(len(y_int), np.nan),
        "blend_linear_plus_student": np.full(len(y_int), np.nan),
    }

    student_bytes = None
    for held in cohorts:
        te = (coh_int == held)
        tr = ~te
        sel_idx, _, sel_pos = TCR._select_genes(X_int[tr], common, gpos, k=3000)
        R_tr = TCR.rank_probit_rows(X_int[tr][:, sel_idx])
        R_te = TCR.rank_probit_rows(X_int[te][:, sel_idx])
        cur_tr, _ = TCR.curated_scores(R_tr, sel_pos)
        cur_te, _ = TCR.curated_scores(R_te, sel_pos)

        # Phase 1 linear baseline
        mu_r, sd_r = R_tr.mean(0), np.maximum(R_tr.std(0), 0.15)
        Ztr = np.clip((R_tr - mu_r) / sd_r, -5, 5)
        Zte = np.clip((R_te - mu_r) / sd_r, -5, 5)
        mu_b, sd_b = cur_tr.mean(0), np.maximum(cur_tr.std(0), 0.15)
        Btr, Bte = (cur_tr - mu_b) / sd_b, (cur_te - mu_b) / sd_b
        X_tr_ez, X_te_ez = np.hstack([Ztr, Btr * 3.0]), np.hstack([Zte, Bte * 3.0])

        age_med = float(np.nanmedian(age_int[tr]))
        a_tr = np.where(np.isfinite(age_int[tr]), age_int[tr], age_med)
        a_te = np.where(np.isfinite(age_int[te]), age_int[te], age_med)
        a_mu, a_sd = float(a_tr.mean()), float(a_tr.std() or 1.0)
        az_tr = ((a_tr - a_mu) / a_sd).reshape(-1, 1)
        az_te = ((a_te - a_mu) / a_sd).reshape(-1, 1)

        (w_e, w_a, b_s), _, _ = TCR._fit_age_stacker(X_tr_ez, age_int[tr], y_int[tr], coh_int[tr], C=0.005)
        clf_lin = LogisticRegression(C=0.005, class_weight="balanced", max_iter=2000).fit(X_tr_ez, y_int[tr])
        p_lin = expit(np.clip(w_e * clf_lin.decision_function(X_te_ez) + w_a * az_te.ravel() + b_s, -30, 30))
        oof["phase1_linear"][te] = p_lin

        # Compact 26-D space (identical to Track 2C)
        pca = PCA(n_components=20, random_state=0).fit(R_tr)
        F_tr = np.hstack([pca.transform(R_tr), cur_tr, az_tr]).astype(np.float32)
        F_te = np.hstack([pca.transform(R_te), cur_te, az_te]).astype(np.float32)

        # TabICLv2 Teacher fitted STRICTLY on training cohorts
        teacher = TabICLClassifier(n_estimators=8, device=str(DEVICE), random_state=0)
        teacher.fit(F_tr, y_int[tr])
        p_teach_te = teacher.predict_proba(F_te)[:, 1]
        oof["tabicl_teacher"][te] = p_teach_te

        # Query teacher strictly on synthetic Mixup points (avoids querying TabICL on its own memorized training points!)
        F_syn = synthesize_mixup_manifold(F_tr, n_syn=3000, seed=0)
        p_teach_syn = teacher.predict_proba(F_syn)[:, 1]
        z_syn = _logit(p_teach_syn)
        # 5-fold out-of-fold teacher logits on F_tr (never in-sample memorization!)
        from sklearn.model_selection import StratifiedKFold
        z_tr = np.zeros(len(F_tr), dtype=np.float32)
        for fi, vi in StratifiedKFold(n_splits=5, shuffle=True, random_state=0).split(F_tr, y_int[tr]):
            t_fold = TabICLClassifier(n_estimators=4, device=str(DEVICE), random_state=0).fit(F_tr[fi], y_int[tr][fi])
            z_tr[vi] = _logit(t_fold.predict_proba(F_tr[vi])[:, 1])

        # Student A: 5-seed tiny pure-NumPy MLP distilled from teacher soft logits
        p_stu, exported, _ = train_student_mlp_ensemble(F_tr, y_int[tr], F_syn, z_syn, z_tr, F_te)
        oof["student_mlp_kd"][te] = p_stu
        if student_bytes is None:
            student_bytes = sum(arr.nbytes for sd in exported for arr in sd.values())

        # Student B: Closed-form RBF Kernel Ridge on teacher soft logits (trained on F_tr + 1000 syn)
        sc_k = StandardScaler().fit(F_tr)
        Xk_tr = np.vstack([sc_k.transform(F_tr), sc_k.transform(F_syn[:1000])])
        zk_tr = np.concatenate([z_tr, z_syn[:1000]])
        krr = KernelRidge(alpha=1.0, kernel="rbf", gamma=1.0 / (2.0 * F_tr.shape[1])).fit(Xk_tr, zk_tr)
        p_krr = expit(np.clip(krr.predict(sc_k.transform(F_te)), -30.0, 30.0))
        oof["student_krr_kd"][te] = p_krr

        oof["blend_linear_plus_student"][te] = 0.5 * p_lin + 0.5 * p_stu
        print(f"  Held={held:10s} | Lin={roc_auc_score(y_int[te], p_lin):.4f} | "
              f"TabICL={roc_auc_score(y_int[te], p_teach_te):.4f} | "
              f"StudentMLP={roc_auc_score(y_int[te], p_stu):.4f} | "
              f"StudentKRR={roc_auc_score(y_int[te], p_krr):.4f} | "
              f"Blend={roc_auc_score(y_int[te], oof['blend_linear_plus_student'][te]):.4f}", flush=True)

    summary = {}
    for k, preds in oof.items():
        per_c = {c: {"auroc": round(float(roc_auc_score(y_int[coh_int == c], preds[coh_int == c])), 4),
                     "brier": round(float(brier_score_loss(y_int[coh_int == c], preds[coh_int == c])), 4)}
                 for c in cohorts}
        mean_auc = round(float(np.mean([v["auroc"] for v in per_c.values()])), 4)
        brier = round(float(brier_score_loss(y_int, preds)), 4)
        summary[k] = {"mean_loco_auroc": mean_auc, "pooled_brier": brier, "per_cohort": per_c}
        print(f"  {k:28s} | Mean LOCO AUROC={mean_auc:.4f} | Brier={brier:.4f} | {per_c}", flush=True)

    out = {
        "seconds": round(time.time() - t0, 1),
        "student_mlp_5seed_kb": round((student_bytes or 0) / 1024.0, 1),
        "results": summary,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {OUT_JSON} (5-seed pure-NumPy student size = {out['student_mlp_5seed_kb']} KB)", flush=True)


if __name__ == "__main__":
    main()
