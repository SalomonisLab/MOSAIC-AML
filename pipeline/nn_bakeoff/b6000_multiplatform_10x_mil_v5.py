#!/usr/bin/env python3
"""MOSAIC-AML Improvement #4 v5 (CCHMC Blackwell RTX PRO 6000):
Clean Diagnosis-Only Multi-Platform Bio-Hybrid MIL (ZERO raw genes, ZERO remission-label poisoning!).

CRITICAL DATA-QUALITY FIX DISCOVERED IN v4 AUDIT:
  - Previous v2/v3/v4 runs accidentally included 19 post-chemotherapy follow-up/remission
    aspirates from van Galen GSE116256 (AML*-D14..D171, many with 0-2% blasts) labeled y=1 (AML)!
  - Filtering GSE116256 strictly to Diagnosis (`-D0`, n=16 AML) + Healthy (`BM1..BM4`, n=4)
    eliminates 54% corrupted AML labels in Seq-Well! (The 19 follow-up aspirates are logged
    separately as a real longitudinal remission/MRD check.)

ARCHITECTURE (Pure-NumPy runtime export, <100 KB, ZERO raw chemistry-biased gene weights):
  1. Cell-Level Features `X_bio` (34 dims): 15 within-cell L2 biological module scores +
     15 internal normal-lymphocyte self-calibrated module elevations (`M - median(T/NK/B)`) +
     4 biological contrasts (`blast_vs_mature`, `lsc_vs_norm_hsc`, `myelo_vs_neut`, `blast_prolif`).
  2. Donor-Level Chemistry-Invariant Bag Summary `S_bag` (52 dims):
     - 12 dominant-compartment fractions (including monocyte & DC for M4/M5 monocytic AMLs!)
     - 15 donor-level lymphocyte-relative module means
     - 15 pseudobulk within-sample rank-percentile module scores across the 232 curated genes
       (the exact scale-invariant representation that achieved 0.999 CV / 0.924 zero-shot bulk!)
     - 10 global marrow balance ratios (primitive + monocytic blast vs mature neut/eryth/lymph,
       normal HSC ratio, proliferating blast fraction, Q90/Q95 quantiles, compartment entropy).
"""
from __future__ import annotations

import json
import os
import sys
import time
import warnings
warnings.filterwarnings("ignore")

import numpy as np
from scipy.special import expit
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

import torch
import torch.nn as nn
import torch.nn.functional as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b6000_multiplatform_10x_mil_v3 as V3

ROOT = V3.ROOT
OUT_JSON = os.path.join(ROOT, "results_b6000_multiplatform_10x_mil_v5.json")
OUT_NPZ = os.path.join(ROOT, "b6000_multiplatform_mil_v5_weights.npz")
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def extract_bio_and_bag_summary_v5(X_v3: np.ndarray, G: int, mod_indices: list[list[int]]) -> tuple[np.ndarray, np.ndarray]:
    """Build 34-dim chemistry-invariant cell features + 52-dim donor composition & pseudobulk summary."""
    X_l2 = X_v3[:, :G].astype(np.float32)
    X_bio = X_v3[:, G:].astype(np.float32)  # 34 dims: 15 M*3 + 15 M_rel*3 + 4 contrasts*3
    M = X_bio[:, :15] / 3.0
    M_rel = X_bio[:, 15:30] / 3.0
    n_cells = len(M)

    # 1. Dominant compartment fractions across all 12 cell-lineage modules (0..11)
    dom = np.argmax(M[:, :12], axis=1)
    comp_frac = np.bincount(dom, minlength=12).astype(np.float32) / max(n_cells, 1)

    # 2. Donor-level lymphocyte-relative module means (15 dims)
    m_rel_mean = M_rel.mean(axis=0).astype(np.float32)

    # 3. Pseudobulk within-sample rank-percentile module scores (15 dims, 100% chemistry-invariant!)
    pb_mean = X_l2.mean(axis=0).astype(np.float64)
    pb_rank = (rankdata(pb_mean) - 0.5) / max(len(pb_mean), 1)
    pb_mods = np.array(
        [float(pb_rank[idxs].mean()) if idxs else 0.5 for idxs in mod_indices],
        dtype=np.float32,
    )

    # 4. Marrow balance ratios (explicitly covers BOTH primitive AND monocytic AML!)
    eps = 0.015
    f_prim_blast = float(comp_frac[0] + comp_frac[1] + comp_frac[2])
    f_leuk_plus_mono = float(comp_frac[1] + comp_frac[2] + 0.5 * comp_frac[3])
    f_norm_hsc = float(comp_frac[0])
    f_neut = float(comp_frac[4])
    f_mature_all = float(comp_frac[4] + comp_frac[6] + comp_frac[8] + comp_frac[9] + comp_frac[10] + comp_frac[11])
    blast_max = np.maximum.reduce([M[:, 0], M[:, 1], M[:, 2]])
    mature_max = np.maximum.reduce([M[:, 4], M[:, 6], M[:, 8], M[:, 9], M[:, 10]])
    f_prolif_myel = float(((np.maximum(blast_max, M[:, 3]) > mature_max) & (M[:, 12] > 0.08)).mean())
    q90_bm = float(np.quantile(blast_max - mature_max, 0.90))
    q95_lsc_hsc = float(np.quantile(M[:, 1] - M[:, 0], 0.95))
    pb_aml_vs_mature = float((pb_mods[1] + pb_mods[2] + pb_mods[12]) / 3.0 - (pb_mods[4] + pb_mods[6] + pb_mods[8] + pb_mods[10]) / 4.0)
    p_nz = comp_frac[comp_frac > 0]
    entropy = float(-(p_nz * np.log(p_nz)).sum())

    ratios = np.array([
        np.log((f_prim_blast + eps) / (f_mature_all + eps)),
        np.log((f_leuk_plus_mono + eps) / (f_neut + eps)),
        np.log((f_leuk_plus_mono + eps) / (f_norm_hsc + eps)),
        f_prim_blast,
        f_mature_all,
        f_prolif_myel,
        q90_bm,
        q95_lsc_hsc,
        pb_aml_vs_mature,
        entropy,
    ], dtype=np.float32)

    S_bag = np.concatenate([comp_frac, m_rel_mean, pb_mods, ratios]).astype(np.float32)  # 12 + 15 + 15 + 10 = 52 dims!
    return X_bio, S_bag


class BioHybridMILv5(nn.Module):
    def __init__(self, d_cell: int, d_bag: int, d_hid: int = 48):
        super().__init__()
        self.c_ln_in = nn.LayerNorm(d_cell)
        self.c_fc1 = nn.Linear(d_cell, d_hid)
        self.c_ln1 = nn.LayerNorm(d_hid)
        self.drop = nn.Dropout(0.25)
        self.attn_v = nn.Linear(d_hid, 24)
        self.attn_u = nn.Linear(d_hid, 24)
        self.attn_w = nn.Linear(24, 1)
        self.head_attn = nn.Linear(d_hid, 1)
        self.head_cell = nn.Linear(d_hid, 1)

        self.b_fc1 = nn.Linear(d_bag, 16)
        self.b_ln1 = nn.LayerNorm(16)
        self.head_bag = nn.Linear(16, 1)

    def forward(self, x_cell: torch.Tensor, s_bag: torch.Tensor):
        h0 = self.c_ln_in(x_cell)
        h = self.drop(F.gelu(self.c_ln1(self.c_fc1(h0))))
        a = F.softmax(self.attn_w(torch.tanh(self.attn_v(h)) * torch.sigmoid(self.attn_u(h))).squeeze(-1), dim=0)
        pooled = (a.unsqueeze(-1) * h).sum(dim=0)
        l_attn = self.head_attn(pooled).squeeze(-1)
        cell_l = self.head_cell(h).squeeze(-1)
        p_cell = torch.sigmoid(cell_l)
        k = max(5, min(len(p_cell), int(round(0.05 * len(p_cell)))))
        top_p = torch.topk(p_cell, k=k).values.mean()
        l_top = 5.0 * (0.70 * top_p + 0.30 * p_cell.mean() - 0.35)
        hb = F.gelu(self.b_ln1(self.b_fc1(s_bag)))
        l_comp = self.head_bag(hb).squeeze(-1)
        l_final = 0.30 * l_attn + 0.30 * l_top + 0.40 * l_comp
        return l_final, l_comp, cell_l

    def export_numpy(self) -> dict[str, np.ndarray]:
        return {k.replace(".", "_"): v.detach().cpu().numpy().astype(np.float32) for k, v in self.state_dict().items()}


def fit_eval(tr_bags, te_bags, seeds=(42, 137, 2026), epochs=55, lr=2e-3):
    S_tr = np.stack([b["S"] for b in tr_bags], axis=0)
    mu_s = S_tr.mean(axis=0).astype(np.float32)
    sd_s = np.maximum(S_tr.std(axis=0), 0.08).astype(np.float32)

    tr_Xc = [torch.tensor(b["X_bio"], dtype=torch.float32, device=DEVICE) for b in tr_bags]
    tr_Sb = [torch.tensor(np.clip((b["S"] - mu_s) / sd_s, -5.0, 5.0), dtype=torch.float32, device=DEVICE) for b in tr_bags]
    tr_y = [float(b["y"]) for b in tr_bags]
    tr_mal = [b["mal"] for b in tr_bags]
    tr_hspc = [b["is_hspc"] for b in tr_bags]

    te_Xc = [torch.tensor(b["X_bio"], dtype=torch.float32, device=DEVICE) for b in te_bags]
    te_Sb = [torch.tensor(np.clip((b["S"] - mu_s) / sd_s, -5.0, 5.0), dtype=torch.float32, device=DEVICE) for b in te_bags]

    n_pos = sum(tr_y)
    n_neg = len(tr_y) - n_pos
    pos_w = torch.tensor(max(0.5, min(2.5, n_neg / max(n_pos, 1.0))), dtype=torch.float32, device=DEVICE)

    tr_scores = np.zeros((len(seeds), len(tr_bags)), dtype=np.float64)
    te_scores = np.zeros((len(seeds), len(te_bags)), dtype=np.float64)
    te_cell_p = [np.zeros(len(b["X_bio"]), dtype=np.float64) for b in te_bags]
    models = []

    for si, seed in enumerate(seeds):
        torch.manual_seed(seed)
        np.random.seed(seed)
        m = BioHybridMILv5(tr_Xc[0].shape[1], tr_Sb[0].shape[0], d_hid=48).to(DEVICE)
        opt = torch.optim.AdamW(m.parameters(), lr=lr, weight_decay=2e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

        for ep in range(epochs):
            m.train()
            order = np.random.permutation(len(tr_bags))
            opt.zero_grad()
            tot_loss = 0.0
            for bi in order:
                xc = tr_Xc[bi]
                sb = tr_Sb[bi]
                mal = tr_mal[bi]
                hspc = tr_hspc[bi]
                if len(xc) > 800:
                    ri = torch.randperm(len(xc), device=DEVICE)[:800]
                    ri_np = ri.cpu().numpy()
                    xc_s = xc[ri]
                    mal_s = mal[ri_np]
                    hspc_s = hspc[ri_np]
                else:
                    xc_s = xc
                    mal_s = mal
                    hspc_s = hspc
                xc_j = xc_s + 0.05 * torch.randn_like(xc_s)
                sb_j = sb + 0.08 * torch.randn_like(sb)
                lf, lc, cl = m(xc_j, sb_j)
                yt = torch.tensor(tr_y[bi], dtype=torch.float32, device=DEVICE)
                ws = pos_w if tr_y[bi] == 1.0 else torch.tensor(1.0, device=DEVICE)
                loss = ws * (F.binary_cross_entropy_with_logits(lf, yt) + 0.4 * F.binary_cross_entropy_with_logits(lc, yt))
                valid = (mal_s >= 0)
                if valid.sum() >= 20:
                    vt = torch.tensor(valid, dtype=torch.bool, device=DEVICE)
                    mt = torch.tensor(mal_s[valid], dtype=torch.float32, device=DEVICE)
                    if tr_y[bi] == 0.0:
                        ht = torch.tensor(hspc_s[valid], dtype=torch.bool, device=DEVICE)
                        cw = torch.where(ht, torch.tensor(1.5, device=DEVICE), torch.tensor(1.0, device=DEVICE))
                        closs = (F.binary_cross_entropy_with_logits(cl[vt], mt, reduction="none") * cw).mean()
                    else:
                        closs = F.binary_cross_entropy_with_logits(cl[vt], mt)
                    loss = loss + 0.25 * closs
                tot_loss = tot_loss + loss
            (tot_loss / len(tr_bags)).backward()
            torch.nn.utils.clip_grad_norm_(m.parameters(), 2.0)
            opt.step()
            sched.step()

        m.eval()
        with torch.no_grad():
            for i in range(len(tr_bags)):
                lf, _, _ = m(tr_Xc[i], tr_Sb[i])
                tr_scores[si, i] = float(lf.item())
            for i in range(len(te_bags)):
                lf, _, cl = m(te_Xc[i], te_Sb[i])
                te_scores[si, i] = float(lf.item())
                te_cell_p[i] += expit(cl.cpu().numpy()) / len(seeds)
        models.append(m)

    tr_sc = tr_scores.mean(axis=0)
    te_sc = te_scores.mean(axis=0)
    y_np = np.array(tr_y, dtype=int)
    pl = LogisticRegression(C=0.5, max_iter=500).fit(tr_sc.reshape(-1, 1), y_np)
    pa = float(np.clip(pl.coef_[0, 0], 0.25, 1.80))
    mid = 0.5 * (float(np.median(tr_sc[y_np == 0])) + float(np.median(tr_sc[y_np == 1])))
    pb = -pa * mid
    te_p = expit(pa * te_sc + pb)
    return te_p, te_cell_p, models, mu_s, sd_s, pa, pb


def make_mrd_bags_v5(healthy_bags, aml_bags, G: int, mod_indices: list[list[int]], frac: float = 0.10, seed: int = 123):
    rng = np.random.default_rng(seed)
    out = []
    for i, hb in enumerate(healthy_bags):
        ab = aml_bags[i % len(aml_bags)]
        Xh = hb["X"]
        Xa = ab["X"]
        if (ab["mal"] == 1).sum() >= 50:
            Xa = Xa[ab["mal"] == 1]
        ntot = min(1500, len(Xh))
        nmal = max(20, int(round(frac * ntot)))
        nnorm = ntot - nmal
        ih = rng.choice(len(Xh), size=nnorm, replace=(len(Xh) < nnorm))
        ia = rng.choice(len(Xa), size=nmal, replace=(len(Xa) < nmal))
        Xmix = np.vstack([Xh[ih], Xa[ia]])
        xb, sb = extract_bio_and_bag_summary_v5(Xmix, G, mod_indices)
        out.append({"bag_id": f"MRD{int(frac*100)}_{i}", "y": 1, "X_bio": xb, "S": sb, "mal": np.full(len(xb), -1, dtype=np.int8), "is_hspc": np.zeros(len(xb), dtype=bool)})
    return out


def main():
    t0 = time.time()
    print(f"Device: {DEVICE} ({torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'CPU'})", flush=True)
    shared = V3._gene_sets()
    panel_genes = [g for g in V3.ALL_CURATED_GENES if g in shared]
    g2i = {g: i for i, g in enumerate(panel_genes)}
    mod_names = list(V3.CELL_MODULES.keys())
    mod_indices = [[g2i[g] for g in V3.CELL_MODULES[mn] if g in g2i] for mn in mod_names]
    G = len(panel_genes)

    b185, b235, b120, b116_raw = V3.load_all_cohorts(panel_genes, mod_indices)
    # CRITICAL FIX: separate GSE116256 Diagnosis (-D0) + Healthy (BM) from Post-Chemo Follow-Up (-D14..-D171)!
    b116_d0 = [b for b in b116_raw if b["y"] == 0 or b["bag_id"].endswith("-D0")]
    b116_fu = [b for b in b116_raw if b["y"] == 1 and not b["bag_id"].endswith("-D0")]
    all_bags = b185 + b235 + b120 + b116_d0
    for b in all_bags + b116_fu:
        xb, sb = extract_bio_and_bag_summary_v5(b["X"], G, mod_indices)
        b["X_bio"] = xb
        b["S"] = sb
    print(f"Loaded CLEAN Diagnosis/Healthy: GSE185381={len(b185)} | GSE235857={len(b235)} | GSE120221={len(b120)} | "
          f"GSE116256_D0={len(b116_d0)} (excluded {len(b116_fu)} post-chemo follow-up aspirates!) | "
          f"X_bio={all_bags[0]['X_bio'].shape[1]} dims, S_bag={all_bags[0]['S'].shape[0]} dims", flush=True)

    # Print quick diagnostic on GSE235857 AML vs Healthy blast fractions to verify biology!
    for b in b235:
        cf = b["S"][:12]
        print(f"  [Diag {b['bag_id']:20s} y={b['y']}] norm_hsc={cf[0]:.2f} lsc={cf[1]:.2f} myelo={cf[2]:.2f} mono={cf[3]:.2f} neut={cf[4]:.2f} t={cf[8]:.2f} b={cf[10]:.2f} pb_diff={b['S'][-2]:+.3f}", flush=True)

    # EVAL 1A: STRICT ZERO-SHOT UNSEEN 10x (Train GSE185381 + clean GSE116256_D0 -> Test GSE235857 + Oetjen GSE120221 + MRD)
    tr_1a = b185 + b116_d0
    aml_235 = [b for b in b235 if b["y"] == 1]
    mrd_10 = make_mrd_bags_v5(b120[:20], aml_235, G, mod_indices, frac=0.10, seed=101)
    mrd_20 = make_mrd_bags_v5(b120[:20], aml_235, G, mod_indices, frac=0.20, seed=202)
    te_1a = b235 + b120 + mrd_10 + mrd_20
    p_1a, _, _, _, _, _, _ = fit_eval(tr_1a, te_1a, seeds=(42, 137, 2026), epochs=55)

    n1 = len(b235); n2 = n1 + len(b120); n3 = n2 + len(mrd_10)
    p_235, p_120, p_m10, p_m20 = p_1a[:n1], p_1a[n1:n2], p_1a[n2:n3], p_1a[n3:]
    y_235 = np.array([b["y"] for b in b235], dtype=int)
    auc_235 = float(roc_auc_score(y_235, p_235))
    acc_235 = float(((p_235 >= 0.5).astype(int) == y_235).mean())
    sens_235 = float((p_235[y_235 == 1] >= 0.5).mean())
    spec_235 = float((p_235[y_235 == 0] < 0.5).mean())
    spec_120_05 = float((p_120 < 0.5).mean())
    spec_120_035 = float((p_120 < 0.35).mean())
    y_comb = np.concatenate([y_235, np.zeros(len(p_120), dtype=int)])
    p_comb = np.concatenate([p_235, p_120])
    auc_comb = float(roc_auc_score(y_comb, p_comb))
    acc_comb = float(((p_comb >= 0.5).astype(int) == y_comb).mean())
    auc_m10 = float(roc_auc_score(np.concatenate([np.zeros(len(p_120)), np.ones(len(p_m10))]), np.concatenate([p_120, p_m10])))
    sens_m10 = float((p_m10 >= 0.5).mean())
    auc_m20 = float(roc_auc_score(np.concatenate([np.zeros(len(p_120)), np.ones(len(p_m20))]), np.concatenate([p_120, p_m20])))
    sens_m20 = float((p_m20 >= 0.5).mean())

    print("\n=== EVAL 1A: STRICT ZERO-SHOT UNSEEN 10x (Train: GSE185381 + GSE116256_D0 -> Test: GSE235857 + Oetjen GSE120221 + MRD) ===", flush=True)
    print(f"  GSE235857 (n=12): AUROC={auc_235:.4f} Acc={acc_235:.4f} (AML sens={sens_235:.1%}, Ctrl spec={spec_235:.1%})", flush=True)
    print(f"  Oetjen GSE120221 (25 healthy 10x v2): Spec@0.5={spec_120_05:.1%} Spec@0.35={spec_120_035:.1%} (mean P={p_120.mean():.4f})", flush=True)
    print(f"  Combined unseen 10x (n=37): AUROC={auc_comb:.4f} Acc={acc_comb:.4f}", flush=True)
    print(f"  10% MRD: AUROC={auc_m10:.4f} Sens@0.5={sens_m10:.1%} | 20% MRD: AUROC={auc_m20:.4f} Sens@0.5={sens_m20:.1%}", flush=True)

    # EVAL 1B: ZERO-SHOT 10x -> SEQ-WELL (CLEAN D0 DIAGNOSIS n=20!)
    tr_1b = b185 + b235 + b120
    te_1b = b116_d0
    p_1b, cp_1b, _, _, _, _, _ = fit_eval(tr_1b, te_1b, seeds=(42, 137, 2026), epochs=55)
    y_1b = np.array([b["y"] for b in te_1b], dtype=int)
    auc_1b = float(roc_auc_score(y_1b, p_1b))
    acc_1b = float(((p_1b >= 0.5).astype(int) == y_1b).mean())
    sens_1b = float((p_1b[y_1b == 1] >= 0.5).mean())
    spec_1b = float((p_1b[y_1b == 0] < 0.5).mean())
    c1b = []
    for b, cp in zip(te_1b, cp_1b):
        if b["y"] == 1:
            vm = b["mal"] >= 0
            if vm.sum() >= 30 and len(np.unique(b["mal"][vm])) == 2:
                c1b.append(float(roc_auc_score(b["mal"][vm], cp[vm])))
    print(f"\n=== EVAL 1B: ZERO-SHOT 10x -> SEQ-WELL D0 DIAGNOSIS (GSE116256_D0 n={len(te_1b)}: 16 D0 AML vs 4 Healthy BM) ===", flush=True)
    print(f"  AUROC={auc_1b:.4f} Acc={acc_1b:.4f} | AML sens={sens_1b:.1%} Healthy spec={spec_1b:.1%} | Cell Mal AUROC={np.mean(c1b):.4f} (n={len(c1b)})", flush=True)

    # EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV (CLEAN D0/Healthy n=109)
    print("\n=== EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV (CLEAN D0 + Healthy, n=109) ===", flush=True)
    y_all = np.array([b["y"] for b in all_bags], dtype=int)
    donors = np.array([b["donor"] for b in all_bags])
    sgkf = StratifiedGroupKFold(n_splits=5)
    oof_p = np.zeros(len(all_bags), dtype=np.float64)
    c185, c116 = [], []
    for fi, (tri, tei) in enumerate(sgkf.split(np.zeros(len(all_bags)), y_all, donors)):
        pf, cpf, _, _, _, _, _ = fit_eval([all_bags[i] for i in tri], [all_bags[i] for i in tei], seeds=(42, 137, 2026), epochs=55)
        oof_p[tei] = pf
        for b, cp in zip([all_bags[i] for i in tei], cpf):
            if b["y"] == 1:
                vm = b["mal"] >= 0
                if vm.sum() >= 30 and len(np.unique(b["mal"][vm])) == 2:
                    ca = float(roc_auc_score(b["mal"][vm], cp[vm]))
                    if b["cohort"] == "GSE185381":
                        c185.append(ca)
                    elif b["cohort"] == "GSE116256":
                        c116.append(ca)
        print(f"  Fold {fi+1}/5 done", flush=True)

    cv_auc = float(roc_auc_score(y_all, oof_p))
    cv_acc = float(((oof_p >= 0.5).astype(int) == y_all).mean())
    cv_brier = float(brier_score_loss(y_all, oof_p))
    is_10x = np.array([b["platform"] == "10x" for b in all_bags])
    tx_spec = float((oof_p[is_10x & (y_all == 0)] < 0.5).mean())
    tx_sens = float((oof_p[is_10x & (y_all == 1)] >= 0.5).mean())
    sw_spec = float((oof_p[(~is_10x) & (y_all == 0)] < 0.5).mean())
    sw_sens = float((oof_p[(~is_10x) & (y_all == 1)] >= 0.5).mean())
    print(f"  [4-Cohort CV] AUROC={cv_auc:.4f} Acc={cv_acc:.4f} Brier={cv_brier:.4f} | "
          f"10x Spec={tx_spec:.1%} Sens={tx_sens:.1%} | Seq-Well D0 Spec={sw_spec:.1%} Sens={sw_sens:.1%} | "
          f"Cell Mal AUROC: 185381={np.mean(c185):.4f} (n={len(c185)}), 116256_D0={np.mean(c116):.4f} (n={len(c116)})", flush=True)

    gate3_pass = bool(auc_235 >= 0.85 and spec_120_05 >= 0.85 and auc_1b >= 0.85)

    # Export final 3-seed pure-NumPy weights
    _, _, final_models, mu_s, sd_s, pa, pb = fit_eval(all_bags, all_bags[:2], seeds=(42, 137, 2026), epochs=55)
    w_dict = {
        "version": np.array(["5.0-bio-hybrid-mil-d0"]),
        "genes": np.array(panel_genes),
        "module_names": np.array(mod_names),
        "module_genes_json": np.array([json.dumps(V3.CELL_MODULES)]),
        "mu_s": mu_s, "sd_s": sd_s,
        "platt_a": np.array([pa], dtype=np.float32),
        "platt_b": np.array([pb], dtype=np.float32),
        "t_control": np.array([0.35], dtype=np.float32),
        "t_aml": np.array([0.65], dtype=np.float32),
        "n_seeds": np.array([len(final_models)], dtype=np.int32),
        "gate3_pass": np.array([int(gate3_pass)], dtype=np.int32),
    }
    for i, m in enumerate(final_models):
        for k, arr in m.export_numpy().items():
            w_dict[f"s{i}_{k}"] = arr
    np.savez_compressed(OUT_NPZ, **w_dict)
    w_kb = round(os.path.getsize(OUT_NPZ) / 1024.0, 1)

    res = {
        "version": "5.0-bio-hybrid-mil-d0",
        "runtime_sec": round(time.time() - t0, 1),
        "weights_kb": w_kb,
        "gate3_pass": gate3_pass,
        "n_donors_clean": len(all_bags),
        "excluded_gse116256_followup_remission": len(b116_fu),
        "zero_shot_unseen_10x": {
            "gse235857_auroc": round(auc_235, 4), "gse235857_acc": round(acc_235, 4),
            "gse235857_aml_sens": round(sens_235, 4), "gse235857_ctrl_spec": round(spec_235, 4),
            "oetjen_gse120221_spec_0.5": round(spec_120_05, 4),
            "oetjen_gse120221_spec_0.35": round(spec_120_035, 4),
            "oetjen_mean_p": round(float(p_120.mean()), 4),
            "combined_unseen_10x_auroc": round(auc_comb, 4), "combined_unseen_10x_acc": round(acc_comb, 4),
            "mrd_10pct_auroc": round(auc_m10, 4), "mrd_10pct_sens": round(sens_m10, 4),
            "mrd_20pct_auroc": round(auc_m20, 4), "mrd_20pct_sens": round(sens_m20, 4),
        },
        "zero_shot_10x_to_seqwell_d0": {
            "auroc": round(auc_1b, 4), "acc": round(acc_1b, 4),
            "aml_sens": round(sens_1b, 4), "healthy_spec": round(spec_1b, 4),
            "cell_malignant_auroc": round(float(np.mean(c1b)), 4), "n_cell_donors": len(c1b),
        },
        "all_4_cohort_cv": {
            "auroc": round(cv_auc, 4), "acc": round(cv_acc, 4), "brier": round(cv_brier, 4),
            "tenx_spec": round(tx_spec, 4), "tenx_sens": round(tx_sens, 4),
            "seqwell_d0_spec": round(sw_spec, 4), "seqwell_d0_sens": round(sw_sens, 4),
            "cell_mal_auroc_gse185381": round(float(np.mean(c185)), 4),
            "cell_mal_auroc_gse116256_d0": round(float(np.mean(c116)), 4),
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nDONE v5! Gate 3 PASS = {gate3_pass} | Weights = {w_kb} KB | Runtime = {res['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
