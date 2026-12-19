#!/usr/bin/env python3
"""B6000 Experiment 2 — Full-Scale Unsupervised scVI (batch_key=platform) & Within-Cell Rank-Probit
vs Raw logCP10k for Zero-Shot Cross-Platform Single-Cell Attention-MIL (Seq-Well -> 10x Chromium).

Runs on NVIDIA RTX PRO 6000 Blackwell (102 GB VRAM) across ~80,000+ real primary human bone marrow
single cells spanning TWO platforms:
  - Van Galen et al. (Cell 2019, GSE116256 — Seq-Well): 41 primary aspirates (35 AML + 6 Healthy BM)
  - Oetjen et al. (JCI Insight 2018, GSE120221 — 10x Chromium): 25 healthy adult BM aspirates

Zero-Label Cross-Platform Protocol:
  1. Fit unsupervised `scVI` Negative-Binomial VAE (`batch_key="platform"`, ZERO disease labels!) on
     pooled Seq-Well + 10x raw UMI counts (2,000 shared HVGs) to map both platforms into one shared 32D
     biological latent space.
  2. Train Gated Attention-MIL STRICTLY on Seq-Well GSE116256 AML vs Healthy labels (ZERO 10x labels!).
  3. Measure:
       (a) Donor-grouped 5-fold CV AUROC on GSE116256 (all 41 aspirates),
       (b) Zero-shot specificity on ALL 25 UNSEEN 10x Chromium healthy BM donors (`GSE120221`),
       (c) 5% & 10% Low-Blast MRD Spike-In AUROC (real malignant Seq-Well blasts spiked into healthy BM),
       (d) Zero-cell-label biological attention enrichment (malignant blasts vs T/NK/B bystanders).
"""
from __future__ import annotations

import glob
import gzip
import json
import os
import re
import time
import warnings
warnings.filterwarnings("ignore")

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import scvi
import torch
import torch.nn as nn
from scipy.stats import rankdata, norm
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

BASE = "/scratch/krog5w/mosaic_b6000"
GSE116 = os.path.join(BASE, "data", "gse116256")
GSE120 = os.path.join(BASE, "data", "gse120221")
OUT_JSON = os.path.join(BASE, "results_b6000_scvi_mil.json")
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")


def set_seed(s: int = 0) -> None:
    np.random.seed(s)
    torch.manual_seed(s)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(s)


def cell_rank_probit(X: np.ndarray) -> np.ndarray:
    """Platform-invariant within-cell rank-probit over the selected gene universe."""
    out = np.empty_like(X, dtype=np.float32)
    G = X.shape[1]
    for i in range(X.shape[0]):
        r = rankdata(X[i], method="average") / (G + 1.0)
        out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    return out


def load_all_single_cell(n_hvg: int = 2000, max_cells_sw: int = 1500, max_cells_10x: int = 1500):
    print("Loading GSE116256 (Seq-Well) + GSE120221 (10x Chromium)...", flush=True)
    # 1. GSE116256 Seq-Well
    dem_files = sorted(glob.glob(os.path.join(GSE116, "*dem.txt.gz")))
    anno_files = sorted(glob.glob(os.path.join(GSE116, "*anno.txt.gz")))
    anno_by_key = {}
    for afp in anno_files:
        m = re.match(r"GSM\d+_(.+?)[._]anno\.txt\.gz$", os.path.basename(afp), re.I)
        if m:
            anno_by_key[m.group(1)] = afp

    sw_raw = []
    sw_genes = None
    for dfp in dem_files:
        bn = os.path.basename(dfp)
        if any(k in bn.upper() for k in ("MUTZ", "OCI", "MOLM", "K562", "THP1")):
            continue
        m_key = re.match(r"GSM\d+_(.+?)[._]dem\.txt\.gz$", bn, re.I)
        if not m_key:
            continue
        skey = m_key.group(1)
        afp = anno_by_key.get(skey)
        if not afp:
            continue
        if re.match(r"^AML\d+", skey, re.I):
            donor, is_aml = skey.split("-")[0], 1
        elif re.match(r"^BM\d+", skey, re.I):
            donor, is_aml = skey.split("-")[0].split("_")[0], 0
        else:
            continue
        with gzip.open(dfp, "rt", encoding="utf-8", errors="replace") as f:
            dem = pd.read_csv(f, sep="\t", index_col=0)
        with gzip.open(afp, "rt", encoding="utf-8", errors="replace") as f:
            anno = pd.read_csv(f, sep="\t")
        anno = anno.set_index(anno.columns[0])
        cells = [c for c in dem.columns if c in anno.index]
        if len(cells) < 30:
            continue
        if len(cells) > max_cells_sw:
            cells = list(np.random.RandomState(0).choice(cells, size=max_cells_sw, replace=False))
        dem = dem[cells]
        anno = anno.loc[cells]
        if sw_genes is None:
            sw_genes = list(dem.index.astype(str))
        else:
            dem = dem.reindex(sw_genes, fill_value=0.0)
        cnt = np.maximum(dem.values.T.astype(np.float32), 0.0)
        pr = anno["PredictionRefined"].astype(str).values if "PredictionRefined" in anno.columns else np.full(len(cells), "unknown")
        ct = anno["CellType"].astype(str).values if "CellType" in anno.columns else np.full(len(cells), "unknown")
        mal = np.array([1 if str(s).lower() == "malignant" else (0 if str(s).lower() == "normal" else -1) for s in pr], dtype=np.int8)
        sw_raw.append({"sample_id": skey, "donor_id": donor, "platform": "seq_well", "is_aml": is_aml,
                       "counts": cnt, "malignant": mal, "cell_type": ct})

    # 2. GSE120221 10x Chromium (25 healthy adult BM aspirates)
    mtx_files = sorted(glob.glob(os.path.join(GSE120, "*matrix*.mtx.gz")))
    tenx_raw = []
    tenx_genes_set = None
    for mfp in mtx_files:
        bn = os.path.basename(mfp)
        gfp = mfp.replace("_matrix_", "_genes_").replace(".mtx.gz", ".tsv.gz")
        if not os.path.exists(gfp):
            gsm = bn.split("_")[0]
            cands = glob.glob(os.path.join(GSE120, f"{gsm}*genes*.tsv.gz"))
            if not cands:
                continue
            gfp = cands[0]
        with gzip.open(gfp, "rb") as f:
            gdf = pd.read_csv(f, sep="\t", header=None)
        syms = list(gdf.iloc[:, 1].astype(str).values if gdf.shape[1] >= 2 else gdf.iloc[:, 0].astype(str).values)
        if tenx_genes_set is None:
            tenx_genes_set = set(syms)
        with gzip.open(mfp, "rb") as f:
            M = scipy.io.mmread(f).tocsc()
        n_c = M.shape[1]
        if n_c < 50:
            continue
        if n_c > max_cells_10x:
            sel = np.sort(np.random.RandomState(0).choice(n_c, size=max_cells_10x, replace=False))
            M = M[:, sel]
        sid = bn.replace(".mtx.gz", "")
        donor = sid.split("_")[-1][0] if "_" in sid else sid
        tenx_raw.append({"sample_id": sid, "donor_id": f"10x_{donor}", "platform": "10x_chromium", "is_aml": 0,
                         "M_csc": M, "syms": syms})

    # Select top n_hvg shared genes present in BOTH Seq-Well & 10x Chromium (unsupervised variance on Seq-Well!)
    shared_genes = sorted(set(sw_genes) & tenx_genes_set)
    sw_gpos = {g: i for i, g in enumerate(sw_genes)}
    sh_sw_idx = np.array([sw_gpos[g] for g in shared_genes], dtype=int)

    # Unsupervised variance selection on Seq-Well log1p-CP10k
    sub_sw = np.vstack([
        np.log1p(b["counts"][::max(1, len(b["counts"]) // 80)][:, sh_sw_idx] /
                 np.maximum(b["counts"][::max(1, len(b["counts"]) // 80)].sum(1, keepdims=True), 1.0) * 1e4)
        for b in sw_raw
    ])
    top_local = np.argsort(sub_sw.var(0))[::-1][:min(n_hvg, len(shared_genes))]
    hvg_genes = [shared_genes[i] for i in top_local]
    hvg_sw_idx = sh_sw_idx[top_local]
    hvg_pos = {g: i for i, g in enumerate(hvg_genes)}

    bags = []
    for b in sw_raw:
        cnt = b["counts"][:, hvg_sw_idx].astype(np.float32)
        lib = np.maximum(b["counts"].sum(1, keepdims=True), 1.0)
        lcp = np.log1p(cnt / lib * 1e4).astype(np.float32)
        bags.append({
            "sample_id": b["sample_id"], "donor_id": b["donor_id"], "platform": "seq_well",
            "is_aml": b["is_aml"], "counts": cnt, "log_cp10k": lcp,
            "rank_probit": cell_rank_probit(lcp),
            "malignant": b["malignant"], "cell_type": b["cell_type"],
        })

    for b in tenx_raw:
        M = b["M_csc"]
        lib = np.maximum(np.asarray(M.sum(0)).ravel().astype(np.float32), 1.0)
        r_idx, c_idx, seen = [], [], set()
        for ri, sym in enumerate(b["syms"]):
            j = hvg_pos.get(sym)
            if j is not None and j not in seen:
                r_idx.append(ri); c_idx.append(j); seen.add(j)
        cnt = np.zeros((M.shape[1], len(hvg_genes)), dtype=np.float32)
        cnt[:, c_idx] = M[r_idx, :].toarray().T.astype(np.float32)
        lcp = np.log1p(cnt / lib[:, None] * 1e4).astype(np.float32)
        bags.append({
            "sample_id": b["sample_id"], "donor_id": b["donor_id"], "platform": "10x_chromium",
            "is_aml": 0, "counts": cnt, "log_cp10k": lcp,
            "rank_probit": cell_rank_probit(lcp),
            "malignant": np.zeros(cnt.shape[0], dtype=np.int8),
            "cell_type": np.full(cnt.shape[0], "healthy_10x"),
        })

    n_cells = sum(b["counts"].shape[0] for b in bags)
    print(f"Loaded {len(bags)} aspirates ({sum(b['platform']=='seq_well' for b in bags)} Seq-Well, "
          f"{sum(b['platform']=='10x_chromium' for b in bags)} 10x Chromium), {n_cells:,} total cells x {len(hvg_genes)} HVGs!",
          flush=True)
    return bags, hvg_genes


class GatedAttentionMIL(nn.Module):
    def __init__(self, d_in: int, d_hid: int = 128, d_attn: int = 64, dropout: float = 0.35):
        super().__init__()
        self.inst = nn.Sequential(nn.Linear(d_in, d_hid), nn.LayerNorm(d_hid), nn.GELU(), nn.Dropout(dropout))
        self.attn_V = nn.Linear(d_hid, d_attn)
        self.attn_U = nn.Linear(d_hid, d_attn)
        self.attn_w = nn.Linear(d_attn, 1)
        self.cls = nn.Sequential(nn.Dropout(dropout * 0.5), nn.Linear(d_hid, 1))

    def forward(self, x: torch.Tensor):
        h = self.inst(x)
        a = torch.softmax(self.attn_w(torch.tanh(self.attn_V(h)) * torch.sigmoid(self.attn_U(h))).squeeze(-1), dim=0)
        z = torch.sum(a.unsqueeze(-1) * h, dim=0)
        return self.cls(z).squeeze(-1), a


def train_mil(X_bags: list[np.ndarray], y: np.ndarray, epochs: int = 50, max_sub: int = 512, seed: int = 0):
    set_seed(seed)
    all_c = np.vstack([x[::max(1, len(x) // 100)] for x in X_bags])
    sc = StandardScaler().fit(all_c)
    bags_t = [torch.from_numpy(np.clip(sc.transform(x), -5.0, 5.0).astype(np.float32)).to(DEVICE) for x in X_bags]
    y_t = torch.from_numpy(y.astype(np.float32)).to(DEVICE)

    net = GatedAttentionMIL(bags_t[0].shape[1]).to(DEVICE)
    opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=2e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    pos_w = torch.tensor((len(y) - y.sum()) / max(y.sum(), 1.0), dtype=torch.float32, device=DEVICE)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_w)
    rng = np.random.RandomState(seed)

    net.train()
    for _ in range(epochs):
        order = rng.permutation(len(bags_t))
        opt.zero_grad()
        acc = 0
        for pos, i in enumerate(order):
            bag = bags_t[i]
            if bag.shape[0] > max_sub:
                bag = bag[torch.randperm(bag.shape[0], device=DEVICE)[:max_sub]]
            logit, _ = net(bag)
            (loss_fn(logit.reshape(1), y_t[i].reshape(1)) / 8.0).backward()
            acc += 1
            if acc == 8 or pos == len(order) - 1:
                torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
                opt.zero_grad()
                acc = 0
        sched.step()
    net.eval()
    return net, sc


@torch.no_grad()
def pred_mil(net, sc, X: np.ndarray):
    xb = torch.from_numpy(np.clip(sc.transform(X), -5.0, 5.0).astype(np.float32)).to(DEVICE)
    logit, attn = net(xb)
    return float(torch.sigmoid(logit).cpu().item()), attn.cpu().numpy()


def main():
    t0 = time.time()
    print(f"=== B6000 SCVI CROSS-PLATFORM ATTENTION-MIL ({torch.cuda.get_device_name(0)}) ===", flush=True)
    bags, hvg_genes = load_all_single_cell(n_hvg=2000, max_cells_sw=1500, max_cells_10x=1500)

    # Fit UNSUPERVISED scVI Negative-Binomial VAE (batch_key="platform", ZERO disease labels!)
    print("Training unsupervised scVI (batch_key='platform', n_latent=32, 2 layers x 256) on B6000...", flush=True)
    X_cnt_all = sp.csr_matrix(np.vstack([b["counts"] for b in bags]))
    plat_obs = np.concatenate([np.full(b["counts"].shape[0], b["platform"]) for b in bags])
    adata = ad.AnnData(X=X_cnt_all, obs=pd.DataFrame({"platform": plat_obs}))
    scvi.settings.seed = 0
    scvi.model.SCVI.setup_anndata(adata, batch_key="platform")
    vae = scvi.model.SCVI(adata, n_layers=2, n_hidden=256, n_latent=32, gene_likelihood="nb")
    vae.train(max_epochs=60, batch_size=1024, accelerator="gpu", devices=1, enable_progress_bar=False)
    Z_scvi = vae.get_latent_representation().astype(np.float32)
    print(f"scVI trained! Latent matrix shape: {Z_scvi.shape} ({time.time()-t0:.1f}s)", flush=True)

    # Slice scVI latent embeddings back into each bag
    off = 0
    for b in bags:
        nc = b["counts"].shape[0]
        b["scvi_32d"] = Z_scvi[off:off + nc]
        off += nc

    sw_bags = [b for b in bags if b["platform"] == "seq_well"]
    tenx_bags = [b for b in bags if b["platform"] == "10x_chromium"]
    y_sw = np.array([b["is_aml"] for b in sw_bags], dtype=int)
    don_sw = np.array([b["donor_id"] for b in sw_bags])

    results = {}
    for rep_key in ("log_cp10k", "rank_probit", "scvi_32d"):
        print(f"\n--- Evaluating representation: {rep_key} ---", flush=True)
        # 1. Donor-grouped 5-fold CV on GSE116256 (Seq-Well) + biological attention check
        sgkf = StratifiedGroupKFold(n_splits=5)
        oof = np.zeros(len(sw_bags))
        attn_aucs, attn_ratios = [], []
        for fold, (tri, tei) in enumerate(sgkf.split(np.zeros(len(sw_bags)), y_sw, don_sw)):
            nets = [train_mil([sw_bags[i][rep_key] for i in tri], y_sw[tri], epochs=50, max_sub=512, seed=fold * 10 + s) for s in range(3)]
            for i in tei:
                ps, ats = [], []
                for n, s in nets:
                    p, a = pred_mil(n, s, sw_bags[i][rep_key])
                    ps.append(p); ats.append(a)
                oof[i] = float(np.mean(ps))
                if sw_bags[i]["is_aml"] == 1:
                    mal = sw_bags[i]["malignant"]
                    v = mal >= 0
                    if v.sum() >= 30 and (mal[v] == 1).sum() >= 10 and (mal[v] == 0).sum() >= 10:
                        am = np.mean(ats, axis=0)
                        attn_aucs.append(float(roc_auc_score(mal[v], am[v])))
                        byst = np.array([any(k in str(ct) for k in ("T", "CTL", "NK", "B", "Plasma")) and ("like" not in str(ct))
                                         for ct in sw_bags[i]["cell_type"]])
                        if byst.sum() >= 5:
                            attn_ratios.append(float(am[mal == 1].mean() / max(am[byst].mean(), 1e-8)))

        # 2. TRUE ZERO-SHOT CROSS-PLATFORM TEST: Train on Seq-Well ONLY -> test ALL 25 UNSEEN 10x Healthy BM!
        full_nets = [train_mil([b[rep_key] for b in sw_bags], y_sw, epochs=50, max_sub=512, seed=s) for s in range(5)]
        p_10x = [float(np.mean([pred_mil(n, s, b[rep_key])[0] for n, s in full_nets])) for b in tenx_bags]
        spec_10x = float(np.mean([p < 0.5 for p in p_10x]))

        # 3. Cross-Platform 10% MRD Spike-In (real Seq-Well AML blasts spiked at 10% into UNSEEN 10x Healthy BM!)
        aml_sw = [b for b in sw_bags if b["is_aml"] == 1 and (b["malignant"] == 1).sum() >= 50]
        p_mix_10, y_mix_10 = [], []
        rng = np.random.RandomState(0)
        for tb in tenx_bags[:12]:
            hc = tb[rep_key]
            # 2 pure 10x healthy bags
            for _ in range(2):
                sub = hc[rng.choice(len(hc), size=500, replace=True)]
                p_mix_10.append(float(np.mean([pred_mil(n, s, sub)[0] for n, s in full_nets])))
                y_mix_10.append(0)
            # 2 10%-blast cross-platform spike-in bags
            for _ in range(2):
                ab = aml_sw[rng.randint(0, len(aml_sw))]
                mc = ab[rep_key][ab["malignant"] == 1]
                mix = np.vstack([hc[rng.choice(len(hc), size=450, replace=True)],
                                 mc[rng.choice(len(mc), size=50, replace=True)]])
                p_mix_10.append(float(np.mean([pred_mil(n, s, mix)[0] for n, s in full_nets])))
                y_mix_10.append(1)

        rec = {
            "gse116256_donor_cv_auroc": round(float(roc_auc_score(y_sw, oof)), 4),
            "gse116256_donor_cv_auprc": round(float(average_precision_score(y_sw, oof)), 4),
            "gse116256_donor_cv_brier": round(float(brier_score_loss(y_sw, oof)), 4),
            "zero_cell_label_malignant_auroc": round(float(np.mean(attn_aucs)), 4) if attn_aucs else None,
            "blast_vs_bystander_attn_ratio": round(float(np.mean(attn_ratios)), 2) if attn_ratios else None,
            "zero_shot_10x_healthy_specificity_at_0.5": round(spec_10x, 4),
            "zero_shot_10x_healthy_mean_p_aml": round(float(np.mean(p_10x)), 4),
            "cross_platform_10pct_mrd_auroc": round(float(roc_auc_score(y_mix_10, p_mix_10)), 4),
        }
        results[rep_key] = rec
        print(f"  {rep_key:12s} | SeqWell CV AUROC={rec['gse116256_donor_cv_auroc']:.4f} | "
              f"Zero-Shot 10x Spec={rec['zero_shot_10x_healthy_specificity_at_0.5']:.2%} (p_AML={rec['zero_shot_10x_healthy_mean_p_aml']:.3f}) | "
              f"10% MRD 10x AUROC={rec['cross_platform_10pct_mrd_auroc']:.4f} | Blast/Byst={rec['blast_vs_bystander_attn_ratio']}x",
              flush=True)

    out = {
        "gpu": torch.cuda.get_device_name(0),
        "seconds": round(time.time() - t0, 1),
        "n_seqwell_aspirates": len(sw_bags),
        "n_10x_healthy_aspirates": len(tenx_bags),
        "n_total_cells": sum(b["counts"].shape[0] for b in bags),
        "n_hvg": len(hvg_genes),
        "results": results,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE! Saved {OUT_JSON} in {out['seconds']}s", flush=True)


if __name__ == "__main__":
    main()
