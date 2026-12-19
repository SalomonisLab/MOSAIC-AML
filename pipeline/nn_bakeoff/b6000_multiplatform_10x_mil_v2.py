#!/usr/bin/env python3
"""MOSAIC-AML Improvement #4 v2 (CCHMC Blackwell RTX PRO 6000):
Domain-Adversarial Bio-Anchored Dual-Head (Gated-Attention + Top-5% Instance) MIL.

Key upgrades over v1 (which already beat Pseudobulk on every zero-shot metric:
GSE235857 0.778 vs 0.667, Oetjen 10x Healthy Spec 72% vs 44%, 10% MRD 0.698 vs 0.616):
  1. Pure Curated Cross-Platform Hematopoiesis + AML Gene Panel (~190 shared genes) +
     16 Per-Cell Biological Module Contrast Features (eliminates Seq-Well-specific HVG
     chemistry drift across 10x v2, 10x v3, and Seq-Well!).
  2. Cohort/Platform-Adversarial Gradient Reversal Layer (GRL) on cell embeddings so the
     encoder explicitly strips lab/chemistry/platform batch effects while preserving blast biology.
  3. Dual-Head MIL Pooling: 0.5 * Gated-Attention + 0.5 * Top-5% Instance Pooling —
     healthy marrow has <1.5% normal HSCs so Top-5% stays low, whereas 10% MRD bags
     fill the Top-5% with pure AML blasts!
  4. Strict Leave-Cohort-Out Zero-Shot Benchmarks:
     - Eval 1A: Train GSE185381 (10x) + GSE116256 (Seq-Well) -> Zero-shot test on UNSEEN
       GSE235857 (6 10x AML + 6 10x Healthy) + UNSEEN GSE120221 (25 10x Healthy BM) + 10% MRD!
     - Eval 1B: Train GSE185381 + GSE235857 + GSE120221 (10x ONLY!) -> Zero-shot test on
       UNSEEN Seq-Well GSE116256 (35 AML + 4 Healthy)!
     - Eval 2: All-4-Cohort Donor-Grouped 5-Fold CV + Unsupervised Malignant-Cell Attention
       AUROC + Pure-NumPy Production Weights Export (<200 KB!).
"""
from __future__ import annotations

import csv
import glob
import gzip
import json
import os
import re
import time
import warnings
from collections import defaultdict

import numpy as np
import scipy.io
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

import torch
import torch.nn as nn
import torch.nn.functional as F

warnings.filterwarnings("ignore")

ROOT = "/scratch/krog5w/mosaic_b6000"
DATA = os.path.join(ROOT, "data")
OUT_JSON = os.path.join(ROOT, "results_b6000_multiplatform_10x_mil_v2.json")
OUT_NPZ = os.path.join(ROOT, "b6000_multiplatform_mil_v2_weights.npz")

MAX_CELLS_PER_BAG = 1500
SEEDS = [42, 137, 2026]

# Curated biological modules (computed per-cell in log1p(CP10k) L2 space)
CELL_MODULES = {
    "hsc_lsc": ["CD34", "SPINK2", "PROM1", "HLF", "CRHBP", "AVP", "MLLT3", "MECOM", "MSI2", "NPR3", "HOPX", "GATA2", "ERG", "FLI1"],
    "hox_leuk": ["HOXA9", "HOXA10", "HOXA5", "HOXA7", "HOXB4", "HOXB6", "MEIS1", "PBX3", "SOX4", "DNMT3B", "CDK6", "LAPTM4B", "BAALC", "MN1", "WT1"],
    "myeloblast": ["MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "PRG2", "CLC", "SRGN", "KIT", "FLT3", "CD38", "CLEC12A", "IL3RA", "CD99", "MYB", "CEBPA"],
    "monocyte": ["CD14", "LYZ", "VCAN", "FCN1", "MAFB", "CSF1R", "CD68", "CD163", "FCGR3A", "MS4A7", "LST1", "S100A8", "S100A9", "S100A12", "TYROBP", "FCER1G", "AIF1"],
    "mature_neut": ["FCGR3B", "CXCR2", "CSF3R", "MMP8", "MMP9", "LTF", "LCN2", "CAMP", "DEFA3", "DEFA4", "NAMPT", "PROK2", "SELL", "GFI1", "CEBPE"],
    "dc_mhc2": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "CD1C", "FCER1A", "CLEC10A", "IRF8", "TCF4", "LILRA4", "CLEC4C"],
    "erythroid": ["HBA1", "HBA2", "HBB", "HBD", "ALAS2", "GYPA", "GYPB", "KLF1", "GATA1", "AHSP", "CA1", "CA2", "SLC4A1", "TFRC", "ANK1", "EPB42", "BLVRB", "PRDX2"],
    "megakaryo": ["PF4", "PPBP", "ITGA2B", "GP9", "GP1BA", "TUBB1", "MPL", "VWF", "CLU", "TREML1"],
    "t_cell": ["CD3D", "CD3E", "CD3G", "CD2", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "TCF7", "LEF1", "TRAC", "TRBC1", "TRBC2", "CD7"],
    "nk_cell": ["NKG7", "GNLY", "KLRD1", "KLRB1", "KLRF1", "PRF1", "GZMA", "GZMH", "GZMK", "GZMB", "NCAM1", "XCL1", "XCL2", "CCL5"],
    "b_cell": ["MS4A1", "CD79A", "CD79B", "CD19", "PAX5", "VPREB1", "VPREB3", "DNTT", "RAG1", "RAG2", "TCL1A", "BANK1", "IGHD", "IGHM"],
    "plasma": ["MZB1", "JCHAIN", "SDC1", "XBP1", "DERL3", "SSR4"],
    "prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "TYMS", "MCM2", "MCM4", "BIRC5", "NUSAP1", "HMGB2", "STMN1", "TUBA1B", "TUBB"],
    "apoptosis_aml": ["BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "BAK1", "PMAIP1", "BBC3", "TP53", "MDM2", "CDKN1A", "MYC", "NPM1", "RUNX1", "CBFB", "PML", "RARA"],
    "inflam_ifn": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF1", "NFKBIA", "TNF", "IL1B", "CXCL8", "CCL3", "CCL4", "FOS", "JUN", "JUNB", "EGR1", "DUSP1", "ZFP36", "IER2"],
}

ALL_CURATED_GENES = list(dict.fromkeys([g for gs in CELL_MODULES.values() for g in gs] + [
    "LGALS1", "LGALS3", "ANXA1", "ANXA2", "VIM", "PSAP", "CTSS", "CTSB",
    "EMP1", "ARHGAP22", "CPXM1", "MMRN1", "DPYSL3", "ZBTB46", "NYNRIN", "HAVCR2", "CD96",
]))


def _normalize_cells_and_modules(X_counts: np.ndarray, mod_indices: list[list[int]]) -> np.ndarray:
    """Platform-invariant per-cell features:
       [L2-normalized log1p(CP10k) on curated genes] + [15 module means + 3 blast-vs-normal contrasts].
    """
    X = np.clip(np.asarray(X_counts, dtype=np.float32), 0.0, None)
    totals = X.sum(axis=1, keepdims=True)
    X_log = np.log1p(X / np.maximum(totals, 1.0) * 1e4)
    norms = np.linalg.norm(X_log, axis=1, keepdims=True)
    X_l2 = X_log / np.maximum(norms, 1e-6)

    mods = []
    for idxs in mod_indices:
        if idxs:
            mods.append(X_l2[:, idxs].mean(axis=1, keepdims=True))
        else:
            mods.append(np.zeros((X_l2.shape[0], 1), dtype=np.float32))
    M = np.concatenate(mods, axis=1)  # (N, 15)
    # 3 key biological contrasts per cell:
    # 0: max(hsc_lsc, hox_leuk, myeloblast) - max(t_cell, nk_cell, b_cell, erythroid, mature_neut)
    blast_max = np.maximum.reduce([M[:, 0], M[:, 1], M[:, 2]])
    mature_max = np.maximum.reduce([M[:, 4], M[:, 6], M[:, 8], M[:, 9], M[:, 10]])
    c_blast_vs_mature = (blast_max - mature_max)[:, None]
    # 1: hox_leuk + myeloblast - mature_neut
    c_leuk_vs_neut = (0.5 * (M[:, 1] + M[:, 2]) - M[:, 4])[:, None]
    # 2: blast_prolif interaction
    c_blast_prolif = (blast_max * M[:, 12])[:, None]
    return np.concatenate([X_l2, M * 3.0, c_blast_vs_mature * 3.0, c_leuk_vs_neut * 3.0, c_blast_prolif * 3.0], axis=1).astype(np.float32)


def _subsample_bag(X: np.ndarray, mal: np.ndarray | None, max_cells: int, rng: np.random.Generator):
    if X.shape[0] <= max_cells:
        return X, mal
    idx = rng.choice(X.shape[0], size=max_cells, replace=False)
    idx.sort()
    return X[idx], (mal[idx] if mal is not None else None)


def _gene_sets():
    def _g185():
        f0 = sorted(glob.glob(os.path.join(DATA, "gse185381", "mtx", "*features.tsv.gz")))[0]
        s = set()
        with gzip.open(f0, "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2] != "Gene Expression":
                    continue
                s.add((p[1] if len(p) >= 2 else p[0]).strip())
        return s

    def _g235():
        f0 = sorted(glob.glob(os.path.join(DATA, "gse235857", "*expression_counts.csv.gz")))[0]
        s = set()
        with gzip.open(f0, "rt") as fh:
            fh.readline()
            for line in fh:
                g = line.split(",", 1)[0].strip().strip('"')
                if g:
                    s.add(g)
        return s

    def _g120():
        f0 = sorted(glob.glob(os.path.join(DATA, "gse120221", "**", "*genes*.tsv.gz"), recursive=True))[0]
        s = set()
        with gzip.open(f0, "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                s.add((p[1] if len(p) >= 2 else p[0]).strip())
        return s

    def _g116():
        f0 = sorted(glob.glob(os.path.join(DATA, "gse116256", "*.dem.txt.gz")))[0]
        s = set()
        with gzip.open(f0, "rt") as fh:
            fh.readline()
            for line in fh:
                g = line.split("\t", 1)[0].strip()
                if g:
                    s.add(g)
        return s

    return _g185() & _g235() & _g120() & _g116()


def load_all_cohorts(panel_genes: list[str], mod_indices: list[list[int]]):
    rng = np.random.default_rng(42)
    g2i = {g: i for i, g in enumerate(panel_genes)}
    G = len(panel_genes)

    # 1. GSE185381 (10x Chromium: 42 AML + 10 Control donors)
    b185 = []
    donor_chunks, donor_mal, donor_label = defaultdict(list), defaultdict(list), {}
    for mf in sorted(glob.glob(os.path.join(DATA, "gse185381", "mtx", "*matrix.mtx.gz"))):
        prefix = mf[:-len("matrix.mtx.gz")]
        bf, ff, metaf = prefix + "barcodes.tsv.gz", prefix + "features.tsv.gz", prefix + "metadata.csv.gz"
        if not (os.path.exists(bf) and os.path.exists(ff) and os.path.exists(metaf)):
            continue
        bc_info = {}
        with gzip.open(metaf, "rt") as fh:
            for row in csv.DictReader(fh):
                a = (row.get("aml") or "").strip()
                if a not in ("AML", "Control"):
                    continue
                bc = (row.get("cell") or "").strip().split(":")[-1].split("-")[0]
                d = (row.get("samples") or "").strip()
                if d:
                    bc_info[bc] = (d, 1 if a == "AML" else 0, 1 if (row.get("malignant") or "").strip().lower() == "malignant" else 0)
        if not bc_info:
            continue
        with gzip.open(bf, "rt") as fh:
            bcs = [line.strip().split("-")[0] for line in fh]
        keep_cols, col_meta = [], []
        for ci, bc in enumerate(bcs):
            if bc in bc_info:
                keep_cols.append(ci)
                col_meta.append(bc_info[bc])
        if not keep_cols:
            continue
        row_to_p = {}
        with gzip.open(ff, "rt") as fh:
            for ri, line in enumerate(fh):
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2] != "Gene Expression":
                    continue
                pi = g2i.get((p[1] if len(p) >= 2 else p[0]).strip())
                if pi is not None and pi not in row_to_p.values():
                    row_to_p[ri] = pi
        mat = scipy.io.mmread(mf).tocsc()[:, keep_cols].tocsr()
        krows = sorted(row_to_p.keys())
        pcols = [row_to_p[r] for r in krows]
        sub = mat[krows, :].toarray().T
        Xf = np.zeros((sub.shape[0], G), dtype=np.float32)
        Xf[:, pcols] = sub
        by_d = defaultdict(list)
        for li, (d, y, mf_) in enumerate(col_meta):
            by_d[d].append((li, y, mf_))
        for d, items in by_d.items():
            donor_chunks[d].append(Xf[[t[0] for t in items]])
            donor_mal[d].append(np.array([t[2] for t in items], dtype=np.int8))
            donor_label[d] = items[0][1]
    for d in sorted(donor_chunks.keys()):
        X = np.concatenate(donor_chunks[d], axis=0)
        mal = np.concatenate(donor_mal[d], axis=0)
        if X.shape[0] < 50:
            continue
        X, mal = _subsample_bag(X, mal, MAX_CELLS_PER_BAG, rng)
        b185.append({"bag_id": f"GSE185381::{d}", "donor": f"GSE185381::{d}", "cohort": "GSE185381", "platform": "10x",
                     "y": int(donor_label[d]), "X": _normalize_cells_and_modules(X, mod_indices), "mal": mal})

    # 2. GSE235857 (Unseen 10x Chromium: 6 AML + 6 Healthy)
    b235 = []
    for f in sorted(glob.glob(os.path.join(DATA, "gse235857", "*expression_counts.csv.gz"))):
        sample = os.path.basename(f).replace("_expression_counts.csv.gz", "")
        is_aml = 1 if sample.upper().startswith("AML") else 0
        donor = "AML3" if sample.upper() in ("AML3", "AML3B") else sample
        with gzip.open(f, "rt") as fh:
            n_cells = len(fh.readline().rstrip("\n").split(",")) - 1
            X = np.zeros((n_cells, G), dtype=np.float32)
            seen = set()
            for line in fh:
                c = line.find(",")
                if c <= 0:
                    continue
                pi = g2i.get(line[:c].strip().strip('"'))
                if pi is None or pi in seen:
                    continue
                seen.add(pi)
                vals = np.fromstring(line[c + 1:], sep=",", dtype=np.float32)
                if len(vals) == n_cells:
                    X[:, pi] = vals
        if X.shape[0] < 50:
            continue
        X, _ = _subsample_bag(X, None, MAX_CELLS_PER_BAG, rng)
        b235.append({"bag_id": f"GSE235857::{sample}", "donor": f"GSE235857::{donor}", "cohort": "GSE235857", "platform": "10x",
                     "y": is_aml, "X": _normalize_cells_and_modules(X, mod_indices), "mal": None})

    # 3. GSE120221 (Oetjen 25 unseen 10x Healthy BM donors)
    b120 = []
    for mf in sorted(glob.glob(os.path.join(DATA, "gse120221", "**", "*matrix*.mtx.gz"), recursive=True)):
        d = os.path.dirname(mf)
        gfs = glob.glob(os.path.join(d, "*genes*.tsv.gz")) or glob.glob(os.path.join(d, "*features*.tsv.gz"))
        if not gfs:
            continue
        bn = os.path.basename(mf)
        donor = os.path.basename(d) if os.path.basename(d) != "gse120221" else bn.split("_matrix")[0]
        row_to_p = {}
        with gzip.open(gfs[0], "rt") as fh:
            for ri, line in enumerate(fh):
                p = line.rstrip("\n").split("\t")
                pi = g2i.get((p[1] if len(p) >= 2 else p[0]).strip())
                if pi is not None and pi not in row_to_p.values():
                    row_to_p[ri] = pi
        mat = scipy.io.mmread(mf).tocsr()
        nc = mat.shape[1]
        if nc < 50:
            continue
        cidx = np.sort(rng.choice(nc, size=MAX_CELLS_PER_BAG, replace=False)) if nc > MAX_CELLS_PER_BAG else np.arange(nc)
        krows = sorted(row_to_p.keys())
        pcols = [row_to_p[r] for r in krows]
        sub = mat[krows, :][:, cidx].toarray().T
        X = np.zeros((len(cidx), G), dtype=np.float32)
        X[:, pcols] = sub
        md = re.search(r"matrix_([A-Za-z]+)", bn)
        dgrp = f"GSE120221::{md.group(1)}" if md else f"GSE120221::{donor}"
        b120.append({"bag_id": f"GSE120221::{donor}", "donor": dgrp, "cohort": "GSE120221", "platform": "10x",
                     "y": 0, "X": _normalize_cells_and_modules(X, mod_indices), "mal": np.zeros(X.shape[0], dtype=np.int8)})

    # 4. GSE116256 (van Galen Seq-Well: 35 AML + 4 unsorted Healthy BM)
    b116 = []
    for f in sorted(glob.glob(os.path.join(DATA, "gse116256", "*.dem.txt.gz"))):
        bn = os.path.basename(f)
        if any(cl in bn.upper() for cl in ("MUTZ", "OCI-AML", "OCI_AML")):
            continue
        is_bm, is_aml = "_BM" in bn.upper(), "_AML" in bn.upper()
        if not (is_bm or is_aml) or (is_bm and "34P" in bn.upper()):
            continue
        m = re.search(r"_(AML\d+[A-Z]?|BM\d+)", bn)
        donor_core = m.group(1) if m else bn.split(".")[0]
        anno_f = f.replace(".dem.txt.gz", ".anno.txt.gz")
        mal_map = {}
        if os.path.exists(anno_f):
            with gzip.open(anno_f, "rt") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    cid = (row.get("Cell") or "").strip()
                    p = (row.get("PredictionRF2") or "").strip().lower()
                    if p in ("malignant", "normal"):
                        mal_map[cid] = 1 if p == "malignant" else 0
        with gzip.open(f, "rt") as fh:
            cids = fh.readline().rstrip("\n").split("\t")[1:]
            nc = len(cids)
            X = np.zeros((nc, G), dtype=np.float32)
            seen = set()
            for line in fh:
                t = line.find("\t")
                if t <= 0:
                    continue
                pi = g2i.get(line[:t].strip())
                if pi is None or pi in seen:
                    continue
                seen.add(pi)
                vals = np.fromstring(line[t + 1:], sep="\t", dtype=np.float32)
                if len(vals) == nc:
                    X[:, pi] = vals
        if nc < 40:
            continue
        mal = np.array([mal_map.get(c, -1) for c in cids], dtype=np.int8) if mal_map else None
        X, mal = _subsample_bag(X, mal, MAX_CELLS_PER_BAG, rng)
        b116.append({"bag_id": f"GSE116256::{bn.replace('.dem.txt.gz', '')}", "donor": f"GSE116256::{donor_core}",
                     "cohort": "GSE116256", "platform": "seqwell", "y": 1 if is_aml else 0,
                     "X": _normalize_cells_and_modules(X, mod_indices), "mal": mal})

    return b185, b235, b120, b116


class GradReverse(torch.autograd.Function):
    @staticmethod
    def forward(ctx, x, lam):
        ctx.lam = lam
        return x.view_as(x)

    @staticmethod
    def backward(ctx, grad_output):
        return -ctx.lam * grad_output, None


class DualHeadGRLMIL(nn.Module):
    """Domain-Adversarial Dual-Head (Gated-Attention + Top-5% Instance) MIL.
    Pure-NumPy inference exportable (~120 KB for 3 seeds!)."""
    def __init__(self, d_in: int, n_domains: int, d_hid: int = 48, d_attn: int = 24, dropout: float = 0.25):
        super().__init__()
        self.enc_w = nn.Linear(d_in, d_hid)
        self.enc_ln = nn.LayerNorm(d_hid)
        self.attn_v = nn.Linear(d_hid, d_attn)
        self.attn_u = nn.Linear(d_hid, d_attn)
        self.attn_w = nn.Linear(d_attn, 1)
        self.head_bag = nn.Linear(d_hid, 1)
        self.head_inst = nn.Linear(d_hid, 1)  # per-cell blast score for Top-5% pooling!
        self.domain_head = nn.Linear(d_hid, max(n_domains, 2))
        self.drop = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor, grl_lam: float = 0.0):
        h = F.gelu(self.enc_ln(self.enc_w(self.drop(x))))
        a_raw = self.attn_w(torch.tanh(self.attn_v(h)) * torch.sigmoid(self.attn_u(h))).squeeze(-1)
        a = torch.softmax(a_raw, dim=0)
        z = torch.sum(a.unsqueeze(-1) * h, dim=0)
        logit_attn = self.head_bag(self.drop(z)).squeeze(-1)

        inst_logits = self.head_inst(self.drop(h)).squeeze(-1)
        k = max(5, int(round(0.05 * h.shape[0])))
        topk_vals, _ = torch.topk(inst_logits, k=min(k, h.shape[0]))
        logit_topk = topk_vals.mean()

        logit = 0.5 * logit_attn + 0.5 * logit_topk

        dom_logits = None
        if grl_lam > 0.0:
            h_rev = GradReverse.apply(h.mean(dim=0, keepdim=True), grl_lam)
            dom_logits = self.domain_head(h_rev)
        return logit, logit_attn, logit_topk, a, inst_logits, dom_logits

    def export_numpy(self) -> dict[str, np.ndarray]:
        return {
            "enc_w": self.enc_w.weight.detach().cpu().numpy().astype(np.float32),
            "enc_b": self.enc_w.bias.detach().cpu().numpy().astype(np.float32),
            "ln_w": self.enc_ln.weight.detach().cpu().numpy().astype(np.float32),
            "ln_b": self.enc_ln.bias.detach().cpu().numpy().astype(np.float32),
            "attn_v_w": self.attn_v.weight.detach().cpu().numpy().astype(np.float32),
            "attn_v_b": self.attn_v.bias.detach().cpu().numpy().astype(np.float32),
            "attn_u_w": self.attn_u.weight.detach().cpu().numpy().astype(np.float32),
            "attn_u_b": self.attn_u.bias.detach().cpu().numpy().astype(np.float32),
            "attn_w_w": self.attn_w.weight.detach().cpu().numpy().astype(np.float32),
            "attn_w_b": self.attn_w.bias.detach().cpu().numpy().astype(np.float32),
            "head_bag_w": self.head_bag.weight.detach().cpu().numpy().astype(np.float32),
            "head_bag_b": self.head_bag.bias.detach().cpu().numpy().astype(np.float32),
            "head_inst_w": self.head_inst.weight.detach().cpu().numpy().astype(np.float32),
            "head_inst_b": self.head_inst.bias.detach().cpu().numpy().astype(np.float32),
        }


def numpy_dual_mil_predict(w: dict[str, np.ndarray], X: np.ndarray):
    x = X.astype(np.float32)
    z = x @ w["enc_w"].T + w["enc_b"]
    z_ln = (z - z.mean(axis=-1, keepdims=True)) / np.sqrt(z.var(axis=-1, keepdims=True) + 1e-5) * w["ln_w"] + w["ln_b"]
    h = 0.5 * z_ln * (1.0 + np.tanh(np.sqrt(2.0 / np.pi) * (z_ln + 0.044715 * (z_ln ** 3))))
    v = np.tanh(h @ w["attn_v_w"].T + w["attn_v_b"])
    u = expit(h @ w["attn_u_w"].T + w["attn_u_b"])
    a_raw = ((v * u) @ w["attn_w_w"].T + w["attn_w_b"]).reshape(-1)
    a_raw = a_raw - np.max(a_raw)
    a = np.exp(a_raw)
    a = a / np.sum(a)
    pooled = (a[:, None] * h).sum(axis=0)
    logit_attn = float(np.dot(pooled, w["head_bag_w"].reshape(-1)) + w["head_bag_b"].reshape(-1)[0])
    inst_logits = (h @ w["head_inst_w"].T + w["head_inst_b"]).reshape(-1)
    k = max(5, int(round(0.05 * len(inst_logits))))
    k = min(k, len(inst_logits))
    logit_topk = float(np.partition(inst_logits, -k)[-k:].mean())
    return 0.5 * logit_attn + 0.5 * logit_topk, a, inst_logits


def fit_dual_mil(train_bags: list[dict], device: torch.device, seeds=SEEDS, epochs: int = 42, grl_weight: float = 0.35):
    # Balance standardization across healthy and AML means so skewed cohorts don't bias mu!
    proto_a = np.stack([b["X"].mean(axis=0) for b in train_bags if b["y"] == 1], axis=0)
    proto_c = np.stack([b["X"].mean(axis=0) for b in train_bags if b["y"] == 0], axis=0)
    mu = (0.5 * proto_a.mean(axis=0) + 0.5 * proto_c.mean(axis=0)).astype(np.float32)
    proto_all = np.vstack([proto_a, proto_c])
    sd = np.maximum(proto_all.std(axis=0), 0.03).astype(np.float32)

    X_tr_t = [torch.tensor(np.clip((b["X"] - mu) / sd, -5.0, 5.0), dtype=torch.float32, device=device) for b in train_bags]
    y_tr = np.array([b["y"] for b in train_bags], dtype=np.float32)

    cohorts = sorted(set(b["cohort"] for b in train_bags))
    c2i = {c: i for i, c in enumerate(cohorts)}
    dom_tr = np.array([c2i[b["cohort"]] for b in train_bags], dtype=np.int64)

    strata = [(b["platform"], b["y"]) for b in train_bags]
    sc = defaultdict(int)
    for s in strata:
        sc[s] += 1
    w_bag = np.clip(np.array([len(train_bags) / (len(sc) * sc[s]) for s in strata], dtype=np.float32), 0.3, 4.0)

    aml_by_p, ctrl_by_p = defaultdict(list), defaultdict(list)
    for i, b in enumerate(train_bags):
        (aml_by_p if b["y"] == 1 else ctrl_by_p)[b["platform"]].append(i)

    d_in = train_bags[0]["X"].shape[1]
    models = []
    for seed in seeds:
        torch.manual_seed(seed)
        np.random.seed(seed)
        rng = np.random.default_rng(seed)
        model = DualHeadGRLMIL(d_in=d_in, n_domains=len(cohorts), d_hid=48, d_attn=24, dropout=0.25).to(device)
        opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=3e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs, eta_min=1e-4)

        model.train()
        for ep in range(epochs):
            grl_lam = grl_weight * min(1.0, (ep + 1) / 15.0) if len(cohorts) >= 2 else 0.0
            order = rng.permutation(len(train_bags))
            opt.zero_grad()
            loss_acc = 0.0
            n_step = 0
            for idx in order:
                xb = X_tr_t[idx]
                if xb.shape[0] > 450:
                    k = int(rng.integers(320, min(xb.shape[0], 950) + 1))
                    xb = xb[torch.randperm(xb.shape[0], device=device)[:k]]
                logit, l_attn, l_topk, a, _, dom_logits = model(xb, grl_lam=grl_lam)
                yt = torch.tensor(y_tr[idx], dtype=torch.float32, device=device)
                bw = float(w_bag[idx])
                # Train both heads + combined logit so both attention and top-5% stay calibrated!
                l_cls = (
                    0.5 * F.binary_cross_entropy_with_logits(logit, yt)
                    + 0.25 * F.binary_cross_entropy_with_logits(l_attn, yt)
                    + 0.25 * F.binary_cross_entropy_with_logits(l_topk, yt)
                ) * bw
                if dom_logits is not None:
                    dt = torch.tensor([dom_tr[idx]], dtype=torch.long, device=device)
                    l_cls = l_cls + 0.15 * F.cross_entropy(dom_logits, dt)
                loss_acc = loss_acc + l_cls
                n_step += 1
                if n_step % 8 == 0:
                    (loss_acc / 8.0).backward()
                    torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                    opt.step()
                    opt.zero_grad()
                    loss_acc = 0.0
            if n_step % 8 != 0:
                (loss_acc / float(n_step % 8)).backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()
                opt.zero_grad()

            # In-fold synthetic MRD mixup bags (8% - 25% training AML blasts in training Healthy BM)
            # AND cross-platform mixup (training AML from one platform + training Healthy from same/other!)
            all_aml = [i for i, b in enumerate(train_bags) if b["y"] == 1]
            all_ctrl = [i for i, b in enumerate(train_bags) if b["y"] == 0]
            if all_aml and all_ctrl:
                opt.zero_grad()
                mloss = 0.0
                for _ in range(20):
                    ai = int(rng.choice(all_aml))
                    ci = int(rng.choice(all_ctrl))
                    xa, xc = X_tr_t[ai], X_tr_t[ci]
                    frac = float(rng.uniform(0.08, 0.25))
                    nt = 600
                    na = max(35, int(nt * frac))
                    nc = nt - na
                    xm = torch.cat([
                        xa[torch.randint(0, xa.shape[0], (na,), device=device)],
                        xc[torch.randint(0, xc.shape[0], (nc,), device=device)],
                    ], dim=0)
                    logit, l_attn, l_topk, _, _, _ = model(xm, grl_lam=0.0)
                    y1 = torch.tensor(1.0, dtype=torch.float32, device=device)
                    mloss = mloss + 0.5 * F.binary_cross_entropy_with_logits(logit, y1) + 0.5 * F.binary_cross_entropy_with_logits(l_topk, y1)
                (0.55 * mloss / 20.0).backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()
            sched.step()
        model.eval()
        models.append(model.export_numpy())
    return models, mu, sd


def predict_dual_mil(models, mu, sd, bags):
    logits, attns, insts = [], [], []
    for b in bags:
        xn = np.clip((b["X"] - mu) / sd, -5.0, 5.0)
        ls, as_, is_ = [], [], []
        for m in models:
            l, a, il = numpy_dual_mil_predict(m, xn)
            ls.append(l); as_.append(a); is_.append(il)
        logits.append(float(np.mean(ls)))
        attns.append(np.mean(np.stack(as_, axis=0), axis=0))
        insts.append(np.mean(np.stack(is_, axis=0), axis=0))
    return np.asarray(logits, dtype=np.float64), attns, insts


def fit_platt(scores: np.ndarray, y: np.ndarray, max_slope: float = 2.0):
    s = np.asarray(scores, float).reshape(-1, 1)
    y = np.asarray(y, int)
    lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=500).fit(s, y)
    a = float(np.clip(lr.coef_[0, 0], 0.1, max_slope))
    mid = 0.5 * (float(np.median(scores[y == 0])) + float(np.median(scores[y == 1])))
    return a, float(-a * mid)


def build_mrd_spike_bags(aml_bags, healthy_bags, frac: float, rng):
    mrd = []
    for i in range(min(20, len(healthy_bags))):
        hb = healthy_bags[i]
        ab = aml_bags[i % len(aml_bags)]
        nt = min(1000, hb["X"].shape[0])
        na = max(25, int(round(nt * frac)))
        nc = nt - na
        ia = rng.choice(ab["X"].shape[0], size=na, replace=(na > ab["X"].shape[0]))
        ic = rng.choice(hb["X"].shape[0], size=nc, replace=False)
        mrd.append({"bag_id": f"MRD_{int(frac*100)}::{i}", "y": 1, "X": np.concatenate([ab["X"][ia], hb["X"][ic]], axis=0)})
    return mrd


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}" + (f" ({torch.cuda.get_device_name(0)})" if device.type == "cuda" else ""), flush=True)

    shared = _gene_sets()
    panel_genes = [g for g in ALL_CURATED_GENES if g in shared]
    g2i = {g: i for i, g in enumerate(panel_genes)}
    mod_indices = [[g2i[g] for g in gs if g in g2i] for gs in CELL_MODULES.values()]
    print(f"Curated cross-platform panel: {len(panel_genes)} genes + 18 per-cell bio module features = {len(panel_genes)+18} dims", flush=True)

    b185, b235, b120, b116 = load_all_cohorts(panel_genes, mod_indices)
    print(f"Loaded: GSE185381={len(b185)} | GSE235857={len(b235)} | GSE120221={len(b120)} | GSE116256={len(b116)}", flush=True)

    # =========================================================================
    # EVAL 1A: STRICT ZERO-SHOT TO UNSEEN 10x COHORTS (GSE235857 + GSE120221 + 10% MRD)
    # =========================================================================
    print("\n=== EVAL 1A: STRICT ZERO-SHOT (Train: GSE185381 + GSE116256 -> Test: UNSEEN GSE235857 + GSE120221 + 10% MRD) ===", flush=True)
    tr_z = b185 + b116
    y_z = np.array([b["y"] for b in tr_z], dtype=int)
    grp_z = np.array([b["donor"] for b in tr_z])
    oof_z = np.zeros(len(tr_z))
    for ti, vi in StratifiedGroupKFold(n_splits=5).split(np.zeros(len(tr_z)), y_z, grp_z):
        mf, muf, sdf = fit_dual_mil([tr_z[i] for i in ti], device, seeds=[42, 137], epochs=35)
        oof_z[vi], _, _ = predict_dual_mil(mf, muf, sdf, [tr_z[i] for i in vi])
    pa_z, pb_z = fit_platt(oof_z, y_z)
    m_z, mu_z, sd_z = fit_dual_mil(tr_z, device, seeds=SEEDS, epochs=42)

    s235, _, _ = predict_dual_mil(m_z, mu_z, sd_z, b235)
    p235 = expit(pa_z * s235 + pb_z)
    y235 = np.array([b["y"] for b in b235], dtype=int)

    s120, _, _ = predict_dual_mil(m_z, mu_z, sd_z, b120)
    p120 = expit(pa_z * s120 + pb_z)

    b235_aml = [b for b in b235 if b["y"] == 1]
    mrd10 = build_mrd_spike_bags(b235_aml, b120, 0.10, np.random.default_rng(77))
    mrd20 = build_mrd_spike_bags(b235_aml, b120, 0.20, np.random.default_rng(88))
    sm10, _, _ = predict_dual_mil(m_z, mu_z, sd_z, mrd10)
    pm10 = expit(pa_z * sm10 + pb_z)
    sm20, _, _ = predict_dual_mil(m_z, mu_z, sd_z, mrd20)
    pm20 = expit(pa_z * sm20 + pb_z)

    y_comb = np.concatenate([y235, np.zeros(len(b120), dtype=int)])
    p_comb = np.concatenate([p235, p120])
    y_m10 = np.concatenate([np.ones(len(mrd10), dtype=int), np.zeros(len(b120), dtype=int)])
    p_m10 = np.concatenate([pm10, p120])
    y_m20 = np.concatenate([np.ones(len(mrd20), dtype=int), np.zeros(len(b120), dtype=int)])
    p_m20 = np.concatenate([pm20, p120])

    eval1a = {
        "gse235857_auroc": round(float(roc_auc_score(y235, p235)), 4),
        "gse235857_aml_sens_at_0.5": round(float(np.mean(p235[y235 == 1] >= 0.5)), 4),
        "gse235857_healthy_spec_at_0.5": round(float(np.mean(p235[y235 == 0] < 0.5)), 4),
        "gse235857_healthy_mean_p": round(float(np.mean(p235[y235 == 0])), 4),
        "gse235857_aml_mean_p": round(float(np.mean(p235[y235 == 1])), 4),
        "gse120221_unseen_10x_healthy_spec_at_0.5": round(float(np.mean(p120 < 0.5)), 4),
        "gse120221_unseen_10x_healthy_spec_at_0.35": round(float(np.mean(p120 < 0.35)), 4),
        "gse120221_unseen_10x_healthy_mean_p": round(float(np.mean(p120)), 4),
        "unseen_10x_combined_auroc": round(float(roc_auc_score(y_comb, p_comb)), 4),
        "unseen_10x_combined_brier": round(float(brier_score_loss(y_comb, p_comb)), 4),
        "mrd_10pct_vs_unseen_10x_healthy_auroc": round(float(roc_auc_score(y_m10, p_m10)), 4),
        "mrd_10pct_sens_at_0.5": round(float(np.mean(pm10 >= 0.5)), 4),
        "mrd_10pct_mean_p": round(float(np.mean(pm10)), 4),
        "mrd_20pct_vs_unseen_10x_healthy_auroc": round(float(roc_auc_score(y_m20, p_m20)), 4),
        "mrd_20pct_sens_at_0.5": round(float(np.mean(pm20 >= 0.5)), 4),
    }
    print(f"  [DualHead_GRL_Bio_MIL] GSE235857 AUROC={eval1a['gse235857_auroc']} (AML sens={eval1a['gse235857_aml_sens_at_0.5']}, Ctrl spec={eval1a['gse235857_healthy_spec_at_0.5']}) | "
          f"Oetjen GSE120221 10x Healthy Spec@0.5={eval1a['gse120221_unseen_10x_healthy_spec_at_0.5']} (mean P={eval1a['gse120221_unseen_10x_healthy_mean_p']}) | "
          f"Combined 10x AUROC={eval1a['unseen_10x_combined_auroc']} | "
          f"10% MRD AUROC={eval1a['mrd_10pct_vs_unseen_10x_healthy_auroc']} (sens={eval1a['mrd_10pct_sens_at_0.5']}) | "
          f"20% MRD AUROC={eval1a['mrd_20pct_vs_unseen_10x_healthy_auroc']}", flush=True)

    # =========================================================================
    # EVAL 1B: STRICT ZERO-SHOT 10x -> SEQ-WELL (Train ONLY 10x -> Test UNSEEN Seq-Well GSE116256!)
    # =========================================================================
    print("\n=== EVAL 1B: ZERO-SHOT CROSS-PLATFORM 10x -> SEQ-WELL (Train: GSE185381+GSE235857+GSE120221 -> Test: UNSEEN GSE116256) ===", flush=True)
    tr_10x = b185 + b235 + b120
    y_10x = np.array([b["y"] for b in tr_10x], dtype=int)
    grp_10x = np.array([b["donor"] for b in tr_10x])
    oof_10x = np.zeros(len(tr_10x))
    for ti, vi in StratifiedGroupKFold(n_splits=5).split(np.zeros(len(tr_10x)), y_10x, grp_10x):
        mf, muf, sdf = fit_dual_mil([tr_10x[i] for i in ti], device, seeds=[42, 137], epochs=35)
        oof_10x[vi], _, _ = predict_dual_mil(mf, muf, sdf, [tr_10x[i] for i in vi])
    pa_10x, pb_10x = fit_platt(oof_10x, y_10x)
    m_10x, mu_10x, sd_10x = fit_dual_mil(tr_10x, device, seeds=SEEDS, epochs=42)
    s116, _, inst116 = predict_dual_mil(m_10x, mu_10x, sd_10x, b116)
    p116 = expit(pa_10x * s116 + pb_10x)
    y116 = np.array([b["y"] for b in b116], dtype=int)
    eval1b = {
        "gse116256_seqwell_auroc": round(float(roc_auc_score(y116, p116)), 4),
        "gse116256_aml_sens_at_0.5": round(float(np.mean(p116[y116 == 1] >= 0.5)), 4),
        "gse116256_healthy_spec_at_0.5": round(float(np.mean(p116[y116 == 0] < 0.5)), 4),
        "gse116256_healthy_mean_p": round(float(np.mean(p116[y116 == 0])), 4),
        "gse116256_aml_mean_p": round(float(np.mean(p116[y116 == 1])), 4),
    }
    print(f"  [10x -> Seq-Well ZERO-SHOT] GSE116256 AUROC={eval1b['gse116256_seqwell_auroc']} | "
          f"AML sens={eval1b['gse116256_aml_sens_at_0.5']} | Healthy spec={eval1b['gse116256_healthy_spec_at_0.5']}", flush=True)

    # =========================================================================
    # EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV + MALIGNANT CELL LOCALIZATION
    # =========================================================================
    print("\n=== EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV ===", flush=True)
    all_bags = b185 + b235 + b120 + b116
    y_all = np.array([b["y"] for b in all_bags], dtype=int)
    grp_all = np.array([b["donor"] for b in all_bags])
    plat_all = np.array([b["platform"] for b in all_bags])
    coh_all = np.array([b["cohort"] for b in all_bags])

    oof_mil = np.zeros(len(all_bags))
    mal_attn_185, mal_inst_185 = [], []
    for fidx, (ti, vi) in enumerate(StratifiedGroupKFold(n_splits=5).split(np.zeros(len(all_bags)), y_all, grp_all)):
        mf, muf, sdf = fit_dual_mil([all_bags[i] for i in ti], device, seeds=SEEDS, epochs=42)
        s_va, a_va, i_va = predict_dual_mil(mf, muf, sdf, [all_bags[i] for i in vi])
        oof_mil[vi] = s_va
        for b, a, il in zip([all_bags[i] for i in vi], a_va, i_va):
            if b["y"] == 1 and b["mal"] is not None:
                valid = b["mal"] >= 0
                if valid.sum() >= 30 and len(np.unique(b["mal"][valid])) == 2:
                    if b["cohort"] == "GSE185381":
                        mal_attn_185.append(float(roc_auc_score(b["mal"][valid], a[valid])))
                        mal_inst_185.append(float(roc_auc_score(b["mal"][valid], il[valid])))
        print(f"  Fold {fidx+1}/5 done", flush=True)

    pa_all, pb_all = fit_platt(oof_mil, y_all)
    p_oof = expit(pa_all * oof_mil + pb_all)

    cv_summary = {
        "overall_auroc": round(float(roc_auc_score(y_all, p_oof)), 4),
        "overall_auprc": round(float(average_precision_score(y_all, p_oof)), 4),
        "overall_brier": round(float(brier_score_loss(y_all, p_oof)), 4),
        "10x_healthy_spec_at_0.5": round(float(np.mean(p_oof[(plat_all == "10x") & (y_all == 0)] < 0.5)), 4),
        "10x_aml_sens_at_0.5": round(float(np.mean(p_oof[(plat_all == "10x") & (y_all == 1)] >= 0.5)), 4),
        "seqwell_healthy_spec_at_0.5": round(float(np.mean(p_oof[(plat_all == "seqwell") & (y_all == 0)] < 0.5)), 4),
        "seqwell_aml_sens_at_0.5": round(float(np.mean(p_oof[(plat_all == "seqwell") & (y_all == 1)] >= 0.5)), 4),
        "malignant_cell_attn_auroc_gse185381": round(float(np.mean(mal_attn_185)), 4) if mal_attn_185 else None,
        "malignant_cell_inst_auroc_gse185381": round(float(np.mean(mal_inst_185)), 4) if mal_inst_185 else None,
        "per_cohort": {},
    }
    for coh in sorted(set(coh_all)):
        m = coh_all == coh
        yc, pc = y_all[m], p_oof[m]
        d = {"n": int(m.sum()), "n_aml": int(yc.sum()), "n_ctrl": int((yc == 0).sum())}
        if len(np.unique(yc)) == 2:
            d["auroc"] = round(float(roc_auc_score(yc, pc)), 4)
            d["aml_sens_0.5"] = round(float(np.mean(pc[yc == 1] >= 0.5)), 4)
            d["ctrl_spec_0.5"] = round(float(np.mean(pc[yc == 0] < 0.5)), 4)
        elif yc.sum() == 0:
            d["ctrl_spec_0.5"] = round(float(np.mean(pc < 0.5)), 4)
            d["ctrl_mean_p"] = round(float(np.mean(pc)), 4)
        cv_summary["per_cohort"][coh] = d

    print(f"  [4-Cohort CV] AUROC={cv_summary['overall_auroc']} Brier={cv_summary['overall_brier']} | "
          f"10x Healthy Spec={cv_summary['10x_healthy_spec_at_0.5']} 10x AML Sens={cv_summary['10x_aml_sens_at_0.5']} | "
          f"Seq-Well Healthy Spec={cv_summary['seqwell_healthy_spec_at_0.5']} Seq-Well AML Sens={cv_summary['seqwell_aml_sens_at_0.5']} | "
          f"Cell-Mal Inst AUROC={cv_summary['malignant_cell_inst_auroc_gse185381']} Attn AUROC={cv_summary['malignant_cell_attn_auroc_gse185381']}", flush=True)

    # Train final 4-cohort production 3-seed pure-NumPy weights (<150 KB!)
    final_models, final_mu, final_sd = fit_dual_mil(all_bags, device, seeds=SEEDS, epochs=45)
    save_dict = {
        "genes": np.array(panel_genes, dtype=object),
        "module_names": np.array(list(CELL_MODULES.keys()), dtype=object),
        "module_genes_json": np.array([json.dumps(CELL_MODULES)], dtype=object),
        "mu": final_mu.astype(np.float32),
        "sd": final_sd.astype(np.float32),
        "platt_a": np.array([pa_all], dtype=np.float32),
        "platt_b": np.array([pb_all], dtype=np.float32),
        "t_control": np.array([0.35], dtype=np.float32),
        "t_aml": np.array([0.65], dtype=np.float32),
        "n_seeds": np.array([len(final_models)], dtype=np.int32),
    }
    for si, m in enumerate(final_models):
        for k, v in m.items():
            save_dict[f"s{si}_{k}"] = v.astype(np.float32)
    np.savez_compressed(OUT_NPZ, **save_dict)
    npz_kb = os.path.getsize(OUT_NPZ) / 1024.0

    gate3_pass = bool(
        eval1a["gse120221_unseen_10x_healthy_spec_at_0.5"] >= 0.85
        and eval1a["unseen_10x_combined_auroc"] >= 0.85
        and eval1a["mrd_10pct_vs_unseen_10x_healthy_auroc"] >= 0.85
    )
    report = {
        "experiment": "MOSAIC-AML Improvement #4 v2 — Domain-Adversarial Bio-Anchored Dual-Head (Gated-Attention + Top-5%) MIL",
        "hardware": torch.cuda.get_device_name(0) if device.type == "cuda" else "CPU",
        "runtime_sec": round(time.time() - t0, 1),
        "n_curated_genes": len(panel_genes),
        "n_features_per_cell": len(panel_genes) + 18,
        "eval1a_zero_shot_unseen_10x_and_mrd": eval1a,
        "eval1b_zero_shot_10x_to_seqwell": eval1b,
        "eval2_all4_cohort_donor_grouped_5fold_cv": cv_summary,
        "promotion_gate3_pass": gate3_pass,
        "exported_weights_npz": OUT_NPZ,
        "exported_weights_kb": round(npz_kb, 1),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nDONE v2! Gate 3 PASS = {gate3_pass} | Weights = {npz_kb:.1f} KB | Runtime = {report['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
