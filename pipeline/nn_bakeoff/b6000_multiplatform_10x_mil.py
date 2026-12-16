#!/usr/bin/env python3
"""MOSAIC-AML Improvement #4 (CCHMC Blackwell RTX PRO 6000):
Multi-Platform Paired 10x + Seq-Well Cell-Level Gated Attention-MIL.

Solves the single-cell cross-platform control-gate wall (Gate 3: previously 0-4%
unseen 10x Healthy specificity when trained only on Seq-Well GSE116256) by
co-training across FOUR independent scRNA cohorts spanning BOTH 10x Chromium
and Seq-Well:
  1. GSE185381 (Lasry et al., Nature Cancer 2023) — 10x Chromium: 42 AML donors
     + 10 Healthy BM donors (with ground-truth malignant vs microenvironment labels!)
  2. GSE116256 (van Galen et al., Cell 2019) — Seq-Well: 35 AML + 6 Healthy
     aspirates across 21 donors (with malignant vs normal cell labels)
  3. GSE235857 (Unseen 10x Chromium cohort) — 6 AML + 6 Healthy BM donors
  4. GSE120221 (Oetjen et al., JCI Insight 2018) — 25 unseen 10x Healthy Adult BM donors

Runs TWO strict leak-free evaluations:
  Eval 1 (STRICT ZERO-SHOT CROSS-COHORT):
    Train ONLY on GSE185381 (10x) + GSE116256 (Seq-Well).
    Zero-shot external test on UNSEEN GSE235857 (6 10x AML + 6 10x Healthy),
    UNSEEN GSE120221 (25 10x Healthy BM), AND 10% MRD blast spike-ins
    (10% unseen GSE235857 AML cells mixed into 90% unseen GSE120221 Healthy BM).
  Eval 2 (ALL-4-COHORT DONOR-GROUPED 5-FOLD CV + PURE-NUMPY EXPORT):
    Donor-grouped 5-fold CV across all 4 cohorts with OOF Platt calibration,
    unsupervised malignant-cell attention localization AUROC on GSE185381 & GSE116256,
    and export of compact (<500 KB) pure-NumPy 3-seed GatedAttentionMIL weights.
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
import pandas as pd
import scipy.io
import scipy.sparse as sp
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
OUT_JSON = os.path.join(ROOT, "results_b6000_multiplatform_10x_mil.json")
OUT_NPZ = os.path.join(ROOT, "b6000_multiplatform_mil_weights.npz")

MAX_CELLS_PER_BAG = 1500
N_GENES = 512
SEEDS = [42, 137, 2026]

# Curated hematopoiesis + AML lineage / LSC / immune / erythroid / neutrophil anchor genes
# Always included in the 512-gene panel if present across all 4 cohorts.
ANCHOR_GENES = [
    # Primitive blast / LSC / HSPC
    "CD34", "SPINK2", "PROM1", "HLF", "CRHBP", "AVP", "MLLT3", "MECOM", "MSI2", "NPR3",
    "HOPX", "GATA2", "ERG", "FLI1", "MEIS1", "HOXA9", "HOXA10", "HOXA5", "HOXA7", "HOXB4",
    "HOXB6", "PBX3", "SOX4", "DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "CPXM1", "MMRN1",
    "DPYSL3", "KIAA0125", "FAM30A", "CDK6", "LAPTM4B", "NGFRAP1", "EMP1", "CD99", "BAALC",
    "MN1", "WT1", "MYB", "KIT", "FLT3", "CD38", "CLEC12A", "IL3RA", "HAVCR2", "CD96",
    # Myeloblast / GMP / Promyelocyte / Granule
    "MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "PRG2", "CLC", "SRGN", "LYZ", "CEBPA",
    "CEBPE", "CSF3R", "GFI1", "DEFA3", "DEFA4", "CAMP", "LTF", "LCN2", "MMP8", "MMP9",
    "S100A8", "S100A9", "S100A12", "FCGR3B", "CXCR2", "CSF2RA", "NAMPT", "PROK2", "SELL",
    # Monocytic / Macrophage / cDC / pDC
    "CD14", "VCAN", "FCN1", "MAFB", "CSF1R", "CD68", "CD163", "FCGR3A", "MS4A7", "LST1",
    "C1QA", "C1QB", "CD1C", "FCER1A", "CLEC10A", "IRF8", "TCF4", "LILRA4", "GZMB", "IL3RA",
    "CLEC4C", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "LGALS1", "LGALS3",
    "ANXA1", "ANXA2", "VIM", "PSAP", "CTSS", "CTSB", "TYROBP", "FCER1G", "AIF1",
    # Erythroid / Megakaryocyte
    "HBA1", "HBA2", "HBB", "HBD", "ALAS2", "GYPA", "GYPB", "KLF1", "GATA1", "AHSP",
    "CA1", "CA2", "SLC4A1", "TFRC", "ANK1", "EPB42", "HBM", "BLVRB", "PRDX2",
    "PF4", "PPBP", "ITGA2B", "GP9", "GP1BA", "TUBB1", "MPL", "VWF", "CLU", "TREML1",
    # T / NK / B / Plasma (normal marrow microenvironment)
    "CD3D", "CD3E", "CD3G", "CD2", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "TCF7",
    "LEF1", "TRAC", "TRBC1", "TRBC2", "NKG7", "GNLY", "KLRD1", "KLRB1", "KLRF1", "PRF1",
    "GZMA", "GZMH", "GZMK", "NCAM1", "XCL1", "XCL2", "CCL5", "CD7",
    "MS4A1", "CD79A", "CD79B", "CD19", "PAX5", "VPREB1", "VPREB3", "DNTT", "RAG1", "RAG2",
    "TCL1A", "BANK1", "IGHD", "IGHM", "MZB1", "JCHAIN", "SDC1", "XBP1", "DERL3", "SSR4",
    # Proliferation / Apoptosis / AML Drug Biology
    "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "TYMS", "MCM2", "MCM4",
    "BIRC5", "NUSAP1", "HMGB2", "STMN1", "TUBA1B", "TUBB",
    "BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "BAK1", "PMAIP1", "BBC3", "TP53", "MDM2",
    "CDKN1A", "CDKN2A", "MYC", "NPM1", "DDX3X", "KMT2A", "RUNX1", "CBFB", "PML", "RARA",
    "ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF1", "NFKBIA", "TNF", "IL1B",
    "CXCL8", "CCL3", "CCL4", "FOS", "JUN", "JUNB", "EGR1", "DUSP1", "ZFP36", "IER2",
]


def _normalize_cells(X_counts: np.ndarray) -> np.ndarray:
    """Platform-invariant per-cell normalization: CP10k -> log1p -> L2 unit norm."""
    X = np.asarray(X_counts, dtype=np.float32)
    X = np.clip(X, 0.0, None)
    totals = X.sum(axis=1, keepdims=True)
    X = np.log1p(X / np.maximum(totals, 1.0) * 1e4)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    X = X / np.maximum(norms, 1e-6)
    return X.astype(np.float32)


def _subsample_bag(X: np.ndarray, mal: np.ndarray | None, max_cells: int, rng: np.random.Generator):
    if X.shape[0] <= max_cells:
        return X, mal
    idx = rng.choice(X.shape[0], size=max_cells, replace=False)
    idx.sort()
    return X[idx], (mal[idx] if mal is not None else None)


def _load_gse185381_gene_set() -> set[str]:
    f0 = sorted(glob.glob(os.path.join(DATA, "gse185381", "mtx", "*features.tsv.gz")))[0]
    genes = set()
    with gzip.open(f0, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[2] != "Gene Expression":
                continue
            g = parts[1] if len(parts) >= 2 else parts[0]
            genes.add(g.strip())
    return genes


def _load_gse235857_gene_set() -> set[str]:
    f0 = sorted(glob.glob(os.path.join(DATA, "gse235857", "*expression_counts.csv.gz")))[0]
    genes = set()
    with gzip.open(f0, "rt") as fh:
        fh.readline()
        for line in fh:
            g = line.split(",", 1)[0].strip().strip('"')
            if g:
                genes.add(g)
    return genes


def _load_gse120221_gene_set() -> set[str]:
    f0 = sorted(glob.glob(os.path.join(DATA, "gse120221", "**", "*genes*.tsv.gz"), recursive=True))[0]
    genes = set()
    with gzip.open(f0, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            g = parts[1] if len(parts) >= 2 else parts[0]
            genes.add(g.strip())
    return genes


def _load_gse116256_gene_set() -> set[str]:
    f0 = sorted(glob.glob(os.path.join(DATA, "gse116256", "*.dem.txt.gz")))[0]
    genes = set()
    with gzip.open(f0, "rt") as fh:
        fh.readline()
        for line in fh:
            g = line.split("\t", 1)[0].strip()
            if g:
                genes.add(g)
    return genes


def load_gse185381(panel_genes: list[str], rng: np.random.Generator) -> list[dict]:
    """Load Lasry et al. GSE185381 10x Chromium AML + Healthy BM split by individual donor."""
    gene_to_idx = {g: i for i, g in enumerate(panel_genes)}
    G = len(panel_genes)
    mtx_files = sorted(glob.glob(os.path.join(DATA, "gse185381", "mtx", "*matrix.mtx.gz")))
    donor_chunks = defaultdict(list)
    donor_mal = defaultdict(list)
    donor_label = {}

    for mf in mtx_files:
        prefix = mf[:-len("matrix.mtx.gz")]
        bf = prefix + "barcodes.tsv.gz"
        ff = prefix + "features.tsv.gz"
        metaf = prefix + "metadata.csv.gz"
        if not (os.path.exists(bf) and os.path.exists(ff) and os.path.exists(metaf)):
            continue
        # Parse metadata
        bc_info = {}
        with gzip.open(metaf, "rt") as fh:
            r = csv.DictReader(fh)
            for row in r:
                aml_val = (row.get("aml") or "").strip()
                if aml_val not in ("AML", "Control"):
                    continue
                cell_id = (row.get("cell") or "").strip()
                bc = cell_id.split(":")[-1].split("-")[0]
                donor = (row.get("samples") or "").strip()
                if not donor:
                    continue
                mal_str = (row.get("malignant") or "").strip().lower()
                mal_flag = 1 if mal_str == "malignant" else 0
                bc_info[bc] = (donor, 1 if aml_val == "AML" else 0, mal_flag)
        if not bc_info:
            continue

        # Parse barcodes
        with gzip.open(bf, "rt") as fh:
            bcs = [line.strip().split("-")[0] for line in fh]
        keep_cols = []
        col_meta = []
        for ci, bc in enumerate(bcs):
            info = bc_info.get(bc)
            if info is not None:
                keep_cols.append(ci)
                col_meta.append(info)
        if not keep_cols:
            continue

        # Parse features -> map to panel
        row_to_panel = {}
        with gzip.open(ff, "rt") as fh:
            for ri, line in enumerate(fh):
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[2] != "Gene Expression":
                    continue
                sym = (parts[1] if len(parts) >= 2 else parts[0]).strip()
                pi = gene_to_idx.get(sym)
                if pi is not None and pi not in row_to_panel.values():
                    row_to_panel[ri] = pi

        mat = scipy.io.mmread(mf).tocsc()
        sub = mat[:, keep_cols].tocsr()
        keep_rows = sorted(row_to_panel.keys())
        panel_cols = [row_to_panel[r] for r in keep_rows]
        sub_g = sub[keep_rows, :].toarray().T  # (n_cells, len(keep_rows))
        X_full = np.zeros((sub_g.shape[0], G), dtype=np.float32)
        X_full[:, panel_cols] = sub_g

        # Group cells by individual donor
        by_donor = defaultdict(list)
        for local_i, (donor, y, mal_flag) in enumerate(col_meta):
            by_donor[donor].append((local_i, y, mal_flag))
        for donor, items in by_donor.items():
            idxs = [t[0] for t in items]
            y = items[0][1]
            mals = np.array([t[2] for t in items], dtype=np.int8)
            donor_chunks[donor].append(X_full[idxs])
            donor_mal[donor].append(mals)
            donor_label[donor] = y

    bags = []
    for donor in sorted(donor_chunks.keys()):
        X = np.concatenate(donor_chunks[donor], axis=0)
        mal = np.concatenate(donor_mal[donor], axis=0)
        if X.shape[0] < 50:
            continue
        X, mal = _subsample_bag(X, mal, MAX_CELLS_PER_BAG, rng)
        bags.append({
            "bag_id": f"GSE185381::{donor}",
            "donor": f"GSE185381::{donor}",
            "cohort": "GSE185381",
            "platform": "10x",
            "y": int(donor_label[donor]),
            "X": _normalize_cells(X),
            "mal": mal,
            "n_cells_raw": int(sum(c.shape[0] for c in donor_chunks[donor])),
        })
    return bags


def load_gse235857(panel_genes: list[str], rng: np.random.Generator) -> list[dict]:
    """Load unseen 10x Chromium cohort GSE235857 (6 AML + 6 Healthy BM)."""
    gene_to_idx = {g: i for i, g in enumerate(panel_genes)}
    G = len(panel_genes)
    files = sorted(glob.glob(os.path.join(DATA, "gse235857", "*expression_counts.csv.gz")))
    bags = []
    for f in files:
        bn = os.path.basename(f)
        sample = bn.replace("_expression_counts.csv.gz", "")
        is_aml = 1 if sample.upper().startswith("AML") else 0
        # Keep AML3 and AML3B under same donor group "AML3" to prevent any leakage!
        donor = "AML3" if sample.upper() in ("AML3", "AML3B") else sample
        with gzip.open(f, "rt") as fh:
            header = fh.readline().rstrip("\n").split(",")
            n_cells = len(header) - 1
            X = np.zeros((n_cells, G), dtype=np.float32)
            seen = set()
            for line in fh:
                comma = line.find(",")
                if comma <= 0:
                    continue
                g = line[:comma].strip().strip('"')
                pi = gene_to_idx.get(g)
                if pi is None or pi in seen:
                    continue
                seen.add(pi)
                vals = np.fromstring(line[comma + 1:], sep=",", dtype=np.float32)
                if len(vals) == n_cells:
                    X[:, pi] = vals
        if X.shape[0] < 50:
            continue
        X, _ = _subsample_bag(X, None, MAX_CELLS_PER_BAG, rng)
        bags.append({
            "bag_id": f"GSE235857::{sample}",
            "donor": f"GSE235857::{donor}",
            "cohort": "GSE235857",
            "platform": "10x",
            "y": is_aml,
            "X": _normalize_cells(X),
            "mal": None,
            "n_cells_raw": n_cells,
        })
    return bags


def load_gse120221(panel_genes: list[str], rng: np.random.Generator) -> list[dict]:
    """Load Oetjen GSE120221 (25 unseen 10x Healthy Adult BM donors)."""
    gene_to_idx = {g: i for i, g in enumerate(panel_genes)}
    G = len(panel_genes)
    mtx_files = sorted(glob.glob(os.path.join(DATA, "gse120221", "**", "*matrix*.mtx.gz"), recursive=True))
    bags = []
    for mf in mtx_files:
        d = os.path.dirname(mf)
        gfs = glob.glob(os.path.join(d, "*genes*.tsv.gz")) or glob.glob(os.path.join(d, "*features*.tsv.gz"))
        if not gfs:
            continue
        gf = gfs[0]
        bn = os.path.basename(mf)
        donor = os.path.basename(d)
        if donor == "gse120221":
            donor = bn.split("_matrix")[0]
        row_to_panel = {}
        with gzip.open(gf, "rt") as fh:
            for ri, line in enumerate(fh):
                parts = line.rstrip("\n").split("\t")
                sym = (parts[1] if len(parts) >= 2 else parts[0]).strip()
                pi = gene_to_idx.get(sym)
                if pi is not None and pi not in row_to_panel.values():
                    row_to_panel[ri] = pi
        mat = scipy.io.mmread(mf).tocsr()
        n_cells = mat.shape[1]
        if n_cells < 50:
            continue
        # Subsample cells BEFORE converting to dense for speed
        if n_cells > MAX_CELLS_PER_BAG:
            cidx = np.sort(rng.choice(n_cells, size=MAX_CELLS_PER_BAG, replace=False))
        else:
            cidx = np.arange(n_cells)
        keep_rows = sorted(row_to_panel.keys())
        panel_cols = [row_to_panel[r] for r in keep_rows]
        sub = mat[keep_rows, :][:, cidx].toarray().T
        X = np.zeros((len(cidx), G), dtype=np.float32)
        X[:, panel_cols] = sub
        # Group replicate aspirates like C1/C2/Ck by letter prefix so CV never leaks donor!
        m_donor = re.search(r"matrix_([A-Za-z]+)", bn)
        donor_grp = f"GSE120221::{m_donor.group(1)}" if m_donor else f"GSE120221::{donor}"
        bags.append({
            "bag_id": f"GSE120221::{donor}",
            "donor": donor_grp,
            "cohort": "GSE120221",
            "platform": "10x",
            "y": 0,
            "X": _normalize_cells(X),
            "mal": np.zeros(X.shape[0], dtype=np.int8),
            "n_cells_raw": n_cells,
        })
    return bags


def load_gse116256(panel_genes: list[str], rng: np.random.Generator) -> list[dict]:
    """Load van Galen GSE116256 (Seq-Well: 35 AML + 6 Healthy BM aspirates)."""
    gene_to_idx = {g: i for i, g in enumerate(panel_genes)}
    G = len(panel_genes)
    dem_files = sorted(glob.glob(os.path.join(DATA, "gse116256", "*.dem.txt.gz")))
    bags = []
    for f in dem_files:
        bn = os.path.basename(f)
        # Skip cell lines (MUTZ3, OCI-AML3)
        if any(cl in bn.upper() for cl in ("MUTZ", "OCI-AML", "OCI_AML")):
            continue
        is_bm = "_BM" in bn.upper()
        is_aml = "_AML" in bn.upper()
        if not (is_bm or is_aml):
            continue
        # Parse donor name (e.g. AML328 from GSM3587931_AML328-D0.dem.txt.gz, BM5 from GSM3588002_BM5-34p.dem.txt.gz)
        m = re.search(r"_(AML\d+[A-Z]?|BM\d+)", bn)
        donor_core = m.group(1) if m else bn.split(".")[0]
        # Skip CD34+ sorted healthy BM5-34p / BM5-34p38n from healthy training labels (purified HSPCs!)
        if is_bm and ("34P" in bn.upper()):
            continue
        # Load anno file if present for malignant labels
        anno_f = f.replace(".dem.txt.gz", ".anno.txt.gz")
        mal_map = {}
        if os.path.exists(anno_f):
            with gzip.open(anno_f, "rt") as fh:
                r = csv.DictReader(fh, delimiter="\t")
                for row in r:
                    cid = (row.get("Cell") or "").strip()
                    p = (row.get("PredictionRF2") or "").strip().lower()
                    if p in ("malignant", "normal"):
                        mal_map[cid] = 1 if p == "malignant" else 0
        with gzip.open(f, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            cell_ids = header[1:]
            n_cells = len(cell_ids)
            X = np.zeros((n_cells, G), dtype=np.float32)
            seen = set()
            for line in fh:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                g = line[:tab].strip()
                pi = gene_to_idx.get(g)
                if pi is None or pi in seen:
                    continue
                seen.add(pi)
                vals = np.fromstring(line[tab + 1:], sep="\t", dtype=np.float32)
                if len(vals) == n_cells:
                    X[:, pi] = vals
        if n_cells < 40:
            continue
        mal = np.array([mal_map.get(cid, -1) for cid in cell_ids], dtype=np.int8) if mal_map else None
        X, mal = _subsample_bag(X, mal, MAX_CELLS_PER_BAG, rng)
        bags.append({
            "bag_id": f"GSE116256::{bn.replace('.dem.txt.gz', '')}",
            "donor": f"GSE116256::{donor_core}",
            "cohort": "GSE116256",
            "platform": "seqwell",
            "y": 1 if is_aml else 0,
            "X": _normalize_cells(X),
            "mal": mal,
            "n_cells_raw": n_cells,
        })
    return bags


class GatedAttentionMIL(nn.Module):
    """Compact Ilse et al. Gated Attention-MIL (pure NumPy exportable, <200 KB per seed)."""
    def __init__(self, d_in: int, d_hid: int = 64, d_attn: int = 32, dropout: float = 0.25):
        super().__init__()
        self.enc_w = nn.Linear(d_in, d_hid)
        self.enc_ln = nn.LayerNorm(d_hid)
        self.attn_v = nn.Linear(d_hid, d_attn)
        self.attn_u = nn.Linear(d_hid, d_attn)
        self.attn_w = nn.Linear(d_attn, 1)
        self.head = nn.Linear(d_hid, 1)
        self.drop = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor):
        # x: (N_cells, d_in)
        h = F.gelu(self.enc_ln(self.enc_w(self.drop(x))))
        a_raw = self.attn_w(torch.tanh(self.attn_v(h)) * torch.sigmoid(self.attn_u(h))).squeeze(-1)
        a = torch.softmax(a_raw, dim=0)
        z = torch.sum(a.unsqueeze(-1) * h, dim=0)
        logit = self.head(self.drop(z)).squeeze(-1)
        return logit, a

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
            "head_w": self.head.weight.detach().cpu().numpy().astype(np.float32),
            "head_b": self.head.bias.detach().cpu().numpy().astype(np.float32),
        }


def numpy_mil_predict(weights: dict[str, np.ndarray], X: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact pure-NumPy forward pass matching GatedAttentionMIL (zero PyTorch!)."""
    x = X.astype(np.float32)
    z = x @ weights["enc_w"].T + weights["enc_b"]
    mu = z.mean(axis=-1, keepdims=True)
    var = z.var(axis=-1, keepdims=True)
    z_ln = (z - mu) / np.sqrt(var + 1e-5) * weights["ln_w"] + weights["ln_b"]
    # Exact GELU approximation matching PyTorch
    h = 0.5 * z_ln * (1.0 + np.tanh(np.sqrt(2.0 / np.pi) * (z_ln + 0.044715 * (z_ln ** 3))))
    v = np.tanh(h @ weights["attn_v_w"].T + weights["attn_v_b"])
    u = expit(h @ weights["attn_u_w"].T + weights["attn_u_b"])
    a_raw = (v * u) @ weights["attn_w_w"].T + weights["attn_w_b"]
    a_raw = a_raw.reshape(-1)
    a_raw = a_raw - np.max(a_raw)
    a = np.exp(a_raw)
    a = a / np.sum(a)
    pooled = (a[:, None] * h).sum(axis=0)
    logit = float(np.dot(pooled, weights["head_w"].reshape(-1)) + weights["head_b"].reshape(-1)[0])
    return logit, a


def fit_mil_ensemble(
    train_bags: list[dict],
    device: torch.device,
    seeds: list[int] = SEEDS,
    epochs: int = 38,
    mrd_aug_per_epoch: int = 16,
) -> tuple[list[dict], np.ndarray, np.ndarray]:
    """Train 3-seed GatedAttentionMIL with platform-balanced weighting and in-fold MRD mixup bags."""
    # Compute gene standardization strictly from training bags (balanced across platforms/classes)
    proto = np.stack([b["X"].mean(axis=0) for b in train_bags], axis=0)
    mu = proto.mean(axis=0).astype(np.float32)
    sd = np.maximum(proto.std(axis=0), 0.02).astype(np.float32)

    X_tr_t = [torch.tensor(np.clip((b["X"] - mu) / sd, -5.0, 5.0), dtype=torch.float32, device=device) for b in train_bags]
    y_tr = np.array([b["y"] for b in train_bags], dtype=np.float32)

    # Platform × Class balanced weights so 10x Healthy, 10x AML, Seq-Well Healthy, Seq-Well AML
    # each carry equal representation in the loss!
    strata = [(b["platform"], b["y"]) for b in train_bags]
    counts = defaultdict(int)
    for s in strata:
        counts[s] += 1
    weights_bag = np.array([len(train_bags) / (len(counts) * counts[s]) for s in strata], dtype=np.float32)
    weights_bag = np.clip(weights_bag, 0.3, 4.0)

    aml_idx_by_plat = defaultdict(list)
    ctrl_idx_by_plat = defaultdict(list)
    for i, b in enumerate(train_bags):
        if b["y"] == 1:
            aml_idx_by_plat[b["platform"]].append(i)
        else:
            ctrl_idx_by_plat[b["platform"]].append(i)

    d_in = train_bags[0]["X"].shape[1]
    exported_models = []
    for seed in seeds:
        torch.manual_seed(seed)
        np.random.seed(seed)
        rng = np.random.default_rng(seed)
        model = GatedAttentionMIL(d_in=d_in, d_hid=64, d_attn=32, dropout=0.25).to(device)
        opt = torch.optim.AdamW(model.parameters(), lr=1.5e-3, weight_decay=2e-2)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs, eta_min=1e-4)

        model.train()
        for ep in range(epochs):
            order = rng.permutation(len(train_bags))
            opt.zero_grad()
            loss_acc = 0.0
            n_step = 0
            for idx in order:
                xb = X_tr_t[idx]
                # Bag cell subsampling augmentation (400-1000 cells per step)
                if xb.shape[0] > 500:
                    k = int(rng.integers(350, min(xb.shape[0], 1000) + 1))
                    sel = torch.randperm(xb.shape[0], device=device)[:k]
                    xb = xb[sel]
                logit, a = model(xb)
                yt = torch.tensor(y_tr[idx], dtype=torch.float32, device=device)
                bw = float(weights_bag[idx])
                # Slight attention entropy regularization prevents collapsing onto 1 noisy outlier cell
                ent = -(a * torch.log(a + 1e-8)).sum() / np.log(max(xb.shape[0], 2))
                loss_bag = F.binary_cross_entropy_with_logits(logit, yt) * bw - 0.01 * ent
                loss_acc = loss_acc + loss_bag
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

            # In-fold synthetic MRD spike-in bags (8% - 25% training AML blasts mixed into training Healthy BM)
            # Uses ONLY training-fold donors — ZERO test leakage!
            valid_plats = [p for p in aml_idx_by_plat if p in ctrl_idx_by_plat]
            if valid_plats and mrd_aug_per_epoch > 0:
                opt.zero_grad()
                mrd_loss = 0.0
                for _ in range(mrd_aug_per_epoch):
                    p = valid_plats[int(rng.integers(0, len(valid_plats)))]
                    ai = int(rng.choice(aml_idx_by_plat[p]))
                    ci = int(rng.choice(ctrl_idx_by_plat[p]))
                    xa = X_tr_t[ai]
                    xc = X_tr_t[ci]
                    frac = float(rng.uniform(0.08, 0.25))
                    n_tot = min(600, xa.shape[0] + xc.shape[0])
                    na = max(25, int(n_tot * frac))
                    nc = max(100, n_tot - na)
                    sa = xa[torch.randint(0, xa.shape[0], (na,), device=device)]
                    sc = xc[torch.randint(0, xc.shape[0], (nc,), device=device)]
                    xm = torch.cat([sa, sc], dim=0)
                    logit, _ = model(xm)
                    mrd_loss = mrd_loss + F.binary_cross_entropy_with_logits(
                        logit, torch.tensor(1.0, dtype=torch.float32, device=device)
                    )
                (0.5 * mrd_loss / float(mrd_aug_per_epoch)).backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
                opt.step()
            sched.step()

        model.eval()
        exported_models.append(model.export_numpy())
    return exported_models, mu, sd


def predict_mil_ensemble(models: list[dict], mu: np.ndarray, sd: np.ndarray, bags: list[dict]):
    logits = []
    attns = []
    for b in bags:
        xn = np.clip((b["X"] - mu) / sd, -5.0, 5.0)
        ls = []
        as_ = []
        for m in models:
            l, a = numpy_mil_predict(m, xn)
            ls.append(l)
            as_.append(a)
        logits.append(float(np.mean(ls)))
        attns.append(np.mean(np.stack(as_, axis=0), axis=0))
    return np.asarray(logits, dtype=np.float64), attns


def fit_pseudobulk_baseline(train_bags: list[dict]):
    X_tr = np.stack([b["X"].mean(axis=0) for b in train_bags], axis=0)
    y_tr = np.array([b["y"] for b in train_bags], dtype=int)
    mu = X_tr.mean(axis=0)
    sd = np.maximum(X_tr.std(axis=0), 1e-4)
    Z_tr = np.clip((X_tr - mu) / sd, -5.0, 5.0)
    clf = LogisticRegression(C=0.2, class_weight="balanced", max_iter=1000)
    clf.fit(Z_tr, y_tr)
    return clf, mu, sd


def predict_pseudobulk(clf, mu, sd, bags: list[dict]) -> np.ndarray:
    X = np.stack([b["X"].mean(axis=0) for b in bags], axis=0)
    Z = np.clip((X - mu) / sd, -5.0, 5.0)
    return clf.decision_function(Z)


def fit_platt(scores: np.ndarray, y: np.ndarray, max_slope: float = 2.0) -> tuple[float, float]:
    s = np.asarray(scores, dtype=np.float64).reshape(-1, 1)
    y = np.asarray(y, dtype=int)
    lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=500)
    lr.fit(s, y)
    a = float(np.clip(lr.coef_[0, 0], 0.1, max_slope))
    # Re-center intercept with capped slope
    mid = 0.5 * (float(np.median(scores[y == 0])) + float(np.median(scores[y == 1])))
    b = float(-a * mid)
    return a, b


def build_mrd_spike_bags(aml_bags: list[dict], healthy_bags: list[dict], frac: float, rng: np.random.Generator) -> list[dict]:
    """Mix `frac` unseen AML cells into `1-frac` unseen Healthy BM cells (20 synthetic MRD patients)."""
    mrd = []
    for i in range(min(20, len(healthy_bags))):
        hb = healthy_bags[i]
        ab = aml_bags[i % len(aml_bags)]
        n_tot = min(1000, hb["X"].shape[0])
        na = max(20, int(round(n_tot * frac)))
        nc = n_tot - na
        ia = rng.choice(ab["X"].shape[0], size=na, replace=(na > ab["X"].shape[0]))
        ic = rng.choice(hb["X"].shape[0], size=nc, replace=False)
        Xm = np.concatenate([ab["X"][ia], hb["X"][ic]], axis=0)
        mrd.append({
            "bag_id": f"MRD_{int(frac*100)}pct::{hb['bag_id']}+{ab['bag_id']}",
            "donor": hb["donor"],
            "cohort": "MRD_SPIKE",
            "platform": "10x",
            "y": 1,
            "X": Xm,
            "mal": np.concatenate([np.ones(na, dtype=np.int8), np.zeros(nc, dtype=np.int8)]),
        })
    return mrd


def main():
    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}" + (f" ({torch.cuda.get_device_name(0)})" if device.type == "cuda" else ""), flush=True)

    # 1. Shared gene universe across all 4 cohorts
    g185 = _load_gse185381_gene_set()
    g235 = _load_gse235857_gene_set()
    g120 = _load_gse120221_gene_set()
    g116 = _load_gse116256_gene_set()
    shared = sorted(g185 & g235 & g120 & g116)
    print(f"Shared genes across ALL 4 cohorts: {len(shared)} "
          f"(185381={len(g185)}, 235857={len(g235)}, 120221={len(g120)}, 116256={len(g116)})", flush=True)

    # Curated anchors + deterministic filler from shared genes? Better: select HVGs on GSE185381+GSE116256!
    # First load anchors + top 2000 shared genes? Even cleaner: load GSE185381 metadata/counts on a fast 2000-gene screen,
    # OR build a rich 512-gene panel: all shared ANCHOR_GENES (~175) + top 337 high-variance genes from GSE116256+GSE185381!
    anchors_shared = [g for g in dict.fromkeys(ANCHOR_GENES) if g in set(shared)]
    print(f"Anchor hematopoiesis/AML genes in shared intersection: {len(anchors_shared)}", flush=True)

    # Quick variance ranker strictly on GSE116256 (training cohort only — zero test leakage!)
    g_var = defaultdict(list)
    dem_files = sorted(glob.glob(os.path.join(DATA, "gse116256", "*.dem.txt.gz")))[:12]
    shared_set = set(shared)
    for f in dem_files:
        if any(cl in f.upper() for cl in ("MUTZ", "OCI-AML", "34P")):
            continue
        with gzip.open(f, "rt") as fh:
            fh.readline()
            for line in fh:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                g = line[:tab].strip()
                if g not in shared_set or g in anchors_shared:
                    continue
                vals = np.fromstring(line[tab + 1:], sep="\t", dtype=np.float32)
                if len(vals) > 0:
                    g_var[g].append(float(np.log1p(vals.mean())))
    var_ranked = sorted(
        [(float(np.std(v)), g) for g, v in g_var.items() if len(v) >= 6],
        reverse=True,
    )
    panel_genes = list(anchors_shared) + [g for _, g in var_ranked[: max(0, N_GENES - len(anchors_shared))]]
    print(f"Final cross-platform panel: {len(panel_genes)} genes (anchors={len(anchors_shared)}, HVGs={len(panel_genes)-len(anchors_shared)})", flush=True)

    rng = np.random.default_rng(42)
    print("Loading 4 cohorts...", flush=True)
    b185 = load_gse185381(panel_genes, rng)
    print(f"  GSE185381 (10x): {len(b185)} donors (AML={sum(b['y']==1 for b in b185)}, Ctrl={sum(b['y']==0 for b in b185)})", flush=True)
    b235 = load_gse235857(panel_genes, rng)
    print(f"  GSE235857 (10x): {len(b235)} samples (AML={sum(b['y']==1 for b in b235)}, Ctrl={sum(b['y']==0 for b in b235)})", flush=True)
    b120 = load_gse120221(panel_genes, rng)
    print(f"  GSE120221 (10x): {len(b120)} healthy BM donors", flush=True)
    b116 = load_gse116256(panel_genes, rng)
    print(f"  GSE116256 (Seq-Well): {len(b116)} aspirates (AML={sum(b['y']==1 for b in b116)}, Ctrl={sum(b['y']==0 for b in b116)})", flush=True)

    # =========================================================================
    # EVAL 1: STRICT ZERO-SHOT CROSS-COHORT (Leave-Entire-10x-Cohorts-Out!)
    # Train ONLY on GSE185381 (10x) + GSE116256 (Seq-Well)
    # Test ZERO-SHOT on UNSEEN GSE235857 (6 10x AML + 6 10x Healthy)
    #               AND UNSEEN GSE120221 (25 10x Healthy BM)
    #               AND 10% MRD spike-ins (10% GSE235857 AML + 90% GSE120221 Healthy)
    # =========================================================================
    print("\n=== EVAL 1: STRICT ZERO-SHOT CROSS-COHORT (Train: GSE185381 + GSE116256 -> Test: GSE235857 + GSE120221 + 10% MRD) ===", flush=True)
    tr_z = b185 + b116
    y_tr_z = np.array([b["y"] for b in tr_z], dtype=int)
    grp_tr_z = np.array([b["donor"] for b in tr_z])

    # Internal OOF Platt on tr_z (5-fold donor-grouped) so threshold 0.5 is calibrated strictly on train!
    sgkf_z = StratifiedGroupKFold(n_splits=5)
    oof_mil_z = np.zeros(len(tr_z), dtype=np.float64)
    oof_pb_z = np.zeros(len(tr_z), dtype=np.float64)
    for fidx, (ti, vi) in enumerate(sgkf_z.split(np.zeros(len(tr_z)), y_tr_z, grp_tr_z)):
        sub_tr = [tr_z[i] for i in ti]
        sub_va = [tr_z[i] for i in vi]
        m_f, mu_f, sd_f = fit_mil_ensemble(sub_tr, device, seeds=[42, 137], epochs=32, mrd_aug_per_epoch=12)
        oof_mil_z[vi], _ = predict_mil_ensemble(m_f, mu_f, sd_f, sub_va)
        pb_clf, pb_mu, pb_sd = fit_pseudobulk_baseline(sub_tr)
        oof_pb_z[vi] = predict_pseudobulk(pb_clf, pb_mu, pb_sd, sub_va)
    pa_mil_z, pb_mil_z = fit_platt(oof_mil_z, y_tr_z)
    pa_pb_z, pb_pb_z = fit_platt(oof_pb_z, y_tr_z)

    # Fit full zero-shot train models on GSE185381 + GSE116256
    mil_z, mu_z, sd_z = fit_mil_ensemble(tr_z, device, seeds=SEEDS, epochs=38, mrd_aug_per_epoch=16)
    pb_z, pb_mu_z, pb_sd_z = fit_pseudobulk_baseline(tr_z)

    # Zero-shot test sets
    b235_aml = [b for b in b235 if b["y"] == 1]
    mrd_10 = build_mrd_spike_bags(b235_aml, b120, frac=0.10, rng=np.random.default_rng(77))
    mrd_20 = build_mrd_spike_bags(b235_aml, b120, frac=0.20, rng=np.random.default_rng(88))

    def eval_zero_shot(name, pred_fn, pa, pb):
        s235 = pred_fn(b235)
        p235 = expit(pa * s235 + pb)
        y235 = np.array([b["y"] for b in b235], dtype=int)

        s120 = pred_fn(b120)
        p120 = expit(pa * s120 + pb)

        sm10 = pred_fn(mrd_10)
        pm10 = expit(pa * sm10 + pb)

        sm20 = pred_fn(mrd_20)
        pm20 = expit(pa * sm20 + pb)

        # Combined unseen 10x test: GSE235857 (6 AML + 6 Healthy) + GSE120221 (25 Healthy)
        y_all = np.concatenate([y235, np.zeros(len(b120), dtype=int)])
        p_all = np.concatenate([p235, p120])

        # 10% MRD vs 25 unseen 10x Healthy BM (Oetjen)
        y_m10 = np.concatenate([np.ones(len(mrd_10), dtype=int), np.zeros(len(b120), dtype=int)])
        p_m10 = np.concatenate([pm10, p120])

        y_m20 = np.concatenate([np.ones(len(mrd_20), dtype=int), np.zeros(len(b120), dtype=int)])
        p_m20 = np.concatenate([pm20, p120])

        res = {
            "gse235857_auroc": round(float(roc_auc_score(y235, p235)), 4),
            "gse235857_aml_sens_at_0.5": round(float(np.mean(p235[y235 == 1] >= 0.5)), 4),
            "gse235857_healthy_spec_at_0.5": round(float(np.mean(p235[y235 == 0] < 0.5)), 4),
            "gse235857_healthy_mean_p": round(float(np.mean(p235[y235 == 0])), 4),
            "gse235857_aml_mean_p": round(float(np.mean(p235[y235 == 1])), 4),
            "gse120221_unseen_10x_healthy_spec_at_0.5": round(float(np.mean(p120 < 0.5)), 4),
            "gse120221_unseen_10x_healthy_spec_at_0.35": round(float(np.mean(p120 < 0.35)), 4),
            "gse120221_unseen_10x_healthy_mean_p": round(float(np.mean(p120)), 4),
            "unseen_10x_combined_auroc": round(float(roc_auc_score(y_all, p_all)), 4),
            "unseen_10x_combined_brier": round(float(brier_score_loss(y_all, p_all)), 4),
            "mrd_10pct_vs_unseen_10x_healthy_auroc": round(float(roc_auc_score(y_m10, p_m10)), 4),
            "mrd_10pct_sens_at_0.5": round(float(np.mean(pm10 >= 0.5)), 4),
            "mrd_10pct_mean_p": round(float(np.mean(pm10)), 4),
            "mrd_20pct_vs_unseen_10x_healthy_auroc": round(float(roc_auc_score(y_m20, p_m20)), 4),
            "mrd_20pct_sens_at_0.5": round(float(np.mean(pm20 >= 0.5)), 4),
        }
        print(f"  [{name}] GSE235857 AUROC={res['gse235857_auroc']} (AML sens={res['gse235857_aml_sens_at_0.5']}, Ctrl spec={res['gse235857_healthy_spec_at_0.5']}) | "
              f"Oetjen GSE120221 10x Healthy Spec@0.5={res['gse120221_unseen_10x_healthy_spec_at_0.5']} (mean P={res['gse120221_unseen_10x_healthy_mean_p']}) | "
              f"10% MRD AUROC={res['mrd_10pct_vs_unseen_10x_healthy_auroc']} (sens@0.5={res['mrd_10pct_sens_at_0.5']}) | "
              f"20% MRD AUROC={res['mrd_20pct_vs_unseen_10x_healthy_auroc']}", flush=True)
        return res

    zs_pb = eval_zero_shot("Pseudobulk_L2", lambda bs: predict_pseudobulk(pb_z, pb_mu_z, pb_sd_z, bs), pa_pb_z, pb_pb_z)
    zs_mil = eval_zero_shot("GatedAttnMIL_3seed", lambda bs: predict_mil_ensemble(mil_z, mu_z, sd_z, bs)[0], pa_mil_z, pb_mil_z)

    # =========================================================================
    # EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV + MALIGNANT ATTENTION AUROC
    # =========================================================================
    print("\n=== EVAL 2: ALL-4-COHORT DONOR-GROUPED 5-FOLD CV ===", flush=True)
    all_bags = b185 + b235 + b120 + b116
    y_all = np.array([b["y"] for b in all_bags], dtype=int)
    grp_all = np.array([b["donor"] for b in all_bags])
    plat_all = np.array([b["platform"] for b in all_bags])
    coh_all = np.array([b["cohort"] for b in all_bags])

    sgkf = StratifiedGroupKFold(n_splits=5)
    oof_mil = np.zeros(len(all_bags), dtype=np.float64)
    oof_pb = np.zeros(len(all_bags), dtype=np.float64)
    cell_mal_aurocs_185 = []
    cell_mal_aurocs_116 = []

    for fidx, (ti, vi) in enumerate(sgkf.split(np.zeros(len(all_bags)), y_all, grp_all)):
        sub_tr = [all_bags[i] for i in ti]
        sub_va = [all_bags[i] for i in vi]
        m_f, mu_f, sd_f = fit_mil_ensemble(sub_tr, device, seeds=SEEDS, epochs=38, mrd_aug_per_epoch=16)
        s_va, a_va = predict_mil_ensemble(m_f, mu_f, sd_f, sub_va)
        oof_mil[vi] = s_va

        pb_clf, pb_mu, pb_sd = fit_pseudobulk_baseline(sub_tr)
        oof_pb[vi] = predict_pseudobulk(pb_clf, pb_mu, pb_sd, sub_va)

        # Unsupervised malignant-cell localization AUROC on held-out AML donors!
        for b, a in zip(sub_va, a_va):
            if b["y"] == 1 and b["mal"] is not None:
                valid = b["mal"] >= 0
                if valid.sum() >= 30 and len(np.unique(b["mal"][valid])) == 2:
                    auc_c = float(roc_auc_score(b["mal"][valid], a[valid]))
                    if b["cohort"] == "GSE185381":
                        cell_mal_aurocs_185.append(auc_c)
                    elif b["cohort"] == "GSE116256":
                        cell_mal_aurocs_116.append(auc_c)
        print(f"  Fold {fidx+1}/5 done (val n={len(vi)}, AML={int(y_all[vi].sum())}, Ctrl={int((y_all[vi]==0).sum())})", flush=True)

    pa_mil, pb_mil = fit_platt(oof_mil, y_all)
    pa_pb, pb_pb = fit_platt(oof_pb, y_all)
    p_oof_mil = expit(pa_mil * oof_mil + pb_mil)
    p_oof_pb = expit(pa_pb * oof_pb + pb_pb)

    def summarize_cv(name, p_oof):
        out = {
            "overall_auroc": round(float(roc_auc_score(y_all, p_oof)), 4),
            "overall_auprc": round(float(average_precision_score(y_all, p_oof)), 4),
            "overall_brier": round(float(brier_score_loss(y_all, p_oof)), 4),
            "10x_healthy_spec_at_0.5": round(float(np.mean(p_oof[(plat_all == "10x") & (y_all == 0)] < 0.5)), 4),
            "10x_aml_sens_at_0.5": round(float(np.mean(p_oof[(plat_all == "10x") & (y_all == 1)] >= 0.5)), 4),
            "seqwell_healthy_spec_at_0.5": round(float(np.mean(p_oof[(plat_all == "seqwell") & (y_all == 0)] < 0.5)), 4),
            "seqwell_aml_sens_at_0.5": round(float(np.mean(p_oof[(plat_all == "seqwell") & (y_all == 1)] >= 0.5)), 4),
            "per_cohort": {},
        }
        for coh in sorted(set(coh_all)):
            m = coh_all == coh
            yc = y_all[m]
            pc = p_oof[m]
            d = {"n": int(m.sum()), "n_aml": int(yc.sum()), "n_ctrl": int((yc == 0).sum())}
            if len(np.unique(yc)) == 2:
                d["auroc"] = round(float(roc_auc_score(yc, pc)), 4)
                d["aml_sens_0.5"] = round(float(np.mean(pc[yc == 1] >= 0.5)), 4)
                d["ctrl_spec_0.5"] = round(float(np.mean(pc[yc == 0] < 0.5)), 4)
            elif yc.sum() == 0:
                d["ctrl_spec_0.5"] = round(float(np.mean(pc < 0.5)), 4)
                d["ctrl_mean_p"] = round(float(np.mean(pc)), 4)
            out["per_cohort"][coh] = d
        print(f"  [{name}] 4-Cohort CV AUROC={out['overall_auroc']} AUPRC={out['overall_auprc']} Brier={out['overall_brier']} | "
              f"10x Healthy Spec={out['10x_healthy_spec_at_0.5']} 10x AML Sens={out['10x_aml_sens_at_0.5']} | "
              f"Seq-Well Healthy Spec={out['seqwell_healthy_spec_at_0.5']} Seq-Well AML Sens={out['seqwell_aml_sens_at_0.5']}", flush=True)
        return out

    cv_pb = summarize_cv("Pseudobulk_L2", p_oof_pb)
    cv_mil = summarize_cv("GatedAttnMIL_3seed", p_oof_mil)
    cv_mil["malignant_cell_attention_auroc_gse185381_mean"] = round(float(np.mean(cell_mal_aurocs_185)), 4) if cell_mal_aurocs_185 else None
    cv_mil["malignant_cell_attention_auroc_gse185381_n_donors"] = len(cell_mal_aurocs_185)
    cv_mil["malignant_cell_attention_auroc_gse116256_mean"] = round(float(np.mean(cell_mal_aurocs_116)), 4) if cell_mal_aurocs_116 else None
    cv_mil["malignant_cell_attention_auroc_gse116256_n_donors"] = len(cell_mal_aurocs_116)
    print(f"  Unsupervised Malignant-Cell Attention AUROC: GSE185381={cv_mil['malignant_cell_attention_auroc_gse185381_mean']} (n={len(cell_mal_aurocs_185)}) | "
          f"GSE116256={cv_mil['malignant_cell_attention_auroc_gse116256_mean']} (n={len(cell_mal_aurocs_116)})", flush=True)

    # =========================================================================
    # FIT FINAL 4-COHORT PRODUCTION 3-SEED PURE-NUMPY WEIGHTS (<500 KB)
    # =========================================================================
    print("\nTraining final 4-cohort production 3-seed GatedAttentionMIL for pure-NumPy export...", flush=True)
    final_models, final_mu, final_sd = fit_mil_ensemble(all_bags, device, seeds=SEEDS, epochs=40, mrd_aug_per_epoch=16)

    # Save compact .npz (zero PyTorch needed at runtime!)
    save_dict = {
        "genes": np.array(panel_genes, dtype=object),
        "mu": final_mu.astype(np.float32),
        "sd": final_sd.astype(np.float32),
        "platt_a": np.array([pa_mil], dtype=np.float32),
        "platt_b": np.array([pb_mil], dtype=np.float32),
        "t_control": np.array([0.35], dtype=np.float32),
        "t_aml": np.array([0.65], dtype=np.float32),
        "n_seeds": np.array([len(final_models)], dtype=np.int32),
    }
    for si, m in enumerate(final_models):
        for k, v in m.items():
            save_dict[f"s{si}_{k}"] = v.astype(np.float32)
    np.savez_compressed(OUT_NPZ, **save_dict)
    npz_kb = os.path.getsize(OUT_NPZ) / 1024.0
    print(f"Exported pure-NumPy weights: {OUT_NPZ} ({npz_kb:.1f} KB)", flush=True)

    gate3_pass = bool(
        zs_mil["gse120221_unseen_10x_healthy_spec_at_0.5"] >= 0.85
        and zs_mil["gse235857_auroc"] >= 0.85
        and zs_mil["mrd_10pct_vs_unseen_10x_healthy_auroc"] >= 0.85
    )

    report = {
        "experiment": "MOSAIC-AML Improvement #4 — Multi-Platform Paired 10x + Seq-Well Gated Attention-MIL",
        "hardware": torch.cuda.get_device_name(0) if device.type == "cuda" else "CPU",
        "runtime_sec": round(time.time() - t0, 1),
        "n_genes": len(panel_genes),
        "n_anchor_genes": len(anchors_shared),
        "cohorts": {
            "GSE185381_10x": {"n_bags": len(b185), "n_aml": sum(b["y"] == 1 for b in b185), "n_ctrl": sum(b["y"] == 0 for b in b185)},
            "GSE235857_10x": {"n_bags": len(b235), "n_aml": sum(b["y"] == 1 for b in b235), "n_ctrl": sum(b["y"] == 0 for b in b235)},
            "GSE120221_10x": {"n_bags": len(b120), "n_aml": 0, "n_ctrl": len(b120)},
            "GSE116256_seqwell": {"n_bags": len(b116), "n_aml": sum(b["y"] == 1 for b in b116), "n_ctrl": sum(b["y"] == 0 for b in b116)},
        },
        "eval1_zero_shot_cross_cohort": {
            "train_cohorts": ["GSE185381 (10x)", "GSE116256 (Seq-Well)"],
            "test_cohorts": ["GSE235857 (unseen 10x AML + Healthy)", "GSE120221 (25 unseen 10x Healthy BM)", "10% & 20% MRD spike-ins"],
            "pseudobulk_l2": zs_pb,
            "gated_attention_mil_3seed": zs_mil,
            "previous_seqwell_only_10x_healthy_spec": 0.04,
        },
        "eval2_all4_cohort_donor_grouped_5fold_cv": {
            "pseudobulk_l2": cv_pb,
            "gated_attention_mil_3seed": cv_mil,
            "platt_a": round(pa_mil, 4),
            "platt_b": round(pb_mil, 4),
        },
        "promotion_gate3_pass": gate3_pass,
        "exported_weights_npz": OUT_NPZ,
        "exported_weights_kb": round(npz_kb, 1),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nDONE! Gate 3 PASS = {gate3_pass} | Saved {OUT_JSON} ({report['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
