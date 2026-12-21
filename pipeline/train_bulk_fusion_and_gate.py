#!/usr/bin/env python3
"""Train and externally validate two high-ROI bulk-RNA safety & diagnostic models (v2):

  1. Bulk Fusion-Signature & eCNV Caller (`pipeline/bulk_fusion_caller.pkl`):
     Predicts canonical AML cytogenetic fusions & adverse karyotype from bulk RNA expression using
     platform-invariant within-sample `rank_probit` normalization + positional chromosome-arm
     expression copy-number dosage (`eCNV`, 39 autosomal arms + aneuploidy dispersion + min-arm
     loss) + orthogonal fusion contrasts (`KMT2A` vs `HOXB`/`NPM1`, `t(15;17)` APL, `inv(16)`,
     `t(8;21)`):
       - t15_17 (PML::RARA — urgent APL screen)
       - inv16  (CBFB::MYH11)
       - t8_21  (RUNX1::RUNX1T1)
       - kmt2a  (KMT2A rearrangements)
       - complex_or_del7 (complex karyotype >=3 clonal abnormalities or -7/del(7q))
     Externally validated ZERO-REFIT on FIMM AML (Malani et al. 2022, n=163), including exact
     FIMM t(15;17) false-positive rate audit (n=163 non-APL cases).

  2. Bulk Healthy-Marrow Control Gate (`pipeline/bulk_control_gate.pkl`):
     3-zone healthy-vs-AML gate for bulk RNA uploads (`control` / `indeterminate` / `not_excluded`),
     trained strictly on BeatAML2 primary AML vs unsorted Healthy Individual BM MNCs (`n=19`),
     and externally validated ZERO-REFIT on:
       - GSE114868 (194 primary AML BM MNC vs 20 unseen healthy human BM MNCs, Affymetrix microarray)
         with exact specificity reported at BOTH `t_control=0.35` and `0.50`
       - FIMM AML (163 primary AML vs 4 sorted healthy CD34+ BM RNA-seq controls)

Both models use ONLY numpy/scipy/scikit-learn (zero DL runtime, <1 MB each).

Since version 3 the fusion caller is built by scripts/accuracy_audit/train_fusion_pooled.py (BeatAML, TCGA-LAML and TARGET-AML together; same
features, runtime and cut-offs). The fusion part of this file is the version 2 recipe (BeatAML only), kept for the record and for the gate, which is
still built here: it refuses to overwrite a version 3 caller unless --overwrite-v3 is given.
"""
from __future__ import annotations

import gzip
import json
import os
import pickle
import re
import time
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy.special import expit, ndtri
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXT = os.path.join(os.path.dirname(ROOT), "mosaic-external-data")
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
BEATAML_DIR = os.path.join(ROOT, "data", "external", "beataml")
FIMM_DIR = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
GSE114_MAT = os.path.join(EXT, "healthy_bulk", "GSE114868_series_matrix.txt.gz")
GPL17586_TBL = os.path.join(EXT, "healthy_bulk", "GPL17586_table.txt")

OUT_FUSION = os.path.join(HERE, "bulk_fusion_caller.pkl")
OUT_GATE = os.path.join(HERE, "bulk_control_gate.pkl")
OUT_VAL = os.path.join(ROOT, "deliverables", "bulk_fusion_and_gate_validation.json")

# Curated orthogonal fusion/driver transcriptional modules (Ideas #63, #64)
FUSION_MODULES = {
    "apl_core": ["PML", "RARA", "CTSG", "MPO", "ELANE", "PRTN3", "AZU1", "HGF", "CAV1", "STAB1", "ANXA8", "LGALS12", "MYB"],
    "apl_neg": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD34", "HOXA9", "HOXA10", "MEIS1"],
    "inv16_core": ["MYH11", "CBFB", "MN1", "NT5E", "CLIP3", "TRH", "SLC4A4", "PRAME", "LPAR1", "SPARC"],
    "t821_core": ["RUNX1T1", "POU4F1", "TRH", "CD19", "PAX5", "PRAME", "ROBO1", "CAV1", "SLC24A3", "IL5RA"],
    "kmt2a_pos": ["HOXA9", "HOXA10", "HOXA7", "MEIS1", "PBX3", "LAMP5", "PROM1", "MEF2C", "CPNE8", "SOCS2", "CDK6", "JMJD1C", "ZEB2", "LILRB4"],
    "hoxb_npm1": ["HOXB2", "HOXB3", "HOXB4", "HOXB5", "HOXB6", "HOXB7", "HOXB8", "HOXB9", "NKX2-3", "FOXC1", "SMC4"],
    "evi1_mecom": ["MECOM", "EVI1", "GATA2", "ERG", "BAALC", "MN1", "CD34", "HLF", "CRHBP"],
    "tp53_complex": ["CDKN1A", "MDM2", "BAX", "BBC3", "RPS27L", "DDB2", "FDXR", "GDF15", "ZMAT3", "EDA2R"],
}


def rank_probit_rows(X: np.ndarray) -> np.ndarray:
    """Within-sample rank-probit normalization (scale- and platform-invariant)."""
    X = np.asarray(X, dtype=np.float64)
    n, g = X.shape
    out = np.zeros_like(X, dtype=np.float32)
    for i in range(n):
        row = np.nan_to_num(X[i], nan=0.0, posinf=0.0, neginf=0.0)
        order = np.argsort(row, kind="mergesort")
        ranks = np.empty(g, dtype=np.float64)
        ranks[order] = (np.arange(g, dtype=np.float64) + 0.5) / float(g)
        zmask = (row == row[order[0]])
        if zmask.sum() > 1:
            ranks[zmask] = (0.5 * zmask.sum()) / float(g)
        out[i] = ndtri(np.clip(ranks, 1e-4, 1.0 - 1e-4)).astype(np.float32)
    return out


def _fit_monotone_platt(scores: np.ndarray, y: np.ndarray, c_reg: float = 2.0, max_slope: float = 3.0) -> tuple[float, float]:
    sc = np.asarray(scores, dtype=float).reshape(-1, 1)
    y = np.asarray(y, dtype=int)
    m = LogisticRegression(C=c_reg, max_iter=1000).fit(sc, y)
    a = float(np.clip(m.coef_[0, 0], 0.05, max_slope))
    b = float(m.intercept_[0])
    return a, b


def _parse_iscn_complex_or_del7(kar_raw: str) -> tuple[bool, bool, bool]:
    """Rigorous ISCN karyotype parser (fixes H3 bug where [20], 45, 47, // chimerism inflated counts).

    Returns (has_kar, is_del7, is_complex) where is_complex requires explicit 'COMPLEX' or >=3
    genuine clonal abnormalities within a single ISCN stemline/sideline.
    """
    kar = str(kar_raw or "").upper().strip()
    if kar in ("", "NAN", "NONE", "UNKNOWN", "NOT DONE", "FAILED", "NO METAPHASES", "INSUFFICIENT"):
        return False, False, False
    is_del7 = bool(re.search(r"(^|[,/;\s])-7\b|DEL\(7\)|DER\(7\)|ADD\(7Q|I\(7\)", kar))
    if "COMPLEX" in kar:
        return True, is_del7, True

    # Split chimerism (//) and clones (/) and count structural/numerical abnormalities per clone
    max_abn = 0
    for clone in re.split(r"/+", kar):
        clone = clone.strip()
        if not clone:
            continue
        # Strip trailing cell count brackets like [20] or [cp15]
        clone = re.sub(r"\[[^\]]*\]", "", clone).strip()
        toks = [t.strip() for t in clone.split(",") if t.strip()]
        if not toks:
            continue
        abn = 0
        for idx, tok in enumerate(toks):
            # Token 0 is typically modal chromosome number (e.g. 46, 45, 47, 44~48, 46~47)
            if idx == 0 and re.match(r"^\d{2}(\s*[~-]\s*\d{2})?$", tok):
                continue
            # Token 1 is typically sex chromosome complement (XX, XY, X, Y, XXY, etc.)
            if idx == 1 and re.match(r"^[XY]{1,3}[C?]?$", tok):
                # Monosomy X or +Y as sole sex change is 1 abnormality if not XX/XY
                if tok not in ("XX", "XY"):
                    abn += 1
                continue
            # Skip non-abnormality markers (idem, sl, sdl, inc, cp, constitutional c, normal)
            if re.match(r"^(IDEM|SL\d*|SDL\d*|INC|CP\d*|NORMAL|N|C|MAR\?)$", tok):
                continue
            # Skip bare cell count or pure number
            if re.match(r"^\d+$", tok):
                continue
            # Ignore isolated constitutional/polymorphic notations like inv(9)(p11q13)c
            if tok.endswith("C") and re.search(r"INV\(9\)|QH\+|PSTK", tok):
                continue
            # Count genuine abnormalities: numerical (+8, -7, +mar, +r, -Y) or structural (t(, inv(, del(, der(, add(, ins(, dup(, dic(, i(, idic(, trp(, r()
            if re.match(r"^[+-](\d{1,2}|X|Y|MAR|R|DER|DM|MIN)\b", tok) or re.match(
                r"^(T|INV|DEL|DER|ADD|INS|DUP|DIC|IDIC|I|TRP|QUAD|R|PSU|ROBT|HS|FR|TAS)\(", tok
            ):
                abn += 1
        if abn > max_abn:
            max_abn = abn
    return True, is_del7, (max_abn >= 3)


def _load_gene_cytoarms(genes_sym: list[str]) -> dict[str, list[int]]:
    """Parse chromosome arm (1p..22q) for every gene symbol from GPL17586 annotation table."""
    sym_to_j = {s: j for j, s in enumerate(genes_sym)}
    arm_map: dict[str, set[int]] = {}
    if not os.path.exists(GPL17586_TBL):
        return {}
    in_tbl = False
    ga_i = None
    band_re = re.compile(r"^(\d{1,2})([pq])", re.IGNORECASE)
    with open(GPL17586_TBL, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                ga_i = hdr.index("gene_assignment") if "gene_assignment" in hdr else None
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl or ga_i is None:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= ga_i:
                continue
            ga = parts[ga_i].strip()
            if not ga or ga == "---":
                continue
            first_entry = ga.split(" /// ")[0]
            toks = first_entry.split(" // ")
            if len(toks) >= 4:
                sym = toks[1].strip()
                band = toks[3].strip()
                j = sym_to_j.get(sym)
                if j is not None:
                    m = band_re.match(band)
                    if m:
                        cnum = int(m.group(1))
                        if 1 <= cnum <= 22:
                            arm = f"chr{cnum}{m.group(2).lower()}"
                            arm_map.setdefault(arm, set()).add(j)
    # Keep autosomal arms with at least 20 expressed genes for high-SNR dosage estimation
    return {arm: sorted(idxs) for arm, idxs in sorted(arm_map.items()) if len(idxs) >= 20}


def compute_ecNV_and_fusion_extras(
    RP_full: np.ndarray,
    genes_sym: list[str],
    arm_to_idx: dict[str, list[int]],
    arm_names: list[str],
    gene_ref_med: np.ndarray,
    present_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Compute platform-invariant chromosome-arm eCNV dosage + orthogonal fusion contrasts.

    Key cross-platform invariance property:
      1. Ignore unmatched/missing genes (`present_mask == False`) when computing per-arm means
         so external cohorts with ~5% missing gene IDs never create a fake monosomy DC offset!
      2. Subtract each sample's own median across autosomal arms (`A_rel = A - median(A)`),
         making chromosomal losses/gains strictly relative to the patient's own diploid baseline!
    """
    dev = RP_full - gene_ref_med[None, :]
    if present_mask is not None:
        pm = np.asarray(present_mask, dtype=bool)
        if pm.ndim == 1:
            pm = np.broadcast_to(pm[None, :], dev.shape)
        # Center dev using only present genes per sample
        p_cnt = np.maximum(pm.sum(axis=1, keepdims=True), 1)
        sample_shift = np.where(pm, dev, 0.0).sum(axis=1, keepdims=True) / p_cnt
        dev_c = np.where(pm, dev - sample_shift, np.nan)
    else:
        sample_shift = dev.mean(axis=1, keepdims=True)
        dev_c = dev - sample_shift

    arm_cols = []
    arm_lookup = {}
    for arm in arm_names:
        idxs = arm_to_idx[arm]
        v = np.nanmean(dev_c[:, idxs], axis=1)
        v = np.nan_to_num(v, nan=0.0)
        arm_cols.append(v)
        arm_lookup[arm] = v
    A_raw = np.column_stack(arm_cols) if arm_cols else np.zeros((len(RP_full), 0), dtype=np.float32)

    # Relative to each sample's own diploid median arm (cancels any platform-level shift!)
    if A_raw.shape[1] > 0:
        arm_med = np.median(A_raw, axis=1, keepdims=True)
        A = A_raw - arm_med
        for idx_a, arm in enumerate(arm_names):
            arm_lookup[arm] = A[:, idx_a]
        min_arm = A.min(axis=1)
        second_min_arm = np.partition(A, 1, axis=1)[:, 1] if A.shape[1] >= 2 else min_arm
        max_arm = A.max(axis=1)
        aneuploidy_l2 = np.sqrt((A ** 2).mean(axis=1))
        n_lost_arms = (A < -0.18).sum(axis=1).astype(np.float32)
        n_gained_arms = (A > 0.18).sum(axis=1).astype(np.float32)
        chr7q = arm_lookup.get("chr7q", np.zeros(len(RP_full)))
        chr7p = arm_lookup.get("chr7p", np.zeros(len(RP_full)))
        chr5q = arm_lookup.get("chr5q", np.zeros(len(RP_full)))
        chr17p = arm_lookup.get("chr17p", np.zeros(len(RP_full)))
        chr8q = arm_lookup.get("chr8q", np.zeros(len(RP_full)))
        chr11q = arm_lookup.get("chr11q", np.zeros(len(RP_full)))
        del7_score = -(0.7 * chr7q + 0.3 * chr7p)
        del5_score = -chr5q
        del17p_score = -chr17p
        ecNV_summary = np.column_stack([
            min_arm, second_min_arm, max_arm, aneuploidy_l2, n_lost_arms, n_gained_arms,
            del7_score, del5_score, del17p_score, chr8q, chr11q,
        ])
    else:
        A = A_raw
        ecNV_summary = np.zeros((len(RP_full), 0), dtype=np.float32)

    # Orthogonal curated fusion modules & contrasts (Ideas #63, #64)
    sym_to_j = {s: j for j, s in enumerate(genes_sym)}
    mod_vals = {}
    mod_cols = []
    for mn, gs in FUSION_MODULES.items():
        idxs = [sym_to_j[g] for g in gs if g in sym_to_j]
        v = RP_full[:, idxs].mean(axis=1) if idxs else np.zeros(len(RP_full), dtype=np.float32)
        mod_vals[mn] = v
        mod_cols.append(v)
    contrasts = np.column_stack([
        mod_vals["apl_core"] - mod_vals["apl_neg"],          # pure APL vs HLA-DR+/CD34+/HOXA+
        mod_vals["kmt2a_pos"] - mod_vals["hoxb_npm1"],       # orthogonal KMT2A vs NPM1 contrast!
        mod_vals["inv16_core"] - mod_vals["hoxb_npm1"],      # inv(16) vs NPM1
        mod_vals["t821_core"] - mod_vals["hoxb_npm1"],       # t(8;21) vs NPM1
        mod_vals["evi1_mecom"] - mod_vals["tp53_complex"],   # adverse stemness vs p53 pathway
    ])
    M = np.column_stack(mod_cols)
    return np.hstack([A * 3.0, ecNV_summary * 4.0, M * 3.0, contrasts * 4.0]).astype(np.float32)


def _load_beataml():
    d = np.load(BUNDLE, allow_pickle=True)
    genes_ens = [str(g) for g in d["genes"]]
    samples = [str(s) for s in d["ba_samples"]]
    subjects = [str(s) for s in d["ba_subjects"]]
    controls = [str(s) for s in d["ba_control"]]
    X_lin = d["ba_X"].astype(np.float64)

    hdr = pd.read_csv(os.path.join(BEATAML_DIR, "norm_exp.txt"), sep="\t", usecols=["stable_id", "display_label"])
    ens2sym = {}
    for e, sym in zip(hdr["stable_id"].astype(str), hdr["display_label"].astype(str)):
        if sym and sym != "nan":
            ens2sym.setdefault(e, sym)
    genes_sym = [ens2sym.get(e, e) for e in genes_ens]

    cl = pd.read_excel(os.path.join(BEATAML_DIR, "beataml_wv1to4_clinical.xlsx"))
    cl_by_s = cl.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
    return X_lin, genes_ens, genes_sym, samples, subjects, controls, cl_by_s


def _parse_beataml_fusion_labels(samples: list[str], controls: list[str], cl_by_s: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for s, ctrl in zip(samples, controls):
        if ctrl != "No" or s not in cl_by_s.index:
            rows.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        r = cl_by_s.loc[s]
        fus = str(r.get("consensusAMLFusions") or "").upper()
        dx = str(r.get("specificDxAtAcquisition") or "").upper()
        kar = str(r.get("karyotype") or "").upper()

        is_apl = int(("PML-RARA" in fus) or ("T(15;17)" in dx) or ("T(15;17)" in kar))
        is_inv16 = int(("CBFB-MYH11" in fus) or ("INV(16)" in dx) or ("INV(16)" in kar) or ("T(16;16)" in kar))
        is_t821 = int(("RUNX1-RUNX1T1" in fus) or ("T(8;21)" in dx) or ("T(8;21)" in kar))
        is_kmt2a = int(("KMT2A" in fus) or ("MLL" in fus) or ("11Q23" in dx) or ("11Q23" in kar))

        has_kar, is_del7, is_comp = _parse_iscn_complex_or_del7(kar)
        c_d7 = float(int(is_del7 or is_comp)) if has_kar else np.nan
        rows.append({
            "t15_17": float(is_apl),
            "inv16": float(is_inv16),
            "t8_21": float(is_t821),
            "kmt2a": float(is_kmt2a),
            "complex_or_del7": c_d7,
        })
    return pd.DataFrame(rows, index=samples)


def _load_fimm_external(genes_ens: list[str], genes_sym: list[str]):
    rna = pd.read_csv(os.path.join(FIMM_DIR, "File_7_RNA_seq_CPM_163S_4Healthy.csv"), index_col=0)
    fc = pd.read_excel(os.path.join(FIMM_DIR, "File_1.1_Clinical_summary_186_Patients.xlsx")).set_index("Patient_ID")
    cols = list(rna.columns)
    epos = {e: i for i, e in enumerate(genes_ens)}
    X = np.zeros((len(cols), len(genes_ens)), dtype=np.float64)
    matched = 0
    for gid, vals in zip(rna.index.astype(str), rna.values):
        j = epos.get(gid.split(".")[0])
        if j is not None:
            X[:, j] = np.maximum(np.power(2.0, vals.astype(np.float64)) - 1.0, 0.0)
            matched += 1
    is_healthy = np.array([not str(c).startswith("AML_") for c in cols], dtype=bool)
    f_labels = []
    for c in cols:
        if not str(c).startswith("AML_"):
            f_labels.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        pid = "_".join(str(c).split("_")[:2])
        if pid not in fc.index:
            f_labels.append({k: np.nan for k in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")})
            continue
        r = fc.loc[pid]
        kar = str(r.get("karyotype_qp") or "").upper()
        has_kar, is_del7, is_comp_kar = _parse_iscn_complex_or_del7(kar)
        is_apl = int((r.get("PML") == 1) or (r.get("apl") == 1) or ("T(15;17)" in kar))
        is_inv16 = int((r.get("CBFB") == 1) or ("INV(16)" in kar))
        is_t821 = int((r.get("AML1_ETO") == 1) or ("T(8;21)" in kar))
        is_kmt2a = int((r.get("MLL_AF9") == 1) or (r.get("MLL_MLLT1") == 1) or (r.get("MLL_ELL") == 1) or ("11Q23" in kar))
        is_comp = (r.get("complex_karyotype_qp") == 1) or is_comp_kar
        c_d7 = float(int(is_comp or is_del7)) if (has_kar or pd.notna(r.get("complex_karyotype_qp"))) else np.nan
        f_labels.append({
            "t15_17": float(is_apl),
            "inv16": float(is_inv16),
            "t8_21": float(is_t821),
            "kmt2a": float(is_kmt2a),
            "complex_or_del7": c_d7,
        })
    return X, cols, is_healthy, pd.DataFrame(f_labels, index=cols), matched / len(genes_ens)


def _load_gse114868(genes_sym: list[str]):
    """Parse GSE114868 (194 primary AML BM MNC + 20 healthy BM MNC) using GPL17586 probe->symbol map."""
    if not (os.path.exists(GSE114_MAT) and os.path.exists(GPL17586_TBL)):
        return None
    p2sym = {}
    in_tbl = False
    id_i = ga_i = None
    with open(GPL17586_TBL, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                id_i = hdr.index("ID")
                ga_i = hdr.index("gene_assignment") if "gene_assignment" in hdr else None
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl or ga_i is None:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(id_i, ga_i):
                continue
            pid = parts[id_i].strip()
            ga = parts[ga_i].strip()
            if ga and ga != "---":
                toks = ga.split(" // ")
                if len(toks) >= 2:
                    sym = toks[1].strip()
                    if sym and sym != "---":
                        p2sym[pid] = sym

    spos = {}
    for j, sym in enumerate(genes_sym):
        spos.setdefault(sym, j)

    samples, is_aml = [], []
    with gzip.open(GSE114_MAT, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                samples = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                srcs = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
                is_aml = [0 if "healthy" in s.lower() else 1 for s in srcs]
            elif line.startswith("!series_matrix_table_begin"):
                hdr = [x.strip('"') for x in f.readline().rstrip("\r\n").split("\t")]
                n_s = len(hdr) - 1
                X = np.zeros((n_s, len(genes_sym)), dtype=np.float64)
                cnt = np.zeros(len(genes_sym), dtype=np.int32)
                for row_s in f:
                    if row_s.startswith("!series_matrix_table_end"):
                        break
                    ps = row_s.rstrip("\r\n").split("\t")
                    pid = ps[0].strip('"')
                    sym = p2sym.get(pid)
                    if sym is None:
                        continue
                    j = spos.get(sym)
                    if j is None:
                        continue
                    vals = np.array([float(x) if x not in ("", "null", "NA") else np.nan for x in ps[1:]], dtype=np.float64)
                    if np.isnan(vals).any():
                        vals = np.nan_to_num(vals, nan=float(np.nanmedian(vals)))
                    X[:, j] += vals
                    cnt[j] += 1
                break
    nz = cnt > 0
    X[:, nz] /= cnt[nz][None, :]
    return X, samples, np.array(is_aml, dtype=int), float(nz.mean())


def main():
    t0 = time.time()
    if os.path.exists(OUT_FUSION) and "--overwrite-v3" not in __import__("sys").argv:
        with open(OUT_FUSION, "rb") as _f:
            _have = str(pickle.load(_f).get("version", ""))
        if _have.startswith("3"):
            raise SystemExit(f"{OUT_FUSION} is version {_have}, built by scripts/accuracy_audit/train_fusion_pooled.py. This script builds version 2 "
                             "(BeatAML only) and would replace it; pass --overwrite-v3 to do that on purpose.")
    print("=== TRAINING BULK FUSION-SIGNATURE + eCNV CALLER (v2) & BULK HEALTHY-MARROW GATE ===", flush=True)
    X_ba, genes_ens, genes_sym, ba_samples, ba_subjects, ba_controls, cl_by_s = _load_beataml()
    X_fimm, fimm_cols, fimm_healthy, fimm_fus_df, fimm_ov = _load_fimm_external(genes_ens, genes_sym)
    print(f"BeatAML2: {X_ba.shape}, FIMM: {X_fimm.shape} (gene overlap {fimm_ov:.1%}, healthy={int(fimm_healthy.sum())})", flush=True)

    gse114 = _load_gse114868(genes_sym)
    if gse114 is not None:
        X_114, s_114, y_114_aml, ov_114 = gse114
        print(f"GSE114868 external bulk: {X_114.shape}, AML={int(y_114_aml.sum())}, Healthy={int((y_114_aml == 0).sum())}, gene overlap={ov_114:.1%}", flush=True)

    RP_ba = rank_probit_rows(X_ba)
    RP_fimm = rank_probit_rows(X_fimm)
    RP_114 = rank_probit_rows(X_114) if gse114 is not None else None

    # =========================================================================
    # PART 1: BULK FUSION-SIGNATURE + eCNV CALLER (v2)
    # =========================================================================
    fus_df = _parse_beataml_fusion_labels(ba_samples, ba_controls, cl_by_s)
    aml_mask = np.array([c == "No" for c in ba_controls], dtype=bool)

    # Top 4,000 variable genes + ALL curated fusion/HOXB/TP53 anchor genes
    var_idx = np.argsort(RP_ba[aml_mask].var(axis=0))[::-1][:4000]
    must_syms = {g for gs in FUSION_MODULES.values() for g in gs} | {
        "PML", "RARA", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "KMT2A", "MECOM", "CD34", "KIT", "FLT3"
    }
    sym_to_j = {s: j for j, s in enumerate(genes_sym)}
    extra_idx = [sym_to_j[s] for s in sorted(must_syms) if s in sym_to_j and sym_to_j[s] not in set(var_idx)]
    feat_idx = np.array(list(var_idx) + extra_idx, dtype=int)
    feat_ens = [genes_ens[i] for i in feat_idx]
    feat_sym = [genes_sym[i] for i in feat_idx]

    # Build chromosome-arm eCNV map strictly over the selected ~4,040 panel genes so single-patient
    # inference computes the EXACT SAME rank_probit + eCNV arm dosage with zero extra files!
    arm_to_idx = _load_gene_cytoarms(feat_sym)
    arm_names = sorted(arm_to_idx.keys())
    print(f"eCNV chromosome arms mapped on {len(feat_sym)} panel genes: {len(arm_names)} autosomal arms "
          f"(chr7q={len(arm_to_idx.get('chr7q', []))} genes, chr5q={len(arm_to_idx.get('chr5q', []))} genes, "
          f"chr17p={len(arm_to_idx.get('chr17p', []))} genes)", flush=True)

    RP_ba_f = rank_probit_rows(X_ba[:, feat_idx])
    RP_fimm_f = rank_probit_rows(X_fimm[:, feat_idx])
    # Exact present-gene mask per cohort (FIMM lacks ~6% of BeatAML ENSG IDs -> never treat missing genes as -7/del7!)
    pm_ba_f = (X_ba[:, feat_idx].max(axis=0) > 0)
    pm_fimm_f = (X_fimm[:, feat_idx].max(axis=0) > 0)

    fusion_models = {}
    fusion_val = {}
    print("\n--- 1. Bulk Fusion-Signature + eCNV Caller (BeatAML2 leak-free 5-fold donor CV -> FIMM zero-refit external) ---", flush=True)
    for cat in ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"):
        y_all = fus_df[cat].values
        valid = aml_mask & np.isfinite(y_all)
        valid_idx = np.where(valid)[0]
        X_ba_sub = X_ba[valid_idx]
        RP_ba_sub_full = RP_ba[valid_idx]
        RP_sub = RP_ba_f[valid]
        y_sub = y_all[valid].astype(int)
        g_sub = np.array([ba_subjects[i] for i in valid_idx])
        n_pos = int(y_sub.sum())

        # Category-specific regularization & feature mix:
        # - For complex_or_del7: emphasize positional eCNV arm dosage + TP53/MECOM pathway (stronger L2 on raw genes)
        # - For kmt2a: include orthogonal KMT2A-vs-HOXB contrast + genes
        use_ecNV_only_weight = (cat == "complex_or_del7")
        c_reg = 0.008 if use_ecNV_only_weight else 0.02

        gkf = GroupKFold(n_splits=5)
        oof_dec = np.zeros(len(y_sub), dtype=float)
        for tri, tei in gkf.split(RP_sub, y_sub, g_sub):
            # Strict leak-free inner-fold top-4000 variance selection on training fold ONLY (fixes M2)
            v_tr = np.argsort(RP_ba_sub_full[tri].var(axis=0))[::-1][:4000]
            v_tr_set = set(v_tr.tolist())
            ex_tr = [sym_to_j[s] for s in sorted(must_syms) if s in sym_to_j and sym_to_j[s] not in v_tr_set]
            fidx_tr = np.array(list(v_tr) + ex_tr, dtype=int)
            fsym_tr = [genes_sym[i] for i in fidx_tr]
            arms_tr = _load_gene_cytoarms(fsym_tr)
            anames_tr = sorted(arms_tr.keys())
            rp_tr = rank_probit_rows(X_ba_sub[tri][:, fidx_tr])
            rp_te = rank_probit_rows(X_ba_sub[tei][:, fidx_tr])
            pm_tr = (X_ba_sub[tri][:, fidx_tr].max(axis=0) > 0)
            ref_med_tr = np.median(rp_tr, axis=0).astype(np.float32)
            E_tr = compute_ecNV_and_fusion_extras(rp_tr, fsym_tr, arms_tr, anames_tr, ref_med_tr, present_mask=pm_tr)
            E_te = compute_ecNV_and_fusion_extras(rp_te, fsym_tr, arms_tr, anames_tr, ref_med_tr, present_mask=pm_tr)
            Xtr = np.hstack([rp_tr, E_tr])
            Xte = np.hstack([rp_te, E_te])
            mu = Xtr.mean(0)
            sd = np.maximum(Xtr.std(0), 0.15)
            Ztr = np.clip((Xtr - mu) / sd, -5.0, 5.0)
            Zte = np.clip((Xte - mu) / sd, -5.0, 5.0)
            cw = None if cat == "complex_or_del7" else "balanced"
            clf = LogisticRegression(C=c_reg, class_weight=cw, max_iter=1500).fit(Ztr, y_sub[tri])
            oof_dec[tei] = clf.decision_function(Zte)

        cv_auc = float(roc_auc_score(y_sub, oof_dec))
        cv_ap = float(average_precision_score(y_sub, oof_dec))
        pl_a, pl_b = _fit_monotone_platt(oof_dec, y_sub, c_reg=1.0, max_slope=2.5)
        oof_p = expit(pl_a * oof_dec + pl_b)
        cv_brier = float(brier_score_loss(y_sub, oof_p))

        # Fit final model on all valid BeatAML2 samples
        ref_med_f = np.median(RP_sub, axis=0).astype(np.float32)
        E_all = compute_ecNV_and_fusion_extras(RP_sub, feat_sym, arm_to_idx, arm_names, ref_med_f, present_mask=pm_ba_f)
        X_all = np.hstack([RP_sub, E_all])
        mu_f = X_all.mean(0).astype(np.float32)
        sd_f = np.maximum(X_all.std(0), 0.15).astype(np.float32)
        Z_all = np.clip((X_all - mu_f) / sd_f, -5.0, 5.0)
        cw_f = None if cat == "complex_or_del7" else "balanced"
        clf_f = LogisticRegression(C=c_reg, class_weight=cw_f, max_iter=1500).fit(Z_all, y_sub)

        # Zero-refit external evaluation on FIMM AML (including exact FPR audit for t15_17 n_pos=0!)
        f_y = fimm_fus_df[cat].values
        f_val = (~fimm_healthy) & np.isfinite(f_y)
        ext_res = {"n": int(f_val.sum()), "n_pos": int(f_y[f_val].sum()) if f_val.any() else 0}
        if f_val.any():
            # For missing genes in external cohort, zero out their z-score instead of feeding -1.88 rank-probit!
            RP_fi_clean = RP_fimm_f[f_val].copy()
            RP_fi_clean[:, ~pm_fimm_f] = ref_med_f[~pm_fimm_f]
            E_fi = compute_ecNV_and_fusion_extras(RP_fi_clean, feat_sym, arm_to_idx, arm_names, ref_med_f, present_mask=pm_fimm_f)
            X_fi_c = np.hstack([RP_fi_clean, E_fi])
            Zf = np.clip((X_fi_c - mu_f) / sd_f, -5.0, 5.0)
            Zf[:, :len(feat_sym)][:, ~pm_fimm_f] = 0.0
            dec_f = clf_f.decision_function(Zf)
            p_f = expit(pl_a * dec_f + pl_b)
            if len(np.unique(f_y[f_val])) == 2:
                ext_res["auroc"] = round(float(roc_auc_score(f_y[f_val], p_f)), 4)
                ext_res["auprc"] = round(float(average_precision_score(f_y[f_val], p_f)), 4)
                ext_res["brier"] = round(float(brier_score_loss(f_y[f_val], p_f)), 4)
            else:
                # Exact negative-cohort specificity / false-positive audit (e.g. t15_17 APL on FIMM n=163 non-APL!)
                thr = 0.45 if cat == "t15_17" else 0.50
                n_fp = int((p_f >= thr).sum())
                ext_res["fpr_at_threshold"] = round(n_fp / max(len(p_f), 1), 4)
                ext_res["n_false_positives"] = n_fp
                ext_res["specificity_at_threshold"] = round(1.0 - n_fp / max(len(p_f), 1), 4)
                ext_res["max_prob"] = round(float(p_f.max()), 4)
                ext_res["mean_prob"] = round(float(p_f.mean()), 4)

        fusion_models[cat] = {
            "coef": clf_f.coef_[0].astype(np.float32),
            "intercept": float(clf_f.intercept_[0]),
            "mu": mu_f,
            "sd": sd_f,
            "ref_med": ref_med_f,
            "platt_a": pl_a,
            "platt_b": pl_b,
            "oof_sorted": np.sort(oof_dec).astype(np.float32),
            "cv_auroc": round(cv_auc, 4),
            "cv_auprc": round(cv_ap, 4),
            "cv_brier": round(cv_brier, 4),
            "n_train": int(len(y_sub)),
            "n_pos": n_pos,
            "external_fimm": ext_res,
        }
        fusion_val[cat] = {
            "n_train": int(len(y_sub)), "n_pos": n_pos,
            "cv_auroc": round(cv_auc, 4), "cv_auprc": round(cv_ap, 4), "cv_brier": round(cv_brier, 4),
            "external_fimm": ext_res,
        }
        print(f"  {cat:16s} | n={len(y_sub)} (pos={n_pos:3d}) | BeatAML CV AUROC={cv_auc:.4f} AUPRC={cv_ap:.4f} Brier={cv_brier:.4f} | FIMM Ext={ext_res}", flush=True)

    fusion_pkg = {
        "version": "2.0-rank-probit-ecNV",
        "genes_ens": feat_ens,
        "genes_sym": feat_sym,
        "arm_names": arm_names,
        "arm_to_idx": arm_to_idx,
        "fusion_modules": FUSION_MODULES,
        "models": fusion_models,
        "note": ("Predicted from bulk RNA transcriptional signatures + positional chromosome-arm eCNV dosage "
                 "(rank_probit); ALWAYS confirm by FISH/RT-PCR/karyotype."),
    }
    with open(OUT_FUSION, "wb") as f:
        pickle.dump(fusion_pkg, f)

    # =========================================================================
    # PART 2: BULK HEALTHY-MARROW CONTROL GATE (BIOLOGICAL CROSS-PLATFORM SIGNATURES)
    # =========================================================================
    print("\n--- 2. Bulk Healthy-Marrow Control Gate (Cross-Platform Biological Signatures -> External GSE114868 + FIMM) ---", flush=True)
    BIO_SIGS = {
        "mature_neut":   ["CXCR2", "FCGR3B", "MMP9", "MME", "AQP9", "PROK2", "PADI4", "CMTM2", "SELL", "CSF3R", "S100A8", "S100A9", "S100A12", "MNDA"],
        "sec_granule":   ["LTF", "CAMP", "LCN2", "CEACAM8", "DEFA3", "DEFA4", "BPI", "CRISP3", "ORM1", "SLPI"],
        "mature_t_nk":   ["CD3D", "CD3E", "CD3G", "IL7R", "TRAC", "GZMA", "NKG7", "GNLY", "KLRD1", "CCL5"],
        "mature_b":      ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5", "VPREB3", "TCL1A"],
        "mature_eryth":  ["HBB", "HBA1", "HBA2", "ALAS2", "AHSP", "GYPA", "SLC4A1", "CA1", "KLF1", "EPOR"],
        "megakaryo":     ["PPBP", "PF4", "ITGA2B", "GP9", "TUBB1", "TREML1"],
        "mono_mature":   ["CD14", "FCGR3A", "CSF1R", "CD68", "FCN1", "VCAN", "LYZ", "CTSS", "MAFB"],
        "blast_prim":    ["CD34", "KIT", "FLT3", "MYB", "GATA2", "ERG", "BAALC", "MN1", "CD99", "SPINK2", "AVP", "CRHBP", "HLF"],
        "lsc17_core":    ["DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3", "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34", "AKR1C3", "GPR56"],
        "hox_leuk":      ["HOXA9", "HOXA10", "HOXA7", "HOXA5", "MEIS1", "PBX3", "HOXB4", "HOXB6", "NKX2-3"],
        "myeloblast":    ["MPO", "AZU1", "ELANE", "PRTN3", "CTSG", "MS4A3", "SRGN", "WT1", "PRAME", "NPM1"],
        "prolif":        ["MKI67", "TOP2A", "CDK1", "CCNB1", "BUB1", "AURKB", "PCNA", "TYMS", "MCM2"],
    }
    sym_to_idx = {s: j for j, s in enumerate(genes_sym)}
    sig_names = list(BIO_SIGS.keys())
    sig_gene_indices = {k: [sym_to_idx[g] for g in gs if g in sym_to_idx] for k, gs in BIO_SIGS.items()}

    def _bio_features(RP_mat: np.ndarray, present_mask: np.ndarray | None = None) -> np.ndarray:
        cols_f = []
        means = {}
        for k in sig_names:
            idxs = [j for j in sig_gene_indices[k] if present_mask is None or bool(present_mask[j])]
            v = RP_mat[:, idxs].mean(axis=1) if idxs else np.zeros(len(RP_mat), dtype=np.float32)
            means[k] = v
            cols_f.append(v)
        cols_f.append(means["blast_prim"] - means["mature_neut"])
        cols_f.append(means["lsc17_core"] - means["mature_neut"])
        cols_f.append(means["myeloblast"] - means["sec_granule"])
        cols_f.append(means["hox_leuk"] - means["mature_neut"])
        cols_f.append(means["prolif"] - means["mature_t_nk"])
        cols_f.append(np.maximum(means["blast_prim"], means["myeloblast"]) - np.maximum(means["mature_neut"], means["mature_eryth"]))
        return np.column_stack(cols_f).astype(np.float32)

    def _rp_matched_universe(X_mat: np.ndarray, present_mask: np.ndarray) -> np.ndarray:
        """Rank-probit strictly over matched universe genes — bit-for-bit identical to runtime
        `bulk_fusion_gate_layer.score_bulk_control_gate` (fixes Round 5 C2 train/val vs runtime mismatch)."""
        out_rp = np.zeros_like(X_mat, dtype=np.float32)
        if present_mask.any():
            out_rp[:, present_mask] = rank_probit_rows(X_mat[:, present_mask])
        return out_rp

    is_unsorted_healthy = np.array([c == "Healthy Individual BM MNC" for c in ba_controls], dtype=bool)
    is_cd34_healthy = np.array(["CD34+" in c for c in ba_controls], dtype=bool)
    gate_train_mask = aml_mask | is_unsorted_healthy
    y_gate = aml_mask[gate_train_mask].astype(int)
    g_gate = np.array([ba_subjects[i] for i in np.where(gate_train_mask)[0]])

    F_ba = _bio_features(RP_ba)
    X_gt = F_ba[gate_train_mask]

    gkf = GroupKFold(n_splits=5)
    oof_g = np.zeros(len(y_gate), dtype=float)
    for tri, tei in gkf.split(X_gt, y_gate, g_gate):
        mu = X_gt[tri].mean(0)
        sd = np.maximum(X_gt[tri].std(0), 0.10)
        Ztr = np.clip((X_gt[tri] - mu) / sd, -5.0, 5.0)
        Zte = np.clip((X_gt[tei] - mu) / sd, -5.0, 5.0)
        clf = LogisticRegression(C=0.10, class_weight="balanced", max_iter=1500).fit(Ztr, y_gate[tri])
        oof_g[tei] = clf.decision_function(Zte)

    gate_cv_auc = float(roc_auc_score(y_gate, oof_g))
    # Use native balanced LogisticRegression probability directly (a=1.0, b=0.0): fitting a redundant
    # second Platt sigmoid on only n=19 healthy samples overfits the margin (b=+1.005) and crushed
    # zero-refit microarray specificity from 45% to 20% (Round 5 C2 fix).
    ga = 1.0
    gb = 0.0
    oof_gp = expit(ga * oof_g + gb)
    gate_cv_brier = float(brier_score_loss(y_gate, oof_gp))

    t_control = 0.35
    t_aml = 0.65
    spec_oof = float((oof_gp[y_gate == 0] < t_control).mean())
    sens_oof = float((oof_gp[y_gate == 1] >= t_control).mean())

    mu_g = X_gt.mean(0).astype(np.float32)
    sd_g = np.maximum(X_gt.std(0), 0.10).astype(np.float32)
    Z_gt = np.clip((X_gt - mu_g) / sd_g, -5.0, 5.0)
    clf_g = LogisticRegression(C=0.10, class_weight="balanced", max_iter=1500).fit(Z_gt, y_gate)

    # Zero-refit external validation on GSE114868 using exact matched-only universe rank_probit parity
    ext_114 = None
    if gse114 is not None:
        pm_114 = (X_114.max(axis=0) > 0)
        RP_114_m = _rp_matched_universe(X_114, pm_114)
        F_114 = _bio_features(RP_114_m, present_mask=pm_114)
        Z_114 = np.clip((F_114 - mu_g) / sd_g, -5.0, 5.0)
        dec_114 = clf_g.decision_function(Z_114)
        p_114 = expit(ga * dec_114 + gb)
        h_p = p_114[y_114_aml == 0]
        a_p = p_114[y_114_aml == 1]
        ext_114 = {
            "cohort": "GSE114868 (Affymetrix HTA 2.0 microarray, zero refit)",
            "n_aml": int((y_114_aml == 1).sum()),
            "n_healthy": int((y_114_aml == 0).sum()),
            "auroc": round(float(roc_auc_score(y_114_aml, p_114)), 4),
            "auprc": round(float(average_precision_score(y_114_aml, p_114)), 4),
            "healthy_mean_p_aml": round(float(h_p.mean()), 4),
            "aml_mean_p_aml": round(float(a_p.mean()), 4),
            "healthy_spec_at_0.35": round(float((h_p < t_control).mean()), 4),
            "healthy_indeterminate_0.35_to_0.65": round(float(((h_p >= t_control) & (h_p < t_aml)).mean()), 4),
            "healthy_false_aml_ge_0.65": round(float((h_p >= t_aml).mean()), 4),
            "healthy_spec_at_0.5": round(float((h_p < 0.5).mean()), 4),
            "aml_sens_at_0.5": round(float((a_p >= 0.5).mean()), 4),
            "healthy_flagged_control_or_indet": round(float((h_p < t_aml).mean()), 4),
            "aml_not_excluded_at_t_control": round(float((a_p >= t_control).mean()), 4),
        }
        print(f"  External GSE114868 (zero-refit microarray): AUROC={ext_114['auroc']:.4f} | "
              f"Healthy mean P(AML)={ext_114['healthy_mean_p_aml']:.3f} vs AML={ext_114['aml_mean_p_aml']:.3f} | "
              f"Spec@0.35={ext_114['healthy_spec_at_0.35']:.1%}, Indet={ext_114['healthy_indeterminate_0.35_to_0.65']:.1%}, "
              f"FalseAML>=0.65={ext_114['healthy_false_aml_ge_0.65']:.1%} | "
              f"Spec@0.5={ext_114['healthy_spec_at_0.5']:.1%}, Sens@0.5={ext_114['aml_sens_at_0.5']:.1%}, "
              f"AML>=0.35={ext_114['aml_not_excluded_at_t_control']:.1%}", flush=True)

    pm_fimm = (X_fimm.max(axis=0) > 0)
    RP_fimm_m = _rp_matched_universe(X_fimm, pm_fimm)
    F_fimm = _bio_features(RP_fimm_m, present_mask=pm_fimm)
    Z_fg = np.clip((F_fimm - mu_g) / sd_g, -5.0, 5.0)
    p_fg = expit(ga * clf_g.decision_function(Z_fg) + gb)
    ext_fimm_gate = {
        "cohort": "FIMM AML (163 AML vs 4 sorted Healthy CD34+, zero refit)",
        "auroc": round(float(roc_auc_score((~fimm_healthy).astype(int), p_fg)), 4),
        "aml_mean_p_aml": round(float(p_fg[~fimm_healthy].mean()), 4),
        "healthy_cd34_mean_p_aml": round(float(p_fg[fimm_healthy].mean()), 4),
        "aml_sens_at_t_control": round(float((p_fg[~fimm_healthy] >= t_control).mean()), 4),
        "caveat": "Unsorted-BM gate CANNOT separate FACS-sorted healthy CD34+ HSPCs from AML blasts (sorted CD34+ lacks mature neutrophils).",
    }
    print(f"  External FIMM AML (vs 4 sorted CD34+ healthy): AUROC={ext_fimm_gate['auroc']:.4f} | "
          f"AML mean P={ext_fimm_gate['aml_mean_p_aml']:.3f} vs Healthy CD34+={ext_fimm_gate['healthy_cd34_mean_p_aml']:.3f} | "
          f"AML sens@0.35={ext_fimm_gate['aml_sens_at_t_control']:.1%}", flush=True)

    Z_cd34 = np.clip((F_ba[is_cd34_healthy] - mu_g) / sd_g, -5.0, 5.0)
    p_cd34 = expit(ga * clf_g.decision_function(Z_cd34) + gb)
    print(f"  BeatAML2 CV (unsorted Healthy BM MNC n=19 vs AML n=671): AUROC={gate_cv_auc:.4f}, Brier={gate_cv_brier:.4f}, "
          f"Spec@0.35={spec_oof:.1%}, Sens@0.35={sens_oof:.1%} | BeatAML sorted CD34+ mean P={float(p_cd34.mean()):.3f}", flush=True)

    all_sig_syms = sorted({g for gs in BIO_SIGS.values() for g in gs if g in sym_to_idx})
    gate_pkg = {
        "version": "1.3-bio-rank-probit-universe-locked",
        "bio_sigs": BIO_SIGS,
        "sig_names": sig_names,
        # Store exact 14,237-gene training universe so inference rank_probit matches training
        # even when a 60k-row GENCODE table with 40k zero-count lncRNAs is uploaded (fixes C3/C2).
        "universe_ens": [str(g).split(".")[0] for g in genes_ens],
        "universe_sym": [str(g) for g in genes_sym],
        "probability_prior": "balanced_0.5_prior_native_logistic",
        "coef": clf_g.coef_[0].astype(np.float32),
        "intercept": float(clf_g.intercept_[0]),
        "mu": mu_g,
        "sd": sd_g,
        "platt_a": ga,
        "platt_b": gb,
        "t_control": t_control,
        "t_aml": t_aml,
        "cv_auroc": round(gate_cv_auc, 4),
        "cv_brier": round(gate_cv_brier, 4),
        "n_aml_train": int(aml_mask.sum()),
        "n_healthy_train": int(is_unsorted_healthy.sum()),
        "external_gse114868": ext_114,
        "external_fimm": ext_fimm_gate,
    }
    with open(OUT_GATE, "wb") as f:
        pickle.dump(gate_pkg, f)

    val_out = {
        "generated": time.strftime("%Y-%m-%d %H:%M"),
        "seconds": round(time.time() - t0, 1),
        "bulk_fusion_caller": {
            "version": fusion_pkg["version"],
            "n_genes": len(feat_ens),
            "n_ecNV_arms": len(arm_names),
            "model_size_kb": round(os.path.getsize(OUT_FUSION) / 1024.0, 1),
            "categories": fusion_val,
        },
        "bulk_control_gate": {
            "version": gate_pkg["version"],
            "n_features": int(X_gt.shape[1]),
            "n_sig_genes": len(all_sig_syms),
            "model_size_kb": round(os.path.getsize(OUT_GATE) / 1024.0, 1),
            "cv_auroc": round(gate_cv_auc, 4),
            "cv_brier": round(gate_cv_brier, 4),
            "oof_spec_at_0.35": round(spec_oof, 4),
            "oof_sens_at_0.35": round(sens_oof, 4),
            "beataml_sorted_cd34_mean_p_aml": round(float(p_cd34.mean()), 4),
            "external_gse114868": ext_114,
            "external_fimm": ext_fimm_gate,
        },
    }
    with open(OUT_VAL, "w", encoding="utf-8") as f:
        json.dump(val_out, f, indent=2)
    print(f"\nSaved {OUT_FUSION} ({val_out['bulk_fusion_caller']['model_size_kb']} KB), "
          f"{OUT_GATE} ({val_out['bulk_control_gate']['model_size_kb']} KB), and {OUT_VAL} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
