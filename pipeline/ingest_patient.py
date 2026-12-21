#!/usr/bin/env python3
"""Ingest a NEW external sample (single-cell OR bulk RNA) as a patient and emit a decision-board report.

  --sample : gene-level scRNA (10x filtered_feature_bc_matrix.h5 | 10x dir | .h5ad)
        -> cell-state COMPOSITION  (cosine to the 89-state cellHarmony BM reference; amlmm.scrna)
        -> COHORT-TRAINED subtype prediction  (RF on the atlas composition->subtype; predict this sample)
        -> PRIMARY variant-level mutation panel (bulk-equivalent -> bulk_mutation_predictor)
        -> optional GENETIC ANCHOR  (from user-supplied mutations)
        -> arbiter v2  ->  runs/<id>/{patient_report.json, ledger.json, PATIENT.md}

  --bulk   : a BULK RNA expression table (gene x value; tsv/csv/txt)
        -> PRIMARY variant-level mutation panel (bulk_mutation_predictor, --bulk-ref cohort)
        -> optional GENETIC ANCHOR  ->  runs/<id>/patient_report.json  (mode "bulk_panel")
        Cell-state composition / subtype / cytogenetics / control-gate need single cells and are skipped.

The report is byte-shape-identical to what `panel.py --patient` writes, so the GUI renders it the
same way. This is the NEW-PATIENT entry path, with two honest properties:
  * the sample is NOT in the cohort, so the composition witness is a cohort-TRAINED classifier applied
    out-of-cohort (held_out=False) — a hypothesis, weighted by the cohort's honest CV accuracy;
  * with no mutations supplied the arbiter runs ANCHOR-FREE (leading hypothesis = composition's call,
    flagged "confirm by sequencing"); supplying even one driver engages the deterministic anchor.

Imputed descriptive witnesses (GRN / ADT / metabolic / lipid / LSC / UDON / cell-comm) are NOT YET
wired for uploads (each needs its own imputer/baseline) — they are listed under `ingest.deferred`
and simply absent from the panel; the arbiter handles a partial roster.

Run on an LSF COMPUTE node (head node OOM-kills the CV step):
  bsub -q normal -K -M 8000 -R "rusage[mem=8000]" /usr/local/anaconda3-2020/bin/python \
    ingest_patient.py --sample <10x_dir|h5> --name "Patient X" [--mutations "TP53,FLT3"] \
    [--dataset uploaded] [--run-id <id>] [--out-root <runs dir>] [--no-llm]
"""
from __future__ import annotations
import argparse, json, math, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd


def _sanitize_json_obj(obj):
    """Recursively replace non-finite floats (NaN/Inf) with None so patient_report.json is ALWAYS
    strict RFC-8259 JSON matching mosaic_engine.py's allow_nan=False (Round 7 M8)."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.floating,)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    if isinstance(obj, dict):
        return {k: _sanitize_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize_json_obj(v) for v in obj]
    if isinstance(obj, tuple):
        return [_sanitize_json_obj(v) for v in obj]
    return obj

from amlmm.context import Config, build_context
from amlmm import scrna, genetics, arbiter, therapy
from amlmm import ledger as _led
from amlmm.agent import AgentResult
from amlmm.panel import evidence_predictive, _write_patient_md
from amlmm.bulk_predictor import BulkMutationPredictor
from amlmm import report_schema as _report_schema
import control_gate as CG

BULK_PKL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bulk_mutation_predictor.pkl")

DEFERRED = ["surfaceome/ADT", "metabolic", "lipid", "GRN-regulon", "LSC",
            "cell-state/UDON", "cell-communication"]
# accepted genetic tokens normalize to the arbiter's de-prefixed flag space (ANCHOR_MAP keys)
SYN = {"NPM1C": "NPM1", "NPM1_EXON12_FRAMESHIFT": "NPM1",
       "FLT3-ITD": "FLT3", "FLT3ITD": "FLT3", "FLT3_ITD": "FLT3",
       "FLT3-TKD": "FLT3", "FLT3_TKD": "FLT3", "FLT3_OTHER_TKD_OR_JM": "FLT3",
       "CKIT": "KIT", "KIT_D816": "KIT",
       "IDH1_R132": "IDH1", "IDH2_R140": "IDH2", "IDH2_R172": "IDH2",
       "DNMT3A_R882": "DNMT3A", "CEBPA_BZIP": "CEBPA",
       "NRAS_G12": "NRAS", "NRAS_G13": "NRAS", "NRAS_Q61": "NRAS",
       "KRAS_G12": "KRAS", "KRAS_G13": "KRAS", "KRAS_Q61": "KRAS",
       "SRSF2_P95": "SRSF2", "SF3B1_K700": "SF3B1", "SF3B1_K666": "SF3B1",
       "U2AF1_S34": "U2AF1", "U2AF1_Q157/R156": "U2AF1", "BRAF_V600": "BRAF",
       "INV16": "inv16", "INV(16)": "inv16", "T(8;21)": "t8_21", "T8_21": "t8_21",
       "T(15;17)": "t15_17", "T15_17": "t15_17", "APL": "t15_17",
       "KMT2AR": "kmt2a", "KMT2A_FUSION": "kmt2a", "KMT2A_REARRANGED": "kmt2a",
       "MLL": "kmt2a", "DEL7": "del7", "DEL(7)": "del7", "-7": "del7", "MONOSOMY7": "del7",
       "DEL5": "del5", "DEL(5)": "del5", "TRISOMY8": "trisomy8", "+8": "trisomy8",
       "COMPLEX": "complex", "INV3": "inv3", "INV(3)": "inv3",
       "T9_22": "t9_22", "T(9;22)": "t9_22", "BCR-ABL1": "t9_22",
       "T6_9": "t6_9", "T(6;9)": "t6_9", "NUP98_REARRANGED": "nup98_rearranged"}


# Strict AML-defining allowlist for bypassing the expression-based healthy-marrow control gate (Round 7 H2).
# Classic CHIP/CCUS/germline-predisposition genes (DNMT3A, TET2, ASXL1, PPM1D, SRSF2, SF3B1, JAK2,
# CBL, U2AF1, ZRSR2, BCOR, EZH2, STAG2, PHF6, GATA2, DDX41, RAD21, SMC1A, SMC3, ETV6, CSF3R) and
# non-hotspot VUSs (`*_other`, `KMT2A_SNV`) NEVER silently bypass the healthy-marrow control gate.
#
# Round 8 M2: the gene-level PTPN11 / WT1 / RUNX1 tokens are NO LONGER on the allowlist (any variant, including a
# benign missense, used to bypass the gate). RUNX1 / WT1 / PTPN11 bypass only through `_AML_DEFINING_RULE_GENES`,
# i.e. when the variant passes the pathogenicity rule table of amlmm.modalities.vcf_fusion_ingest (RUNX1 truncating or
# Runt-domain missense, WT1 truncating, PTPN11 activating-cluster missense); TP53 likewise needs a pathogenic-looking
# variant (truncating, or DNA-binding-domain missense, never a polymorphism such as P72R) at VAF >= 10%.
_AML_DEFINING_VARIANT_TOKENS = {
    "NPM1_EXON12_FRAMESHIFT", "FLT3_ITD", "FLT3_TKD", "FLT3_TKD_D835/I836",
    "FLT3_OTHER_TKD_OR_JM", "CEBPA_BZIP", "IDH1_R132", "IDH2_R140", "IDH2_R172",
    "KIT_D816", "NRAS_G12", "NRAS_G13", "NRAS_Q61", "KRAS_G12", "KRAS_G13", "KRAS_Q61",
    "BRAF_V600",
}
_AML_DEFINING_RULE_GENES = {"RUNX1", "WT1", "PTPN11"}
_AML_DEFINING_FUSION_FLAGS = {
    "t15_17", "inv16", "t8_21", "kmt2a", "inv3", "t6_9", "t9_22", "nup98_rearranged",
    "del7", "del5", "complex", "KMT2A_PTD",
}
_AML_DEFINING_MANUAL_TOKENS = {
    "NPM1", "FLT3", "CEBPA", "IDH1", "IDH2", "KIT", "NRAS", "KRAS",
} | _AML_DEFINING_FUSION_FLAGS


def _accepted_typed_tokens(typed):
    """The typed `--mutations` tokens the engine accepts, each in an engine spelling (a legacy token is returned as typed;
    a token only the typed grammar understands, e.g. 'FLT3 D835Y' or 'NPM1 W288Cfs*12', comes back as its engine token
    FLT3_TKD / NPM1_exon12_frameshift). Every other typed token is reported in report.ingest.unrecognized_mutations and
    must be used NOWHERE (not as a sequenced variant for therapy/survival/COMPASS, not as a gate bypass, not in
    mutations_supplied): `_resolve_typed_token` is the single authority for normalize_mutations, this function, the gate
    and the report's per-token reasons."""
    out = []
    for t in typed:
        r = _resolve_typed_token(t)
        if r["status"] == "accepted":
            out.append(str(t).strip() if r["kind"] in (None, "legacy") else r["canonical"])
    return out


def _variant_category(v):
    """Pathogenicity category of a sequenced variant dict (parser output carries it; hand-built dicts are classified)."""
    cat = v.get("pathogenicity")
    if cat:
        return str(cat)
    from amlmm.modalities.vcf_fusion_ingest import classify_variant
    return classify_variant(v.get("gene") or "", v.get("hgvsp"), v.get("consequence"), v.get("token") or "")["category"]


def _has_aml_defining_lesion(present, seq_summary, manual_tokens=None):
    """Return `(has_aml_lesion: bool, chip_only_warning: str | None)`.

    Uses a strict WHO/ICC-2022 AML-defining allowlist (instead of a narrow CHIP blocklist) so
    isolated CHIP/CCUS genes (DNMT3A, TET2, ASXL1, JAK2, CBL, U2AF1, ZRSR2, BCOR, EZH2, STAG2,
    PHF6, GATA2, DDX41, SRSF2, SF3B1, PPM1D), non-hotspot VUSs (`NPM1_other`, `FLT3_other`,
    `KMT2A_SNV`), and sub-10% VAF TP53 NEVER silently bypass the healthy-marrow control gate.
    """
    seq_vars = (seq_summary or {}).get("variants") or []
    seq_fusions = (seq_summary or {}).get("fusions") or []
    # Confirmed medium/high-confidence AML cytogenetic fusion overrides the healthy-marrow gate
    if any(
        not f.get("low_confidence_urgent_confirm")
        and f.get("cyto_flag") in _AML_DEFINING_FUSION_FLAGS
        for f in seq_fusions
    ):
        return True, None
    # Check sequenced variants against strict AML-defining allowlist with VAF floor
    def _qualifying_tp53(v):
        # a TP53 variant counts only if it looks pathogenic (not VUS / polymorphism) and VAF >= 10% (or unannotated)
        vaf_ = v.get("vaf")
        return _variant_category(v) not in ("vus", "benign_polymorphism") and (vaf_ is None or float(vaf_) >= 0.10)

    def _variant_bypasses(v):
        """One variant (sequenced, or a typed variant turned into the same dict) against the allowlist and rule table."""
        g = str(v.get("gene") or "").upper()
        tok = str(v.get("token") or "").upper()
        vaf = v.get("vaf")
        cat = _variant_category(v)
        if cat in ("vus", "benign_polymorphism"):
            return False                          # a VUS / known polymorphism never bypasses the gate (Round 8 M2)
        if g == "TP53":
            return _qualifying_tp53(v)
        if g in _AML_DEFINING_RULE_GENES:         # RUNX1 / WT1 / PTPN11: only a rule-passing variant, never the gene
            return (cat in ("pathogenic_like", "unannotated") and not tok.endswith(("_OTHER", "_SNV"))
                    and (vaf is None or float(vaf) >= 0.05))
        is_aml_tok = (tok in _AML_DEFINING_VARIANT_TOKENS) if tok else (g in _AML_DEFINING_MANUAL_TOKENS)
        return bool(is_aml_tok and (vaf is None or float(vaf) >= 0.05))

    for v in seq_vars:
        if _variant_bypasses(v):
            return True, None
    # Check manually supplied `--mutations` tokens (not derived from VCF/MAF VUS/CHIP variants)
    seq_tok_set = {str(v.get("token") or "").upper() for v in seq_vars}
    seq_gene_set = {str(v.get("gene") or "").upper() for v in seq_vars}
    low_vaf_tp53_only = bool(seq_vars) and all(
        str(v.get("token") or "").upper() not in _AML_DEFINING_VARIANT_TOKENS
        and (str(v.get("gene") or "").upper() != "TP53" or not _qualifying_tp53(v))
        for v in seq_vars
    )
    check_tokens = list(manual_tokens) if manual_tokens is not None else list(present or [])
    for tok in check_tokens:
        t_str = str(tok).strip()
        t_up = t_str.upper()
        if t_up.endswith("_OTHER") or t_up.endswith("_SNV"):
            continue
        # Round 8 B3: a typed token the engine cannot parse is reported as unrecognized and is NOT accepted, so it
        # must not bypass the healthy-marrow gate either (e.g. a typed 'PTPN11' or 'KMT2A_PTD').
        resolved = _resolve_typed_token(t_str)
        if resolved["status"] != "accepted":
            continue
        # Round 9: a token that only the typed-mutation grammar understands ('NPM1 W288Cfs*12', 'IDH1 R132H', 'TP53
        # R175H', 'NPM1 mutated') is judged by the same rules as the sequenced equivalent. Typed karyotype / fusion
        # names ('t(9;11)', 'PML::RARA') never bypassed the gate before and still do not, and a typed FLT3 variant in a
        # new spelling ('FLT3 ITD', 'FLT3 D835Y') does not either: the hyphen spellings FLT3-ITD / FLT3-TKD never did, and
        # only the legacy underscore spellings FLT3_ITD / FLT3_TKD (kept as they were) bypass.
        if resolved["kind"] not in (None, "legacy"):
            canon = str(resolved["canonical"])
            if resolved["kind"] == "gene":
                t_str, t_up = canon, canon.upper()           # same checks as the legacy gene-level token below
            else:
                if resolved["kind"] == "variant" and resolved["gene"] != "FLT3" and _variant_bypasses(
                        {"gene": resolved["gene"], "token": canon, "pathogenicity": resolved["category"],
                         "vaf": None, "hgvsp": resolved["change"]}):
                    return True, None
                continue
        # If this token came solely from a VCF/MAF variant already evaluated above, don't re-promote it
        if manual_tokens is None and (t_up in seq_tok_set or t_up in seq_gene_set):
            continue
        if t_str in _AML_DEFINING_MANUAL_TOKENS or t_up in _AML_DEFINING_MANUAL_TOKENS or t_up in _AML_DEFINING_VARIANT_TOKENS:
            return True, None
        if t_up == "TP53" and not low_vaf_tp53_only:
            return True, None
    if present or seq_vars:
        genes_seen = sorted({str(v.get("token") or v.get("gene") or "") for v in seq_vars} | {str(t) for t in (present or [])})
        return False, (
            "Supplied variant(s) (%s) are CHIP-ambiguous (CHIP/CCUS), non-hotspot VUS, or sub-10%% VAF TP53 "
            "without an AML-defining lesion/fusion and did NOT bypass the healthy-marrow control gate; "
            "pass --force-aml if clinically confirmed AML."
            % ", ".join(genes_seen[:6])
        )
    return False, None


def _clinical_supplied_dict(args):
    return {
        "age": getattr(args, "age", None),
        "eln": getattr(args, "eln", None),
        "sex": getattr(args, "sex", None),
        "wbc": getattr(args, "wbc", None),
        "blasts_bm": getattr(args, "blasts_bm", None),
        "blasts_pb": getattr(args, "blasts_pb", None),
        "induction": getattr(args, "induction", None),
        "disease_stage": getattr(args, "disease_stage", None),
        "force_aml": bool(getattr(args, "force_aml", False)),
    }


def _clinical(args):
    """Clinical values the user supplied, in the survival & COMPASS layers' keys; None when none were given."""
    stage = str(getattr(args, "disease_stage", None) or "").strip().lower()
    fields = [
        ("age", getattr(args, "age", None)),
        ("eln", getattr(args, "eln", None)),
        ("sex", getattr(args, "sex", None)),
        ("wbc", getattr(args, "wbc", None)),
        ("blasts_bm", getattr(args, "blasts_bm", None)),
        ("blasts_pb", getattr(args, "blasts_pb", None)),
        ("induction", getattr(args, "induction", None)),
    ]
    if stage in ("denovo", "de_novo", "initial"):
        fields += [("is_denovo", True), ("is_relapse", False), ("is_transformed", False), ("prior_mds", False)]
    elif stage in ("relapse", "refractory", "relapsed"):
        fields += [("is_denovo", False), ("is_relapse", True), ("is_transformed", False), ("prior_mds", False)]
    elif stage in ("secondary", "transformed", "therapy_related", "prior_mds"):
        fields += [("is_denovo", False), ("is_relapse", False), ("is_transformed", True), ("prior_mds", True)]
    c = {k: v for k, v in fields if v not in (None, "")}
    return c or None


def _status(run_dir, state, step, message=""):
    """Tiny progress file the GUI polls (state: running|done|error)."""
    try:
        os.makedirs(run_dir, exist_ok=True)
        with open(os.path.join(run_dir, "status.json"), "w", encoding="utf-8") as f:
            json.dump({"state": state, "step": step, "message": message, "ts": time.time()}, f)
    except Exception:
        pass


def _decode_arr(arr):
    return [x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else str(x) for x in arr]


def _read_10x_h5_nosc(path):
    """Read a CellRanger 10x .h5 (v3 or v2) WITHOUT scanpy -> AnnData (cells x genes, Gene Expression only).

    scanpy pulls in numba, which refuses NumPy 2.x on the cluster python:
        ImportError: Numba needs NumPy 2.0 or less. Got NumPy 2.4.
    A bare `import scanpy` therefore kills the whole ingest on a compute node. anndata / h5py / scipy
    are clean there, and all we need is the count matrix + gene names, so read the CSC arrays directly.
    10x stores genes x cells; AnnData wants cells x genes. CITE-seq files also carry Antibody Capture
    rows — keep only Gene Expression (what gex_only did).
    """
    import h5py
    import anndata as ad
    import scipy.sparse as sp
    with h5py.File(path, "r") as h:
        if "matrix" in h:
            g = h["matrix"]
            data = g["data"][:]
            indices = g["indices"][:]
            indptr = g["indptr"][:]
            shape = tuple(int(x) for x in g["shape"][:])            # (n_genes, n_cells)
            barcodes = _decode_arr(g["barcodes"][:])
            names = _decode_arr(g["features/name"][:])
            try:
                ftype = _decode_arr(g["features/feature_type"][:])
            except Exception:
                ftype = ["Gene Expression"] * len(names)
        else:
            # CellRanger v2: top-level genome group (e.g. /GRCh38 or /hg19) with gene_names / genes
            v2 = None
            for k in h.keys():
                cand = h[k]
                if isinstance(cand, h5py.Group) and all(x in cand for x in ("data", "indices", "indptr", "shape", "barcodes")):
                    v2 = cand
                    break
            if v2 is None:
                raise ValueError("not a CellRanger v2 or v3 10x .h5: %s" % path)
            data = v2["data"][:]
            indices = v2["indices"][:]
            indptr = v2["indptr"][:]
            shape = tuple(int(x) for x in v2["shape"][:])
            barcodes = _decode_arr(v2["barcodes"][:])
            if "gene_names" in v2:
                names = _decode_arr(v2["gene_names"][:])
            elif "genes" in v2:
                names = _decode_arr(v2["genes"][:])
            else:
                raise ValueError("CellRanger v2 .h5 missing gene_names/genes: %s" % path)
            ftype = ["Gene Expression"] * len(names)
    M = sp.csc_matrix((data, indices, indptr), shape=shape)      # genes x cells
    a = ad.AnnData(X=M.T.tocsr().astype("float32"))              # -> cells x genes
    a.obs_names = barcodes
    a.var_names = names
    a.var["feature_types"] = ftype
    keep = [t == "Gene Expression" for t in ftype]
    if not all(keep):
        a = a[:, keep].copy()                                    # drop Antibody Capture (CITE-seq)
    a.var_names_make_unique()
    return a


def _open_maybe_gz(path):
    import gzip
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else open(path, "r", encoding="utf-8", errors="replace")


def _find_10x_mtx_dir(dirpath):
    """Find a directory containing 10x matrix.mtx[.gz], barcodes.tsv[.gz], and features/genes.tsv[.gz]."""
    candidates = [dirpath, os.path.join(dirpath, "filtered_feature_bc_matrix")]
    v2_root = os.path.join(dirpath, "filtered_gene_bc_matrices")
    if os.path.isdir(v2_root):
        for sub in sorted(os.listdir(v2_root)):
            sp = os.path.join(v2_root, sub)
            if os.path.isdir(sp):
                candidates.append(sp)
    for d in candidates:
        if not os.path.isdir(d):
            continue
        mtx = next((os.path.join(d, n) for n in ("matrix.mtx.gz", "matrix.mtx") if os.path.isfile(os.path.join(d, n))), None)
        bc = next((os.path.join(d, n) for n in ("barcodes.tsv.gz", "barcodes.tsv") if os.path.isfile(os.path.join(d, n))), None)
        feat = next((os.path.join(d, n) for n in ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv") if os.path.isfile(os.path.join(d, n))), None)
        if mtx and bc and feat:
            return mtx, bc, feat
    return None


def _read_10x_mtx_nosc(dirpath):
    """Read a 10x MTX folder (matrix.mtx[.gz] + features/genes.tsv[.gz] + barcodes.tsv[.gz]) without scanpy."""
    import anndata as ad
    import scipy.io as sio
    found = _find_10x_mtx_dir(dirpath)
    if not found:
        return None
    mtx_p, bc_p, feat_p = found
    M = sio.mmread(mtx_p).tocsc()                                # genes x cells
    with _open_maybe_gz(bc_p) as f:
        barcodes = [line.strip().split("\t")[0] for line in f if line.strip()]
    names, ftype = [], []
    with _open_maybe_gz(feat_p) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split("\t")
            names.append(parts[1] if len(parts) >= 2 and parts[1] else parts[0])
            ftype.append(parts[2] if len(parts) >= 3 and parts[2] else "Gene Expression")
    a = ad.AnnData(X=M.T.tocsr().astype("float32"))              # -> cells x genes
    a.obs_names = barcodes
    a.var_names = names
    a.var["feature_types"] = ftype
    keep = [t == "Gene Expression" for t in ftype]
    if not all(keep):
        a = a[:, keep].copy()
    a.var_names_make_unique()
    return a


_ENS2SYM_CACHE = None


def _ens2sym_map():
    global _ENS2SYM_CACHE
    if _ENS2SYM_CACHE is not None:
        return _ENS2SYM_CACHE
    inv = {}
    if os.path.exists(BULK_PKL):
        try:
            BP = BulkMutationPredictor.load(BULK_PKL)
            for sym, ens in (getattr(BP, "sym2ens", None) or {}).items():
                if ens:
                    inv.setdefault(str(ens).split(".")[0], str(sym))
        except Exception:
            pass
    _ENS2SYM_CACHE = inv
    return inv


def _maybe_map_ensembl_var_names(adata):
    """If an .h5ad / 10x sample uses Ensembl IDs (ENSG...) as var_names, translate to gene symbols so
    cellHarmony composition and bulk-equivalent mapping both work."""
    vn = [str(g) for g in adata.var_names]
    if not vn:
        return adata
    n_ens = sum(1 for g in vn if g.startswith("ENSG"))
    if n_ens / len(vn) < 0.2:
        return adata
    for col in ("gene_symbols", "gene_symbol", "feature_name", "gene_name", "symbol", "Symbol", "Gene"):
        if col in adata.var.columns:
            cand = [str(x) for x in adata.var[col].values]
            non_ens = sum(1 for x in cand if x and x != "nan" and not x.startswith("ENSG"))
            if non_ens / len(cand) >= 0.2:
                adata.var["ensembl_id"] = vn
                adata.var_names = [c if (c and c != "nan") else orig for c, orig in zip(cand, vn)]
                adata.var_names_make_unique()
                return adata
    e2s = _ens2sym_map()
    if e2s:
        mapped = [e2s.get(g.split(".")[0], g) for g in vn]
        if sum(1 for m, o in zip(mapped, vn) if m != o) >= 50:
            adata.var["ensembl_id"] = vn
            adata.var_names = mapped
            adata.var_names_make_unique()
    return adata


def load_query(path):
    """gene-level scRNA -> AnnData with Gene-Expression features only (drops ADT). Returns (adata, note).
    Reads 10x .h5 (v2/v3), 10x MTX folders, and .h5ad (including Ensembl-keyed) WITHOUT scanpy."""
    p = path
    if os.path.isdir(p):
        h5 = os.path.join(p, "filtered_feature_bc_matrix.h5")
        if os.path.exists(h5):
            return _maybe_map_ensembl_var_names(_read_10x_h5_nosc(h5)), "10x_h5"
        mtx_a = _read_10x_mtx_nosc(p)
        if mtx_a is not None:
            return _maybe_map_ensembl_var_names(mtx_a), "10x_mtx"
        raise ValueError("unsupported 10x folder %r — expected filtered_feature_bc_matrix.h5 or "
                         "matrix.mtx[.gz] + features/genes.tsv[.gz] + barcodes.tsv[.gz]" % path)
    if str(p).endswith(".h5ad"):
        import anndata as ad
        a = ad.read_h5ad(p)
        a.var_names_make_unique()
        a = _maybe_map_ensembl_var_names(a)
        return a, "h5ad"
    if str(p).endswith(".h5"):
        return _maybe_map_ensembl_var_names(_read_10x_h5_nosc(p)), "10x_h5"
    raise ValueError("unsupported sample input %r — give a 10x folder (.h5 or MTX), a 10x .h5, or a .h5ad" % path)


def _flag_for_token(tok):
    """The arbiter anchor flag an engine token (variant token, gene symbol or cytogenetic flag) anchors, or None."""
    t = str(tok).strip()
    if t == "kmt2a":
        return "kmt2a"
    u = t.upper()
    if u in SYN:
        return SYN[u]
    return {k.upper(): k for k in arbiter.ANCHOR_MAP}.get(u)


def _resolve_typed_token(raw):
    """THE single authority for one typed `--mutations` token (also used for the tokens of sequencing files).

    Returns {token, status, flag, canonical, kind, gene, change, category, reason}:
      status 'accepted'           -> `flag` is the arbiter anchor, `canonical` the engine spelling of the token
                                     (kind 'legacy' = one of the spellings accepted since Round 6, 'gene' / 'variant' /
                                     'cytogenetic' = understood by the typed-mutation grammar of vcf_fusion_ingest);
      status 'recorded_not_used'  -> a variant the pathogenicity rule table calls a VUS / benign polymorphism: it is
                                     reported (with the reason) and used nowhere;
      status 'unrecognized'       -> reported in report.ingest.unrecognized_mutations with `reason`, used nowhere.
    The grammar reuses `_canonical_token` / `classify_variant`, so a typed variant is judged like a sequenced one."""
    t = str(raw).strip()
    u = t.upper()
    res = {"token": t, "status": "unrecognized", "flag": None, "canonical": None, "kind": None, "gene": None,
           "change": None, "category": None, "reason": ""}
    upper_to_flag = {k.upper(): k for k in arbiter.ANCHOR_MAP}   # de-prefixed flags that can anchor
    # Non-hotspot VUS / DNA SNV tokens (e.g. NPM1_other, KMT2A_SNV) and bare DNA gene 'KMT2A'
    # must NEVER anchor as canonical AML hotspots or 11q23 rearrangements (Round 6 C3, Round 7 C2).
    if u.endswith("_OTHER") or u.endswith("_SNV"):
        res["reason"] = "non-hotspot variant token (variant of uncertain significance): recorded only, never an anchor"
    elif u == "KMT2A_PTD":
        res["reason"] = "KMT2A partial tandem duplication is not modelled as an anchor"
    elif t == "kmt2a":
        res.update(status="accepted", flag="kmt2a", canonical=t, kind="legacy")
    elif u == "KMT2A":
        res["reason"] = ("KMT2A alone does not state a rearrangement (a DNA variant is not an 11q23 rearrangement); "
                         "type KMT2A rearranged, MLL or t(9;11)")
    elif u in SYN:
        res.update(status="accepted", flag=SYN[u], canonical=t, kind="legacy")
    elif u in upper_to_flag:
        res.update(status="accepted", flag=upper_to_flag[u], canonical=t, kind="legacy")
    elif _preserve_sequenced_variants([t], []) and u.replace("-", "_").split("_")[0] in upper_to_flag:
        # hyphenated variant aliases the sequenced-variant map already knows (IDH1-R132, KIT-D816V, SRSF2-P95,
        # NPM1-EXON12 ...): accepted consistently, so a token is never "unrecognized" and used at the same time
        res.update(status="accepted", flag=upper_to_flag[u.replace("-", "_").split("_")[0]], canonical=t, kind="legacy")
    else:
        from amlmm.modalities.vcf_fusion_ingest import parse_typed_mutation
        g = parse_typed_mutation(t)
        res.update(kind=g["kind"], gene=g["gene"], change=g["change"], category=g["category"], reason=g["reason"])
        if g["status"] == "accepted":
            flag = _flag_for_token(g["token"])
            if flag:
                res.update(status="accepted", flag=flag, canonical=g["token"])
            else:
                res["reason"] = ("gene recognised (%s) but the engine has no model category (anchor) for it: recorded "
                                 "only%s" % (g["gene"] or g["token"], "" if g["kind"] == "gene" else "; " + g["reason"]))
        elif g["status"] == "recorded_not_used":
            res["status"] = "recorded_not_used"
    return res


def _typed_ingest_fields(typed):
    """report.ingest extras for the typed tokens (all new fields; `unrecognized_mutations` itself stays a list of the
    tokens that were not used):
      unrecognized_mutation_reasons  {typed token: plain-language reason} for every token that was not used;
      recorded_not_used_mutations    [{token, gene, change, category, reason}] typed variants the pathogenicity rule table
                                     calls a VUS / known polymorphism: understood, recorded, and used nowhere;
      typed_mutations                [{token, status, engine_token, anchor, reason}] one row per typed token, in order."""
    rows, reasons, recorded = [], {}, []
    for raw in typed:
        t = str(raw).strip()
        if not t:
            continue
        r = _resolve_typed_token(t)
        rows.append({"token": t, "status": r["status"], "engine_token": r["canonical"] if r["status"] == "accepted" else None,
                     "anchor": r["flag"], "reason": r["reason"] or None})
        if r["status"] != "accepted":
            reasons[t] = r["reason"] or "not recognised"
        if r["status"] == "recorded_not_used":
            recorded.append({"token": t, "gene": r["gene"], "change": r["change"], "category": r["category"],
                             "reason": r["reason"]})
    return {"unrecognized_mutation_reasons": reasons, "recorded_not_used_mutations": recorded, "typed_mutations": rows}


def normalize_mutations(tokens):
    present, unknown = [], []
    for raw in tokens:
        t = str(raw).strip()
        if not t:
            continue
        r = _resolve_typed_token(t)
        if r["status"] == "accepted":
            present.append(r["flag"])
        else:
            unknown.append(t)                            # recorded but cannot anchor (VUS / unparsed): see the reason
    # stable de-dup, anchor-priority order so the report is reproducible
    seen, order = set(), []
    for f in present:
        if f not in seen:
            seen.add(f); order.append(f)
    return order, unknown


def composition_result(ctx, adata, permutations):
    """Composition witness for a NEW sample: cosine composition + cohort-trained prediction."""
    res = scrna.composition_from_query(adata)            # {composition, mean_cosine, n_cells, ...}
    comp = res["composition"]                            # Series over the 89 reference states (fractions)
    if res["n_shared_markers"] < 50:
        raise ValueError(f"only {res['n_shared_markers']} shared marker genes — not a gene-level query")

    # cohort balanced-accuracy + permutation p via the validated CV path (also leaves X,y in artifacts)
    ev = evidence_predictive(ctx, "subtype", "composition", strategy="donor_kfold",
                             permutations=permutations)
    X, y = ctx.getart("X"), ctx.getart("y")
    if X is None or ev.get("status") != "ok":
        raise RuntimeError(f"cohort composition model unavailable: {ev.get('reason', ev.get('status'))}")

    # fit a final RF on the whole cohort composition -> subtype, predict THIS sample
    from amlmm import models
    est = models.build(["rf"])["rf"][0]
    est.fit(np.asarray(X.values, float), np.asarray(y).astype(str))
    cols = list(X.columns)                               # 'comp::<state>'
    vec = np.array([float(comp.get(c.split("::", 1)[-1], 0.0)) for c in cols], dtype=float)
    s = vec.sum()
    if s > 0:
        vec = vec / s                                    # L1, matching assemble_features
    pred = str(est.predict(vec.reshape(1, -1))[0])
    prob = (round(float(np.max(est.predict_proba(vec.reshape(1, -1)))), 4)
            if hasattr(est, "predict_proba") else None)

    top = sorted(((str(k), float(v)) for k, v in comp.items()), key=lambda kv: (-kv[1], kv[0]))[:6]
    evidence = {
        "witness": "composition", "kind": "measured", "status": "ok", "held_out": False,
        "patient_prediction": pred, "patient_probability": prob, "true_label": None,
        "cohort_balanced_accuracy": ev.get("balanced_accuracy"),
        "cohort_permutation_p": ev.get("permutation_pvalue"),
        "patient_top_cellstates": {k: round(v, 3) for k, v in top},
        "mean_cosine": round(res["mean_cosine"], 3), "n_cells": res["n_cells"],
        "n_shared_markers": res["n_shared_markers"], "n_states_present": res["n_states_present"],
        "trained_classes": sorted(pd.unique(np.asarray(y).astype(str)).tolist()),
    }
    opinion = {"confidence": 0.5, "reliability_weight": 0.85,
               "summary": f"predicts {pred} (prob {prob}); cohort balanced-acc "
                          f"{ev.get('balanced_accuracy')}",
               "caveats": "external sample: cohort-trained classifier, NOT held-out for this sample; "
                          "out-of-cohort domain shift possible"}
    meta = {"mean_cosine": res["mean_cosine"], "n_cells": res["n_cells"],
            "n_states_present": res["n_states_present"], "n_shared_markers": res["n_shared_markers"]}
    try:
        _g = CG.load_gate()                              # healthy-vs-diseased gate on the composition vector
        meta["control_gate"] = CG.score_gate(_g, comp) if _g is not None else None
    except Exception as _ge:                             # a crashed gate must not look like a gate that passed
        print("WARN control gate crashed: %s" % _ge, file=sys.stderr)
        meta["control_gate"] = _gate_crashed(_ge)
    return AgentResult("composition", "predictive", "honest_cv", "independent",
                       status="ok", evidence=evidence, opinion=opinion), meta


def _preserve_sequenced_variants(tokens, present_genes):
    """Preserve exact variant-level sequenced tokens (e.g. FLT3-ITD -> FLT3_ITD, IDH2-R140 -> IDH2_R140)
    alongside canonical gene anchors so downstream therapy, survival, and COMPASS never lose variant
    specificity or broadcast mutually exclusive alleles."""
    _VAR_MAP = {
        "FLT3-ITD": "FLT3_ITD", "FLT3_ITD": "FLT3_ITD",
        "FLT3-TKD": "FLT3_TKD_D835/I836", "FLT3_TKD": "FLT3_TKD_D835/I836",
        "FLT3-D835": "FLT3_TKD_D835/I836", "FLT3_TKD_D835/I836": "FLT3_TKD_D835/I836",
        "FLT3_OTHER_TKD_OR_JM": "FLT3_other_TKD_or_JM",
        "IDH1-R132": "IDH1_R132", "IDH1_R132": "IDH1_R132",
        "IDH2-R140": "IDH2_R140", "IDH2_R140": "IDH2_R140",
        "IDH2-R172": "IDH2_R172", "IDH2_R172": "IDH2_R172",
        "NPM1-EXON12": "NPM1_exon12_frameshift", "NPM1_EXON12_FRAMESHIFT": "NPM1_exon12_frameshift",
        "DNMT3A-R882": "DNMT3A_R882", "DNMT3A_R882": "DNMT3A_R882",
        "KIT-D816": "KIT_D816", "KIT_D816": "KIT_D816", "KIT-D816V": "KIT_D816",
        "JAK2-V617F": "JAK2_V617F", "JAK2_V617F": "JAK2_V617F",
        "CEBPA-BZIP": "CEBPA_bZIP", "CEBPA_BZIP": "CEBPA_bZIP",
        "SF3B1-K700": "SF3B1_K700", "SF3B1_K700": "SF3B1_K700",
        "SF3B1-K666": "SF3B1_K666", "SF3B1_K666": "SF3B1_K666",
        "U2AF1-S34": "U2AF1_S34", "U2AF1_S34": "U2AF1_S34",
        "U2AF1_Q157/R156": "U2AF1_Q157/R156",
        "NRAS-G12": "NRAS_G12", "NRAS_G12": "NRAS_G12",
        "NRAS-G13": "NRAS_G13", "NRAS_G13": "NRAS_G13",
        "NRAS-Q61": "NRAS_Q61", "NRAS_Q61": "NRAS_Q61",
        "KRAS-G12": "KRAS_G12", "KRAS_G12": "KRAS_G12",
        "KRAS-G13": "KRAS_G13", "KRAS_G13": "KRAS_G13",
        "KRAS-Q61": "KRAS_Q61", "KRAS_Q61": "KRAS_Q61",
        "SRSF2-P95": "SRSF2_P95", "SRSF2_P95": "SRSF2_P95",
        "BRAF-V600": "BRAF_V600", "BRAF_V600": "BRAF_V600", "BRAF-V600E": "BRAF_V600",
        "T15_17": "t15_17", "INV16": "inv16", "T8_21": "t8_21",
        "KMT2AR": "kmt2a", "KMT2A_FUSION": "kmt2a", "KMT2A_REARRANGED": "kmt2a", "KMT2A_PTD": "KMT2A_PTD",
        "INV3": "inv3", "T9_22": "t9_22", "T6_9": "t6_9", "NUP98_REARRANGED": "nup98_rearranged",
    }
    out = []
    seen = set()
    for raw in (tokens or []):
        t = str(raw).strip()
        if not t:
            continue
        u = t.upper()
        if u.endswith("_OTHER") or u.endswith("_SNV"):
            continue
        mapped = "kmt2a" if t == "kmt2a" else _VAR_MAP.get(u)
        if mapped and mapped not in seen:
            out.append(mapped); seen.add(mapped)
    for g in (present_genes or []):
        # Only append bare gene anchor if no specific variant of that gene was already supplied
        g_up = str(g).upper()
        if not any(v.upper().startswith(g_up + "_") for v in out) and g not in seen:
            out.append(g); seen.add(g)
    return out


def _load_sequencing_files(args):
    """Parse optional --vcf, --maf, and --fusions files via Track 2D `amlmm.modalities.vcf_fusion_ingest`.

    Returns `(extra_tokens, eln_override, seq_witness_result_or_None, seq_summary_or_None)`.
    """
    vcf_p = getattr(args, "vcf", None)
    maf_p = getattr(args, "maf", None)
    fus_p = getattr(args, "fusions", None)
    if not any((vcf_p, maf_p, fus_p)):
        return [], None, None, None
    from amlmm.modalities import (
        parse_vcf_variants, parse_maf_variants, parse_fusions_tsv, build_genetic_witness_result,
    )
    variants, fusions = [], []
    seq_warnings = []          # surfaces as report.sequencing_ingest.warnings
    if vcf_p:
        variants.extend(parse_vcf_variants(vcf_p, warnings=seq_warnings))
    if maf_p:
        # an empty MAF, a MAF with no Hugo_Symbol column or rows with no gene become warnings here (the expression analysis
        # still runs); a multi-sample cohort MAF stays a deliberate ValueError (subset it to one patient first)
        variants.extend(parse_maf_variants(maf_p, warnings=seq_warnings))
    if fus_p:
        fusions.extend(parse_fusions_tsv(fus_p, warnings=seq_warnings))
    wit = build_genetic_witness_result(variants=variants, fusions=fusions)
    vus_rows = list(wit.evidence.get("variants_of_uncertain_significance") or [])
    benign_rows = list(wit.evidence.get("benign_polymorphisms") or [])
    if vus_rows or benign_rows:
        seq_warnings.append(
            "%d variant(s) of uncertain significance / known polymorphism were recorded but NOT used for the ELN-2022 "
            "hint, the healthy-marrow gate or any gene-level anchor: %s"
            % (len(vus_rows) + len(benign_rows),
               "; ".join("%s %s%s" % (r.get("gene"), r.get("change"),
                                      "" if r.get("vaf") is None else " (VAF %.0f%%)" % (100.0 * float(r["vaf"])))
                         for r in (vus_rows + benign_rows)[:12])
               + (" ..." if len(vus_rows) + len(benign_rows) > 12 else "")))
    extra_tokens = list(wit.evidence.get("present_tokens") or [])
    eln_info = wit.evidence.get("eln_2022_hint") or {}
    eln_hint = eln_info.get("eln_2022")
    # Only propagate an ELN tier to downstream survival models when the sequencing files contain a
    # definite ELN-2022 defining lesion (never fabricate "Intermediate" when karyotype is unknown,
    # and never strip PML::RARA APL emergency into generic Favorable AML survival!).
    eln_clean = None
    if eln_info.get("definite") and not eln_info.get("emergency") and eln_hint:
        for tier in ("Favorable", "Intermediate", "Adverse"):
            if eln_hint.startswith(tier):
                eln_clean = tier
                break
    summary = {
        "vcf": vcf_p, "maf": maf_p, "fusions_file": fus_p,
        "n_variants": len(variants), "n_fusions": len(fusions),
        "variants": variants, "fusions": fusions,
        "variants_of_uncertain_significance": vus_rows,
        "benign_polymorphisms": benign_rows,
        "warnings": seq_warnings,
        "eln_2022_hint": eln_info,
        "emergency_apl": bool(eln_info.get("emergency")),
    }
    return extra_tokens, eln_clean, wit, summary


def bulk_equiv_from_adata(adata):
    """Collapse a single-cell sample to a whole-sample bulk-equivalent: sum linear counts across all
    cells per gene -> CP10k (linear). Automatically linearises pre-log1p-normalised .h5ad matrices
    so Scanpy/GEO uploads are never silently summed in log space!"""
    import scipy.sparse as sp
    X = adata.X
    pre_log = scrna.is_pre_log_normalized(X)
    if sp.issparse(X):
        if pre_log:
            Xc = X.copy()
            Xc.data = np.expm1(np.clip(Xc.data, 0.0, 20.0))
            tot = np.asarray(Xc.sum(axis=0)).ravel()
        else:
            tot = np.asarray(X.sum(axis=0)).ravel()
    else:
        Xd = np.asarray(X, dtype=np.float64)
        if pre_log:
            Xd = np.expm1(np.clip(Xd, 0.0, 20.0))
        tot = Xd.sum(axis=0).ravel()
    s = float(tot.sum()) or 1.0
    cp10k = tot / s * 1e4                                    # counts-per-10k; predictor applies rank_z internally
    return pd.Series(cp10k, index=[str(g) for g in adata.var_names])


# an Ensembl id's version suffix, plus the "_PAR_Y" tag GDC STAR tables put on the Y copy of a pseudo-autosomal gene
# (it has always been merged into its X copy; keeping that, so TCGA tables score exactly as before)
_ENSEMBL_VERSION_RE = r"^(ENS[A-Z]*\d+)\.\d+(?:_PAR_Y)?$"


def parse_bulk_expression(path, scale="auto", column=None, return_columns=False):
    """Parse an uploaded BULK RNA expression file -> linear Series(gene -> value).

    Handles:
      - Standard headered multi-sample or single-sample tables (TSV/CSV/TXT, optional .gz)
      - Headerless 2-column TSVs (`gene <tab> value`) without dropping gene #1 as a column header
      - Auto scale detection:
          * z-scored tables (min < -1, |mean| < 0.5, 0.5 <= std <= 2.5) -> monotone rank-preserving positive scale
          * log2(TPM+1) / BeatAML log2 (min < -0.01 OR max in (11.5, 30]) -> 2^x - 1 (or 2^x when negative)
          * natural log1p(CP10k) (min >= 0 and max <= 11.5) -> expm1(x)
          * linear counts / TPM / FPKM (max > 30) -> as-is."""
    df = pd.read_csv(path, sep=None, engine="python", index_col=0, comment="#")
    # Detect headerless 2-column table where the first row's value became the column name
    if df.shape[1] == 1 and column is None:
        try:
            float(str(df.columns[0]).strip())
            df = pd.read_csv(path, sep=None, engine="python", header=None, index_col=0, comment="#")
            df.columns = ["sample"]
        except Exception:
            pass
    num = df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
    if num.shape[1] == 0:
        raise ValueError("no numeric expression column found in the bulk file")
    cols = [str(c) for c in num.columns]
    if column:
        if column not in num.columns:
            raise ValueError("sample column %r not found in bulk file (available: %s)" % (column, ", ".join(cols[:10])))
        col = str(column)
    else:
        col = cols[0]
    ser = num[col].dropna()
    # strip ONLY Ensembl version suffixes (ENSG00000000003.15 -> ENSG00000000003); a symbol such as AC09.1 keeps its dot
    ser.index = ser.index.astype(str).str.replace(_ENSEMBL_VERSION_RE, r"\1", regex=True)
    v_raw = ser.values.astype(float)
    vmin, vmax = float(np.nanmin(v_raw)), float(np.nanmax(v_raw))
    vmean, vsd = float(np.nanmean(v_raw)), float(np.nanstd(v_raw))
    if scale == "auto":
        # Guard against ComBat/batch-corrected linear counts with small negative entries (`vmin < 0` AND
        # `vmax > 30`): NEVER pass linear values into `2**x` (overflows to inf/NaN; Round 7 H3).
        if vmin < -1.0 and abs(vmean) < 0.5 and 0.5 <= vsd <= 2.5 and vmax <= 20.0:
            scale = "z_scored"
        elif vmin < -0.01 and vmax <= 30.0:
            scale = "log2"
        elif vmin < -0.01 and vmax > 30.0:
            scale = "linear_clipped"
        elif vmax <= 9.3 and vmin < 0.05:
            # Distinguish natural log1p(CP10k) (sum(expm1) ~ 1e4) from low-max log2(TPM+1) (sum(2**x-1) ~ 1e5-1e6)
            sum_expm1 = float(np.nansum(np.expm1(np.clip(v_raw, 0.0, 20.0))))
            sum_pow2 = float(np.nansum(np.clip(np.power(2.0, np.clip(v_raw, 0.0, 30.0)) - 1.0, 0.0, None)))
            if sum_expm1 > 0 and abs(np.log10(sum_expm1) - 4.0) <= 0.65 and abs(np.log10(sum_expm1) - 4.0) <= abs(np.log10(max(sum_pow2, 1.0)) - 6.0):
                scale = "log1p"
            else:
                scale = "log2p1"
        elif vmax <= 30.0:
            scale = "log2p1"
        else:
            scale = "linear"
    if scale == "z_scored":
        # Monotone positive transform preserving exact gene rank order for rank_z / rank_probit models
        ser = np.exp(np.clip(ser, -6.0, 6.0))
        ser = ser.groupby(ser.index).max()
    elif scale == "log2":
        ser = np.power(2.0, np.clip(ser, -20.0, 30.0))        # BeatAML norm_exp is log2 -> linearize safely
        ser = ser.groupby(ser.index).sum()
    elif scale == "log2p1":
        ser = np.clip(np.power(2.0, np.clip(ser, -20.0, 30.0)) - 1.0, 0.0, None)
        ser = ser.groupby(ser.index).sum()
    elif scale == "log1p":
        ser = np.clip(np.expm1(np.clip(ser, 0.0, 20.0)), 0.0, None)
        ser = ser.groupby(ser.index).sum()
    elif scale == "linear_clipped":
        ser = np.clip(ser, 0.0, None)
        ser = ser.groupby(ser.index).sum()
    else:
        ser = np.clip(ser, 0.0, None)
        ser = ser.groupby(ser.index).sum()                    # linear counts / TPM: sum duplicate isoforms/symbols
    if return_columns:
        return ser, col, scale, cols
    return ser, col, scale


# Library size each score reference was built at (log2(x + 1) is applied after): the BeatAML reference is per
# million (a raw-count BeatAML2 specimen lands at mean z +6.5 on the model's genes, per million at +0.24), the
# single-cell reference per 10,000. Leucegene's reference scale was not checked, so it is left as uploaded.
REF_LIBRARY_SIZE = {"beataml": 1e6, "sc": 1e4}


def normalize_bulk(ser, ref, scale):
    """Rescale a linearized bulk vector to the library size of the reference it will be z-scored against.
    Raw counts, TPM and CP10k uploads otherwise sit a constant log offset away from the reference."""
    size = REF_LIBRARY_SIZE.get(ref)
    total = float(np.nansum(ser.values))
    if not size or total <= 0:
        return ser, scale
    return ser / total * size, "%s, rescaled to %g per sample" % (scale, size)


def _supplied_evidence(typed_tokens, seq_summary):
    """What the report's per-category "sequenced" flag is built from, beyond the token list itself.

    A bare gene token ("DNMT3A", "TP53") says the gene carries a variant. Read as "every variant-level category of the gene is
    sequenced" it marked categories the file does not show: on 151 TCGA-LAML patients' MAFs, DNMT3A R882 for the 14 whose DNMT3A
    variant was a truncation or another codon, TP53 loss of function for the 6 whose only TP53 variant was a missense
    (scripts/accuracy_audit/exp26_reader_agreement.py). So a variant that says where it is (a sequencing file, or a typed 'GENE
    change') marks the category it falls in (`categories`, by the rule that labelled the model's data), and its bare gene token
    stops marking the gene's other categories (`drop_bare`). A bare gene the user typed, and a variant that does not say where
    it is, keep the gene-level reading.
    Returns {"categories": [...], "drop_bare": [...]} for bulk_mutation_result."""
    from amlmm.modalities.vcf_fusion_ingest import model_categories_for_variant, _is_anchoring_variant
    categories, placed, unplaced = set(), set(), set()

    def take(gene, hgvsp, consequence, token):
        cats = model_categories_for_variant(gene, hgvsp, consequence, token)
        g = str(gene or "").upper()
        if cats is None:
            unplaced.add(g)
            return False
        categories.update(cats)
        placed.add(g)
        return True

    for v in (seq_summary or {}).get("variants") or []:
        if _is_anchoring_variant(v):
            take(v.get("gene"), v.get("hgvsp"), v.get("consequence"), v.get("token"))
    for raw in typed_tokens or []:
        t = str(raw).strip()
        if not t:
            continue
        r = _resolve_typed_token(t)
        if r["status"] != "accepted":
            continue
        if r["kind"] == "variant" and r["gene"] and r["change"] and take(r["gene"], r["change"], "", r["canonical"]):
            continue
        for f in normalize_mutations([t])[0]:            # anything else typed keeps its gene-level reading
            unplaced.add(str(f).upper())
    return {"categories": sorted(categories), "drop_bare": sorted(placed - unplaced)}


def _supplied_flags(categories, present_truth, supplied=None):
    """{category: bool}: does the typed / sequenced evidence mark this mutation category as supplied?

    A category is marked when the evidence names its gene, the category itself, or (a whole-gene category such as SRSF2) any
    variant of its gene, e.g. SRSF2_P95 (Round 5 C5 fix); and, with `supplied` (see _supplied_evidence), when a variant that
    says where it is falls in the category. `supplied` also takes a bare gene token out of the gene-level reading when the
    variants of that gene have all been placed, so a DNMT3A truncation no longer marks DNMT3A R882."""
    truth = {str(t).upper() for t in present_truth}
    exact = set()
    if supplied is not None:
        truth -= {str(g).upper() for g in supplied.get("drop_bare") or ()}
        exact = {str(c).upper() for c in supplied.get("categories") or ()}
    truth_genes = {t.split("_")[0].upper() for t in truth}
    out = {}
    for cat in categories:
        gene = cat.split("_")[0].upper()                    # coarse gene for a cross-check vs supplied truth
        out[cat] = bool(gene in truth or cat.upper() in truth or cat.upper() in exact
                        or ("_" not in cat and gene in truth_genes))
    return out


def bulk_mutation_result(expr_linear, present_truth, ref="sc", adapter=None, age=None, supplied=None, read_evidence=None):
    """PRIMARY mutation caller: predict ~50 variant-level categories from a LINEAR gene-expression Series
    (a single-cell bulk-equivalent with ref='sc', or an uploaded bulk sample with ref='beataml').
    Returns (predictions_list, caller_meta, AgentResult) or (None, None, None) if the model isn't available.

    `supplied` is `_supplied_evidence(...)`: with it, a variant that says where it is marks only the category it falls in;
    without it (a caller that has only a token list) a bare gene token marks every category of the gene.

    `read_evidence` is `_rna_read_evidence(...)`: when the patient's RNA reads were counted, the evidence is folded into the likelihoods
    here, right after the calibration and before anything downstream reads them."""
    if not os.path.exists(BULK_PKL):
        return None, None, None
    BP = BulkMutationPredictor.load(BULK_PKL)
    adapter_summary = BP.use_cohort_adapter(adapter) if adapter else None   # opt-in, cohort-specific
    calls = BP.predict(expr_linear, ref=ref)                 # {category: {probability, calibrated_probability, call, ...}}
    flagged = _supplied_flags(calls.keys(), present_truth, supplied)
    preds = []
    for cat, v in calls.items():
        pr = dict(v); pr["mutation"] = cat
        # Report BeatAML CV AUROC honestly as `cv_auroc` (never masquerade internal CV as external `heldout_auc`!)
        pr["cv_auroc"] = v.get("cv_auroc")
        pr["heldout_auc"] = None
        pr.setdefault("source", "bulk_rna (BeatAML-trained, variant-level)")
        pr["supplied_truth"] = "present" if flagged.get(cat) else None
        preds.append(pr)
    # Apply granularity-safe calibration INSIDE the pipeline BEFORE therapy/drug_layer/survival_layer
    # consume mutation probabilities so there is ZERO post-hoc split-brain (Round 4 C2 fix).
    cal_meta = None
    try:
        from amlmm import calibration_utils as _calu
        _cal_doc = _calu.load_calibration_json()
        preds, cal_meta = _calu.calibrate_predictions(preds, _cal_doc)
    except Exception as _ce:
        print("WARN in-pipeline mutation calibration skipped: %s" % _ce, file=sys.stderr)
    reads_meta = None
    if read_evidence and read_evidence.get("available"):
        try:
            from amlmm.modalities import rna_reads as _rr
            applied = _rr.apply_to_predictions(preds, read_evidence["evidence"], _rr.load_rates())
            ev = read_evidence["evidence"]
            reads_meta = {"available": True, "source": read_evidence.get("source"), "profile": ev.get("profile"), "notes": ev.get("notes") or [],
                          "seconds": ev.get("seconds"), "catalogue_version": ev.get("catalogue_version"), **applied}
        except Exception as _re:
            print("WARN RNA-read evidence skipped: %s" % _re, file=sys.stderr)
            reads_meta = {"available": False, "reason": "The RNA-read evidence could not be combined with the expression result: %s: %s" % (type(_re).__name__, _re)}
    elif read_evidence:
        reads_meta = {"available": False, "reason": read_evidence.get("reason"), "source": read_evidence.get("source")}
    n_called = sum(1 for p in preds if p["call"] == "present" and p["confidence"] == "ok")
    _inp = "uploaded bulk RNA" if ref != "sc" else "the sample's single-cell bulk-equivalent"
    caller_meta = {"mode": "bulk_variant_primary", "caller": "BulkMutationPredictor", "input": ref,
                   "predictor": BP.summary(), "n_confident_present": n_called,
                   "calibration": cal_meta,
                   "note": "PRIMARY mutation caller — ~50 variant-level categories predicted from %s "
                           "(BeatAML-trained, rank-normalized cross-platform). Predicted, not sequenced: "
                           "high-confidence 'present' calls are leads to confirm by sequencing. Weak "
                           "categories (CV AUROC < 0.65) are marked abstain." % _inp}
    if reads_meta is not None:
        caller_meta["rna_reads"] = reads_meta
    if adapter_summary is not None:
        caller_meta["cohort_adapter"] = adapter_summary
        if BP.cohort_adapter is not None and adapter_summary.get("applied") is not False:
            resp = BP.cohort_adapter.response(BP, expr_linear)
            if resp:
                caller_meta["treatment_response"] = resp
            surv = BP.cohort_adapter.survival(BP, expr_linear, age=age)
            if surv:
                caller_meta["cohort_survival"] = surv
            dcls = BP.cohort_adapter.drug_classes(BP, expr_linear)
            if dcls:
                caller_meta["drug_class_calls"] = dcls
    # Universal platform-invariant clinical regimen response & multi-cohort survival fallback
    # (runs on ALL bulk, 10x, h5ad, and BD Rhapsody uploads when cohort adapter is absent or refused)
    try:
        import clinical_response_layer as CRL
        if CRL.available():
            crl_out = CRL.predict(expr_linear, age=age)
            existing_tr = caller_meta.get("treatment_response") or []
            if not any(r.get("available") for r in existing_tr):
                caller_meta["treatment_response"] = crl_out.get("treatment_response") or existing_tr
            existing_cs = caller_meta.get("cohort_survival")
            if not (existing_cs and existing_cs.get("available")):
                if crl_out.get("multicohort_survival"):
                    caller_meta["cohort_survival"] = crl_out["multicohort_survival"]
    except Exception as _e:
        print("WARN clinical_response_layer skipped: %s" % _e, file=sys.stderr)
        caller_meta.setdefault("treatment_response", [{"name": "intensive_cr", "available": False,
                                                       "reason": "%s: %s" % (type(_e).__name__, _e)}])
    top = [p["mutation"] for p in preds if p["call"] == "present" and p["confidence"] == "ok"][:8]
    # Provide top predicted driver as a subtype signal for the arbiter when confident
    top_cat = None
    top_sub = None
    for c_name in top:
        g_up = c_name.split("_")[0].upper()
        for k_map, v_map in arbiter.ANCHOR_MAP.items():
            if k_map.upper() == g_up:
                top_sub = v_map
                top_cat = c_name
                break
        if top_sub:
            break
    # Real OOF Mann-Whitney p-value from the top called category's donor-grouped CV (never hardcode fake 0.001!)
    real_oof_p = (BP.models[top_cat].get("oof_p") if (top_cat and top_cat in BP.models) else None)
    if real_oof_p is None:
        all_p = [m.get("oof_p") for m in BP.models.values() if m.get("oof_p") is not None]
        real_oof_p = float(np.median(all_p)) if all_p else 1.0
    ev = {"witness": "bulk_mutation", "kind": "predictive", "status": "ok",
          "n_confident_present": n_called, "top_predicted_present": top,
          "patient_prediction": top_sub,
          "cohort_permutation_p": round(float(real_oof_p), 6),
          "p_value_basis": "OOF Mann-Whitney U (BeatAML donor-grouped CV)",
          "mean_cv_auroc": BP.summary().get("mean_cv_auroc"), "n_categories": len(BP.categories)}
    op = {"confidence": 0.5, "reliability_weight": 0.65,
          "summary": f"predicts {n_called} driver categories present (top: {top})",
          "caveats": "mutations PREDICTED from bulk-equivalent expression, not sequenced; confirm by DNA"}
    res = AgentResult("bulk_mutation", "predictive", "honest_cv", "independent",
                      status="ok", evidence=ev, opinion=op)
    return preds, caller_meta, res


def _rna_read_evidence(args, run_dir):
    """The patient's RNA-read evidence: counted from `--bam`, or loaded from `--read-evidence` (a file written by rna_reads.py, e.g. on a
    cluster). None when no reads were given; {"available": False, "reason": ...} when they could not be used, so the analysis still
    completes and the report says why; otherwise {"available": True, "evidence": {...}, "source": file name}."""
    bam, ev_path = getattr(args, "bam", None), getattr(args, "read_evidence", None)
    if not (bam or ev_path):
        return None
    source = _source_name(bam or ev_path)
    try:
        from amlmm.modalities import rna_reads as RR
    except Exception as exc:
        print("WARN RNA reads not used: %s" % exc, file=sys.stderr)
        return {"available": False, "reason": "%s: %s" % (type(exc).__name__, exc), "source": source}
    try:
        if ev_path:
            with open(ev_path, "r", encoding="utf-8") as fh:
                ev = json.load(fh)
            if not isinstance(ev, dict) or ev.get("schema") != RR.SCHEMA or not isinstance(ev.get("categories"), dict) or not isinstance(ev.get("profile"), dict):
                raise RR.RnaReadsError("This is not an RNA-read evidence file written by this version (schema %s expected)." % RR.SCHEMA)
            want = RR.load_catalogue().get("version")
            if ev.get("catalogue_version") != want:
                raise RR.RnaReadsError("This evidence file was counted with catalogue version %s, but this version of the app uses %s, and the likelihoods are only valid for the "
                                       "catalogue they were measured on. Count the reads again with this version (rna_reads.py)." % (ev.get("catalogue_version"), want))
        else:
            _status(run_dir, "running", "rna_reads", "counting mutation and fusion evidence in the RNA reads (about a minute)")
            ev = RR.extract_evidence(bam)
        try:
            os.makedirs(run_dir, exist_ok=True)
            with open(os.path.join(run_dir, "rna_read_evidence.json"), "w", encoding="utf-8") as fh:
                json.dump(ev, fh, separators=(",", ":"))
        except OSError:
            pass
        return {"available": True, "evidence": ev, "source": source}
    except Exception as exc:                          # the analysis goes on without the reads
        reason = str(exc) if isinstance(exc, RR.RnaReadsError) else "%s: %s" % (type(exc).__name__, exc)
        print("WARN RNA reads not used: %s" % reason, file=sys.stderr)
        return {"available": False, "reason": reason, "source": source}


def _apply_fusion_reads(bulk_fusions, read_evidence, thresholds):
    """Fold the junction reads of the patient's RNA reads into the fusion screen's records (a finding only ever raises a likelihood), in place, before the
    screen's calls feed the alerts and the confirmatory tests. The reads never stop the screen: a problem is logged and the signature result stands."""
    if not (read_evidence and read_evidence.get("available") and bulk_fusions and bulk_fusions.get("available")):
        return
    try:
        from amlmm.modalities import rna_reads as _rr
        bulk_fusions["rna_reads"] = _rr.apply_to_fusions(bulk_fusions, read_evidence["evidence"], thresholds, _rr.load_rates())
    except Exception as exc:
        print("WARN RNA-read fusion evidence skipped: %s" % exc, file=sys.stderr)


def _fusion_reads_found(fp):
    """The junction-read evidence of a fusion record when RNA reads join the two genes, else None."""
    reads = fp.get("read_evidence") if isinstance(fp, dict) else None
    return reads if isinstance(reads, dict) and reads.get("status") == "positive" else None


def _fusion_test_why(fp):
    """The sentence under a called fusion's confirmatory test: where the call came from. An RNA read is evidence from sequencing, but not a clinical
    confirmation, so the test is still asked for."""
    prob_pct = int(round((fp.get("calibrated_probability") or 0.0) * 100))
    reads = _fusion_reads_found(fp)
    if reads:
        return (f"Bulk RNA fusion-signature caller predicts {fp.get('label')} ({prob_pct}% calibrated "
                f"likelihood; from expression and the patient's RNA reads: {reads.get('sentence')}; "
                "an RNA read is not a clinical confirmation — confirm by FISH/RT-PCR).")
    return (f"Bulk RNA fusion-signature caller predicts {fp.get('label')} ({prob_pct}% calibrated "
            "likelihood; predicted from expression, NOT sequenced — confirm by FISH/RT-PCR).")


def _apl_basis(bulk_fusions):
    """What a suspected-APL call rests on: the RNA signature, or the signature and RNA reads that join PML and RARA."""
    rows = (bulk_fusions or {}).get("predictions") or []
    return "RNA signature and RNA reads" if any(p.get("fusion") == "t15_17" and _fusion_reads_found(p) for p in rows) else "RNA signature"


def genetic_result(present, unknown, eln):
    targetable = {g.replace("mut_", ""): t for g, t in genetics.TARGETABLE.items()
                  if g.replace("mut_", "") in present}
    evidence = {"witness": "genetic", "kind": "independent", "status": "ok",
                "present": present, "targetable": targetable, "eln": eln}
    if unknown:
        evidence["unrecognized_tokens"] = unknown
    opinion = {"confidence": 0.6 if present else 0.2,
               "reliability_weight": 0.85 if present else 0.1,
               "summary": f"present: {present}; targetable: {list(targetable)}"
                          + (f"; unrecognized: {unknown}" if unknown else ""),
               "caveats": "user-supplied mutation calls" if present
                          else "no mutations supplied — arbiter runs anchor-free"}
    return AgentResult("genetic", "genetic", "deterministic_fact", "independent",
                       status="ok", evidence=evidence, opinion=opinion)


def _source_name(path):
    """The input's file (or folder) NAME only: the report is shared and printed, and an absolute path can carry
    a user name or a patient identifier (Round 8 B5)."""
    return os.path.basename(os.path.normpath(str(path))) if path else path


def _run_input_qc(expr, ref, kind):
    """`report.input_qc` for one linear expression Series (see amlmm/input_qc.py). Never raises: a check that
    cannot run is reported as such (status 'warn'), not as a pass."""
    try:
        from amlmm import input_qc as _qc
        if not os.path.exists(BULK_PKL):
            return _qc.unavailable("bulk_mutation_predictor.pkl not found")
        return _qc.assess(expr, _qc.load_predictor(BULK_PKL), ref=ref)
    except Exception as _e:
        print("WARN input QC (%s) skipped: %s" % (kind, _e), file=sys.stderr)
        from amlmm import input_qc as _qc
        qc = _qc.unavailable("%s" % type(_e).__name__)
        qc["error"] = "%s: %s" % (type(_e).__name__, _e)
        return qc


def _gate_unavailable(reason, error=None):
    """A control-gate block for a gate that did not run. `reason` is a short sentence for the reader; the raw
    exception text, if any, stays in `error` (Round 8 B13)."""
    g = {"available": False, "reason": reason}
    if error:
        g["error"] = error
    return g


def _gate_crashed(exc):
    return _gate_unavailable("The healthy-marrow control gate could not run on this specimen, so it was not checked "
                             "against healthy marrow: treat every AML-specific result as unverified.",
                             "%s: %s" % (type(exc).__name__, exc))


def _unusable_input_reason(what, input_qc):
    """The plain sentence every layer quotes when its input is degenerate (an all-zero, constant or unmatched table,
    see input_qc.degenerate): `what` was not computed, and why. An unmatched table whose gene symbols differ from the
    model's only in letter case says so in the reason itself (input_qc.assess)."""
    why = (input_qc or {}).get("degenerate_reason") or "the expression table is empty or constant"
    return ("%s was not computed: the expression table is unusable (%s; see the input check), so any answer would "
            "come from nothing." % (what, why))


def _unusable_input_block(what, input_qc):
    """An expression-driven block (`what`: 'Survival', 'Drug response') for a run whose input is degenerate (an
    all-zero, constant or unmatched table, see input_qc.degenerate): the layer is not run, because whatever it
    returned would be computed from nothing (Round 9: survival said 'high risk, 2-year 0.086' for an all-zero table)."""
    return {"available": False, "reason": _unusable_input_reason(what, input_qc)}


def _has_numbers(matrix):
    """True when a matrix (dense or sparse) holds any non-zero value. Never raises."""
    try:
        import scipy.sparse as sp
        if sp.issparse(matrix):
            return bool(matrix.nnz) and bool(np.any(matrix.data != 0))
        return bool(np.any(np.asarray(matrix) != 0))
    except Exception:
        return False


def _other_stores_with_numbers(adata):
    """Names of the other parts of an AnnData file that hold numbers: its `raw` copy and its layers. Used ONLY to tell
    the reader where the counts may be; nothing is read from them (the engine analyses the main matrix, never a
    silently chosen alternative)."""
    found = []
    try:
        if getattr(adata, "raw", None) is not None and _has_numbers(adata.raw.X):
            found.append("its raw copy")
    except Exception:
        pass
    try:
        for name in list(getattr(adata, "layers", {}).keys()):
            if _has_numbers(adata.layers[name]):
                found.append("the layer '%s'" % name)
    except Exception:
        pass
    return found


def _empty_matrix_hint(adata, input_qc):
    """One plain sentence for a single-cell file whose main matrix is all zero (the common cause: counts kept in the
    raw part or in a layer of an .h5ad). '' for any other kind of unusable input."""
    if not str((input_qc or {}).get("degenerate_reason") or "").startswith("all-zero"):
        return ""
    found = _other_stores_with_numbers(adata)
    if found:
        return ("The file does hold numbers in %s, but this app reads only the main expression matrix, so they were "
                "not used: save the file again with the counts in the main matrix." % " and ".join(found))
    return ("If the counts are stored elsewhere in the file (for example in its raw copy or in a layer), this app "
            "does not read them: it reads only the main expression matrix.")


def _unusable_composition(adata, input_qc, meta):
    """The composition witness for a single-cell run whose matrix is unusable (all-zero or constant): 'no result'.
    The cell-makeup mapping and the cohort classifier would still return a label for such a matrix (the same one for
    any all-zero file), so the witness is replaced: status 'unavailable', a plain reason, and NO patient_prediction,
    so the arbiter has nothing to vote with. `meta` (ingest.composition_quality) gets status and reason too."""
    why = (input_qc or {}).get("degenerate_reason") or "it is empty or constant"
    if why.startswith("all-zero"):
        what = "the expression matrix is empty (every value is 0)"
    elif why.startswith("constant"):
        what = "the expression matrix is constant (every gene has the same total across the cells)"
    else:
        what = "the expression matrix is unusable (%s)" % why
    reason = "Cell makeup was not computed: %s, so any answer would come from nothing (see the input check)." % what
    hint = _empty_matrix_hint(adata, input_qc)
    if hint:
        reason = "%s %s" % (reason, hint)
    n_cells = int(meta.get("n_cells") or getattr(adata, "n_obs", 0) or 0)
    evidence = {"witness": "composition", "kind": "measured", "status": "unavailable", "reason": reason,
                "held_out": False, "patient_prediction": None, "patient_probability": None, "true_label": None,
                "cohort_balanced_accuracy": None, "cohort_permutation_p": None, "patient_top_cellstates": {},
                "n_cells": n_cells}
    opinion = {"confidence": 0.0, "reliability_weight": 0.0,
               "summary": "no result: %s" % what, "caveats": reason}
    meta["status"] = "unavailable"
    meta["reason"] = reason
    return AgentResult("composition", "predictive", "honest_cv", "independent",
                       status="skipped", evidence=evidence, opinion=opinion)


def _no_result_consensus(consensus, input_qc):
    """The consensus of a single-cell run whose matrix is unusable. A subtype that genetics confirmed stays (the
    sequencing is independent of the matrix); anything else was computed from nothing, so the consensus says 'no
    result' in plain words and carries no leading hypothesis (Round 10: an all-zero file said 'TET2', a constant one
    'NPM1'). Every other field the arbiter wrote stays."""
    if (consensus or {}).get("leading_confirmed_by_genetics"):
        return consensus
    why = (input_qc or {}).get("degenerate_reason") or "it is empty or constant"
    out = dict(consensus or {})
    out.update({
        "leading_hypothesis": "no result: the expression matrix is unusable (%s), so no subtype can be called from it" % why,
        "subtype_call": "no result",
        "overall_confidence": "unverified (the expression matrix is unusable; see the input check)",
        "concordance": None, "per_witness_consistency": {}, "conflicts": "",
        "rationale": ("No subtype was called: the expression matrix is unusable (%s), so there is nothing to compare "
                      "with the cohort. Confirm the subtype by sequencing." % why)})
    return out


def provenance(layout, sample_path, deferred):
    import platform
    out = {"layout": layout, "ingested": True, "source": _source_name(sample_path),
           "python": platform.python_version(), "deferred_witnesses": deferred}
    for mod in ("scikit-learn", "numpy", "anndata", "scanpy"):
        try:
            import importlib.metadata as im
            out[mod] = im.version(mod)
        except Exception:
            pass
    return out


def make_client(args):
    """The narrating agent (therapy explanations + arbiter rationale). None with --no-llm or if the
    gateway is unreachable — every downstream consumer degrades to its deterministic text."""
    if getattr(args, "no_llm", False):
        return None
    try:
        from amlmm.llm import LLMClient
        return LLMClient()
    except Exception:
        return None


def main_bulk(args, cfg, run_dir, sample_key):
    """BULK-RNA ingest path: an expression file -> the PRIMARY variant-level mutation panel (+ genetic anchor).
    No cell-state composition / subtype / cytogenetics / control-gate — those require single-cell input — so
    this path skips the atlas load entirely and is fast."""
    try:
        _status(run_dir, "running", "loading_bulk", "parsing bulk expression file")
        ser, col, scale, bulk_cols = parse_bulk_expression(
            args.bulk, scale=args.bulk_scale, column=getattr(args, "bulk_column", None), return_columns=True
        )
        ser, scale = normalize_bulk(ser, args.bulk_ref, scale)
        input_qc = _run_input_qc(ser, args.bulk_ref, "bulk")      # report.input_qc; on 'fail' everything still runs
        multi_warn = None
        if len(bulk_cols) > 1 and not getattr(args, "bulk_column", None):
            multi_warn = ("This bulk table contains %d numeric sample columns (%s%s); only the first column (%r) "
                          "was analyzed. Choose a specific sample column if you intended another sample."
                          % (len(bulk_cols), ", ".join(bulk_cols[:5]), "…" if len(bulk_cols) > 5 else "", col))

        _status(run_dir, "running", "genetic", "applying genetic anchor")
        seq_tokens, seq_eln, seq_wit, seq_summary = _load_sequencing_files(args)
        if seq_eln and not args.eln:
            args.eln = seq_eln
        manual_raw_tokens = [t.strip() for t in args.mutations.split(",") if t.strip()]
        raw_mut_tokens = manual_raw_tokens + seq_tokens
        present = normalize_mutations(raw_mut_tokens)[0]
        # `unknown` = the TYPED tokens the engine could not parse (report.ingest.unrecognized_mutations); they are
        # used nowhere. Non-anchoring sequencing-file tokens stay in sequencing_ingest.variants (Round 8 B3).
        unknown = normalize_mutations(manual_raw_tokens)[1]
        sequenced_all = _preserve_sequenced_variants(_accepted_typed_tokens(manual_raw_tokens) + seq_tokens, present)
        gen_res = genetic_result(present, unknown, args.eln)

        # Biological 3-zone bulk healthy-marrow control gate (rank_probit hematopoiesis signatures)
        _status(run_dir, "running", "control_gate", "evaluating bulk healthy-marrow biological gate")
        bulk_gate = None
        if input_qc.get("degenerate"):
            # an all-zero, constant or unmatched table: the gate would answer from nothing. (The gate matches gene
            # symbols without regard to letter case, so a lower-case symbol column that the mutation models cannot read
            # would otherwise pass as a normal table here; Round 10.)
            bulk_gate = _gate_unavailable(_unusable_input_reason("The healthy-marrow control gate", input_qc))
        else:
            try:
                import bulk_fusion_gate_layer as BFG
                bulk_gate = BFG.score_bulk_control_gate(ser)
            except Exception as _e:
                print("WARN bulk control gate skipped: %s" % _e, file=sys.stderr)
                bulk_gate = _gate_crashed(_e)

        has_confirmed_aml_lesion, chip_warn = _has_aml_defining_lesion(present, seq_summary, manual_tokens=manual_raw_tokens)
        if chip_warn and isinstance(bulk_gate, dict):
            bulk_gate["chip_warning"] = chip_warn
        is_healthy_gated = bool(
            bulk_gate and bulk_gate.get("available") and bulk_gate.get("call") == "control"
            and not getattr(args, "force_aml", False)
            and not has_confirmed_aml_lesion
        )
        # Resolve CHIP vs ELN-Adverse contradiction when isolated splicing/chromatin variant is in healthy-gated marrow (Round 5 H4)
        if is_healthy_gated and chip_warn and isinstance(seq_summary, dict) and isinstance(seq_summary.get("eln_2022_hint"), dict):
            eh = seq_summary["eln_2022_hint"]
            if eh.get("definite") and str(eh.get("eln_2022", "")).startswith("Adverse"):
                eh["definite"] = False
                eh["eln_2022"] = "Conditional Adverse (if AML confirmed — isolated variant in healthy-gated marrow may represent CHIP)"
                eh["chip_caveat"] = chip_warn
        gate_reason = ("Bulk healthy-marrow control gate called this specimen healthy marrow; AML-specific models "
                       "were suppressed (re-run with --force-aml if confirmed AML).")
        # A gate that could not run (crash, all-zero table, too few signature genes) is "unavailable", never a
        # missing value that downstream text can read as "nothing found" (Round 8 M9).
        specimen_class = "unavailable"
        if bulk_gate and bulk_gate.get("available"):
            specimen_class = ("control" if bulk_gate.get("call") == "control"
                              else ("indeterminate" if bulk_gate.get("call") == "indeterminate" else "not_excluded"))

        has_low_conf_apl = bool(
            seq_summary and any(f.get("low_confidence_urgent_confirm") for f in (seq_summary.get("fusions") or []))
        )
        bulk_fusions = None
        if is_healthy_gated:
            mut_preds = []
            mut_caller = {"mode": "gated_by_control", "caller": "BulkMutationPredictor", "gated": True,
                          "n_confident_present": 0, "reason": gate_reason,
                          "treatment_response": [{"name": "intensive_cr", "available": False, "reason": gate_reason}],
                          "cohort_survival": {"available": False, "reason": gate_reason}}
            top_present = []
            gated_tests = []
            if has_low_conf_apl:
                # Never bury a low-confidence PML::RARA fusion read in a hypocellular APL marrow (Round 6 C4)
                gated_tests.append({
                    "test": "PML::RARA FISH / RT-PCR — SAME DAY (low-confidence RNA fusion read)",
                    "priority": "confirm",
                    "why": "Low-support RNA fusion read for PML::RARA detected in a healthy-gated/hypocellular specimen; NOT yet confirmed APL — confirm urgently by SAME-DAY FISH/RT-PCR.",
                })
            panels = {"treatments": [], "tests": gated_tests, "note": gate_reason}
            bulk_fusions = {"available": False, "gated": True, "reason": gate_reason, "predictions": [], "called_fusions": [], "suspected_apl": False}
            coarse_comp = None
            try:
                from amlmm import bulk as _bulk
                coarse_comp = _bulk.deconvolve_coarse(ser)
            except Exception as _e:
                coarse_comp = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}
            drug_summary = {"available": False, "gated": True, "reason": gate_reason}
            survival = {"available": False, "gated": True, "reason": gate_reason}
        else:
            read_ev = _rna_read_evidence(args, run_dir)
            _status(run_dir, "running", "mutation_calling", "predicting drivers + fusion signatures from bulk RNA (primary)")
            mut_preds, mut_caller, _ = bulk_mutation_result(ser, sequenced_all, ref=args.bulk_ref,
                                                            adapter=args.cohort_adapter, age=args.age,
                                                            supplied=_supplied_evidence(manual_raw_tokens, seq_summary),
                                                            read_evidence=read_ev)
            if mut_preds is None:
                raise RuntimeError("bulk mutation predictor not found (pipeline/bulk_mutation_predictor.pkl)")
            top_present = [p["mutation"] for p in mut_preds
                           if p["call"] == "present" and p["confidence"] == "ok"]
            panels = therapy.build_panels(mut_preds, sequenced_all, client=make_client(args),
                                          context={"input": "bulk RNA", "dataset": args.dataset},
                                          class_calls=(mut_caller or {}).get("drug_class_calls"))

            if seq_summary and any(f.get("low_confidence_urgent_confirm") for f in (seq_summary.get("fusions") or [])):
                tests_list = list(panels.get("tests") or [])
                tests_list.insert(0, {
                    "test": "PML::RARA FISH / RT-PCR — SAME DAY (low-confidence RNA fusion read)",
                    "priority": "confirm",
                    "why": "Low-support RNA fusion read for PML::RARA detected; NOT yet confirmed APL — confirm urgently by FISH/RT-PCR.",
                })
                panels["tests"] = tests_list
            # Bulk RNA fusion-signature caller (t15_17 APL, inv16, t8_21, KMT2Ar, complex/-7)
            try:
                if input_qc.get("degenerate"):                 # an unusable table: nothing to call a fusion from
                    bulk_fusions = {"available": False,
                                    "reason": _unusable_input_reason("Fusion-signature prediction", input_qc)}
                else:
                    import bulk_fusion_gate_layer as BFG
                    bulk_fusions = BFG.predict_bulk_fusions(ser)
                    _apply_fusion_reads(bulk_fusions, read_ev, BFG._FUSION_META)
            except Exception as _e:
                print("WARN bulk fusion caller skipped: %s" % _e, file=sys.stderr)
                bulk_fusions = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

            if bulk_fusions and bulk_fusions.get("available"):
                tests_list = list(panels.get("tests") or [])
                existing_tests = {str(t.get("test", "")).lower() for t in tests_list}
                for fp in bulk_fusions.get("predictions", []):
                    if fp.get("call") != "present":
                        continue
                    fcode = fp.get("fusion")
                    if fcode in present:
                        continue
                    tname = fp.get("confirmatory_test") or f"{fp.get('label')} FISH"
                    if tname.lower() in existing_tests:
                        continue
                    entry = {
                        "test": tname,
                        "priority": "confirm",
                        "why": _fusion_test_why(fp),
                    }
                    if fp.get("urgent_apl_screen"):
                        tests_list.insert(0, entry)
                    else:
                        tests_list.append(entry)
                    existing_tests.add(tname.lower())
                panels["tests"] = tests_list

            # Coarse 9-lineage deconvolution + continuous stemness/differentiation axis for bulk RNA
            coarse_comp = None
            try:
                if input_qc.get("degenerate"):                 # an unusable table: nothing to deconvolve
                    coarse_comp = {"available": False,
                                   "reason": _unusable_input_reason("Coarse cell-type makeup", input_qc)}
                else:
                    from amlmm import bulk as _bulk
                    coarse_comp = _bulk.deconvolve_coarse(ser)
            except Exception as _e:
                print("WARN coarse bulk deconvolution skipped: %s" % _e, file=sys.stderr)
                coarse_comp = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

            # COMPASS-AML on bulk: Models A and C (with clinical + calibrated mutations wired).
            _status(run_dir, "running", "drug_layer", "predicting ex-vivo drug response (COMPASS-AML)")
            try:
                if input_qc.get("degenerate"):                 # an all-zero / constant table: nothing to predict from
                    drug_summary = _unusable_input_block("Drug-response prediction", input_qc)
                else:
                    import drug_layer
                    drug_summary = drug_layer.run_for_bulk(ser, run_dir, mut_preds=mut_preds,
                                                           observed=sequenced_all, clinical=_clinical(args))
            except Exception as _e:
                print("WARN COMPASS-AML drug layer skipped: %s" % _e, file=sys.stderr)
                drug_summary = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

            _status(run_dir, "running", "survival", "estimating prognosis")
            try:
                if input_qc.get("degenerate"):                 # an all-zero / constant table: nothing to predict from
                    survival = _unusable_input_block("Survival", input_qc)
                else:
                    import survival_layer
                    # When --force-aml or an AML-defining lesion overrode the expression control gate,
                    # pass 'forced_aml' so survival_layer actually runs instead of staying suppressed (Round 6 C2).
                    # survival_layer reads a falsy class as "no gate ran" and says so; any other value as "gate passed"
                    eff_spec_class = ("forced_aml" if specimen_class == "control"
                                      else (None if specimen_class == "unavailable" else specimen_class))
                    survival = survival_layer.run_for_sample(ser, cohort="beataml", mut_preds=mut_preds,
                                                             observed=sequenced_all, clinical=_clinical(args),
                                                             specimen_class=eff_spec_class)
            except Exception as _e:
                print("WARN survival layer skipped: %s" % _e, file=sys.stderr)
                survival = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        is_apl_emergency = bool(seq_summary and seq_summary.get("emergency_apl")) or ("t15_17" in present)
        suspected_apl_rna = bool(bulk_fusions and bulk_fusions.get("suspected_apl")) and not is_apl_emergency
        apl_basis = _apl_basis(bulk_fusions)
        if is_healthy_gated:
            lead_bulk = "Healthy / non-leukemic bone marrow (bulk biological control gate)"
        elif is_apl_emergency:
            lead_bulk = "APL — PML::RARA fusion detected (CLINICAL EMERGENCY: initiate ATRA immediately)"
        elif suspected_apl_rna:
            lead_bulk = "Suspected APL (PML::RARA %s) — confirm by SAME-DAY FISH / RT-PCR" % apl_basis
        elif present:
            lead_bulk = "confirmed drivers: " + ", ".join(sequenced_all[:5])
        elif bulk_fusions and bulk_fusions.get("called_fusions"):
            lead_bulk = "predicted fusion/drivers: " + ", ".join((bulk_fusions["called_fusions"] + top_present)[:4])
        elif top_present:
            lead_bulk = "predicted drivers: " + ", ".join(top_present[:4])
        elif input_qc.get("degenerate"):
            # an all-zero, constant or unmatched table: say why, in the reason the input check gave
            lead_bulk = ("no result: the expression table is unusable (%s), so the absence of predicted drivers "
                         "cannot be interpreted" % (input_qc.get("degenerate_reason") or "it is empty or constant"))
        elif specimen_class == "unavailable":
            # the gate did not run, so "nothing predicted" would read as a negative result it is not
            lead_bulk = ("no result: the healthy-marrow check could not run on this input, so the absence of "
                         "predicted drivers cannot be interpreted")
        else:
            lead_bulk = "no high-confidence drivers predicted"
        consensus = {
            "leading_hypothesis": lead_bulk,
            "overall_confidence": ("control-gated (bulk biological healthy-marrow signature)" if is_healthy_gated
                                   else ("high (sequenced PML::RARA APL emergency)" if is_apl_emergency
                                         else ("urgent confirmation needed (predicted PML::RARA %s)" % apl_basis if suspected_apl_rna
                                               else ("genetic-anchored (bulk RNA + sequencing)" if present
                                                     else ("unverified (the expression table is unusable; see the input check)"
                                                           if input_qc.get("degenerate")
                                                           else ("unverified (the healthy-marrow check could not run on this input)"
                                                                 if specimen_class == "unavailable"
                                                                 else "bulk RNA mutation + fusion-signature panel (no single-cell subtype witness)")))))),
            "leading_confirmed_by_genetics": bool(present), "supplied_mutations": present,
            "emergency_alert": ("CLINICAL EMERGENCY: PML::RARA fusion detected — initiate ATRA immediately and confirm by same-day FISH/RT-PCR."
                                if is_apl_emergency else None),
            "urgent_confirm_alert": (
                "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL."
                if (has_low_conf_apl and not is_apl_emergency) else None
            ),
        }
        prov = {"layout": "bulk", "ingested": True, "source": _source_name(args.bulk), "input_kind": "bulk_rna",
                "deferred_witnesses": ["composition/subtype", "cytogenetics (karyotype)"] + DEFERRED}
        bulk_panel_entries = [{"witness": gen_res.name, "grounding": gen_res.grounding,
                               "independence": gen_res.independence, "evidence": gen_res.evidence,
                               "opinion": gen_res.opinion}]
        if seq_wit is not None:
            bulk_panel_entries.append({"witness": seq_wit.name, "grounding": seq_wit.grounding,
                                       "independence": seq_wit.independence, "evidence": seq_wit.evidence,
                                       "opinion": seq_wit.opinion})
        report = {
            "schema_version": _report_schema.SCHEMA_VERSION, "input_qc": input_qc,
            "mode": "bulk_panel", "sample_key": sample_key, "annotation": None, "dataset": args.dataset,
            "provenance": prov, "specimen_class": specimen_class, "control_gate": bulk_gate,
            "clinical_supplied": _clinical_supplied_dict(args),
            "calibration": (mut_caller or {}).get("calibration"),
            "calibration_applied_in_pipeline": True,
            "panel": bulk_panel_entries,
            "sequencing_ingest": seq_summary,
            "mutation_predictions": mut_preds, "mutation_caller": mut_caller,
            "rna_reads": (mut_caller or {}).get("rna_reads"),     # what the patient's RNA reads added (None: no BAM given)
            "bulk_fusion_predictions": bulk_fusions,
            "treatment_panel": panels.get("treatments"),           # therapy hypotheses (research decision support)
            "tests_panel": panels.get("tests"),                    # what to sequence/order to close the loop
            "panels_note": panels.get("note"),
            "drug_response": drug_summary,     # COMPASS-AML summary; full detail in runs/<id>/drug_report.json
            "treatment_response": (mut_caller or {}).get("treatment_response"),
            "cohort_survival": (mut_caller or {}).get("cohort_survival"),
            "coarse_composition": coarse_comp,
            "survival": survival,
            "consensus": consensus, "deliberation": None,
            "ingest": {"source": _source_name(args.bulk), "input_kind": "bulk_rna", "name": args.name,
                       "bulk_ref": args.bulk_ref, "bulk_scale_detected": scale, "bulk_column": col,
                       "bulk_columns_available": bulk_cols[:50],
                       "bulk_multi_sample_warning": multi_warn,
                       "n_genes": int(ser.shape[0]), "mutations_supplied": present,
                       "unrecognized_mutations": unknown, **_typed_ingest_fields(manual_raw_tokens),
                       "note": "BULK RNA input — 3-zone biological healthy-marrow gate, variant-level mutation panel, "
                               "canonical cytogenetic fusion-signature caller (PML::RARA, inv(16), t(8;21), KMT2Ar, complex/-7), "
                               "coarse 9-lineage deconvolution, COMPASS-AML drug sensitivity (Models A + C), universal clinical CR "
                               "response, and survival prognosis are produced. Single-cell 89-state composition and cell-state "
                               "subtype classification require single-cell input."},
        }
        os.makedirs(run_dir, exist_ok=True)
        with open(os.path.join(run_dir, "patient_report.json"), "w", encoding="utf-8") as _rf:
            json.dump(_sanitize_json_obj(report), _rf, default=str, indent=1, allow_nan=False)
        _status(run_dir, "done", "done",
                f"{sample_key}: {mut_caller['n_confident_present']} drivers predicted (bulk RNA)")
        print("OK %s\n  sample_key: %s\n  input: bulk RNA (%d genes, scale=%s, ref=%s)\n  drivers present: %s"
              % (run_dir, sample_key, ser.shape[0], scale, args.bulk_ref, ", ".join(top_present) or "none"))
        return 0
    except Exception as e:
        import traceback
        traceback.print_exc()
        _status(run_dir, "error", "failed", f"{type(e).__name__}: {e}")
        print(f"ERROR {type(e).__name__}: {e}", file=sys.stderr)
        return 1


def main():
    ap = argparse.ArgumentParser(description="Ingest an scRNA or bulk-RNA sample as a MOSAIC-AML patient.")
    ap.add_argument("--sample", help="single-cell input: 10x filtered_feature_bc_matrix.h5, a 10x dir, or .h5ad")
    ap.add_argument("--bulk", help="BULK RNA input: a gene x value table (tsv/csv/txt). Mutually exclusive with --sample")
    ap.add_argument("--bulk-ref", default="beataml", choices=["beataml", "tcga", "sc"],
                    help="z-score reference cohort for a bulk upload (default beataml = the training cohort)")
    ap.add_argument("--bulk-scale", default="auto", choices=["auto", "linear", "log2", "log1p"],
                    help="expression scale of the bulk file (default auto-detect)")
    ap.add_argument("--bulk-column", default=None,
                    help="sample column name to read when a bulk table has multiple sample columns")
    ap.add_argument("--name", required=True, help="patient/sample display name")
    ap.add_argument("--mutations", default="", help="comma-separated observed drivers, e.g. 'TP53,FLT3'")
    ap.add_argument("--vcf", default=None, help="optional somatic DNA variant file (.vcf / .vcf.gz)")
    ap.add_argument("--maf", default=None, help="optional somatic DNA variant file (.maf / .tsv)")
    ap.add_argument("--fusions", default=None, help="optional RNA-seq fusion TSV (Arriba or STAR-Fusion)")
    ap.add_argument("--bam", default=None, help="optional coordinate-sorted, indexed RNA-seq BAM of the same patient: the reads themselves are "
                                                "checked for the hotspot mutations, the NPM1 insertion, FLT3-ITD, truncating, missense and in-frame variants and the exon junctions of the common AML fusions")
    ap.add_argument("--read-evidence", default=None, help="optional RNA-read evidence file already counted from a BAM (rna_reads.py), used instead of --bam")
    ap.add_argument("--eln", default=None, help="optional ELN risk label")
    ap.add_argument("--age", type=float, default=None, help="optional age at diagnosis (years), used by the survival layer")
    ap.add_argument("--sex", default=None, help="optional sex (Male/Female), used by the survival layer")
    ap.add_argument("--wbc", type=float, default=None, help="optional white blood cell count (x10^9/L), used by the survival layer")
    ap.add_argument("--blasts-bm", type=float, default=None, help="optional bone marrow blast %, used by the survival layer")
    ap.add_argument("--blasts-pb", type=float, default=None, help="optional peripheral blood blast %, used by the survival layer")
    ap.add_argument("--induction", default=None, help="optional induction type (intensive/non_intensive), selects treatment-stratified survival")
    ap.add_argument("--disease-stage", default=None, choices=["denovo", "relapse", "secondary"],
                    help="optional AML disease origin/stage (denovo, relapse, or secondary/post-MDS)")
    ap.add_argument("--dataset", default="uploaded", help="dataset/source label for the report")
    ap.add_argument("--run-id", default=None, help="runs/<id> subdir (default: slug of --name)")
    ap.add_argument("--out-root", default=None, help="override the runs/ root dir")
    ap.add_argument("--permutations", type=int, default=40)
    ap.add_argument("--no-llm", action="store_true", help="skip LLM narration (deterministic only)")
    ap.add_argument("--force-aml", action="store_true",
                    help="run AML mutation/therapy/drug/CR/survival models even if the control gate calls the sample healthy")
    ap.add_argument("--cohort-adapter", default=None,
                    help="cohort adapter JSON from train_cohort_adapter.py: routes the mutation categories that "
                         "cohort's model calls better, keeps the shipped call for all others (opt-in)")
    args = ap.parse_args()
    if bool(args.sample) == bool(args.bulk):
        ap.error("provide exactly one of --sample (single-cell) or --bulk (bulk RNA)")

    run_id = args.run_id or ("ingest_" + "".join(ch if ch.isalnum() else "_" for ch in args.name).strip("_"))
    cfg = Config(run_id=run_id)
    if args.out_root:
        cfg = Config(out_dir=args.out_root, run_id=run_id)
    run_dir = os.path.join(cfg.out_dir, run_id)
    _status(run_dir, "running", "starting", f"ingesting {args.name}")
    sample_key = f"{args.dataset}::{args.name}"
    if args.bulk:
        return main_bulk(args, cfg, run_dir, sample_key)

    try:
        _status(run_dir, "running", "loading_cohort", "loading atlas + knowledge base")
        ctx = build_context(cfg)
        ctx.set("provenance", provenance(ctx.layout, args.sample, DEFERRED))     # stores the file NAME only

        _status(run_dir, "running", "composition", "assigning cells -> composition + subtype")
        adata, how = load_query(args.sample)
        sc_pre_log = bool(scrna.is_pre_log_normalized(adata.X))
        comp_res, meta = composition_result(ctx, adata, args.permutations)
        meta["sc_scale_detected"] = "pre_log1p_linearized" if sc_pre_log else "raw_counts"

        # Multi-platform (10x + Seq-Well, 4 cohorts, 128 donors) pure-NumPy Cell-Level Attention-MIL gate
        mil_gate = None
        try:
            import sc_mil_gate as SMIL
            if SMIL.available():
                mil_gate = SMIL.score_scrna_mil(adata)
        except Exception as _e:
            print("WARN sc_mil_gate skipped: %s" % _e, file=sys.stderr)
            mil_gate = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}
        if mil_gate and mil_gate.get("available"):
            cg = meta.get("control_gate")
            if isinstance(cg, dict):
                cg["mil_multiplatform"] = mil_gate
                # Cross-platform safety gate:
                # ONLY allow hard "control" override (suppressing AML models) if the loaded MIL
                # weights explicitly cleared Gate 3 zero-shot promotion criteria (`gate3_pass == True`).
                # Otherwise, downgrade discordant "not_excluded" calls ONLY to "indeterminate" (advisory),
                # and ALWAYS keep p_diseased, interpretation, note, and specimen_class consistent!
                mil_promoted = bool(mil_gate.get("gate3_pass"))
                if cg.get("call") == "not_excluded" and mil_gate["call"] == "control":
                    if mil_promoted and mil_gate["p_diseased"] < 0.25 and mil_gate["estimated_malignant_cell_fraction"] < 0.15:
                        cg["legacy_centroid_call"] = cg["call"]
                        cg["legacy_centroid_p_diseased"] = cg.get("p_diseased")
                        cg["call"] = "control"
                        cg["p_diseased"] = mil_gate["p_diseased"]
                        msg = (
                            "Overridden to 'control' by Gate-3-verified 4-cohort 10x+Seq-Well "
                            "Attention-MIL gate (MIL p_diseased=%.3f, est_blast_frac=%.1f%%; legacy centroid p=%.3f)."
                            % (mil_gate["p_diseased"], 100.0 * mil_gate["estimated_malignant_cell_fraction"],
                               float(cg["legacy_centroid_p_diseased"] or 0.0))
                        )
                        cg["interpretation"] = msg
                        cg["note"] = msg
                        meta["specimen_class"] = "control"
                    else:
                        # Unpromoted MIL (gate3_pass=False, e.g. MIL v5 with 16.7% unseen 10x AML sens)
                        # MUST remain strictly advisory and MUST NOT mutate the validated centroid gate call (Round 5 H8).
                        cg["mil_advisory_note"] = (
                            "Advisory only (gate3_pass=False): MIL v5 scored p_diseased=%.3f (est_blast_frac=%.1f%%) "
                            "while validated cellHarmony centroid gate scored p=%.3f; centroid call retained."
                            % (mil_gate["p_diseased"], 100.0 * mil_gate["estimated_malignant_cell_fraction"],
                               float(cg.get("p_diseased") or 0.0))
                        )
            else:
                # Never allow an unpromoted MIL gate (gate3_pass=False) to hard-suppress AML models
                # when legacy control_gate.pkl is missing (Round 4 C4 fix).
                mil_copy = dict(mil_gate)
                if not mil_copy.get("gate3_pass") and mil_copy.get("call") == "control":
                    mil_copy["mil_raw_call"] = "control"
                    mil_copy["call"] = "indeterminate"
                    mil_copy["advisory_only"] = True
                    mil_copy["interpretation"] = (
                        "Advisory indeterminate: legacy centroid control gate unavailable and MIL v5 "
                        "(gate3_pass=False) cannot hard-suppress AML models; confirm diagnosis clinically."
                    )
                    meta["specimen_class"] = "indeterminate"
                meta["control_gate"] = mil_copy

        _status(run_dir, "running", "genetic", "applying genetic anchor")
        seq_tokens, seq_eln, seq_wit, seq_summary = _load_sequencing_files(args)
        if seq_eln and not args.eln:
            args.eln = seq_eln
        manual_raw_tokens = [t.strip() for t in args.mutations.split(",") if t.strip()]
        raw_mut_tokens = manual_raw_tokens + seq_tokens
        present = normalize_mutations(raw_mut_tokens)[0]
        # `unknown` = the TYPED tokens the engine could not parse (report.ingest.unrecognized_mutations); they are
        # used nowhere. Non-anchoring sequencing-file tokens stay in sequencing_ingest.variants (Round 8 B3).
        unknown = normalize_mutations(manual_raw_tokens)[1]
        sequenced_all = _preserve_sequenced_variants(_accepted_typed_tokens(manual_raw_tokens) + seq_tokens, present)
        gen_res = genetic_result(present, unknown, args.eln)

        client = make_client(args)                               # shared by the therapy agent + the arbiter
        pb_equiv = bulk_equiv_from_adata(adata)
        input_qc = _run_input_qc(pb_equiv, "sc", "sc")           # report.input_qc; on 'fail' everything still runs
        gate_call = meta.get("control_gate")
        if input_qc.get("degenerate"):
            # an all-zero / constant matrix: the composition gate's answer on it means nothing
            gate_call = _gate_unavailable("The healthy-marrow control gate could not be applied: the expression "
                                          "matrix is empty or constant (see input quality control).")
            meta["control_gate"] = gate_call
            # ... and neither does the cell makeup or the subtype the cohort classifier derives from it (Round 10)
            comp_res = _unusable_composition(adata, input_qc, meta)
            hint = _empty_matrix_hint(adata, input_qc)
            if hint:
                input_qc.setdefault("notes", []).append(hint)
        has_confirmed_aml_lesion, chip_warn_sc = _has_aml_defining_lesion(present, seq_summary, manual_tokens=manual_raw_tokens)
        if chip_warn_sc and isinstance(gate_call, dict):
            gate_call["chip_warning"] = chip_warn_sc
        # Confirmed AML-defining lesions/fusions override the expression-based healthy control gate;
        # isolated CHIP variants (DNMT3A/TET2/ASXL1) or unpromoted MIL gates never silently override.
        is_healthy_gated = bool(
            gate_call and gate_call.get("call") == "control"
            and not gate_call.get("advisory_only")
            and gate_call.get("gate3_pass", True)
            and not getattr(args, "force_aml", False)
            and not has_confirmed_aml_lesion
        )
        if is_healthy_gated and chip_warn_sc and isinstance(seq_summary, dict) and isinstance(seq_summary.get("eln_2022_hint"), dict):
            eh = seq_summary["eln_2022_hint"]
            if eh.get("definite") and str(eh.get("eln_2022", "")).startswith("Adverse"):
                eh["definite"] = False
                eh["eln_2022"] = "Conditional Adverse (if AML confirmed — isolated variant in healthy-gated marrow may represent CHIP)"
                eh["chip_caveat"] = chip_warn_sc
        gate_reason = ("Control gate called this specimen healthy marrow; AML-specific models were suppressed "
                       "(re-run with --force-aml if confirmed AML).")

        _status(run_dir, "running", "mutation_calling", "predicting drivers + fusion signatures from bulk-equivalent (primary)")
        mut_preds, mut_caller, mut_res, panels, bulk_fusions_sc = None, None, None, None, None
        has_low_conf_apl_sc = bool(
            seq_summary and any(f.get("low_confidence_urgent_confirm") for f in (seq_summary.get("fusions") or []))
        )
        if is_healthy_gated:
            mut_preds = []
            mut_caller = {"mode": "gated_by_control", "caller": "BulkMutationPredictor", "gated": True,
                          "n_confident_present": 0, "reason": gate_reason,
                          "treatment_response": [{"name": "intensive_cr", "available": False, "reason": gate_reason}],
                          "cohort_survival": {"available": False, "reason": gate_reason}}
            gated_tests_sc = []
            if has_low_conf_apl_sc:
                gated_tests_sc.append({
                    "test": "PML::RARA FISH / RT-PCR — SAME DAY (low-confidence RNA fusion read)",
                    "priority": "confirm",
                    "why": "Low-support RNA fusion read for PML::RARA detected in a healthy-gated/hypocellular specimen; NOT yet confirmed APL — confirm urgently by SAME-DAY FISH/RT-PCR.",
                })
            panels = {"treatments": [], "tests": gated_tests_sc, "note": gate_reason}
            bulk_fusions_sc = {"available": False, "gated": True, "reason": gate_reason,
                               "predictions": [], "called_fusions": [], "suspected_apl": False}
        else:
            try:
                mut_preds, mut_caller, mut_res = bulk_mutation_result(pb_equiv, sequenced_all, ref="sc",
                                                                      adapter=args.cohort_adapter, age=args.age,
                                                                      supplied=_supplied_evidence(manual_raw_tokens, seq_summary),
                                                                      read_evidence=_rna_read_evidence(args, run_dir))
            except Exception as _e:
                print("WARN bulk mutation caller skipped: %s" % _e, file=sys.stderr)
            # Always build sequenced therapy/test panels even if expression mutation caller fails (Round 7 M8)
            try:
                panels = therapy.build_panels(mut_preds or [], sequenced_all, client=client,
                                              context={"input": "single-cell", "dataset": args.dataset},
                                              class_calls=(mut_caller or {}).get("drug_class_calls"))
            except Exception as _e:
                print("WARN therapy panel build skipped: %s" % _e, file=sys.stderr)
                panels = {"treatments": [], "tests": [], "note": str(_e)}
            if has_low_conf_apl_sc and isinstance(panels, dict):
                tests_list = list(panels.get("tests") or [])
                tests_list.insert(0, {
                    "test": "PML::RARA FISH / RT-PCR — SAME DAY (low-confidence RNA fusion read)",
                    "priority": "confirm",
                    "why": "Low-support RNA fusion read for PML::RARA detected; NOT yet confirmed APL — confirm urgently by FISH/RT-PCR.",
                })
                panels["tests"] = tests_list
            # Experimental pseudobulk fusion screen on scRNA: bulk_fusion_caller.pkl was trained/validated
            # ONLY on bulk RNA-seq (zero scRNA validation, zero external APL positives), so on scRNA we
            # tag it `experimental_unvalidated_on_scrna=True`, suppress `suspected_apl`/`urgent_apl_screen`,
            # and NEVER emit emergency_alert or urgent tests from it (Round 5 C4 fix).
            try:
                import bulk_fusion_gate_layer as BFG
                bulk_fusions_sc = BFG.predict_bulk_fusions(pb_equiv)
                if isinstance(bulk_fusions_sc, dict):
                    bulk_fusions_sc["experimental_unvalidated_on_scrna"] = True
                    bulk_fusions_sc["suspected_apl"] = False
                    for fp in bulk_fusions_sc.get("predictions") or []:
                        fp["urgent_apl_screen"] = False
                    bulk_fusions_sc["note"] = (
                        "Experimental scRNA pseudobulk screen only — trained & validated strictly on bulk RNA-seq "
                        "(zero scRNA sensitivity/specificity validation); do not use for clinical emergency alerts."
                    )
            except Exception as _e:
                print("WARN bulk fusion caller (scRNA) skipped: %s" % _e, file=sys.stderr)
                bulk_fusions_sc = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        _status(run_dir, "running", "arbiter", "reconciling witnesses")
        led = _led.Ledger(sample_key, "subtype", provenance=ctx.getart("provenance"))
        ctx.ledger = led
        led.append(comp_res, round=0)
        led.append(gen_res, round=0)
        if seq_wit is not None:
            led.append(seq_wit, round=0)
        if mut_res is not None:
            led.append(mut_res, round=0)
        led.persist(ctx)

        consensus = arbiter.reconcile_patient(client, ctx, led)
        if input_qc.get("degenerate"):
            consensus = _no_result_consensus(consensus, input_qc)
        led.set_arbiter(consensus, round=0)
        led.finalize("single_pass")
        led.persist(ctx)

        # COMPASS-AML: suppressed when control gate calls specimen healthy (unless --force-aml).
        _status(run_dir, "running", "drug_layer", "predicting ex-vivo drug response (COMPASS-AML)")
        drug_summary = None
        if is_healthy_gated:
            drug_summary = {"available": False, "reason": gate_reason}
        elif input_qc.get("degenerate"):
            drug_summary = _unusable_input_block("Drug-response prediction", input_qc)
        else:
            try:
                import drug_layer
                drug_summary = drug_layer.run_for_adata(adata, run_dir, mut_preds=mut_preds,
                                                        observed=sequenced_all, clinical=_clinical(args),
                                                        full_bulk=pb_equiv)
            except Exception as _e:
                print("WARN COMPASS-AML drug layer skipped: %s" % _e, file=sys.stderr)
                drug_summary = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        # Survival layer: suppressed on healthy control calls (runs under --force-aml / confirmed AML; Round 6 C2).
        _status(run_dir, "running", "survival", "estimating prognosis")
        survival = None
        if is_healthy_gated:
            survival = {"available": False, "reason": gate_reason}
        elif input_qc.get("degenerate"):
            survival = _unusable_input_block("Survival", input_qc)
        else:
            try:
                import survival_layer
                raw_sc_class = (gate_call or {}).get("call")
                eff_sc_class = ("forced_aml" if raw_sc_class == "control" else raw_sc_class)
                survival = survival_layer.run_for_sample(
                    pb_equiv, cohort="sc", mut_preds=mut_preds, observed=sequenced_all,
                    clinical=_clinical(args), specimen_class=eff_sc_class)
            except Exception as _e:
                print("WARN survival layer skipped: %s" % _e, file=sys.stderr)
                survival = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        coarse_comp = None
        try:
            from amlmm import bulk as _bulk
            coarse_comp = _bulk.deconvolve_coarse(pb_equiv)
        except Exception as _e:
            print("WARN coarse bulk deconvolution skipped: %s" % _e, file=sys.stderr)
            coarse_comp = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        is_apl_sc = bool(seq_summary and seq_summary.get("emergency_apl")) or ("t15_17" in present)
        if is_apl_sc:
            consensus["emergency_alert"] = (
                "CLINICAL EMERGENCY: PML::RARA fusion detected — initiate ATRA immediately and confirm by same-day FISH/RT-PCR."
            )
        elif has_low_conf_apl_sc:
            consensus["urgent_confirm_alert"] = (
                "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL."
            )
        if is_healthy_gated and gate_call and gate_call.get("call") == "control":
            consensus["subtype_if_diseased"] = consensus.get("leading_hypothesis")
            consensus["leading_hypothesis"] = "control / no mutation"
            consensus["specimen_class"] = "control"
        report = {
            "schema_version": _report_schema.SCHEMA_VERSION, "input_qc": input_qc,
            "mode": "patient_panel", "sample_key": sample_key, "annotation": None,
            "dataset": args.dataset, "provenance": ctx.getart("provenance"),
            "specimen_class": (gate_call or {}).get("call") or "unavailable", "control_gate": gate_call,
            "clinical_supplied": _clinical_supplied_dict(args),
            "calibration": (mut_caller or {}).get("calibration"),
            "calibration_applied_in_pipeline": True,
            "panel": [{"witness": e["witness"], "grounding": e["grounding"],
                       "independence": e["independence"], "evidence": e["evidence"],
                       "opinion": e["opinion"]} for e in led.current_entries()],
            "sequencing_ingest": seq_summary,
            "mutation_predictions": mut_preds,        # PRIMARY variant-level mutation caller (bulk-equivalent)
            "mutation_caller": mut_caller,
            "rna_reads": (mut_caller or {}).get("rna_reads"),     # what the patient's RNA reads added (None: no BAM given)
            "bulk_fusion_predictions": bulk_fusions_sc,
            "treatment_panel": (panels or {}).get("treatments"),   # therapy hypotheses (research decision support)
            "tests_panel": (panels or {}).get("tests"),            # what to sequence/order to close the loop
            "panels_note": (panels or {}).get("note"),
            "drug_response": drug_summary,     # COMPASS-AML summary; full detail in runs/<id>/drug_report.json
            "treatment_response": (mut_caller or {}).get("treatment_response"),
            "cohort_survival": (mut_caller or {}).get("cohort_survival"),
            "coarse_composition": coarse_comp,
            "survival": survival,
            "consensus": consensus, "deliberation": None,
            "ingest": {"source": _source_name(args.sample), "input_kind": how, "name": args.name,
                       "mutations_supplied": present, "unrecognized_mutations": unknown,
                       **_typed_ingest_fields(manual_raw_tokens),
                       "composition_quality": meta, "deferred_witnesses": DEFERRED},
        }
        ctx.save_json(_sanitize_json_obj(report), "patient_report.json")
        _write_patient_md(ctx, report)
        _status(run_dir, "done", "done",
                f"{sample_key}: leading {consensus.get('leading_hypothesis')} "
                f"({consensus.get('overall_confidence')})")
        print(f"OK {run_dir}\n  sample_key: {sample_key}\n  specimen_class: {(gate_call or {}).get('call') or 'unavailable'} "
              f"(gate p_diseased={gate_call.get('p_diseased') if gate_call else 'NA'})\n  "
              f"leading: {consensus.get('leading_hypothesis')} "
              f"(confirmed_by_genetics={consensus.get('leading_confirmed_by_genetics')}, "
              f"{consensus.get('overall_confidence')})")
        return 0
    except Exception as e:
        import traceback
        traceback.print_exc()
        _status(run_dir, "error", "failed", f"{type(e).__name__}: {e}")
        print(f"ERROR {type(e).__name__}: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
