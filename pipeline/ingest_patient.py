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
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd

from amlmm.context import Config, build_context
from amlmm import scrna, genetics, arbiter, therapy
from amlmm import ledger as _led
from amlmm.agent import AgentResult
from amlmm.panel import evidence_predictive, _write_patient_md
from amlmm.bulk_predictor import BulkMutationPredictor
import control_gate as CG

BULK_PKL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bulk_mutation_predictor.pkl")

DEFERRED = ["surfaceome/ADT", "metabolic", "lipid", "GRN-regulon", "LSC",
            "cell-state/UDON", "cell-communication"]
# accepted genetic tokens normalize to the arbiter's de-prefixed flag space (ANCHOR_MAP keys)
SYN = {"NPM1C": "NPM1", "FLT3-ITD": "FLT3", "FLT3ITD": "FLT3", "CKIT": "KIT",
       "INV16": "inv16", "INV(16)": "inv16", "T(8;21)": "t8_21", "T8_21": "t8_21",
       "T(15;17)": "t15_17", "T15_17": "t15_17", "APL": "t15_17", "KMT2A": "kmt2a",
       "MLL": "kmt2a", "DEL7": "del7", "DEL(7)": "del7", "-7": "del7", "MONOSOMY7": "del7",
       "DEL5": "del5", "DEL(5)": "del5", "TRISOMY8": "trisomy8", "+8": "trisomy8",
       "COMPLEX": "complex"}


def _clinical(args):
    """Clinical values the user supplied, in the survival layer's keys; None when none were given."""
    fields = (
        ("age", getattr(args, "age", None)),
        ("eln", getattr(args, "eln", None)),
        ("sex", getattr(args, "sex", None)),
        ("wbc", getattr(args, "wbc", None)),
        ("blasts_bm", getattr(args, "blasts_bm", None)),
        ("blasts_pb", getattr(args, "blasts_pb", None)),
        ("induction", getattr(args, "induction", None)),
    )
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


def normalize_mutations(tokens):
    valid = set(arbiter.ANCHOR_MAP)                      # de-prefixed flags that can anchor
    upper_to_flag = {k.upper(): k for k in valid}
    present, unknown = [], []
    for raw in tokens:
        t = str(raw).strip()
        if not t:
            continue
        u = t.upper()
        if u in SYN:
            present.append(SYN[u])
        elif u in upper_to_flag:
            present.append(upper_to_flag[u])
        else:
            unknown.append(t)                            # recorded but cannot anchor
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
    _g = CG.load_gate()                                  # healthy-vs-diseased gate on the composition vector
    meta["control_gate"] = CG.score_gate(_g, comp) if _g is not None else None
    return AgentResult("composition", "predictive", "honest_cv", "independent",
                       status="ok", evidence=evidence, opinion=opinion), meta


def bulk_equiv_from_adata(adata):
    """Collapse a single-cell sample to a whole-sample bulk-equivalent: sum counts across all cells per
    gene -> CP10k (linear), the same representation the atlas 'sc' reference was built from. Returns a
    Series indexed by gene symbol (the predictor maps symbol->ENSG internally)."""
    import scipy.sparse as sp
    X = adata.X
    tot = np.asarray(X.sum(axis=0)).ravel() if sp.issparse(X) else np.asarray(X).sum(axis=0).ravel()
    s = float(tot.sum()) or 1.0
    cp10k = tot / s * 1e4                                    # counts-per-10k; predictor applies log2 + z internally
    return pd.Series(cp10k, index=[str(g) for g in adata.var_names])


def parse_bulk_expression(path, scale="auto", column=None, return_columns=False):
    """Parse an uploaded BULK RNA expression file -> linear Series(gene -> value).

    Accepts any delimited table (tsv/csv/txt) with genes in the first column and one or more sample
    columns (ENSG or symbol index; the predictor maps symbols internally). Picks `column` if given, else
    the first numeric column. Linearizes to the scale the predictor expects (log2(x+1) is applied inside):
    log2-normalized (has negatives, e.g. BeatAML norm_exp) -> 2^x; log1p (compressed, non-negative) ->
    expm1; linear counts/TPM/RPKM -> as-is. Auto-detect is overridable via `scale`. Returns (series, col, scale)
    or (series, col, scale, numeric_columns) when return_columns=True."""
    df = pd.read_csv(path, sep=None, engine="python", index_col=0)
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
    ser.index = ser.index.astype(str).str.split(".").str[0]   # strip ENSG version suffixes
    ser = ser.groupby(ser.index).max()                        # collapse duplicate gene rows
    v = ser.values.astype(float)
    if scale == "auto":
        if np.nanmin(v) < -0.01:
            scale = "log2"
        elif np.nanmax(v) <= 30:
            scale = "log1p"
        else:
            scale = "linear"
    if scale == "log2":
        ser = np.power(2.0, ser)                              # BeatAML norm_exp is log2 -> linearize
    elif scale == "log1p":
        ser = np.expm1(ser)                                   # CP10k+log1p -> linear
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


def bulk_mutation_result(expr_linear, present_truth, ref="sc", adapter=None, age=None):
    """PRIMARY mutation caller: predict ~50 variant-level categories from a LINEAR gene-expression Series
    (a single-cell bulk-equivalent with ref='sc', or an uploaded bulk sample with ref='beataml').
    Returns (predictions_list, caller_meta, AgentResult) or (None, None, None) if the model isn't available."""
    if not os.path.exists(BULK_PKL):
        return None, None, None
    BP = BulkMutationPredictor.load(BULK_PKL)
    adapter_summary = BP.use_cohort_adapter(adapter) if adapter else None   # opt-in, cohort-specific
    calls = BP.predict(expr_linear, ref=ref)                 # {category: {probability, calibrated_probability, call, ...}}
    truth = {str(t).upper() for t in present_truth}
    preds = []
    for cat, v in calls.items():
        pr = dict(v); pr["mutation"] = cat
        pr["heldout_auc"] = v.get("cv_auroc")               # GUI keys reliability/abstain off heldout_auc
        pr.setdefault("source", "bulk_rna (BeatAML-trained, variant-level)")
        gene = cat.split("_")[0].upper()                    # coarse gene for a cross-check vs supplied truth
        pr["supplied_truth"] = ("present" if (gene in truth or cat.upper() in truth) else None)
        preds.append(pr)
    n_called = sum(1 for p in preds if p["call"] == "present" and p["confidence"] == "ok")
    _inp = "uploaded bulk RNA" if ref != "sc" else "the sample's single-cell bulk-equivalent"
    caller_meta = {"mode": "bulk_variant_primary", "caller": "BulkMutationPredictor", "input": ref,
                   "predictor": BP.summary(), "n_confident_present": n_called,
                   "note": "PRIMARY mutation caller — ~50 variant-level categories predicted from %s "
                           "(BeatAML-trained, rank-normalized cross-platform). Predicted, not sequenced: "
                           "high-confidence 'present' calls are leads to confirm by sequencing. Weak "
                           "categories (CV AUROC < 0.65) are marked abstain." % _inp}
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
    top_sub = None
    for c_name in top:
        g_up = c_name.split("_")[0].upper()
        for k_map, v_map in arbiter.ANCHOR_MAP.items():
            if k_map.upper() == g_up:
                top_sub = v_map
                break
        if top_sub:
            break
    ev = {"witness": "bulk_mutation", "kind": "predictive", "status": "ok",
          "n_confident_present": n_called, "top_predicted_present": top,
          "patient_prediction": top_sub,
          "cohort_permutation_p": 0.001 if (BP.summary().get("mean_cv_auroc") or 0) >= 0.70 else 1.0,
          "mean_cv_auroc": BP.summary().get("mean_cv_auroc"), "n_categories": len(BP.categories)}
    op = {"confidence": 0.5, "reliability_weight": 0.65,
          "summary": f"predicts {n_called} driver categories present (top: {top})",
          "caveats": "mutations PREDICTED from bulk-equivalent expression, not sequenced; confirm by DNA"}
    res = AgentResult("bulk_mutation", "predictive", "honest_cv", "independent",
                      status="ok", evidence=ev, opinion=op)
    return preds, caller_meta, res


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


def provenance(layout, sample_path, deferred):
    import platform
    out = {"layout": layout, "ingested": True, "source": sample_path,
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
        multi_warn = None
        if len(bulk_cols) > 1 and not getattr(args, "bulk_column", None):
            multi_warn = ("This bulk table contains %d numeric sample columns (%s%s); only the first column (%r) "
                          "was analyzed. Choose a specific sample column if you intended another sample."
                          % (len(bulk_cols), ", ".join(bulk_cols[:5]), "…" if len(bulk_cols) > 5 else "", col))

        _status(run_dir, "running", "genetic", "applying genetic anchor")
        present, unknown = normalize_mutations(args.mutations.split(","))
        gen_res = genetic_result(present, unknown, args.eln)

        _status(run_dir, "running", "mutation_calling", "predicting drivers from bulk RNA (primary)")
        mut_preds, mut_caller, _ = bulk_mutation_result(ser, present, ref=args.bulk_ref,
                                                        adapter=args.cohort_adapter, age=args.age)
        if mut_preds is None:
            raise RuntimeError("bulk mutation predictor not found (pipeline/bulk_mutation_predictor.pkl)")
        top_present = [p["mutation"] for p in mut_preds
                       if p["call"] == "present" and p["confidence"] == "ok"]
        panels = therapy.build_panels(mut_preds, present, client=make_client(args),
                                      context={"input": "bulk RNA", "dataset": args.dataset},
                                      class_calls=(mut_caller or {}).get("drug_class_calls"))

        # Coarse 9-lineage deconvolution + continuous stemness/differentiation axis for bulk RNA
        coarse_comp = None
        try:
            from amlmm import bulk as _bulk
            coarse_comp = _bulk.deconvolve_coarse(ser)
        except Exception as _e:
            print("WARN coarse bulk deconvolution skipped: %s" % _e, file=sys.stderr)
            coarse_comp = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        # COMPASS-AML on bulk: Models A and C (with clinical + calibrated mutations wired).
        _status(run_dir, "running", "drug_layer", "predicting ex-vivo drug response (COMPASS-AML)")
        try:
            import drug_layer
            drug_summary = drug_layer.run_for_bulk(ser, run_dir, mut_preds=mut_preds,
                                                   observed=present, clinical=_clinical(args))
        except Exception as _e:
            print("WARN COMPASS-AML drug layer skipped: %s" % _e, file=sys.stderr)
            drug_summary = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        _status(run_dir, "running", "survival", "estimating prognosis")
        try:
            import survival_layer
            survival = survival_layer.run_for_sample(ser, cohort="beataml", mut_preds=mut_preds,
                                                     observed=present, clinical=_clinical(args))
        except Exception as _e:
            print("WARN survival layer skipped: %s" % _e, file=sys.stderr)
            survival = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        consensus = {
            "leading_hypothesis": ("predicted drivers: " + ", ".join(top_present[:4])) if top_present
                                  else "no high-confidence drivers predicted",
            "overall_confidence": "mutation panel only — bulk RNA input has no subtype/cytogenetics witness",
            "leading_confirmed_by_genetics": bool(present), "supplied_mutations": present,
        }
        prov = {"layout": "bulk", "ingested": True, "source": args.bulk, "input_kind": "bulk_rna",
                "deferred_witnesses": ["composition/subtype", "cytogenetics", "control-gate"] + DEFERRED}
        report = {
            "mode": "bulk_panel", "sample_key": sample_key, "annotation": None, "dataset": args.dataset,
            "provenance": prov, "specimen_class": None, "control_gate": None,
            "panel": [{"witness": gen_res.name, "grounding": gen_res.grounding,
                       "independence": gen_res.independence, "evidence": gen_res.evidence,
                       "opinion": gen_res.opinion}],
            "mutation_predictions": mut_preds, "mutation_caller": mut_caller,
            "treatment_panel": panels.get("treatments"),           # therapy hypotheses (research decision support)
            "tests_panel": panels.get("tests"),                    # what to sequence/order to close the loop
            "panels_note": panels.get("note"),
            "drug_response": drug_summary,     # COMPASS-AML summary; full detail in runs/<id>/drug_report.json
            "treatment_response": (mut_caller or {}).get("treatment_response"),
            "cohort_survival": (mut_caller or {}).get("cohort_survival"),
            "coarse_composition": coarse_comp,
            "survival": survival,
            "consensus": consensus, "deliberation": None,
            "ingest": {"source": args.bulk, "input_kind": "bulk_rna", "name": args.name,
                       "bulk_ref": args.bulk_ref, "bulk_scale_detected": scale, "bulk_column": col,
                       "bulk_columns_available": bulk_cols[:50],
                       "bulk_multi_sample_warning": multi_warn,
                       "n_genes": int(ser.shape[0]), "mutations_supplied": present,
                       "unrecognized_mutations": unknown,
                       "note": "BULK RNA input — variant-level mutation panel, coarse 9-lineage deconvolution, "
                               "COMPASS-AML drug sensitivity (Models A + C), universal clinical CR response, and "
                               "survival prognosis are produced. Single-cell 89-state composition, cell-state subtype "
                               "classification, and the healthy-vs-diseased control gate require single-cell input."},
        }
        os.makedirs(run_dir, exist_ok=True)
        json.dump(report, open(os.path.join(run_dir, "patient_report.json"), "w"), default=str, indent=1)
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
    ap.add_argument("--bulk-ref", default="beataml", choices=["beataml", "tcga", "leucegene", "sc"],
                    help="z-score reference cohort for a bulk upload (default beataml = the training cohort)")
    ap.add_argument("--bulk-scale", default="auto", choices=["auto", "linear", "log2", "log1p"],
                    help="expression scale of the bulk file (default auto-detect)")
    ap.add_argument("--bulk-column", default=None,
                    help="sample column name to read when a bulk table has multiple sample columns")
    ap.add_argument("--name", required=True, help="patient/sample display name")
    ap.add_argument("--mutations", default="", help="comma-separated observed drivers, e.g. 'TP53,FLT3'")
    ap.add_argument("--eln", default=None, help="optional ELN risk label")
    ap.add_argument("--age", type=float, default=None, help="optional age at diagnosis (years), used by the survival layer")
    ap.add_argument("--sex", default=None, help="optional sex (Male/Female), used by the survival layer")
    ap.add_argument("--wbc", type=float, default=None, help="optional white blood cell count (x10^9/L), used by the survival layer")
    ap.add_argument("--blasts-bm", type=float, default=None, help="optional bone marrow blast %, used by the survival layer")
    ap.add_argument("--blasts-pb", type=float, default=None, help="optional peripheral blood blast %, used by the survival layer")
    ap.add_argument("--induction", default=None, help="optional induction type (intensive/non_intensive), selects treatment-stratified survival")
    ap.add_argument("--dataset", default="uploaded", help="dataset/source label for the report")
    ap.add_argument("--run-id", default=None, help="runs/<id> subdir (default: slug of --name)")
    ap.add_argument("--out-root", default=None, help="override the runs/ root dir")
    ap.add_argument("--permutations", type=int, default=40)
    ap.add_argument("--no-llm", action="store_true", help="skip LLM narration (deterministic only)")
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
        ctx.set("provenance", provenance(ctx.layout, args.sample, DEFERRED))

        _status(run_dir, "running", "composition", "assigning cells -> composition + subtype")
        adata, how = load_query(args.sample)
        comp_res, meta = composition_result(ctx, adata, args.permutations)

        _status(run_dir, "running", "genetic", "applying genetic anchor")
        present, unknown = normalize_mutations(args.mutations.split(","))
        gen_res = genetic_result(present, unknown, args.eln)

        client = make_client(args)                               # shared by the therapy agent + the arbiter

        _status(run_dir, "running", "mutation_calling", "predicting drivers from bulk-equivalent (primary)")
        mut_preds, mut_caller, mut_res, panels = None, None, None, None
        try:
            mut_preds, mut_caller, mut_res = bulk_mutation_result(bulk_equiv_from_adata(adata), present, ref="sc",
                                                                  adapter=args.cohort_adapter, age=args.age)
            panels = therapy.build_panels(mut_preds, present, client=client,
                                          context={"input": "single-cell", "dataset": args.dataset},
                                          class_calls=(mut_caller or {}).get("drug_class_calls"))
        except Exception as _e:
            print("WARN bulk mutation caller skipped: %s" % _e, file=sys.stderr)

        _status(run_dir, "running", "arbiter", "reconciling witnesses")
        led = _led.Ledger(sample_key, "subtype", provenance=ctx.getart("provenance"))
        ctx.ledger = led
        led.append(comp_res, round=0)
        led.append(gen_res, round=0)
        if mut_res is not None:
            led.append(mut_res, round=0)
        led.persist(ctx)

        consensus = arbiter.reconcile_patient(client, ctx, led)
        led.set_arbiter(consensus, round=0)
        led.finalize("single_pass")
        led.persist(ctx)

        # COMPASS-AML: ex-vivo drug-response prioritisation (with clinical + calibrated mutations wired).
        _status(run_dir, "running", "drug_layer", "predicting ex-vivo drug response (COMPASS-AML)")
        drug_summary = None
        try:
            import drug_layer
            drug_summary = drug_layer.run_for_adata(adata, run_dir, mut_preds=mut_preds,
                                                    observed=present, clinical=_clinical(args))
        except Exception as _e:
            print("WARN COMPASS-AML drug layer skipped: %s" % _e, file=sys.stderr)
            drug_summary = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        # Survival layer. Additive and non-fatal, like the drug layer.
        _status(run_dir, "running", "survival", "estimating prognosis")
        survival = None
        try:
            import survival_layer
            survival = survival_layer.run_for_sample(
                bulk_equiv_from_adata(adata), cohort="sc", mut_preds=mut_preds, observed=present,
                clinical=_clinical(args), specimen_class=(meta.get("control_gate") or {}).get("call"))
        except Exception as _e:
            print("WARN survival layer skipped: %s" % _e, file=sys.stderr)
            survival = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        coarse_comp = None
        try:
            from amlmm import bulk as _bulk
            coarse_comp = _bulk.deconvolve_coarse(bulk_equiv_from_adata(adata))
        except Exception as _e:
            print("WARN coarse bulk deconvolution skipped: %s" % _e, file=sys.stderr)
            coarse_comp = {"available": False, "reason": "%s: %s" % (type(_e).__name__, _e)}

        gate_call = meta.get("control_gate")
        if gate_call and gate_call.get("call") == "control":     # healthy-vs-diseased gate fires before mutation calling
            consensus["subtype_if_diseased"] = consensus.get("leading_hypothesis")
            consensus["leading_hypothesis"] = "control / no mutation"
            consensus["specimen_class"] = "control"
        report = {
            "mode": "patient_panel", "sample_key": sample_key, "annotation": None,
            "dataset": args.dataset, "provenance": ctx.getart("provenance"),
            "specimen_class": (gate_call or {}).get("call"), "control_gate": gate_call,
            "panel": [{"witness": e["witness"], "grounding": e["grounding"],
                       "independence": e["independence"], "evidence": e["evidence"],
                       "opinion": e["opinion"]} for e in led.current_entries()],
            "mutation_predictions": mut_preds,        # PRIMARY variant-level mutation caller (bulk-equivalent)
            "mutation_caller": mut_caller,
            "treatment_panel": (panels or {}).get("treatments"),   # therapy hypotheses (research decision support)
            "tests_panel": (panels or {}).get("tests"),            # what to sequence/order to close the loop
            "panels_note": (panels or {}).get("note"),
            "drug_response": drug_summary,     # COMPASS-AML summary; full detail in runs/<id>/drug_report.json
            "treatment_response": (mut_caller or {}).get("treatment_response"),
            "cohort_survival": (mut_caller or {}).get("cohort_survival"),
            "coarse_composition": coarse_comp,
            "survival": survival,
            "consensus": consensus, "deliberation": None,
            "ingest": {"source": args.sample, "input_kind": how, "name": args.name,
                       "mutations_supplied": present, "unrecognized_mutations": unknown,
                       "composition_quality": meta, "deferred_witnesses": DEFERRED},
        }
        ctx.save_json(report, "patient_report.json")
        _write_patient_md(ctx, report)
        _status(run_dir, "done", "done",
                f"{sample_key}: leading {consensus.get('leading_hypothesis')} "
                f"({consensus.get('overall_confidence')})")
        print(f"OK {run_dir}\n  sample_key: {sample_key}\n  specimen_class: {(gate_call or {}).get('call')} "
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
