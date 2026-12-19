"""Input quality control for an uploaded expression profile (bulk table or single-cell pseudobulk).

The mutation caller, control gate and survival model are all trained on bone-marrow / blood RNA. A table
that is not that (uniform noise, a shuffled gene column, an all-zero export, a different tissue, a gene
column that does not carry the model's identifiers) still goes through every one of them and comes back
with a normal-looking Summary. This module measures how well the profile resembles the reference
cohort it is about to be scored against, and the pipeline writes the verdict to `report.input_qc`:

    {"status": "ok" | "warn" | "fail", "gene_overlap": 0.0-1.0, "profile_correlation": rho | None,
     "reference": "beataml" | "sc" | "tcga", "n_genes_matched": int, "n_genes_detected": int,
     "n_model_genes": int, "notes": [str, ...], "thresholds": {...},
     "missing_mass": float, "missing_model_weight": float,          # Round 9: what the missing genes cost
     "degenerate": bool, "degenerate_reason": str | None}

Statistic: Spearman correlation, over the model genes the sample supplies, between the sample's expression
profile (log1p of the library-size-normalised values) and the reference cohort's mean profile that the
mutation caller already stores for z-scoring (`BulkMutationPredictor.refs[ref][0]`, the per-gene mean of the
within-sample rank-probit). It is rank based, so it does not depend on the unit (counts, TPM, CP10k) once
the table has been linearised, and it needs no cohort at n = 1.

Thresholds were fitted on real data, not guessed. Measured on 1,050 real specimens (707 BeatAML2 bulk, 151
TCGA-LAML STAR counts against `beataml`; 192 single-cell bulk-equivalents of dataset 32266596, 184 AML + 8
healthy controls, against `sc`) the correlation ranged 0.707 - 0.962 (lowest: a TCGA specimen), gene overlap
was at least 99.0% and at least 66% of matched genes had signal. Uniform-random, iid log-normal,
gene-label-shuffled, one-row-shifted-gene-column, all-zero, constant and empty profiles gave correlation
-0.03 - 0.27 or no correlation at all. `correlation_fail` sits at 0.50 (0.21 under the lowest real specimen,
0.23 over the highest negative control) and `correlation_warn` at 0.65 as the band above it, so every real
specimen is 'ok' and every negative control is 'fail'.

Gene coverage is judged by WHICH genes the table lacks, not how many (Round 9; the earlier flat 95% overlap floor
failed tables filtered to detected genes, protein-coding-only tables and the README's own FIMM table, whose calls
agree with the complete-table result). A missing gene is scored as zero: free when it is lowly expressed, costly
when it is not. `missing_mass` is the missing model genes' summed mean reference rank percentile over the number of
model genes, `missing_model_weight` their share of the mutation models' squared coefficients; both, their limits and
the measurements behind them are in BulkMutationPredictor (comment above COVERAGE_ABSTAIN_MASS). The table 'fails'
(the caller abstains) from 0.0275 / 40% and 'warns' from 0.010 / 30%. The 1,050 real specimens above have
missing_mass <= 0.0039 and missing_model_weight <= 0.014, so none changes; all 562 negative controls still fail.

On 'fail' the pipeline still computes everything and marks the report; the app decides how to show it. The one
exception is a degenerate input (all-zero, constant or unmatched table): the layers that would compute from it
(gate, fusion, composition, survival, drug response, clinical response) report themselves unavailable.
"""
from __future__ import annotations

import os
import pickle
import numpy as np

from .bulk_predictor import BulkMutationPredictor as _BMP

# status 'fail' below correlation_fail, 'warn' from there up to correlation_warn, 'ok' at or above it.
THRESHOLDS = {
    "correlation_fail": 0.50,
    "correlation_warn": 0.65,
    # gene coverage is judged by WHICH genes are missing, not how many (Round 9): the mutation caller abstains
    # (QC 'fail') when the missing genes' expression-weighted share reaches `coverage_abstain_mass` or they carry
    # `coverage_abstain_weight` of the model weight, and flags every call ('warn') from `coverage_warn_*`. The
    # numbers are defined and measured in BulkMutationPredictor (see the comment above COVERAGE_ABSTAIN_MASS).
    "coverage_abstain_mass": _BMP.COVERAGE_ABSTAIN_MASS,
    "coverage_abstain_weight": _BMP.COVERAGE_ABSTAIN_WEIGHT,
    "coverage_warn_mass": _BMP.COVERAGE_WARN_MASS,
    "coverage_warn_weight": _BMP.COVERAGE_WARN_WEIGHT,
    # a profile in which fewer than this fraction of the matched genes has any signal is degenerate
    "detected_fail": 0.05,
}

_REF_CACHE: dict = {}


def load_predictor(pkl_path):
    """The bulk mutation predictor (gene order, symbol -> ENSG map, per-reference mean profiles), cached."""
    key = (os.path.abspath(pkl_path), os.path.getmtime(pkl_path))
    hit = _REF_CACHE.get(key)
    if hit is None:
        with open(pkl_path, "rb") as f:
            hit = _REF_CACHE[key] = pickle.load(f)
    return hit


def statistics(expr, predictor, ref="beataml"):
    """All raw statistics for one LINEAR expression Series/dict (gene id or symbol -> value) against `ref`, as a
    dict: gene_overlap, profile_correlation (None when undefined), n_matched, n_detected, degenerate (reason or
    None) and `coverage` (BulkMutationPredictor.coverage_stats: missing_mass, missing_model_weight, level)."""
    from scipy.stats import spearmanr
    if ref not in predictor.refs:
        ref = next(iter(predictor.refs))
    vec, mask = predictor._align_with_mask(expr)
    n_matched = int(mask.sum())
    overlap = n_matched / max(len(predictor.genes), 1)
    out = {"gene_overlap": overlap, "profile_correlation": None, "n_matched": n_matched, "n_detected": 0,
           "degenerate": None, "coverage": predictor.coverage_stats(mask, ref)}
    v = vec[mask]
    v = np.where(np.isfinite(v), v, 0.0)
    out["n_detected"] = int((v > 0).sum())
    if n_matched == 0:
        out["degenerate"] = "no gene of the table matched the model's gene identifiers"
    elif not np.any(v > 0):
        out["degenerate"] = "all-zero expression (every matched gene is 0)"
    elif float(v.max()) - float(v.min()) < 1e-12:
        out["degenerate"] = "constant expression (zero variance across genes)"
    else:
        # library-size normalise (per million) then log1p; rank based, so the unit is irrelevant
        vp = np.clip(v, 0.0, None)
        prof = np.log1p(vp / float(vp.sum()) * 1e6)
        mu = np.asarray(predictor.refs[ref][0], float)[mask]
        rho = spearmanr(prof, mu).correlation
        if rho is None or not np.isfinite(rho):
            out["degenerate"] = "profile correlation is undefined"
        else:
            out["profile_correlation"] = float(rho)
    return out


def profile_statistics(expr, predictor, ref="beataml"):
    """(overlap, rho, n_matched, n_detected, degenerate_reason); `rho` is None when it is undefined."""
    s = statistics(expr, predictor, ref)
    return s["gene_overlap"], s["profile_correlation"], s["n_matched"], s["n_detected"], s["degenerate"]


def classify(overlap, rho, n_matched, n_detected, degenerate, n_model_genes, ref, coverage=None):
    """Apply THRESHOLDS to the statistics. `coverage` is BulkMutationPredictor.coverage_stats (None: not judged).
    Returns (status, notes)."""
    T = THRESHOLDS
    notes = []
    status = "ok"
    rank = {"ok": 0, "warn": 1, "fail": 2}

    def worse(new):
        nonlocal status
        if rank[new] > rank[status]:
            status = new

    if degenerate:
        worse("fail")
        notes.append("Input is unusable: %s. No result for this specimen can be trusted." % degenerate)
    else:
        cov = coverage or {}
        # what the missing genes cost, as 'losing this share of the genes at random' (a random gene has a mean
        # reference percentile of ~0.5, so the missing mass doubles into that share)
        eq = cov.get("random_equivalent", 2.0 * cov.get("missing_mass", 0.0))
        eq_limit = cov.get("random_equivalent_limit", 2.0 * T["coverage_abstain_mass"])
        if cov.get("level") == "abstain":
            worse("fail")
            notes.append("Too many of the genes the mutation models need are missing from this table: %.0f%% of the "
                         "model's %d genes are present, and the missing ones cost as much as losing %.1f%% of the "
                         "genes at random (limit %.1f%%) and carry %.0f%% of the model weight (limit %.0f%%). The "
                         "gene column may not carry gene symbols or Ensembl IDs, or the table is a gene panel, a "
                         "subset or a different assay. The mutation caller abstains." %
                         (100 * overlap, n_model_genes, 100 * eq, 100 * eq_limit,
                          100 * cov.get("missing_model_weight", 0.0), 100 * T["coverage_abstain_weight"]))
        elif cov.get("level") == "warn":
            worse("warn")
            notes.append("Low coverage: %.0f%% of the model's %d genes are in the table. The missing ones cost as "
                         "much as losing %.1f%% of the genes at random and carry %.0f%% of the model weight (the "
                         "caller abstains at %.1f%% or %.0f%%). Mutation calls are made but are less reliable." %
                         (100 * overlap, n_model_genes, 100 * eq, 100 * cov.get("missing_model_weight", 0.0),
                          100 * eq_limit, 100 * T["coverage_abstain_weight"]))
        if n_matched and n_detected < T["detected_fail"] * n_matched:
            worse("fail")
            notes.append("Only %d of %d matched genes have any signal: the profile is almost empty." %
                         (n_detected, n_matched))
        if rho is not None:
            if rho < T["correlation_fail"]:
                worse("fail")
                notes.append("The expression profile does not resemble marrow or blood RNA (Spearman %.2f against "
                             "the %s reference mean profile; real specimens are above %.2f). Check that the table "
                             "is a gene-by-expression export of one marrow or blood sample and that the gene "
                             "column was not shifted or shuffled." % (rho, ref, T["correlation_warn"]))
            elif rho < T["correlation_warn"]:
                worse("warn")
                notes.append("The expression profile only weakly resembles the %s reference (Spearman %.2f; real "
                             "specimens are above %.2f): possible non-marrow tissue, a sorted population, very "
                             "low depth, or a poorly annotated table." % (ref, rho, T["correlation_warn"]))
    return status, notes


def assess(expr, predictor, ref="beataml"):
    """Run the input QC on one LINEAR expression Series; returns the `report.input_qc` dict."""
    ref_used = ref if ref in predictor.refs else next(iter(predictor.refs))
    st = statistics(expr, predictor, ref_used)
    overlap, rho, n_matched, n_detected, degenerate = (st["gene_overlap"], st["profile_correlation"], st["n_matched"],
                                                       st["n_detected"], st["degenerate"])
    n_genes = len(predictor.genes)
    status, notes = classify(overlap, rho, n_matched, n_detected, degenerate, n_genes, ref_used, coverage=st["coverage"])
    return {"status": status,
            "gene_overlap": round(float(overlap), 4),
            "missing_mass": round(float(st["coverage"]["missing_mass"]), 4),
            "missing_model_weight": round(float(st["coverage"]["missing_model_weight"]), 4),
            "profile_correlation": None if rho is None else round(float(rho), 4),
            "reference": ref_used, "n_genes_matched": int(n_matched), "n_genes_detected": int(n_detected),
            "n_model_genes": int(n_genes), "notes": notes, "degenerate": bool(degenerate),
            "degenerate_reason": degenerate or None,
            "thresholds": dict(THRESHOLDS)}


def unavailable(reason):
    """`report.input_qc` for a run where the check itself could not run (kept fail-safe, never 'ok')."""
    return {"status": "warn", "gene_overlap": None, "missing_mass": None, "missing_model_weight": None,
            "profile_correlation": None, "reference": None,
            "n_genes_matched": 0, "n_genes_detected": 0, "n_model_genes": None, "degenerate": False,
            "degenerate_reason": None,
            "notes": ["Input quality control could not run (%s); the expression profile was not checked." % reason],
            "thresholds": dict(THRESHOLDS)}
