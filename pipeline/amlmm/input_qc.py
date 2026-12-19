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
     "degenerate": bool, "degenerate_reason": str | None,
     "fail_cause": "profile" | "coverage" | "both" | "degenerate" | "unmatched" | None,    # Round 10: why it failed
     "symbol_case_hint": {"extra_genes": int, "style": "lower-case" | "mixed-case"} | None,  # Round 10
     "n_genes_zero": int, "n_genes_zero_well_expressed": int}                               # Round 10: exact zeros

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

Zero-filled genes (Round 10). A gene the table supplies as exactly 0 (or NaN) is scored like an absent one, yet it is
'supplied', so it costs nothing in the two numbers above: a table with 10% of its genes zero-filled was rated 'ok' while
the same genes deleted fail. Counting those zeros as missing was MEASURED AND NOT ADOPTED, because real tables hold many
natural zeros (genes that are exactly 0 per specimen, min / median / max: BeatAML2 78 / 396 / 1,164, TCGA-LAML STAR
74 / 222 / 537, single-cell bulk-equivalents 715 / 1,519 / 4,793 of the model's 14,237 genes): the rule would have moved
166 of the 1,050 real specimens out of 'ok' (165 of the 192 single-cell ones, 19 of them to 'fail'). What separates
zero-filling from natural zeros is WHICH genes are zero. `n_genes_zero_well_expressed` counts the supplied genes that are
exactly 0 although they sit in the top fifth of the reference (mean rank percentile >= 0.8, about 2,400 model genes):
at most 1 / 4 / 3 in the three real groups against 135 / 226 / 341 when 5 / 10 / 15% of a marrow-like table's genes are
zero-filled at random (at least 97 / 209 / 332 on 30 real BeatAML2 specimens zero-filled the same way), and 0 for a table
filtered to detected genes (unexpressed genes zeroed or dropped). From 20 such genes (5 times the real maximum) the status
is raised to 'warn' with a plain note; it never raises a table to 'fail', so no real specimen (all 1,050 are still 'ok') and
no negative control (all 562 still 'fail') changes status. Numbers and the reasoning are in BulkMutationPredictor (comment
above COVERAGE_ABSTAIN_MASS).

On 'fail' the pipeline still computes what a partly usable table can feed and marks the report; the app decides how to
show it. The exception is a degenerate input (all-zero, constant, or a table in which no gene matched): the layers that
would compute from it (gate, fusion, coarse cell types, cell makeup, survival, drug response, clinical response) report
themselves unavailable with a plain reason, and the consensus says 'no result' (a driver confirmed by typed mutations is
kept). `fail_cause` says why the check failed - 'degenerate' or 'unmatched' (no gene matched), 'coverage' (only the missing
genes), 'profile' (only the correlation or too little signal) or 'both' - so the app can word its banner without blaming
the sample for a table problem. When a table's gene symbols differ from the model's only in letter case (all lower-case,
for example) `symbol_case_hint` and the notes say so in plain words; the matching itself stays exact, because a mouse
Title-case table must never read as human.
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
    # Round 10: supplied genes that are exactly 0 although they sit in the top fifth of the reference (percentile >= 0.8)
    # raise the check to 'warn' from this many genes (never to 'fail'; measured in BulkMutationPredictor)
    "zero_well_expressed_percentile": _BMP.ZERO_WELL_EXPRESSED_PCT,
    "zero_well_expressed_warn": _BMP.ZERO_WELL_EXPRESSED_WARN,
}

# Gene symbols are matched exactly: 'npm1' does not match NPM1, and a mouse Title-case table ('Npm1') must never read as
# human, so the match is NOT made case-blind. A table that fails only because of letter case is recognised here, so the
# report can say what is wrong in plain words: upper-casing the table's symbols would make at least CASE_HINT_MIN_SHARE of
# the model genes match and add at least CASE_HINT_MIN_GAIN of them (a few mixed-case symbols in an ordinary table add ~0).
CASE_HINT_MIN_SHARE = 0.5
CASE_HINT_MIN_GAIN = 0.05

_REF_CACHE: dict = {}


def load_predictor(pkl_path):
    """The bulk mutation predictor (gene order, symbol -> ENSG map, per-reference mean profiles), cached."""
    key = (os.path.abspath(pkl_path), os.path.getmtime(pkl_path))
    hit = _REF_CACHE.get(key)
    if hit is None:
        with open(pkl_path, "rb") as f:
            hit = _REF_CACHE[key] = pickle.load(f)
    return hit


def symbol_case_hint(expr, predictor, mask):
    """None, or {"extra_genes": n, "style": "lower-case" | "mixed-case"} when the table's gene symbols differ from the
    model's only in letter case: upper-casing them would match `extra_genes` more model genes, enough to reach
    CASE_HINT_MIN_SHARE of the model's genes. `mask` is the exact-match mask of `predictor._align_with_mask`. This only
    DETECTS the problem; the predictor's matching itself is unchanged. Never raises."""
    try:
        n_model = len(predictor.genes)
        gidx = {g: i for i, g in enumerate(predictor.genes)}
        items = expr.to_dict() if hasattr(expr, "to_dict") else dict(expr)
        hit = {}
        for k in items:
            k = str(k)
            if k.startswith("ENSG") or k == k.upper():
                continue                                    # an Ensembl id or an upper-case symbol: nothing to gain
            i = gidx.get(predictor.sym2ens.get(k.upper()))
            if i is None or mask[i] or i in hit:
                continue
            hit[i] = (k == k.lower())
        gain = len(hit)
        if gain < CASE_HINT_MIN_GAIN * n_model or int(np.sum(mask)) + gain < CASE_HINT_MIN_SHARE * n_model:
            return None
        lower = sum(1 for v in hit.values() if v)
        return {"extra_genes": int(gain), "style": "lower-case" if lower >= 0.5 * gain else "mixed-case"}
    except Exception:
        return None


def statistics(expr, predictor, ref="beataml"):
    """All raw statistics for one LINEAR expression Series/dict (gene id or symbol -> value) against `ref`, as a
    dict: gene_overlap, profile_correlation (None when undefined), n_matched, n_detected, degenerate (reason or
    None), `coverage` (BulkMutationPredictor.coverage_stats: missing_mass, missing_model_weight, level) and
    `case_hint` (symbol_case_hint; only looked for when the coverage is not 'ok')."""
    from scipy.stats import spearmanr
    if ref not in predictor.refs:
        ref = next(iter(predictor.refs))
    vec, mask = predictor._align_with_mask(expr)
    n_matched = int(mask.sum())
    overlap = n_matched / max(len(predictor.genes), 1)
    out = {"gene_overlap": overlap, "profile_correlation": None, "n_matched": n_matched, "n_detected": 0,
           "degenerate": None, "coverage": predictor.coverage_stats(mask, ref, vec=vec), "case_hint": None}
    if out["coverage"]["level"] != "ok":
        out["case_hint"] = symbol_case_hint(expr, predictor, mask)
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


def case_hint_clause(hint):
    """The short clause for a degenerate reason: what the symbols look like and what the models need."""
    return ("the gene symbols look %s and the models need upper-case human (HGNC) symbols such as NPM1" % hint["style"])


def case_hint_note(hint, n_model_genes):
    """The plain-language note for a table whose gene symbols differ from the model's only in letter case."""
    return ("The gene symbols in this table look %s, and the models need upper-case human (HGNC) symbols such as NPM1: "
            "upper-casing them would match %d more of the model's %d genes. If this is a human table, convert the "
            "symbols to upper case and run it again; tables from other species (for example mouse) are not supported."
            % (hint["style"], hint["extra_genes"], n_model_genes))


def classify(overlap, rho, n_matched, n_detected, degenerate, n_model_genes, ref, coverage=None, case_hint=None,
             detail=None):
    """Apply THRESHOLDS to the statistics. `coverage` is BulkMutationPredictor.coverage_stats (None: not judged);
    `case_hint` is symbol_case_hint. When `detail` is a dict it receives `fail_cause` (why the status is 'fail':
    'unmatched' no gene matched, 'degenerate' all-zero / constant, 'coverage' too many model genes missing,
    'profile' does not resemble marrow or blood RNA, 'both' coverage and profile; None when not 'fail').
    Returns (status, notes)."""
    T = THRESHOLDS
    notes = []
    status = "ok"
    rank = {"ok": 0, "warn": 1, "fail": 2}
    causes = []

    def worse(new):
        nonlocal status
        if rank[new] > rank[status]:
            status = new

    if degenerate:
        worse("fail")
        causes.append("degenerate" if n_matched else "unmatched")
        notes.append("Input is unusable: %s. No result for this specimen can be trusted." % degenerate)
        if case_hint:
            notes.append(case_hint_note(case_hint, n_model_genes))
    else:
        cov = coverage or {}
        # what the missing genes cost, as 'losing this share of the genes at random' (a random gene has a mean
        # reference percentile of ~0.5, so the missing mass doubles into that share)
        eq = cov.get("random_equivalent", 2.0 * cov.get("missing_mass", 0.0))
        eq_limit = cov.get("random_equivalent_limit", 2.0 * T["coverage_abstain_mass"])
        if cov.get("level") == "abstain":
            worse("fail")
            causes.append("coverage")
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
        if case_hint and cov.get("level") in ("warn", "abstain"):
            notes.append(case_hint_note(case_hint, n_model_genes))
        n_zero_well = cov.get("n_zero_well_expressed") or 0
        zero_note = None
        if n_zero_well >= T["zero_well_expressed_warn"]:
            # exact zeros among genes that are normally well expressed: scored like absent genes by the models, but
            # not counted as missing by the coverage check (real specimens: at most 4; see BulkMutationPredictor)
            worse("warn")
            zero_note = len(notes)
            notes.append("%d genes that are normally among the best expressed in marrow are exactly 0 in this table "
                         "(real specimens have at most 4). The models score a gene given as 0 as if it were missing, so "
                         "the table may have been zero-filled, or filtered in a way that kept the gene names." % n_zero_well)
        if n_matched and n_detected < T["detected_fail"] * n_matched:
            worse("fail")
            causes.append("profile")
            notes.append("Only %d of %d matched genes have any signal: the profile is almost empty." %
                         (n_detected, n_matched))
        if rho is not None:
            if rho < T["correlation_fail"]:
                worse("fail")
                causes.append("profile")
                notes.append("The expression profile does not resemble marrow or blood RNA (Spearman %.2f against "
                             "the %s reference mean profile; real specimens are above %.2f). Check that the table "
                             "is a gene-by-expression export of one marrow or blood sample and that the gene "
                             "column was not shifted or shuffled." % (rho, ref, T["correlation_warn"]))
            elif rho < T["correlation_warn"]:
                worse("warn")
                notes.append("The expression profile only weakly resembles the %s reference (Spearman %.2f; real "
                             "specimens are above %.2f): possible non-marrow tissue, a sorted population, very "
                             "low depth, or a poorly annotated table." % (ref, rho, T["correlation_warn"]))
        if zero_note is not None and status != "fail":
            # only a table that is not failing for another reason is described as one whose calls are made but less reliable
            notes[zero_note] += " Mutation calls are made but are less reliable."
    if detail is not None:
        distinct = set(causes)
        detail["fail_cause"] = (None if status != "fail" else
                                ("both" if len(distinct) > 1 else (next(iter(distinct)) if distinct else None)))
    return status, notes


def assess(expr, predictor, ref="beataml"):
    """Run the input QC on one LINEAR expression Series; returns the `report.input_qc` dict."""
    ref_used = ref if ref in predictor.refs else next(iter(predictor.refs))
    st = statistics(expr, predictor, ref_used)
    overlap, rho, n_matched, n_detected, degenerate = (st["gene_overlap"], st["profile_correlation"], st["n_matched"],
                                                       st["n_detected"], st["degenerate"])
    n_genes = len(predictor.genes)
    hint = st.get("case_hint")
    if degenerate and hint and n_matched == 0:
        # name the letter-case problem in the reason itself: every layer that reports "no result" quotes it
        degenerate = "%s; %s" % (degenerate, case_hint_clause(hint))
    detail = {}
    status, notes = classify(overlap, rho, n_matched, n_detected, degenerate, n_genes, ref_used, coverage=st["coverage"],
                             case_hint=hint, detail=detail)
    return {"status": status,
            "gene_overlap": round(float(overlap), 4),
            "missing_mass": round(float(st["coverage"]["missing_mass"]), 4),
            "missing_model_weight": round(float(st["coverage"]["missing_model_weight"]), 4),
            "profile_correlation": None if rho is None else round(float(rho), 4),
            "reference": ref_used, "n_genes_matched": int(n_matched), "n_genes_detected": int(n_detected),
            "n_model_genes": int(n_genes), "notes": notes, "degenerate": bool(degenerate),
            "degenerate_reason": degenerate or None,
            "fail_cause": detail.get("fail_cause"), "symbol_case_hint": hint,
            "n_genes_zero": st["coverage"].get("n_zero"),
            "n_genes_zero_well_expressed": st["coverage"].get("n_zero_well_expressed"),
            "thresholds": dict(THRESHOLDS)}


def unavailable(reason):
    """`report.input_qc` for a run where the check itself could not run (kept fail-safe, never 'ok')."""
    return {"status": "warn", "gene_overlap": None, "missing_mass": None, "missing_model_weight": None,
            "profile_correlation": None, "reference": None,
            "n_genes_matched": 0, "n_genes_detected": 0, "n_model_genes": None, "degenerate": False,
            "degenerate_reason": None, "fail_cause": None, "symbol_case_hint": None,
            "n_genes_zero": None, "n_genes_zero_well_expressed": None,
            "notes": ["Input quality control could not run (%s); the expression profile was not checked." % reason],
            "thresholds": dict(THRESHOLDS)}
