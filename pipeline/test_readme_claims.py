#!/usr/bin/env python3
"""Check that README.md (and the bake-off report) quote the numbers stored in the result files.

Why this exists: an earlier README carried numbers that no result file contained (FIMM CR 0.734,
FIMM OS 0.707/0.713, BeatAML_NI 0.626, 32266596_NI 0.670), numbers from a different
normalization regime than the label said (a transductive value labeled "zero refit"), and file
sizes that were never measured. This script compares each key claim with the saved JSON or the
file on disk and fails when they disagree.

What it checks
  1. A claims table: README text -> saved value. A printed number agrees when the saved value,
     rounded half-up to the number of decimals printed in the README, equals it. A claim whose
     text cannot be found is reported as MISSING, so a rewrite cannot silently drop a number.
  2. File sizes: every "<file>.pkl|npz, N bytes" statement must equal the size on disk, and the
     README must state a size in bytes for each shipped model file listed in REQUIRED_SIZES.
  3. The TCGA-LAML gain over age + ELN: when the saved confidence interval includes zero, the
     README must say so.
  4. Forbidden strings: numbers that have no saved source and were removed.

Usage
    python pipeline/test_readme_claims.py [path/to/README.md]
    MOSAIC_README_PATH=path/to/README.md python pipeline/test_readme_claims.py

Exit status is 0 when every check agrees and 1 otherwise. check_metric_gates.py calls run_claims().
"""
from __future__ import annotations

import json
import os
import re
import sys
from decimal import ROUND_HALF_UP, Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DELIV = os.path.join(ROOT, "deliverables")
README = os.path.join(ROOT, "README.md")
NN_REPORT = os.path.join(DELIV, "NN_BAKEOFF_REPORT.md")

# Model files the README must give a measured size for.
REQUIRED_SIZES = (
    "bulk_fusion_caller.pkl",
    "drug_response_model.pkl",
    "survival_model.pkl",
    "clinical_response_model.pkl",
    "coarse_deconv.pkl",
    "bulk_control_gate.pkl",
    "control_gate.pkl",
    "sc_multiplatform_mil_weights.npz",
)

_NUM = r"([+-]?\d+\.\d+)"
_cache: dict[str, dict] = {}


def _json(name: str) -> dict:
    """Load a deliverables JSON file once, rejecting NaN and Infinity tokens."""
    if name not in _cache:
        def _reject(tok: str):
            raise ValueError(f"Invalid JSON token {tok!r} in {name}")
        with open(os.path.join(DELIV, name), encoding="utf-8") as f:
            _cache[name] = json.load(f, parse_constant=_reject)
    return _cache[name]


def _dig(obj, *path):
    """Follow dict keys and list indexes; return None when any step is missing."""
    cur = obj
    for key in path:
        if isinstance(cur, dict) and key in cur:
            cur = cur[key]
        elif isinstance(cur, (list, tuple)) and isinstance(key, int) and -len(cur) <= key < len(cur):
            cur = cur[key]
        else:
            return None
    return cur


def _normalize(text: str) -> str:
    """Drop Markdown emphasis and code ticks and use ASCII minus so patterns see plain text."""
    return re.sub(r"[*`]", "", text).replace("\u2212", "-")


def _round_half_up(value: float, decimals: int, scale: int = 1) -> Decimal:
    q = Decimal(1).scaleb(-decimals)
    return (Decimal(repr(value)) * scale).quantize(q, rounding=ROUND_HALF_UP)


def _agree(printed: str, expected, scale: int = 1) -> bool:
    """True when `expected` rounds (half up) to the number printed, at the printed precision."""
    if expected is None:
        return False
    text = printed.strip().lstrip("+")
    decimals = len(text.split(".")[1]) if "." in text else 0
    return _round_half_up(float(expected), decimals, scale) == Decimal(text)


# --- Claims table -------------------------------------------------------------------------
# (name, [regexes tried in order against the normalized README], source, scale)
# Each regex captures one number per group. `source` returns the saved value for each group
# (a number, or a list when the regex has several groups). `scale` is 100 for percent claims.
# Alternatives let the same claim be read in older phrasings, so a stale value is reported as
# a mismatch against the saved value instead of as a missing statement.

_BA = r"sealed 15% hold-?out"
_FIMM = r"FIMM sealed 20% subject hold-out.{0,220}?\(zero refit\):\s*"
_LD = r"Discovery microarray \(n=29[^)]*\)"
_LV = r"Validation RNA-seq \(n=12[^)]*\)"
_TCGA0 = r"zero refit, the regime the desktop app uses\) the C-index is"


def _card(*path):
    return lambda: _dig(_json("drug_model_card.json"), *path)


def _val(*path):
    return lambda: _dig(_json("drug_model_validation.json"), *path)


def _surv(*path):
    return lambda: _dig(_json("survival_model_card.json"), *path)


def _tcga(*path):
    return lambda: _dig(_json("validation_tcga_laml.json"), *path)


def _gate(*path):
    return lambda: _dig(_json("bulk_fusion_and_gate_validation.json"), "bulk_control_gate", *path)


def _rnaseq(*path):
    return lambda: _dig(_json("validation_amlcg.json"), "healthy_vs_aml_check", "rnaseq_marrow", *path)


def _fus(cat, *path):
    return lambda: _dig(_json("bulk_fusion_and_gate_validation.json"), "bulk_fusion_caller", "categories", cat, *path)


_FIMM_HO = ("fimm_sealed_holdout_validation",)
_LEE_D = ("external_cohort_validation", "discovery_microarray_n29")
_LEE_V = ("external_cohort_validation", "validation_rnaseq_n12")

CLAIMS: list[tuple] = [
    # The healthy-vs-AML check on RNA-seq bone marrow it never saw (deliverables/validation_amlcg.json)
    ("Gate RNA-seq healthy marrows called control", [r"(\d+) of (\d+) healthy marrows called control"],
     lambda: [_rnaseq("healthy_marrow", "control")(), _rnaseq("healthy_marrow", "n")()], 1),
    ("Gate RNA-seq healthy marrows indeterminate and not excluded", [r"\((\d+) indeterminate, (\d+) not_excluded\)"],
     lambda: [_rnaseq("healthy_marrow", "indeterminate")(), _rnaseq("healthy_marrow", "not_excluded")()], 1),
    ("Gate RNA-seq CD34+ normal cell samples not excluded", [r"(\d+) of (\d+) CD34\+ normal cell samples (?:were )?called not_excluded"],
     lambda: [_rnaseq("cd34_normal_progenitors", "not_excluded")(), _rnaseq("cd34_normal_progenitors", "n")()], 1),
    ("Gate RNA-seq AML samples not excluded", [r"(\d+) of (\d+) AML samples not_excluded"],
     lambda: [_rnaseq("aml_marrow", "not_excluded")(), _rnaseq("aml_marrow", "n")()], 1),
    ("Gate RNA-seq MDS marrows called control", [r"(\d+) of (\d+) MDS marrows called control"],
     lambda: [_rnaseq("cohorts", "GSE264117", "MDS", "control")(), _rnaseq("cohorts", "GSE264117", "MDS", "n")()], 1),
    ("Gate RNA-seq CMML marrows called control", [r"(\d+) of (\d+) CMML marrows called control"],
     lambda: [_rnaseq("cohorts", "GSE249547", "CMML", "control")(), _rnaseq("cohorts", "GSE249547", "CMML", "n")()], 1),
    # COMPASS-AML 2.5, BeatAML2 sealed hold-out
    ("COMPASS BeatAML hold-out Spearman", [_BA + r".{0,200}?Spearman\s+" + _NUM],
     _card("summary", "holdout_mean_spearman", 0), 1),
    ("COMPASS BeatAML hold-out AUROC", [_BA + r".{0,250}?mean AUROC\s+" + _NUM],
     _card("summary", "holdout_mean_auroc", 0), 1),
    ("COMPASS BeatAML hold-out AUPRC", [_BA + r".{0,350}?AUPRC\s+" + _NUM],
     _card("summary", "holdout_mean_auprc", 0), 1),
    ("COMPASS BeatAML hold-out interaction Spearman", [_BA + r".{0,450}?[Ii]nteraction Spearman\s+" + _NUM],
     _card("summary", "holdout_interaction_spearman", 0), 1),
    ("COMPASS BeatAML hold-out interaction AUROC", [_BA + r".{0,450}?[Ii]nteraction AUROC\s+" + _NUM],
     _card("summary", "holdout_interaction_auroc", 0), 1),
    ("COMPASS BeatAML hold-out within-patient Spearman", [_BA + r".{0,550}?within-patient Spearman\s+" + _NUM],
     _val("per_patient", "holdout_mean_spearman"), 1),
    ("COMPASS BeatAML hold-out Venetoclax AUROC", [_BA + r".{0,700}?Venetoclax[^0-9]{0,30}" + _NUM],
     _card("per_drug", "Venetoclax", "holdout", "auroc"), 1),
    ("COMPASS BeatAML hold-out subjects", [_BA + r" \((\d+) subjects"],
     _card("holdout", "subjects"), 1),
    # COMPASS-AML 2.5, FIMM sealed hold-out, zero refit
    ("COMPASS FIMM zero-refit Spearman", [_FIMM + r"Spearman\s+" + _NUM],
     _card(*_FIMM_HO, "mean_spearman"), 1),
    ("COMPASS FIMM zero-refit AUROC",
     [_FIMM + r"Spearman\s+\d\.\d+,\s*AUROC\s+" + _NUM,
      r"sealed 20% FIMM subject holdout.{0,120}?mean AUROC\s+" + _NUM],
     _card(*_FIMM_HO, "mean_auroc"), 1),
    ("COMPASS FIMM zero-refit interaction Spearman",
     [_FIMM + r".{0,80}?interaction Spearman\s+" + _NUM,
      r"sealed 20% FIMM subject holdout.{0,200}?interaction r\s+\+?" + _NUM],
     _card(*_FIMM_HO, "interaction_mean_spearman"), 1),
    ("COMPASS FIMM zero-refit within-patient Spearman", [_FIMM + r".{0,160}?within-patient Spearman\s+" + _NUM],
     _card(*_FIMM_HO, "patient_mean_spearman"), 1),
    ("COMPASS FIMM transductive Spearman/AUROC/interaction/within-patient",
     [r"transductive\), the same four values are " + _NUM + r", " + _NUM + r", " + _NUM + r" and " + _NUM],
     lambda: [_dig(_json("drug_model_card.json"), "fimm_sealed_holdout_validation", "transductive_cohort_z_matched", k)
              for k in ("mean_spearman", "mean_auroc", "interaction_mean_spearman", "patient_mean_spearman")], 1),
    # COMPASS-AML 2.5, Lee 2018 (frozen BeatAML reference, zero refit)
    ("COMPASS Lee Discovery Spearman", [_LD + r":\s*Spearman\s+" + _NUM], _card(*_LEE_D, "mean_spearman"), 1),
    ("COMPASS Lee Discovery AUROC", [_LD + r":\s*Spearman\s+\d\.\d+,\s*AUROC\s+" + _NUM],
     _card(*_LEE_D, "mean_auroc"), 1),
    ("COMPASS Lee Discovery interaction Spearman", [_LD + r".{0,80}?interaction (?:r|Spearman)\s+\+?" + _NUM],
     _card(*_LEE_D, "interaction_mean_spearman"), 1),
    ("COMPASS Lee Discovery within-patient Spearman", [_LD + r".{0,160}?within-patient Spearman\s+" + _NUM],
     _card(*_LEE_D, "patient_mean_spearman"), 1),
    ("COMPASS Lee Validation Spearman", [_LV + r":\s*Spearman\s+" + _NUM], _card(*_LEE_V, "mean_spearman"), 1),
    ("COMPASS Lee Validation AUROC", [_LV + r":\s*Spearman\s+\d\.\d+,\s*AUROC\s+" + _NUM],
     _card(*_LEE_V, "mean_auroc"), 1),
    ("COMPASS Lee Validation interaction Spearman", [_LV + r".{0,80}?interaction (?:r|Spearman)\s+\+?" + _NUM],
     _card(*_LEE_V, "interaction_mean_spearman"), 1),
    ("COMPASS Lee Validation within-patient Spearman", [_LV + r".{0,160}?within-patient Spearman\s+" + _NUM],
     _card(*_LEE_V, "patient_mean_spearman"), 1),
    # Survival: BeatAML2
    ("Survival BeatAML CV C-index",
     [r"donor-grouped 5-fold CV C-index\s+" + _NUM, r"BeatAML CV\s+" + _NUM + r", holdout"],
     _surv("oof", "deployed_no_tx", "c_index"), 1),
    ("Survival BeatAML hold-out C-index",
     [r"sealed hold-out\s+" + _NUM + r"\s+\(n=", r", holdout\s+" + _NUM + r"\s+\("],
     _surv("holdout", "deployed_no_tx", "c_index"), 1),
    ("Survival BeatAML hold-out n and events",
     [r"sealed hold-out\s+\d\.\d+\s+\(n=(\d+), (\d+) events\)"],
     lambda: [_dig(_json("survival_model_card.json"), "holdout", "deployed_no_tx", k) for k in ("n", "events")], 1),
    # Survival: TCGA-LAML, zero refit (frozen BeatAML2 reference) and transductive
    ("Survival TCGA-LAML zero-refit C-index",
     [_TCGA0 + r"\s+" + _NUM, r"TCGA-LAML \(n=142, zero refit\)\s*" + _NUM],
     _tcga("true_n1_zero_refit_arms", "deployed_no_tx", "c_index"), 1),
    ("Survival TCGA-LAML zero-refit C-index 95% CI",
     [_TCGA0 + r"\s+\d\.\d+\s+\(95% CI\s+" + _NUM + r" to " + _NUM + r"\)"],
     _tcga("true_n1_zero_refit_arms", "deployed_no_tx", "c_index_ci95"), 1),
    ("Survival TCGA-LAML transductive C-index and CI",
     [r"\(transductive\) it is\s+" + _NUM + r"\s+\(" + _NUM + r" to " + _NUM + r"\)"],
     lambda: [_dig(_json("validation_tcga_laml.json"), "arms", "deployed_no_tx", "c_index")]
     + list(_dig(_json("validation_tcga_laml.json"), "arms", "deployed_no_tx", "c_index_ci95") or []), 1),
    ("Survival TCGA-LAML n and deaths",
     [r"TCGA-LAML \(n=(\d+), (\d+) deaths\)"],
     lambda: [_dig(_json("validation_tcga_laml.json"), "n"), _dig(_json("validation_tcga_laml.json"), "deaths")], 1),
    ("Survival TCGA-LAML age + ELN baseline C-index",
     [r"Gain over an age \+ ELN baseline \(C-index\s+" + _NUM + r"\)"],
     _tcga("true_n1_zero_refit_arms", "age_eln", "c_index"), 1),
    ("Survival TCGA-LAML zero-refit gain over age + ELN, CI, one-sided p",
     [r"zero refit:\s+" + _NUM + r"\s+\(95% CI\s+" + _NUM + r" to " + _NUM + r", one-sided p\s+" + _NUM + r"\)"],
     lambda: [_dig(_json("validation_tcga_laml.json"), "true_n1_zero_refit_gain_over_age_eln", "deployed_no_tx", k)
              for k in ("delta_c",)]
     + list(_dig(_json("validation_tcga_laml.json"), "true_n1_zero_refit_gain_over_age_eln", "deployed_no_tx", "ci95")
            or [])
     + [_dig(_json("validation_tcga_laml.json"), "true_n1_zero_refit_gain_over_age_eln", "deployed_no_tx",
             "p_one_sided")], 1),
    # Bulk healthy-marrow gate
    ("Bulk gate BeatAML2 CV AUROC",
     [r"BeatAML2 CV \([^)]*\):\s*AUROC\s+" + _NUM, r"BeatAML CV\s+" + _NUM + r", zero-refit external GSE114868"],
     _gate("cv_auroc"), 1),
    ("Bulk gate external GSE114868 AUROC",
     [r"GSE114868 \([^)]*\):\s*AUROC\s+" + _NUM, r"GSE114868 Affymetrix microarray AUROC\s+" + _NUM],
     _gate("external_gse114868", "auroc"), 1),
    ("Bulk gate GSE114868 AML sensitivity at 0.35 (%)",
     [r"AML sensitivity, meaning not called control, is\s+" + _NUM + r"%", _NUM + r"% AML sens"],
     _gate("external_gse114868", "aml_not_excluded_at_t_control"), 100),
    ("Bulk gate GSE114868 healthy specificity at 0.35 (%)",
     [r"Healthy specificity is\s+(\d+)%"],
     _gate("external_gse114868", "healthy_spec_at_0.35"), 100),
    ("Bulk gate GSE114868 healthy called AML at 0.65 or more (%)",
     [r"and\s+(\d+)% are called AML"],
     _gate("external_gse114868", "healthy_false_aml_ge_0.65"), 100),
    # Bulk fusion caller, external FIMM AUROC
    ("Fusion inv(16) FIMM AUROC", [r"inv\(16\)\s+" + _NUM], _fus("inv16", "external_fimm", "auroc"), 1),
    ("Fusion t(8;21) FIMM AUROC", [r"t\(8;21\)\s+" + _NUM], _fus("t8_21", "external_fimm", "auroc"), 1),
    ("Fusion KMT2Ar FIMM AUROC", [r"KMT2Ar\s+" + _NUM], _fus("kmt2a", "external_fimm", "auroc"), 1),
    ("Fusion complex/-7 FIMM AUROC", [r"complex/-7\s+" + _NUM], _fus("complex_or_del7", "external_fimm", "auroc"), 1),
    ("Fusion t(15;17) cross-validated AUROC",
     [r"t\(15;17\) APL: cross-validated AUROC\s+" + _NUM, r"t\(15;17\) APL: BeatAML2 CV AUROC\s+" + _NUM, r"BeatAML2 CV t\(15;17\) APL\s+" + _NUM],
     _fus("t15_17", "cv_auroc"), 1),
]


def _first_match(patterns: list[str], text: str):
    for pat in patterns:
        m = re.search(pat, text)
        if m:
            return m
    return None


def check_claims(text: str) -> list[str]:
    """Compare every claim in CLAIMS with the saved value. Returns error strings."""
    errs: list[str] = []
    for name, patterns, source, scale in CLAIMS:
        m = _first_match(patterns, text)
        if m is None:
            errs.append(f"MISSING  {name}: no statement of this number was found in the text")
            continue
        try:
            expected = source()
        except Exception as exc:  # a missing result file is itself a failure
            errs.append(f"SOURCE   {name}: cannot read the saved value ({exc})")
            continue
        exp_list = list(expected) if isinstance(expected, (list, tuple)) else [expected]
        printed = list(m.groups())
        if len(exp_list) != len(printed):
            errs.append(f"SOURCE   {name}: {len(printed)} number(s) in the text but {len(exp_list)} saved value(s)")
            continue
        for p, e in zip(printed, exp_list):
            if e is None:
                errs.append(f"SOURCE   {name}: the saved result file has no value to compare with {p}")
            elif not _agree(p, e, scale):
                errs.append(f"MISMATCH {name}: text says {p}, saved value is {e}" + (" (x100)" if scale == 100 else ""))
    return errs


def _dir_bytes(path: str) -> int:
    """Bytes on disk under `path`, counting each hard-linked file once (as `du -sb` does)."""
    total = 0
    seen: set[tuple[int, int]] = set()
    for dirpath, _dirs, files in os.walk(path):
        for fn in files:
            st = os.stat(os.path.join(dirpath, fn))
            if st.st_nlink > 1:
                key = (st.st_dev, st.st_ino)
                if key in seen:
                    continue
                seen.add(key)
            total += st.st_size
    return total


_SIZE_RE = re.compile(r"(\w+\.(?:pkl|npz))\W{0,4}(?:is\s+)?(\d[\d,]{3,}) bytes")


def check_sizes(text: str, label: str, require: tuple[str, ...] = ()) -> list[str]:
    """Every 'file, N bytes' statement must equal the size on disk."""
    errs: list[str] = []
    seen: set[str] = set()
    for m in _SIZE_RE.finditer(text):
        fname, printed = m.group(1), int(m.group(2).replace(",", ""))
        path = os.path.join(HERE, fname)
        if not os.path.exists(path):
            errs.append(f"SIZE     {label}: {fname} is stated at {printed} bytes but pipeline/{fname} does not exist")
            continue
        seen.add(fname)
        actual = os.path.getsize(path)
        if printed != actual:
            errs.append(f"SIZE     {label}: {fname} is stated at {printed:,} bytes, on disk it is {actual:,} bytes")
    for fname in require:
        if fname not in seen:
            errs.append(f"SIZE     {label}: no size in bytes is stated for pipeline/{fname}")
    m = re.search(r"data/external/ \((\d[\d,]{3,}) bytes\)", text)
    ext = os.path.join(ROOT, "data", "external")
    if m and os.path.isdir(ext):
        printed = int(m.group(1).replace(",", ""))
        actual = _dir_bytes(ext)
        if printed != actual:
            errs.append(f"SIZE     {label}: data/external/ is stated at {printed:,} bytes, on disk it is {actual:,} bytes")
    return errs


def check_zero_included(text: str) -> list[str]:
    """If the saved TCGA-LAML gain interval includes zero, the README must say so."""
    ci = _dig(_json("validation_tcga_laml.json"), "true_n1_zero_refit_gain_over_age_eln", "deployed_no_tx", "ci95")
    if not ci or len(ci) != 2:
        return ["SOURCE   TCGA gain CI: the saved result file has no confidence interval"]
    if ci[0] <= 0.0 <= ci[1] and not re.search(r"(?:interval|CI)[^.\n]{0,30}includes zero", text):
        return [f"OMITTED  TCGA gain over age + ELN: the saved 95% CI [{ci[0]}, {ci[1]}] includes zero, "
                "but the text does not say that the interval includes zero"]
    return []


# Numbers with no saved source that were removed. Each entry is (label, regex).
FORBIDDEN_README: list[tuple[str, str]] = [
    ("0.7339 (no saved source)", r"0\.7339"),
    ("FIMM OS (no saved FIMM overall-survival result for the clinical layer)", r"(?i)FIMM OS"),
    ("FIMM Intensive CR 0.734 (no saved source)", r"FIMM[^\n]{0,60}CR[^\n]{0,20}0\.734"),
    ("0.626 or 0.670 as a non-intensive C-index (no saved source)",
     r"(?:NI\b|[Nn]on-?[Ii]ntensive)[^\n]{0,120}?\b0\.(?:626|670)\b"),
    ("FAB M4/M5 transfer AUROC 0.817 (no saved result file)", r"0\.817"),
    ("superseded file sizes 353 KB, 2.3 KB, 172 KB", r"\b(?:353|172) KB\b|\b2\.3 KB\b"),
    ("cell count above 300k (no saved source)", r">\s?300k cells"),
    ("128 donors (the v2 and v4 gates; v5 uses 109)", r"\b128 donors\b"),
]
FORBIDDEN_NN: list[tuple[str, str]] = [
    ("0.7339 (no saved source)", r"0\.7339"),
    ("KDM5D 0.9919 (no saved source)", r"KDM5D[^\n]{0,80}0\.9919"),
    ("0.626 or 0.670 as a non-intensive C-index (no saved source)",
     r"(?:NI\b|[Nn]on-?[Ii]ntensive)[^\n]{0,120}?\b0\.(?:626|670)\b"),
    ("FIMM OS (no saved result)", r"(?i)FIMM OS\s+`?0\.7"),
]


def check_forbidden(text: str, label: str, table: list[tuple[str, str]]) -> list[str]:
    return [f"FORBIDDEN {label}: contains {desc}" for desc, pat in table if re.search(pat, text)]


def run_claims(readme_path: str | None = None, nn_report_path: str | None = None) -> list[str]:
    """Run every check. `readme_path` lets a caller test an older README."""
    readme_path = readme_path or os.environ.get("MOSAIC_README_PATH") or README
    errs: list[str] = []
    with open(readme_path, encoding="utf-8") as f:
        raw = f.read()
    text = _normalize(raw)
    errs += check_claims(text)
    errs += check_sizes(text, "README", REQUIRED_SIZES)
    errs += check_zero_included(text)
    errs += check_forbidden(text, "README", FORBIDDEN_README)
    nn_report_path = nn_report_path or NN_REPORT
    if os.path.exists(nn_report_path):
        with open(nn_report_path, encoding="utf-8") as f:
            nn = _normalize(f.read())
        errs += check_sizes(nn, "NN_BAKEOFF_REPORT")
        errs += check_forbidden(nn, "NN_BAKEOFF_REPORT", FORBIDDEN_NN)
    else:
        errs.append(f"MISSING  {nn_report_path} not found")
    return errs


def test_readme_claims() -> None:
    """pytest entry point."""
    errs = run_claims()
    assert not errs, "README claims disagree with saved results:\n  " + "\n  ".join(errs)


def main(argv: list[str]) -> int:
    path = argv[1] if len(argv) > 1 else None
    errs = run_claims(path)
    target = path or os.environ.get("MOSAIC_README_PATH") or README
    if errs:
        print(f"README CLAIM GATE FAILED for {target} ({len(errs)} problems, {len(CLAIMS)} claims in table):",
              file=sys.stderr)
        for e in errs:
            print("  - " + e, file=sys.stderr)
        return 1
    print(f"README CLAIM GATE PASSED for {target}: {len(CLAIMS)} claims, file sizes, forbidden strings.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
