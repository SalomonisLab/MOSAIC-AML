"""Typed schema, clinical-safety invariant, and canonical token contract validator for MOSAIC-AML.

Catches silent cross-layer dict-key / token-format drift between:
  vcf_fusion_ingest -> ingest_patient -> calibration_utils -> therapy / survival_layer / predict_drugs -> report.js
"""
from __future__ import annotations

import math
from typing import Any


REQUIRED_TOP_KEYS = {
    "mode",
    "sample_key",
    "clinical_supplied",
    "calibration_applied_in_pipeline",
    "mutation_predictions",
    "mutation_caller",
    "treatment_panel",
    "tests_panel",
    "drug_response",
    "treatment_response",
    "survival",
    "consensus",
    "ingest",
}


def _find_nonfinite(obj: Any, path: str = "$") -> list[str]:
    errs: list[str] = []
    if isinstance(obj, float) and not math.isfinite(obj):
        errs.append(f"Non-finite float at {path}: {obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            errs.extend(_find_nonfinite(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            errs.extend(_find_nonfinite(v, f"{path}[{i}]"))
    return errs


def validate_patient_report(report: dict[str, Any]) -> list[str]:
    """Validate structural schema, numeric finiteness, and clinical safety invariants of `patient_report.json`.
    Returns a list of error strings (empty list == valid)."""
    errs: list[str] = []
    if not isinstance(report, dict):
        return ["report must be a JSON object"]

    missing = sorted(REQUIRED_TOP_KEYS - set(report.keys()))
    if missing:
        errs.append(f"Missing required top-level keys: {missing}")

    errs.extend(_find_nonfinite(report))

    mode = report.get("mode")
    if mode not in ("bulk_panel", "patient_panel"):
        errs.append(f"Unexpected report.mode: {mode!r}")

    if report.get("calibration_applied_in_pipeline") is not True:
        errs.append("calibration_applied_in_pipeline must be True (eliminates post-hoc split-brain)")

    # 1. Mutation prediction invariants
    for i, r in enumerate(report.get("mutation_predictions") or []):
        conf = str(r.get("confidence") or "")
        if conf.startswith("abstain"):
            if r.get("call") != "absent":
                errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) abstained but call={r.get('call')!r}")
            if r.get("calibrated_probability") is not None:
                errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) abstained but calibrated_probability is set")
            if r.get("external_auroc") is not None or r.get("external_gene_auroc") is not None:
                errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) abstained but carries external AUROC")

    # 2. Healthy-gate suppression invariants
    mc = report.get("mutation_caller") or {}
    if mc.get("gated") is True:
        if report.get("mutation_predictions"):
            errs.append("gated report must have empty mutation_predictions")
        if report.get("treatment_panel"):
            errs.append("gated report must have empty treatment_panel")
        if (report.get("drug_response") or {}).get("available") is True:
            errs.append("gated report must suppress drug_response")
        if (report.get("survival") or {}).get("available") is True:
            errs.append("gated report must suppress survival")

    # 3. Low-confidence PML::RARA artifact MUST NOT trigger confirmed APL emergency
    seq = report.get("sequencing_ingest") or {}
    fusions = seq.get("fusions") or []
    has_confirmed_apl = any(f.get("cyto_flag") == "t15_17" and not f.get("low_confidence_urgent_confirm") for f in fusions)
    has_low_conf_apl = any(f.get("cyto_flag") == "t15_17" and f.get("low_confidence_urgent_confirm") for f in fusions)
    manual_muts = (report.get("ingest") or {}).get("mutations_supplied") or []
    if has_low_conf_apl and not has_confirmed_apl:
        if "t15_17" in manual_muts:
            errs.append("low-confidence PML::RARA artifact must NOT inject 't15_17' into ingest.mutations_supplied")
        em = str((report.get("consensus") or {}).get("emergency_alert") or "")
        if "CLINICAL EMERGENCY" in em:
            errs.append("low-confidence PML::RARA artifact must NOT fire CLINICAL EMERGENCY immediate-ATRA banner")

    # 4. scRNA fusion screen must stay tagged experimental & non-emergency
    bf = report.get("bulk_fusion_predictions") or {}
    if mode == "patient_panel" and bf.get("available"):
        if bf.get("experimental_unvalidated_on_scrna") is not True:
            errs.append("scRNA bulk_fusion_predictions must set experimental_unvalidated_on_scrna=True")
        if bf.get("suspected_apl") is True:
            errs.append("scRNA unvalidated bulk_fusion_predictions must NOT set suspected_apl=True")

    # 5. Survival invariants
    surv = report.get("survival") or {}
    if surv.get("available"):
        if mode == "bulk_panel" and "single-cell" in str(surv.get("assumes_aml") or "").lower():
            errs.append("bulk_panel survival.assumes_aml must not reference 'single-cell composition'")
        if surv.get("median_survival_years") is None and surv.get("observed_spread_in_this_risk_group") is not None:
            errs.append("survival must not show uncensored deaths-only spread when median_survival_years is None")

    # 6. Clinical response invariants (no fabricated 0.7339; non-intensive CR must abstain if < 0.60)
    for tr in (report.get("treatment_response") or []):
        if tr.get("name") == "intensive_cr":
            ho = tr.get("held_out") or {}
            if "external_fimm_zero_refit" in ho:
                errs.append("intensive_cr must not inject unbacked external_fimm_zero_refit")
        if tr.get("name") == "non_intensive_cr" and tr.get("available") is True:
            auc = (tr.get("held_out") or {}).get("auroc")
            if isinstance(auc, (int, float)) and auc < 0.60:
                errs.append(f"non_intensive_cr available=True despite LOCO AUROC {auc} < 0.60")

    return errs


def validate_token_contracts() -> list[str]:
    """Verify canonical sequenced driver tokens propagate without silent drops across
    therapy.py, predict_drugs._mut_frame, survival_layer._blocks_for, and ingest_patient."""
    import os, pickle, sys
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if here not in sys.path:
        sys.path.insert(0, here)
    import predict_drugs as PD
    import survival_layer as SL
    from amlmm import therapy

    errs: list[str] = []
    # Load real model mutation columns from COMPASS & Survival
    with open(os.path.join(here, "drug_response_model.pkl"), "rb") as f:
        dmod = pickle.load(f)
    d_mut_cols = list(getattr(dmod.fs, "mut_cols", []) or [])

    with open(os.path.join(here, "survival_model.pkl"), "rb") as f:
        sb = pickle.load(f)
    s_mut_cols = list((sb.get("mut_columns") or [])[:-1])

    # Every sequenced token below MUST map cleanly into therapy.py AND matching model columns
    contract_cases = [
        ("SRSF2_P95", "SRSF2", "SRSF2"),
        ("NPM1_exon12_frameshift", "NPM1", "NPM1_exon12_frameshift"),
        ("FLT3_ITD", "FLT3", "FLT3_ITD"),
        ("IDH1_R132", "IDH1", "IDH1_R132"),
        ("IDH2_R140", "IDH2", "IDH2_R140"),
        ("IDH2_R172", "IDH2", "IDH2_R172"),
        ("KIT_D816", "KIT", "KIT_D816"),
        ("CEBPA_bZIP", "CEBPA", "CEBPA_bZIP"),
        ("SF3B1_K700", "SF3B1", "SF3B1_K700"),
        ("U2AF1_S34", "U2AF1", "U2AF1_S34"),
        ("NRAS_G12", "NRAS", "NRAS_G12"),
        ("KRAS_G12", "KRAS", "KRAS_G12"),
        ("ASXL1", "ASXL1", "ASXL1"),
        ("TET2", "TET2", "TET2"),
        ("RUNX1", "RUNX1", "RUNX1_LOF"),
        ("TP53", "TP53", "TP53_hotspot_DBD"),
    ]
    for tok, expect_gene, expect_col in contract_cases:
        pan = therapy.build_panels([], supplied=[tok])
        if not any(expect_gene in str(t.get("driver", "")).upper() for t in pan["treatments"]):
            errs.append(f"therapy.py silently dropped sequenced token {tok!r}")
        if expect_col in d_mut_cols:
            mf = PD._mut_frame({tok: 1.0}, d_mut_cols)
            if float(mf[expect_col].iloc[0]) < 0.99:
                errs.append(f"predict_drugs._mut_frame failed to populate {expect_col!r} from {tok!r}")
        if expect_col in s_mut_cols:
            # Quick check of survival_layer._blocks_for mutation vector
            import numpy as np
            z0 = np.zeros((1, len(sb["feature_space"].genes)), dtype=float)
            bl = SL._blocks_for(sb, z0, mutations={tok: 1.0})
            j = s_mut_cols.index(expect_col)
            if float(bl["mut"][0, j]) < 0.99:
                errs.append(f"survival_layer._blocks_for failed to populate {expect_col!r} from {tok!r}")
    return errs
