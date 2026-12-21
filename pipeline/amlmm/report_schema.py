"""Typed schema, clinical-safety invariant, and canonical token contract validator for MOSAIC-AML.

Catches silent cross-layer dict-key / token-format drift between:
  vcf_fusion_ingest -> ingest_patient -> calibration_utils -> therapy / survival_layer / predict_drugs -> report.js
"""
from __future__ import annotations

import math
import re
from typing import Any


# Bump when a field a reader depends on changes meaning or shape. 2 = input_qc added, ingest.source is a file
# name only, control_gate carries `error` beside a plain-language `reason`, specimen_class may be "unavailable".
SCHEMA_VERSION = 2

INPUT_QC_STATUSES = ("ok", "warn", "fail")

REQUIRED_TOP_KEYS = {
    "schema_version",
    "input_qc",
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

    # 0. Report version, input quality control, and what a degenerate input must look like
    if report.get("schema_version") != SCHEMA_VERSION:
        errs.append(f"schema_version must be {SCHEMA_VERSION}, got {report.get('schema_version')!r}")
    qc = report.get("input_qc")
    if isinstance(qc, dict):
        if qc.get("status") not in INPUT_QC_STATUSES:
            errs.append(f"input_qc.status must be one of {INPUT_QC_STATUSES}, got {qc.get('status')!r}")
        if not isinstance(qc.get("notes"), list):
            errs.append("input_qc.notes must be a list of strings")
        for key, lo, hi in (("gene_overlap", 0.0, 1.0), ("profile_correlation", -1.0, 1.0)):
            v = qc.get(key)
            if v is not None and not (isinstance(v, (int, float)) and lo <= v <= hi):
                errs.append(f"input_qc.{key} must be null or a number in [{lo}, {hi}], got {v!r}")
        if qc.get("status") in ("warn", "fail") and not qc.get("notes"):
            errs.append("input_qc with status warn/fail must carry at least one note saying why")
        if qc.get("degenerate"):
            # an all-zero / constant / empty table: no layer may answer as if it had run
            if qc.get("status") != "fail":
                errs.append("a degenerate input must have input_qc.status == 'fail'")
            if report.get("specimen_class") != "unavailable":
                errs.append(f"degenerate input must have specimen_class 'unavailable', got {report.get('specimen_class')!r}")
            # every block computed from the expression table: survival, drug response and clinical response
            # included (Round 9: survival said 'high risk, 2-year 0.086' for an all-zero table)
            for key in ("control_gate", "bulk_fusion_predictions", "coarse_composition", "survival", "drug_response",
                        "cohort_survival"):
                blk = report.get(key)
                if isinstance(blk, dict) and blk.get("available") is True:
                    errs.append(f"degenerate input must not have {key}.available == True")
                if isinstance(blk, dict) and blk.get("available") is False and key in ("survival", "drug_response") \
                        and not str(blk.get("reason") or "").strip():
                    errs.append(f"degenerate input: {key} is unavailable but gives no reason")
            # Round 10: the single-cell composition witness and the consensus built from it must not answer either (an
            # all-zero matrix used to give 'closest subtype TET2 (39%)' and a TET2 consensus, a constant one NPM1).
            # A subtype the genetics confirmed is independent of the matrix and may stay.
            for i, e in enumerate(report.get("panel") or []):
                ev = e.get("evidence") if isinstance(e, dict) else None
                if isinstance(ev, dict) and e.get("witness") == "composition" and \
                        (ev.get("status") == "ok" or ev.get("patient_prediction")):
                    errs.append(f"degenerate input must not have a composition prediction (panel[{i}])")
            cons = report.get("consensus")
            if isinstance(cons, dict):
                lead = str(cons.get("leading_hypothesis") or "").strip()
                if lead and not cons.get("leading_confirmed_by_genetics") and not lead.lower().startswith("no result"):
                    errs.append("degenerate input must not have a leading hypothesis that genetics did not confirm "
                                f"(consensus.leading_hypothesis is {lead!r})")
            cs = (report.get("mutation_caller") or {}).get("cohort_survival")
            if isinstance(cs, dict) and cs.get("available") is True:
                errs.append("degenerate input must not have mutation_caller.cohort_survival.available == True")
            for i, tr in enumerate(report.get("treatment_response") or []):
                if isinstance(tr, dict) and tr.get("available") is True:
                    errs.append(f"degenerate input must not have treatment_response[{i}] ({tr.get('name')}).available == True")
            for i, p in enumerate(report.get("mutation_predictions") or []):
                if isinstance(p, dict) and p.get("call") == "present":
                    errs.append(f"degenerate input must not have a 'present' mutation call "
                                f"(mutation_predictions[{i}], {p.get('mutation')})")
    elif "input_qc" in report:
        errs.append("input_qc must be an object")
    src = (report.get("ingest") or {}).get("source")
    if isinstance(src, str) and (("/" in src) or ("\\" in src)):
        errs.append(f"ingest.source must be a file name only, got a path: {src!r}")
    cg = report.get("control_gate")
    if isinstance(cg, dict) and cg.get("available") is False:
        why = str(cg.get("reason") or "")
        if not why or re.match(r"^\s*[A-Za-z_.]*(Error|Exception)\b", why) or "Traceback" in why:
            errs.append("an unavailable control_gate needs a plain-language reason (the exception text goes in "
                        f"control_gate.error), got {why!r}")

    if report.get("calibration_applied_in_pipeline") is not True:
        errs.append("calibration_applied_in_pipeline must be True (eliminates post-hoc split-brain)")

    # 1. Mutation prediction invariants
    for i, r in enumerate(report.get("mutation_predictions") or []):
        conf = str(r.get("confidence") or "")
        if conf.startswith("abstain"):
            if r.get("calibration_scope") == "reads_only":
                # the expression model cannot rate this category and the patient's RNA reads rate it alone (rna_reads.apply_to_predictions): the likelihood comes from the
                # reads, which carry their evidence, and stays under 50 percent (what the reads alone show is at most "possible", never "likely" or a "present" call); the
                # abstain confidence stays so that the treatment, drug and survival layers go on ignoring the row
                p = r.get("calibrated_probability")
                if not isinstance(p, (int, float)) or isinstance(p, bool) or not 0.0 <= p <= 1.0:
                    errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) rated by the reads alone but calibrated_probability is {p!r}")
                elif p >= 0.5:
                    errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) rated by the reads alone but calibrated_probability={p} is not under 50%: the reads alone show at most 'possible'")
                if r.get("call") != "absent":
                    errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) rated by the reads alone but call={r.get('call')!r}")
                if not isinstance(r.get("read_evidence"), dict):
                    errs.append(f"mutation_predictions[{i}] ({r.get('mutation')}) rated by the reads alone but has no read_evidence")
            else:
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
