#!/usr/bin/env python3
"""Automated metric-regression & artifact-integrity gate for MOSAIC-AML.

Run after any model retrain or in CI so a refactor can NEVER silently regress external validation
benchmarks, introduce NaN/Infinity JSON tokens, ship version-mismatched pickles, or break schema
contracts. It also fails when the README or the bake-off report quotes a number that differs from
the saved result files (pipeline/test_readme_claims.py).

A saved value of 0.0 is a valid result. Missing values are reported as missing, never replaced by a
default that would pass or fail the floor by accident.

Usage:
    python pipeline/check_metric_gates.py
"""
from __future__ import annotations

import json
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DELIV = os.path.join(ROOT, "deliverables")
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def _load_strict_json(path: str) -> dict:
    def _reject(tok: str):
        raise ValueError(f"Invalid JSON token {tok!r} in {path}")
    with open(path, encoding="utf-8") as f:
        return json.load(f, parse_constant=_reject)


def _first(value):
    """First element of a saved ``[value, n]`` pair, or None when the pair is missing or empty."""
    if isinstance(value, (list, tuple)):
        return value[0] if value else None
    return value


def _require_min(errs: list[str], label: str, value, floor: float) -> None:
    """Record an error when ``value`` is missing or below ``floor``. A saved 0.0 is a real value."""
    if value is None:
        errs.append(f"{label} is missing from the saved results (expected a number >= {floor})")
    elif value < floor:
        errs.append(f"{label} regressed: {value} < {floor}")


def _require_max(errs: list[str], label: str, value, ceiling: float) -> None:
    """Record an error when ``value`` is missing or above ``ceiling``. A saved 0.0 is a real value."""
    if value is None:
        errs.append(f"{label} is missing from the saved results (expected a number <= {ceiling})")
    elif value > ceiling:
        errs.append(f"{label} regressed: {value} > {ceiling}")


def run_gates() -> list[str]:
    errs: list[str] = []

    # 1. Strict JSON validity across key deliverables
    req_jsons = [
        "bulk_fusion_and_gate_validation.json",
        "drug_model_card.json",
        "drug_model_validation.json",
        "validation_tcga_laml.json",
        "nonintensive_multicohort_validation.json",
        "b6000_multiplatform_10x_mil_v5.json",
        "survival_model_card.json",
        "survival_time_validation.json",
    ]
    loaded: dict[str, dict] = {}
    for name in req_jsons:
        p = os.path.join(DELIV, name)
        if not os.path.exists(p):
            errs.append(f"Missing required deliverable JSON: {name}")
            continue
        try:
            loaded[name] = _load_strict_json(p)
        except Exception as e:
            errs.append(f"Invalid JSON {name}: {e}")

    # 2. Bulk fusion caller + universe-locked bulk control gate regression floors
    bf = loaded.get("bulk_fusion_and_gate_validation.json") or {}
    gate = bf.get("bulk_control_gate") or {}
    g114 = gate.get("external_gse114868") or {}
    # Explicit None checks: a saved 0.0 (for example a 0% false-AML rate) is a valid value, not a missing one.
    _require_min(errs, "bulk_control_gate CV AUROC", gate.get("cv_auroc"), 0.99)
    _require_min(errs, "bulk_control_gate GSE114868 AUROC", g114.get("auroc"), 0.92)
    _require_min(errs, "bulk_control_gate GSE114868 Spec@0.35", g114.get("healthy_spec_at_0.35"), 0.50)
    _require_max(errs, "bulk_control_gate GSE114868 FalseAML>=0.65", g114.get("healthy_false_aml_ge_0.65"), 0.25)
    _require_min(errs, "bulk_control_gate GSE114868 AML sens@0.35", g114.get("aml_not_excluded_at_t_control"), 0.95)

    fcats = (bf.get("bulk_fusion_caller") or {}).get("categories") or {}
    for cat, min_cv, min_ext in [
        ("inv16", 0.95, 0.98),
        ("t8_21", 0.78, 0.98),
        ("kmt2a", 0.94, 0.95),
        ("complex_or_del7", 0.90, 0.78),     # relabelled by the ELN definition (pipeline/karyotype_labels.py): pooled out-of-fold AUROC 0.924 (floor 0.90; 0.879 on the first label); FIMM per patient 0.809 (floor 0.78; 0.868 per specimen on the first label)
    ]:
        row = fcats.get(cat) or {}
        _require_min(errs, f"bulk_fusion {cat} CV AUROC", row.get("cv_auroc"), min_cv)
        ext_a = (row.get("external_fimm") or {}).get("auroc")
        _require_min(errs, f"bulk_fusion {cat} FIMM external AUROC", ext_a, min_ext)
    t15_fimm = (fcats.get("t15_17") or {}).get("external_fimm") or {}
    _require_max(errs, "bulk_fusion t15_17 FIMM FPR", t15_fimm.get("fpr_at_threshold"), 0.02)

    # 3. COMPASS-AML 2.5 regression floors (BeatAML sealed holdout + true n=1 FIMM & Lee 2018)
    dmc = loaded.get("drug_model_card.json") or {}
    summ = dmc.get("summary") or {}
    _require_min(errs, "COMPASS BeatAML holdout AUROC", _first(summ.get("holdout_mean_auroc")), 0.80)
    _require_min(errs, "COMPASS BeatAML holdout Spearman", _first(summ.get("holdout_mean_spearman")), 0.39)
    fho = dmc.get("fimm_sealed_holdout_validation") or {}
    if "true_n1_zero_refit" not in str(fho.get("normalization_regime") or ""):
        errs.append("COMPASS FIMM sealed holdout must report true_n1_zero_refit as primary")
    _require_min(errs, "COMPASS FIMM sealed holdout AUROC", fho.get("mean_auroc"), 0.76)
    lee_d = (dmc.get("external_cohort_validation") or {}).get("discovery_microarray_n29") or {}
    if "true_n1_zero_refit" not in str(lee_d.get("normalization_regime") or ""):
        errs.append("COMPASS Lee 2018 Disc must report true_n1_zero_refit as primary")
    _require_min(errs, "COMPASS Lee 2018 Disc true n=1 AUROC", lee_d.get("mean_auroc"), 0.64)

    # 4. Survival regression floors (BeatAML sealed holdout + TCGA-LAML true n=1)
    smc = loaded.get("survival_model_card.json") or {}
    ba_surv_c = ((smc.get("holdout") or {}).get("deployed_no_tx") or {}).get("c_index")
    _require_min(errs, "Survival BeatAML holdout C-index", ba_surv_c, 0.765)
    tcga = loaded.get("validation_tcga_laml.json") or {}
    n1_tcga_c = ((tcga.get("true_n1_zero_refit_arms") or {}).get("deployed_no_tx") or {}).get("c_index")
    _require_min(errs, "Survival TCGA-LAML true n=1 C-index", n1_tcga_c, 0.725)

    # 5. Safety-gate integrity checks
    mil = loaded.get("b6000_multiplatform_10x_mil_v5.json") or {}
    if mil.get("gate3_pass") is not False:
        errs.append("MIL v5 gate3_pass must remain False until cross-platform criteria are actually met")
    ni = loaded.get("nonintensive_multicohort_validation.json") or {}
    ni_loco = ((ni.get("non_intensive_cr") or {}).get("best_candidate") or {}).get("mean_loco_auroc")
    if ni_loco is None:
        errs.append("nonintensive_multicohort_validation.json missing best_candidate.mean_loco_auroc")

    # 6. Shipped pickle integrity (zero InconsistentVersionWarning, universe-locked gate, COMPASS 2.5)
    for pkl_name in (
        "bulk_mutation_predictor.pkl",
        "drug_response_model.pkl",
        "survival_model.pkl",
        "clinical_response_model.pkl",
        "bulk_control_gate.pkl",
        "bulk_fusion_caller.pkl",
        "coarse_deconv.pkl",
        "control_gate.pkl",
    ):
        pp = os.path.join(HERE, pkl_name)
        if not os.path.exists(pp):
            errs.append(f"Missing shipped pickle: {pkl_name}")
            continue
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with open(pp, "rb") as f:
                obj = pickle.load(f)
            bad_w = [str(w.message) for w in caught if "InconsistentVersionWarning" in str(w.category)]
            if bad_w:
                errs.append(f"{pkl_name} raised InconsistentVersionWarning: {bad_w[0]}")
            if pkl_name == "bulk_control_gate.pkl":
                if not obj.get("universe_ens") or not obj.get("universe_sym"):
                    errs.append("bulk_control_gate.pkl missing universe_ens / universe_sym")
            if pkl_name == "drug_response_model.pkl":
                if not str(getattr(obj, "VERSION", "")).startswith("2.5"):
                    errs.append(f"drug_response_model.pkl unexpected version: {getattr(obj, 'VERSION', None)}")

    # 7. Canonical driver token contracts across all layers
    from amlmm import report_schema
    errs.extend(report_schema.validate_token_contracts())

    # 8. Mathematical & numerical safety invariants (Round 7 C1, C4, H4, H8, M2)
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp
    import survival_layer as SL
    import bulk_fusion_gate_layer as BFG
    import clinical_response_layer as CRL
    from amlmm import scrna
    from amlmm.survival import coxph as CX

    # 8a. R7-C1: Survival risk MUST be monotonically non-decreasing across age 20..120 (no cubic tail inversion!)
    sb = SL._load()
    z0 = np.zeros((1, len(sb["feature_space"].genes)))
    z0[0, ::2] = 0.5; z0[0, 1::2] = -0.5
    prev_r = -1e9
    for age in (20, 40, 60, 70, 80, 85, 90, 100, 110, 120):
        sr = SL.run_for_expression(z0, clinical={"age": age, "eln": "Intermediate"})
        if not sr.get("available"):
            errs.append(f"Survival unavailable at age={age}: {sr.get('reason')}")
            break
        if sr["risk_score"] < prev_r - 1e-6:
            errs.append(f"R7-C1 Survival age-spline inversion at age={age}: {sr['risk_score']} < {prev_r}")
        prev_r = sr["risk_score"]

    # 8b. R7-C4: TwoTowerEnsembleNumpy must NOT poison cache across distinct patient arrays at same memory address
    with open(os.path.join(HERE, "drug_response_model.pkl"), "rb") as _df:
        dmod = pickle.load(_df)
    tt = getattr(dmod, "two_tower", None)
    if tt is not None:
        d0 = next(iter(tt.drug_index))
        dim_p = int(tt.p_mean.shape[0])
        T0 = np.zeros((1, int(tt.t_mean.shape[0])), dtype=np.float32)
        Xp_a = np.full((1, dim_p), 1.5, dtype=np.float32)
        p_a = float(tt.predict_drug(Xp_a, np.array([0]), T0, d0)[0])
        del Xp_a
        Xp_b = np.full((1, dim_p), -1.5, dtype=np.float32)
        p_b = float(tt.predict_drug(Xp_b, np.array([0]), T0, d0)[0])
        if abs(p_a - p_b) < 1e-5:
            errs.append(f"R7-C4 TwoTowerEnsembleNumpy cache poisoning detected (p_a={p_a}, p_b={p_b})")

    # 8c. R7-H4: Dense vs sparse log1p(CP10k) parity in scrna.is_pre_log_normalized
    rng = np.random.RandomState(0)
    dense_log = np.zeros((50, 200), dtype=np.float32)
    mask = rng.rand(50, 200) < 0.08
    dense_log[mask] = np.log1p(rng.uniform(1.0, 50.0, size=int(mask.sum()))).astype(np.float32)
    if scrna.is_pre_log_normalized(dense_log) != scrna.is_pre_log_normalized(sp.csr_matrix(dense_log)):
        errs.append("R7-H4 scrna.is_pre_log_normalized dense vs sparse log1p(CP10k) mismatch")

    # 8d. R7-H8: All-zero bulk vector MUST be refused by bulk_control_gate & clinical_response_layer
    z_genes = list(sb["feature_space"].genes)[:2000]
    zero_ser = pd.Series(0.0, index=z_genes)
    if (BFG.score_bulk_control_gate(zero_ser) or {}).get("available") is True:
        errs.append("R7-H8 bulk_control_gate accepted an all-zero bulk matrix as available=True")
    crl_z = CRL.predict(zero_ser)
    if any(r.get("available") is True for r in (crl_z.get("treatment_response") or [])):
        errs.append("R7-H8 clinical_response_layer accepted an all-zero bulk matrix as available=True")

    # 8e. R7-M2: CoxPH Breslow likelihood & gradient MUST be invariant to swapping tied deaths
    X_tie = np.array([[1.0, 0.2], [-0.5, 1.3], [0.3, -0.8], [0.0, 0.1]])
    t_tie = np.array([1.0, 1.0, 2.0, 3.0])
    e_tie = np.array([1, 1, 1, 0])
    beta_t = np.array([0.4, -0.3])
    ll1, g1 = CX.cox_neg_loglik(beta_t, X_tie, t_tie, e_tie, 0.1)
    swap = [1, 0, 2, 3]
    ll2, g2 = CX.cox_neg_loglik(beta_t, X_tie[swap], t_tie[swap], e_tie[swap], 0.1)
    if abs(ll1 - ll2) > 1e-12 or float(np.max(np.abs(g1 - g2))) > 1e-12:
        errs.append(f"R7-M2 CoxPH Breslow tie handling is order-dependent: dll={abs(ll1 - ll2)}")

    # 9. README and bake-off report numbers must equal the saved results (claims table, file sizes,
    #    removed unbacked numbers); see pipeline/test_readme_claims.py
    import test_readme_claims as TRC
    errs.extend("README claims: " + e for e in TRC.run_claims())

    return errs


def main() -> int:
    errs = run_gates()
    if errs:
        print("METRIC / CONTRACT GATE FAILURES (%d):" % len(errs), file=sys.stderr)
        for e in errs:
            print("  - " + e, file=sys.stderr)
        return 1
    print("ALL METRIC, PICKLE-INTEGRITY, AND TOKEN-CONTRACT GATES PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
