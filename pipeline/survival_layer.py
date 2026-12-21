#!/usr/bin/env python3
"""The survival hook the patient pipeline calls: expression (+ whatever clinical data exists) in,
a survival curve out.

Two things this module refuses to do, both of which would make the output look better than it is:

1. **It will not silently use the strong model without the data the strong model needs.** `full`
   (C-index 0.752 on the sealed hold-out) requires age and ELN 2017. Most uploads have neither. When
   they are missing the layer falls back to `molecular` (0.716) and *says so*, rather than imputing a
   median age and quoting the strong model's accuracy.
2. **It will not report a single number of months as the answer.** Group-level median survival is
   accurate to about six weeks, but actual survival inside one predicted-risk band spans roughly a
   year. The per-patient median is returned, labelled, next to the spread that makes it honest.

Kept behind a try/except at the call site like the drug layer: a missing model must cost the survival
section, never the mutation panel.
"""
from __future__ import annotations
import os, sys, json, pickle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
MODEL = os.path.join(HERE, "survival_model.pkl")


def available():
    return os.path.exists(MODEL)


_BUNDLE_CACHE = None


def _load():
    global _BUNDLE_CACHE
    if _BUNDLE_CACHE is not None:
        return _BUNDLE_CACHE
    with open(MODEL, "rb") as f:
        b = pickle.load(f)
    tv = os.path.join(os.path.dirname(HERE), "deliverables", "survival_time_validation.json")
    if os.path.exists(tv):
        with open(tv, encoding="utf-8") as _tf:
            b["card"]["_time"] = json.load(_tf)
    else:
        b["card"]["_time"] = {}
    _BUNDLE_CACHE = b
    return b


def align_and_z(bundle, expr, sym2ens=None, cohort="sc", fs_override=None):
    """Map a gene-keyed expression vector onto the model's ENSG space and z-score it.
    Strips ENSG version suffixes and deduplicates gene keys so duplicate rows never double-count `n`."""
    fs = fs_override if fs_override is not None else bundle["feature_space"]
    gpos = {g: i for i, g in enumerate(fs.genes)}
    s2e = sym2ens or bundle.get("sym2ens") or {}
    vals = expr.values if hasattr(expr, "values") else np.asarray(expr)
    keys = list(expr.index if hasattr(expr, "index") else expr.columns)
    A = np.zeros((1, len(fs.genes)))
    seen = set()
    for k, v in zip(keys, np.asarray(vals).ravel()):
        ks = str(k).strip()
        k0 = ks.split(".")[0] if ks.startswith("ENSG") else ks
        j = gpos.get(k0 if k0 in gpos else s2e.get(ks))
        if j is not None:
            fv = float(v)
            if np.isfinite(fv):
                A[0, j] = fv
                seen.add(j)
    ref = cohort if cohort in fs.ref else "beataml"
    return fs.z(A, ref), len(seen)


# Evidence-based, not a guess: withholding genes from one sample drifts its risk percentile 0.06 ->
# 0.08 (90% coverage) -> 0.23 (75%) -> 0.58 (50%), i.e. below ~80% the risk GROUP starts to flip. Refuse
# under 0.80 and warn between 0.80 and 0.95.
MIN_GENE_FRACTION = 0.80
WARN_GENE_FRACTION = 0.95
# Training-cohort medians (BeatAML2, initial diagnosis, 444 patients) for bundles built before
# train_survival_model.py stored its own `clin_medians`. Without them a patient given age but no labs
# scored NaN: the one-row clinical block filled each missing lab with the median of that row.
CLIN_MEDIANS = {"ageAtDiagnosis": 61.0, "%.Blasts.in.BM": 74.0, "%.Blasts.in.PB": 56.0, "wbcCount": 25.4}


def _arm_note(arm, card, clinical, strat, stratum_fallback_reason=None):
    """Which model was used, and why, in words that match the arm/stratum actually chosen."""
    ho = card.get("holdout", {})
    c = lambda a: ho.get(a, {}).get("c_index", float("nan"))
    if arm == "molecular":
        return ("no age was supplied, so the expression-only model was used; it is weaker (hold-out "
                "C-index %.3f vs %.3f for the clinical+molecular model)" % (c("molecular"), c("deployed_no_tx")))
    given = [k for k in ("age", "eln", "wbc", "blasts_bm", "blasts_pb", "sex", "induction")
             if clinical and clinical.get(k) not in (None, "")]
    missing = [k for k in ("eln", "wbc", "blasts_bm", "blasts_pb") if k not in given]
    if strat is not None:
        s_cv = strat.get("cv_c_index")
        s_ho = strat.get("holdout_c_index")
        acc_txt = ("CV C-index %.3f" % s_cv if s_cv is not None else "CV n/a") + (
            ", hold-out %.3f" % s_ho if s_ho is not None else "")
        note = ("the %s-induction stratum model was used (n=%s train, %s); supplied: %s"
                % (strat["name"], strat.get("n_train", "?"), acc_txt, ", ".join(given) or "none"))
    elif stratum_fallback_reason:
        note = ("the pooled %s model was used as fallback (pooled hold-out C-index %.3f; %s); supplied: %s"
                % (arm, c(arm), stratum_fallback_reason, ", ".join(given) or "none"))
    else:
        note = "the %s model was used (expression + clinical, hold-out C-index %.3f); supplied: %s" % (
            arm, c(arm), ", ".join(given) or "none")
    if missing:
        if "eln" in missing:
            note += ("; ELN risk was NOT supplied (defaulted to Intermediate ordinal 1.0 — full-covariate "
                     "hold-out C-index assumes ELN is known); other omitted fields filled with training medians: %s"
                     % (", ".join(m for m in missing if m != "eln") or "none"))
        else:
            note += "; not supplied, filled the way training filled missing values: %s" % ", ".join(missing)
    return note


# Canonical primary variant when ONLY a bare gene symbol (e.g. "FLT3") is supplied without a variant suffix.
# Never broadcast 1.0 simultaneously to mutually exclusive alleles (e.g. IDH2_R140 + IDH2_R172 or FLT3_ITD + FLT3_TKD).
_PRIMARY_VARIANT_BY_GENE = {
    "FLT3": "FLT3_ITD",
    "NPM1": "NPM1_exon12_frameshift",
    "DNMT3A": "DNMT3A_R882",
    "IDH2": "IDH2_R140",
    "IDH1": "IDH1_R132",
    "CEBPA": "CEBPA_bZIP",
    "TP53": "TP53_hotspot_DBD",
    "KIT": "KIT_D816",
    "NRAS": "NRAS_G12",
    "KRAS": "KRAS_G12",
    "RUNX1": "RUNX1_LOF",
    "WT1": "WT1_LOF",
    "SF3B1": "SF3B1_K700",
    "U2AF1": "U2AF1_S34",
}


def _blocks_for(bundle, z_row, mutations=None, clinical=None,
                fs_override=None, mut_columns=None, age_knots=None, clin_medians=None):
    """Build the feature blocks for ONE patient from an already-z-scored expression row."""
    from amlmm.survival import data as SD
    import pandas as pd
    fs = fs_override if fs_override is not None else bundle["feature_space"]
    P = fs.pca.transform(z_row[:, fs.sel])
    S, _ = fs._state_block(z_row)
    cols = mut_columns if mut_columns is not None else (bundle.get("mut_columns") or [])
    M = None
    if cols:
        M = np.zeros((1, len(cols)))
        drivers = cols[:-1]
        if mutations:
            mut_upper = {str(k).upper(): float(v) for k, v in mutations.items()
                         if k != "__observed__" and isinstance(v, (int, float))}
            # Track genes that already have an explicit variant-level entry so bare gene symbols never overwrite
            explicit_genes = {k.split("_", 1)[0] for k, v in mut_upper.items() if "_" in k and v >= 0.5}
            hit = 0
            for j, name in enumerate(drivers):
                v = mutations.get(name)
                if not isinstance(v, (int, float)):
                    nu = str(name).upper()
                    v = mut_upper.get(nu)
                    if v is None and "_" in nu:
                        gene_prefix = nu.split("_", 1)[0]
                        if (gene_prefix not in explicit_genes
                                and gene_prefix in mut_upper and mut_upper[gene_prefix] >= 0.99):
                            # Map bare sequenced gene ONLY to its single primary variant (never mutually exclusive alleles)
                            canon = _PRIMARY_VARIANT_BY_GENE.get(gene_prefix, "").upper()
                            if nu == canon:
                                v = mut_upper[gene_prefix]
                    elif v is None and "_" not in nu:
                        # Map variant-specific token (e.g. SRSF2_P95) back to whole-gene model column (SRSF2) (Round 5 C5)
                        prefix_matches = [val for mk, val in mut_upper.items() if mk.startswith(nu + "_")]
                        if prefix_matches:
                            v = max(prefix_matches)
                if isinstance(v, (int, float)):
                    M[0, j] = float(v); hit += 1
            M[0, -1] = 1.0 - hit / max(1, len(drivers))
        else:
            M[0, -1] = 1.0
    out = {"rna": P, "state": S}
    if M is not None:
        out["mut"] = M
    if clinical:
        # Keep disease-origin flags 100% consistent with COMPASS (never silently force isDenovo=True
        # for relapsed/secondary AML when --disease-stage was omitted; fixes Round 5 H3).
        cl = pd.DataFrame([{"ageAtDiagnosis": clinical.get("age"),
                            "ELN2017": clinical.get("eln"),
                            "consensus_sex": clinical.get("sex"),
                            "%.Blasts.in.BM": clinical.get("blasts_bm"),
                            "%.Blasts.in.PB": clinical.get("blasts_pb"),
                            "wbcCount": clinical.get("wbc"),
                            "isRelapse": clinical.get("is_relapse"),
                            "isDenovo": clinical.get("is_denovo"),
                            "isTransformed": clinical.get("is_transformed"),
                            "priorMDS": clinical.get("prior_mds")}])
        fill = clin_medians or bundle.get("clin_medians") or CLIN_MEDIANS
        out["clin"], _ = SD.clinical_block(cl, fill)
        out["age_eln"], _ = SD.age_eln_block(cl, fill)
        age = out["age_eln"][:, [0]]
        # Clamp cubic age spline input to [0, 85] (within BeatAML support) so the negative outer
        # cubic knot coefficient NEVER inverts survival risk past age 88 (Round 7 C1 fix);
        # linear age in `clin` preserves strictly monotone increasing risk through age 120.
        age_s = np.clip(age, 0.0, 85.0)
        kn = age_knots or bundle.get("age_knots") or [45.0, 60.0, 71.0]
        out["age_spline"] = np.hstack([age_s] + [np.clip(age_s - q, 0, None) ** 3 for q in kn])
        ty = str(clinical.get("induction") or "").strip().lower()
        is_int = bool(ty) and ("chemo" in ty or "intensive" in ty) and ("non" not in ty)
        is_nonint = bool(ty) and any(tok in ty for tok in ("palliat", "non", "hma", "ven", "ldac", "low", "aza", "decitab"))
        # Clean 2-col documented frontline treatment intent (never an untreated/early-death NaN column!)
        dep_m = (bundle.get("models") or {}).get("deployed")
        tx_m = (getattr(dep_m, "models", {}) or {}).get("txbase") if dep_m is not None else None
        tx_dim = len(getattr(tx_m, "mu", [0, 0])) if tx_m is not None else 2
        if tx_dim == 3:
            out["txbase"] = np.array([[float(is_int), float(is_nonint), 0.0]])
        else:
            out["txbase"] = np.array([[float(is_int), float(is_nonint)]])
    return out


_TCGA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "deliverables", "validation_tcga_laml.json")
_AMLCG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                      "deliverables", "validation_amlcg.json")


def _amlcg_validation(arm):
    """The same arm on AMLCG (246 adults, GEO GSE146173), a second cohort the model was never fitted on, scored one patient at a time against the frozen BeatAML
    reference (scripts/accuracy_audit/exp33_amlcg_survival.py). An absent file, or an arm that was not measured there, gives None, never a made-up number."""
    try:
        with open(_AMLCG, encoding="utf-8") as f:
            v = json.load(f)
        s = v["survival"]; a = (s.get("arms") or {}).get(arm); base = (s.get("arms") or {}).get("age_eln")
        if not a or a.get("c_index") is None:
            return None
        g = (s.get("gain_over_age_eln") or {}).get(arm) or {}
        return {"cohort": v["cohort"]["name"], "n": s["n"], "deaths": s["deaths"], "c_index": a["c_index"], "c_index_ci95": a.get("ci95"),
                "age_eln_c_index": base.get("c_index") if base else None,
                "gain_over_age_eln": g.get("delta_c"), "gain_over_age_eln_ci95": g.get("ci95")}
    except Exception:
        return None


def _external_validation(arm):
    """What the SAME arm scored on a cohort the model was never fitted on.

    A hold-out C-index says the model did not memorise these patients. It does not say the model did not
    memorise this *cohort*, and a report that quotes only the internal number invites exactly that
    over-reading. Carrying the TCGA-LAML transfer next to it makes the generalisation gap visible on the
    patient's own report instead of living in a methods file nobody opens. Absent file -> absent key,
    never a fabricated number.
    """
    try:
        with open(_TCGA, encoding="utf-8") as f:
            v = json.load(f)
        a = (v.get("arms") or {}).get(arm)
        if not a or a.get("c_index") is None:
            return None
        g = (v.get("gain_over_age_eln") or {}).get(arm) or {}
        n1_a = (v.get("true_n1_zero_refit_arms") or {}).get(arm) or {}
        n1_g = (v.get("true_n1_zero_refit_gain_over_age_eln") or {}).get(arm) or {}
        n1_p1 = n1_g.get("p_one_sided")
        n1_p2 = round(min(1.0, 2.0 * float(n1_p1)), 4) if isinstance(n1_p1, (int, float)) else None
        res = {"cohort": v.get("cohort"), "n": v.get("n"), "deaths": v.get("deaths"),
                "c_index": a.get("c_index"), "c_index_ci95": a.get("c_index_ci95"),
                "auc_2y": a.get("auc_2y"),
                "auc_5y": a.get("auc_5y"),
                "gain_over_age_cytogenetics": g.get("delta_c"),
                "gain_over_age_cytogenetics_ci95": g.get("ci95"),
                "gain_over_age_cytogenetics_p_one_sided": g.get("p_one_sided"),
                "normalization_regime": "cohort_z_matched_transductive",
                "true_n1_zero_refit_c_index": n1_a.get("c_index"),
                "true_n1_zero_refit_ci95": n1_g.get("ci95"),
                "true_n1_zero_refit_delta_c": n1_g.get("delta_c"),
                "true_n1_zero_refit_p_one_sided": n1_p1,
                "true_n1_zero_refit_p_two_sided": n1_p2,
                "note": ("TCGA-LAML external validation (n=142, CALGB cytogenetics baseline): "
                         "transductive cohort-z gain over Age+Cyto is non-significant; true n=1 frozen "
                         "BeatAML ref ΔC 95% CI crosses zero (two-sided p > 0.05) and Age+Cyto 5y AUC "
                         "(0.890) exceeds the molecular+clinical model (0.870).")}
        res["amlcg"] = _amlcg_validation(arm)
        return res
    except Exception:
        return None


def _rmst(surv_t, surv_S, horizon):
    """Restricted mean survival time: the area under the survival curve up to `horizon`.

    Preferred over the median because it is DEFINED even when the curve never reaches 0.5 — the
    low-risk group's median was previously reported as 6.9 years, extrapolated past the end of
    follow-up. RMST says "on average, this many of the next N years survived", which is both
    well-defined and easier to act on.
    """
    import numpy as _np
    g = _np.concatenate([[0.0], surv_t[surv_t <= horizon], [horizon]])
    s = _np.concatenate([[1.0], surv_S[surv_t <= horizon],
                         [_np.interp(horizon, surv_t, surv_S, left=1.0,
                                     right=surv_S[-1] if len(surv_S) else 1.0)]])
    return float(_np.sum(_np.diff(g) * s[:-1]))


def _pick_arm(bundle, blocks, clinical):
    """The best leak-free arm whose inputs are actually present.

    Primary pooled arm is `deployed_no_tx` (zero treatment-missingness / early-death confounding).
    When `--induction` is supplied, `_pick_stratum()` selects the dedicated clean treatment stratum."""
    have_clin = bool(clinical) and clinical.get("age") is not None
    order = ("deployed_no_tx", "full", "molecular") if have_clin else ("molecular",)
    for arm in order:
        if arm in bundle["models"] and all(b in blocks for b in bundle["arm_blocks"][arm]):
            return arm
    return next(iter(bundle["models"]))


def _pick_stratum(bundle, clinical):
    """Which treatment stratum this patient belongs to, plus an explicit fallback reason if a
    requested stratum failed the quality gate (never silently pretend no induction was supplied)."""
    strata = bundle.get("strata") or {}
    if not strata or not clinical:
        return None, None
    ty = str(clinical.get("induction") or "").strip().lower()
    if not ty:
        return None, None
    if ("chemo" in ty or "intensive" in ty) and "non" not in ty:
        name = "intensive"
    elif any(tok in ty for tok in ("non", "palliat", "hma", "ven", "ldac", "low", "aza", "decitab")):
        name = "non_intensive"
    else:
        return None, None
    if name not in strata:
        return None, f"no dedicated '{name}' stratum in bundle; using pooled model"
    st = strata[name]
    # Quality gate: never deploy a small-n treatment stratum whose honest within-stratum CV C-index
    # is below 0.58 (e.g. BeatAML documented non-intensive n=80 has CV C=0.44 -> fall back to pooled model).
    if st.get("cv_c_index") is not None and float(st["cv_c_index"]) < 0.58:
        reason = (
            f"dedicated {name} stratum declined by quality gate (BeatAML CV C-index {float(st['cv_c_index']):.3f} < 0.58; "
            f"verified non-intensive OS C-index is 0.506 on BeatAML hold-out, 0.510 on FIMM, 0.514 on 32266596, "
            f"and 0.538 3-cohort LOCO — treat pooled prognostic risk with caution for non-intensive patients)"
        )
        return None, reason
    return {"name": name, "model": st["model"], "arm": st.get("arm") or "deployed_no_tx",
            "feature_space": st.get("feature_space"),
            "mut_columns": st.get("mut_columns"), "age_knots": st.get("age_knots"),
            "clin_medians": st.get("clin_medians"),
            "risk_ref": st["risk_ref"], "risk_ref_sc": st.get("risk_ref_sc"),
            "cv_c_index": st.get("cv_c_index"), "holdout_c_index": st.get("holdout_c_index"),
            "n_train": st.get("n_train"), "events_train": st.get("events_train")}, None


def run_for_expression(z_row, mutations=None, clinical=None, cohort="beataml",
                       n_genes_matched=None, specimen_class=None, expr_series=None):
    """z_row: (1 x genes) expression, z-scored against the reference named by `cohort`
    ("beataml" for a bulk specimen, "sc" for a single-cell bulk-equivalent)."""
    if not available():
        return {"available": False, "reason": "survival_model.pkl not built (run train_survival_model.py)"}
    b = _load()
    card = b["card"]
    ngen = len(b["feature_space"].genes)
    if n_genes_matched is not None and n_genes_matched < MIN_GENE_FRACTION * ngen:
        return {"available": False,
                "reason": ("only %d of the model's %d genes matched this sample (%.0f%%, floor %.0f%%) — "
                           "most likely a gene-identifier mismatch. Refusing to report a prognosis from "
                           "a mostly-empty expression vector."
                           % (n_genes_matched, ngen, 100 * n_genes_matched / ngen,
                              100 * MIN_GENE_FRACTION))}
    if not np.isfinite(z_row).all() or float(np.nanstd(z_row)) < 1e-9:
        return {"available": False, "reason": "the expression vector is empty or constant"}
    if str(specimen_class).lower() == "control":
        return {"available": False,
                "reason": ("the control gate called this specimen healthy; the survival model is fitted "
                           "on AML patients and does not apply to a non-leukaemic sample")}
    blocks = _blocks_for(b, z_row, mutations, clinical)
    arm = _pick_arm(b, blocks, clinical)
    m = b["models"][arm]
    names = b["arm_blocks"][arm]

    # Treatment stratum: when induction is supplied, use the stratum's OWN FeatureSpace, mut_columns,
    # age_knots, and clin_medians (previously discarded, causing mismatched PCA axes).
    strat, strat_fallback = (_pick_stratum(b, clinical) if arm in ("deployed", "deployed_no_tx") else (None, None))
    if strat is not None:
        s_fs = strat.get("feature_space")
        if s_fs is not None and expr_series is not None:
            z_strat, _ = align_and_z(b, expr_series, cohort=cohort, fs_override=s_fs)
            s_blocks = _blocks_for(b, z_strat, mutations, clinical,
                                   fs_override=s_fs, mut_columns=strat.get("mut_columns"),
                                   age_knots=strat.get("age_knots"), clin_medians=strat.get("clin_medians"))
            s_names = b["arm_blocks"].get(strat["arm"], names)
            if all(k in s_blocks for k in s_names):
                m = strat["model"]
                names = s_names
                blocks = s_blocks
            else:
                strat = None
        elif s_fs is None:
            # Legacy bundle without persisted stratum FeatureSpace: do NOT score on mismatched PCA axes!
            strat = None
        else:
            # expr_series not provided (direct z_row call); only use stratum if FeatureSpace matches
            strat = None

    sub = {k: blocks[k] for k in names if k in blocks}
    if len(sub) != len(names):
        return {"available": False, "reason": "no arm could be fed with the data supplied"}

    raw = float((m.risk(sub) if hasattr(m, "stack_blocks") else m.risk(sub[names[0]]))[0])
    ref = strat["risk_ref"] if strat is not None else b["risk_ref"].get(arm)
    # Cohort-matched risk: ONLY quantile-remap the pure expression-only `molecular` arm onto
    # BeatAML's scale via `risk_ref_sc`. For clinical arms (`full`, `deployed_no_tx`, `deployed`,
    # and treatment strata), `risk_ref_sc` has no real patient ages (would be constant-age), which
    # violently clamps real young/old scRNA patients to the extremes! Under `rank_z` + `sc` reference,
    # the RNA/state blocks are already cohort-aligned and clinical covariates are natively on BeatAML's scale.
    ref_sc = ((b.get("risk_ref_sc") or {}).get(arm)
              if (cohort == "sc" and strat is None and arm == "molecular") else None)
    if ref_sc is not None and len(ref_sc) and ref is not None and len(ref):
        pct = float(np.searchsorted(ref_sc, raw, side="right") / len(ref_sc))
        risk = float(np.quantile(ref, min(max(pct, 1e-3), 1 - 1e-3)))
    else:
        risk = raw
        pct = None if ref is None else float(np.searchsorted(ref, risk, side="right") / len(ref))

    H = b["horizons"]
    # Evaluate survival probabilities, median OS, and RMST directly from calibrated `risk` on m._final
    # (never call m.survival(sub), which silently recomputes uncalibrated raw sc risk!).
    risk_arr = np.array([[risk]], dtype=float)
    final_cox = getattr(m, "_final", None)
    if final_cox is not None:
        S = final_cox.survival(risk_arr, H)[0]
        med = final_cox.median_survival(risk_arr)[0]
        grid = np.linspace(0.05, max(H), 200)
        Sg = final_cox.survival(risk_arr, grid)[0]
    else:
        S = m.survival(sub, H)[0]
        med = m.median_survival(sub)[0]
        grid = np.linspace(0.05, max(H), 200)
        Sg = m.survival(sub, grid)[0]
    rmst_out = {"%gy" % h: round(_rmst(grid, Sg, h), 2) for h in H}

    tert = "intermediate"
    if ref is not None and len(ref):
        lo, hi = np.quantile(ref, [1 / 3, 2 / 3])
        tert = "low" if risk < lo else ("high" if risk >= hi else "intermediate")
    tv = card.get("_time") or {}
    # Never display uncensored-deaths-only p10-p90 spread when median survival is not reached
    # (>50% alive/censored), as deaths-only quantiles severely understate survival (Round 4 H3 fix).
    spread = (tv.get("individual_spread_within_risk_group") or {}).get(tert) if np.isfinite(med) else None

    ho = card["holdout"].get(arm, {})
    oof_a = (card.get("oof") or {}).get(arm, {})
    # Report the ACTIVE model's real metrics (stratum metrics when stratified, pooled metrics when pooled).
    active_cv_c = strat.get("cv_c_index") if strat is not None else oof_a.get("c_index")
    active_ho_c = strat.get("holdout_c_index") if strat is not None else ho.get("c_index")
    active_n_tr = strat.get("n_train") if strat is not None else (card["cohort"]["final_patients"] - card.get("holdout_patients", 0))
    active_ev_tr = strat.get("events_train") if strat is not None else (card["cohort"]["events"] - card.get("holdout_events", 0))
    return {
        "available": True, "arm": (f"stratum_{strat['name']}" if strat is not None else arm),
        "arm_note": _arm_note(arm, card, clinical, strat, stratum_fallback_reason=strat_fallback),
        "risk_score": round(risk, 4), "risk_score_raw": round(raw, 4), "cohort_reference": cohort,
        "genes_matched": n_genes_matched,
        "gene_coverage_warning": (None if (n_genes_matched is None
                                           or n_genes_matched >= WARN_GENE_FRACTION * ngen)
                                  else "only %.0f%% of the model's genes matched; the risk score drifts "
                                       "as coverage falls, so treat the risk group as approximate"
                                       % (100 * n_genes_matched / ngen)),
        "risk_percentile": None if pct is None else round(pct, 3),
        "risk_group": tert,
        "survival_probability": {"%gy" % h: round(float(s), 3) for h, s in zip(H, S)},
        "rmst_years": rmst_out,
        "rmst_note": ("restricted mean survival — the average number of the next N years survived by "
                      "comparable patients. Defined even when the median is never reached, which is "
                      "why it is reported ahead of the median."),
        "eln_supplied": bool(clinical and clinical.get("eln")),
        "median_survival_years": None if not np.isfinite(med) else round(float(med), 2),
        "median_survival_note": ("not reached inside the training follow-up — more than half of "
                                 "comparable patients were still alive" if not np.isfinite(med) else
                                 "a point estimate; see the spread below before quoting it"),
        "observed_spread_in_this_risk_group": spread,
        "model_accuracy": {"c_index_cv": active_cv_c,
                           "c_index_holdout": active_ho_c,
                           "auc_2y_holdout": None if strat is not None else ho.get("auc_2y"),
                           "c_index_gain_over_age_eln": None if strat is not None else (card["incremental"].get(arm) or {}).get("delta_c"),
                           "n_train": active_n_tr,
                           "events_train": active_ev_tr,
                           "n_cohort_total": card["cohort"]["final_patients"],
                           "external_validation": None if strat is not None else _external_validation(arm),
                           "treatment_stratum": (None if strat is None else {
                               "stratum": strat["name"], "n_train": strat["n_train"],
                               "events_train": strat["events_train"],
                               "cv_c_index": strat.get("cv_c_index"),
                               "holdout_c_index": strat.get("holdout_c_index"),
                               "why": ("fitted strictly within documented frontline %s patients (excluding "
                                       "untreated/early-death rows) with its own FeatureSpace." % strat["name"])}),
                           "stratum_note": (None if strat is not None else (
                                            strat_fallback if strat_fallback else (
                                                "induction type (%s) was supplied without age, so the expression-only "
                                                "molecular arm was used (dedicated treatment strata require age)"
                                                % clinical.get("induction")
                                                if (clinical and clinical.get("induction") and arm == "molecular") else
                                                "no induction type supplied, so the pooled leak-free model was used; "
                                                "supplying it selects a documented frontline treatment stratum")))},
        "caveat": ("Trained on BeatAML2 (bulk RNA, initial-diagnosis specimens). This is a prognostic "
                   "estimate from data available at diagnosis, not a statement about what will happen "
                   "to this patient, and it does not account for the treatment they go on to receive."),
        "assumes_aml": (
            None if str(specimen_class).lower() == "control" else (
                "the expression control gate called healthy marrow, but AML was explicitly confirmed "
                "(--force-aml or AML-defining genetic lesion); interpret prognosis in clinical context."
                if str(specimen_class).lower() == "forced_aml" else (
                    "the control gate placed this specimen in the indeterminate zone (could be "
                    "healthy marrow, remission, or low-blast AML) — verify AML diagnosis before "
                    "acting on this survival estimate."
                    if str(specimen_class).lower() == "indeterminate" else (
                        ("the %s control gate did not exclude AML (compatible with leukaemia), "
                         "though clinical diagnosis should still be confirmed."
                         % ("single-cell" if cohort == "sc" else "bulk biological"))
                        if specimen_class else
                        "no healthy-vs-diseased gate ran for this input, so "
                        "this number ASSUMES the sample is from an AML patient. Scored against a "
                        "healthy donor it will still return a risk percentile, and that percentile "
                        "will be meaningless."
                    )
                )
            )
        ),
    }



# --------------------------------------------------- pipeline entry points ----
def _mut_probs(mut_preds, observed):
    """The mutation caller's output as {category: calibrated_probability}, with observed genotypes
    pinned to 1. Never passes raw uniform [0,1] cohort percentiles (mean 0.50) into Cox `mut`."""
    out = {}
    for x in (mut_preds or []):
        c = x.get("category") or x.get("mutation")
        if not c:
            continue
        conf = str(x.get("confidence") or "ok")
        cal_p = x.get("calibrated_probability")
        if cal_p is not None and not conf.startswith("abstain"):
            out[str(c)] = float(cal_p)
        elif x.get("call") == "present" and not conf.startswith("abstain"):
            out[str(c)] = 0.5
        else:
            out[str(c)] = 0.0
    for m in (observed or []):
        out[str(m)] = 1.0
    return out or None


def run_for_sample(expr_series, cohort="sc", mut_preds=None, observed=None, clinical=None,
                   specimen_class=None):
    """One gene-keyed expression vector (single-cell bulk-equivalent or bulk RNA) -> survival block."""
    if not available():
        return {"available": False, "reason": "survival_model.pkl not built"}
    b = _load()
    Z, n = align_and_z(b, expr_series, cohort=cohort)
    return run_for_expression(Z, mutations=_mut_probs(mut_preds, observed), clinical=clinical,
                              cohort=cohort, n_genes_matched=n, specimen_class=specimen_class,
                              expr_series=expr_series)


if __name__ == "__main__":
    import argparse, json
    ap = argparse.ArgumentParser(description="Run the survival layer on one atlas sample (smoke test).")
    ap.add_argument("--atlas-sample", default="CCHMC::1009_AfInv16_29M")
    ap.add_argument("--age", type=float)
    ap.add_argument("--eln", choices=["Favorable", "Intermediate", "Adverse"])
    a = ap.parse_args()
    import pandas as pd
    import predict_drugs as PD
    from amlmm.drug import statemodel as SM

    counts, _ = PD.atlas_sample(a.atlas_sample)
    lin = SM.cp10k(counts.values.sum(0, keepdims=True))[0]
    ser = pd.Series(lin, index=[str(c) for c in counts.columns])
    b = _load()
    Z, n = align_and_z(b, ser, cohort="sc")
    clin = {"age": a.age, "eln": a.eln} if a.age is not None else None
    print(json.dumps(run_for_expression(Z, clinical=clin, cohort="sc", n_genes_matched=n), indent=1))
