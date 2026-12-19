#!/usr/bin/env python3
"""COMPASS-AML patient entry point: expression in, tiered drug prioritisation out.

Runs the whole layer for one sample and writes a report:

  Model A   response prediction for every modelled inhibitor, calibrated and percentiled
  Model B   the same model re-applied per cell state (single-cell input only) -> coverage, escape
  Model C   mechanistic target/pathway evidence, computed independently of A
  utility   S_ij, with every penalty term itemised
  agents    the eight expert agents, all non-voting with respect to the anchored subtype call

Accepts either input the platform already produces:
  --pseudobulk  a (cell-state x gene) raw-count TSV, or an atlas sample name to pull from the h5ad
  --bulk        a single expression vector (TSV: gene <tab> value)

  python predict_drugs.py --atlas-sample "3v2::GSM3901485" -o runs/<id>/drug_report.json
"""
import os, sys, json, time, pickle, argparse, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd

from amlmm.drug import (data as D, model as M, statemodel as SM, mechanism as MC,
                        targets as TG, utility as U, agents as AG)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MODEL = os.path.join(HERE, "drug_response_model.pkl")
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
H5 = os.path.join(ROOT, "data", "RNA", "pseudobulk_counts_hashed.h5ad")
STATE_COL = "Hs-BM-titrated-reference-centroid"


# ------------------------------------------------------------------ input ----

ABSTENTION_CURVE = None


def _abstention_curve():
    """The measured coverage->error curve, so a report can state what its own abstention buys."""
    global ABSTENTION_CURVE
    if ABSTENTION_CURVE is None:
        try:
            v = json.load(open(os.path.join(ROOT, "deliverables", "drug_model_validation.json"),
                               encoding="utf-8"))
            ABSTENTION_CURVE = v.get("abstention") or []
        except Exception:
            ABSTENTION_CURVE = []
    return ABSTENTION_CURVE


def _expected_error_at(coverage):
    """Nearest measured point on the published curve, so the number quoted is measured not modelled."""
    c = _abstention_curve()
    if not c:
        return None
    best = min(c, key=lambda r: abs(r.get("coverage", 1.0) - coverage))
    return {"measured_at_coverage": best.get("coverage"), "error_rate": best.get("error_rate"),
            "auroc": best.get("auroc"), "n_calls_measured": best.get("n")}


def _apply_coverage(scored, coverage):
    """Keep the most confident `coverage` fraction WITHIN EACH CLINICAL TIER separately so
    FDA-approved AML drugs are never silently evicted by research tool compounds (Round 4 H2 fix).
    Declined calls are returned with explicit tier and confidence reasons."""
    if not scored or coverage is None or coverage >= 1.0:
        out = {}
        for d, v in (scored or {}).items():
            vc = dict(v); vc.pop("_confidence", None); out[d] = vc
        return out, []
    by_tier = {}
    for d, v in scored.items():
        try:
            ct = TG.get(d)["clinical_tier"]
        except Exception:
            ct = "unknown"
        by_tier.setdefault(str(ct), []).append((d, v))
    keep = set()
    for ct, items in by_tier.items():
        # Always retain all eligible drugs in the tiny FDA-approved AML tier (<=4 drugs); apply
        # confidence-coverage filtering strictly within each larger clinical tier.
        if ct == "approved_AML" or len(items) <= 4:
            keep.update(d for d, _ in items)
            continue
        rank = sorted([(d, v.get("_confidence")) for d, v in items if v.get("_confidence") is not None],
                      key=lambda r: -r[1])
        keep_n = max(1, int(round(coverage * len(rank))))
        keep.update(d for d, _ in rank[:keep_n])
    out, declined = {}, []
    for d, v in scored.items():
        if v.get("_confidence") is None or d in keep:
            vc = dict(v)
            vc.pop("_confidence", None)
            out[d] = vc
        else:
            declined.append({"inhibitor": d, "reason": (
                "declined to reach %.0f%% within-tier coverage: this call sits in the least-confident %.0f%% "
                "of its clinical tier, where measured error rate is higher"
                % (100 * coverage, 100 * (1 - coverage))),
                "confidence": round(float(v["_confidence"]), 4)})
    return out, declined


def _tier_accuracy(mod, drugs):
    """Held-out accuracy for the rankable drugs in each clinical tier (excluding hard-abstained
    ex-vivo/cross-assay discordant agents and below-floor drugs so reported accuracy matches the
    drugs actually eligible for ranking)."""
    oofm = getattr(mod, "oof_metrics", {}) or {}
    oof_inter = getattr(mod, "oof_interaction_metrics", {}) or {}
    buckets = {}
    for d in drugs:
        if d in EXVIVO_CLINICAL_DISCORDANT or d in CROSS_ASSAY_DISCORDANT:
            continue
        om = oofm.get(d) or {}
        im = oof_inter.get(d) or {}
        a = om.get("auroc")
        sp = om.get("spearman")
        ai = im.get("auroc")
        si = im.get("spearman")
        if a is None:
            continue
        if (a < MIN_OOF_AUROC) or (sp is not None and sp < MIN_OOF_SPEARMAN):
            continue
        if (ai is not None and ai < MIN_OOF_INTERACTION_AUROC) or (si is not None and si < MIN_OOF_INTERACTION_SPEARMAN):
            continue
        # the CLINICAL tier the report ranks within, not mod.drug_tier which records the data wave
        try:
            ct = TG.get(d)["clinical_tier"]
        except Exception:
            ct = "unknown"
        buckets.setdefault(str(ct), []).append(float(a))
    out = {k: {"n_drugs": len(v), "mean_auroc": round(float(np.mean(v)), 4)}
           for k, v in sorted(buckets.items())}
    act = [a for k, v in buckets.items() if k in ("approved_AML", "approved_other") for a in v]
    allv = [a for v in buckets.values() for a in v]
    if act:
        out["_actionable"] = {"n_drugs": len(act), "mean_auroc": round(float(np.mean(act)), 4),
                              "definition": "rankable drugs in clinical tier approved_AML or approved_other"}
    if allv:
        out["_all_rankable"] = {"n_drugs": len(allv), "mean_auroc": round(float(np.mean(allv)), 4)}
    return out


def atlas_sample(name):
    """Pull one atlas sample's (cell-state x gene) raw counts straight from the pseudobulk h5ad,
    reading only that sample's rows rather than materialising the 1 GB matrix."""
    import h5py
    from amlmm.drug.h5rows import obs_column, var_index, read_rows
    with h5py.File(H5, "r") as f:
        ds, sm = obs_column(f, "Dataset"), obs_column(f, "Sample")
        key = np.array(["%s::%s" % (a, b) for a, b in zip(ds, sm)])
        m = np.where(key == name)[0]
        if not len(m):
            raise SystemExit("sample %r not in the atlas (e.g. %s)" % (name, sorted(set(key))[:3]))
        st = obs_column(f, STATE_COL)[m]
        nc = np.asarray(obs_column(f, "n_cells"), dtype=float)[m]
        genes = var_index(f)
    _, X = read_rows(H5, m)
    counts = pd.DataFrame(X, index=st, columns=genes).groupby(level=0).sum()
    return counts, pd.Series(nc, index=st).groupby(level=0).sum()


# ------------------------------------------------------------------- run ----
# Coverage the report is scored at. Keeps the most decisive 50% of calls symmetrically by
# |predicted_percentile - 0.5| (retaining both strongly sensitive AND strongly resistant calls
# while abstaining on ambiguous mid-cohort calls). Set to 1.0 to score every modelled agent.
DEFAULT_COVERAGE = 0.50
# Ex-vivo predictive-skill floor: decline inhibitors whose OOF predictive skill is near chance
# (replacing the legacy family-correlation heuristic that falsely banned Dasatinib, 17-AAG,
# Panobinostat, and Idelalisib under an inaccurate "replicate reliability" label).
MIN_OOF_AUROC = 0.62
MIN_OOF_SPEARMAN = 0.08
MIN_OOF_INTERACTION_AUROC = 0.60
MIN_OOF_INTERACTION_SPEARMAN = 0.08
EXVIVO_CLINICAL_DISCORDANT = {"Cytarabine", "Azacytidine"}
# Cross-assay discordant inhibitors whose sign inverts across ex-vivo viability platforms
# (Panobinostat: MTS-based BeatAML/FIMM vs CTG-based Lee 2018 r = -0.566, n=30).
CROSS_ASSAY_DISCORDANT = {"Panobinostat"}


def _clinical_frame(clinical):
    """Map patient clinical dict onto BeatAML clinical schema for Model A's clin block."""
    if not clinical:
        return None
    # diseaseStageAtSpecimenCollection has the levels "Initial Diagnosis", "Relapse" and "Residual" in the model's
    # clinical block (features._CLIN_CAT); "Transformed" is NOT one of them, so it used to encode as all zeros.
    # Secondary AML has no stage level of its own: it is carried by isTransformed / priorMDS and, as the app has no
    # separate specimen-timepoint field, takes the stage most training specimens of that origin have.
    stage_str = None
    if clinical.get("is_relapse"):
        stage_str = "Relapse"
    elif clinical.get("is_transformed") or clinical.get("prior_mds"):
        stage_str = "Initial Diagnosis"
    elif clinical.get("is_denovo"):
        stage_str = "Initial Diagnosis"
    row = {
        "ageAtSpecimenAcquisition": clinical.get("age"),
        "%.Blasts.in.BM": clinical.get("blasts_bm"),
        "%.Blasts.in.PB": clinical.get("blasts_pb"),
        "wbcCount": clinical.get("wbc"),
        "consensus_sex": clinical.get("sex"),
        "ELN2017": clinical.get("eln"),
        "diseaseStageAtSpecimenCollection": stage_str,
        "isRelapse": "TRUE" if clinical.get("is_relapse") else None,
        "isDenovo": "TRUE" if clinical.get("is_denovo") else None,
        "isTransformed": "TRUE" if clinical.get("is_transformed") else None,
        "priorMDS": "y" if clinical.get("prior_mds") else None,
    }
    if all(v is None for v in row.values()):
        return None
    return pd.DataFrame([row])


def _clinical_encoding_notes(clinical):
    """Plain-language notes on how a supplied clinical value was fitted onto the model's training levels."""
    notes = []
    if clinical and not clinical.get("is_relapse") and (clinical.get("is_transformed") or clinical.get("prior_mds")):
        notes.append(
            "Disease stage 'secondary' (post-MDS / therapy-related) has no level of its own in the BeatAML2 training "
            "data (diseaseStageAtSpecimenCollection levels: Initial Diagnosis, Relapse, Residual). It is encoded with the "
            "isTransformed / priorMDS indicators and the stage 'Initial Diagnosis', which is where 87 of the 156 "
            "transformed training specimens sit (Residual 51, Remission 12, Relapse 6). This assumes the specimen is "
            "from diagnosis; use 'relapse' for a relapsed specimen.")
    return notes


_PRIMARY_VARIANT_BY_GENE = {
    "FLT3": "FLT3_ITD", "NPM1": "NPM1_exon12_frameshift", "DNMT3A": "DNMT3A_R882",
    "IDH2": "IDH2_R140", "IDH1": "IDH1_R132", "CEBPA": "CEBPA_bZIP",
    "TP53": "TP53_hotspot_DBD", "KIT": "KIT_D816", "NRAS": "NRAS_G12",
    "KRAS": "KRAS_G12", "RUNX1": "RUNX1_LOF", "WT1": "WT1_LOF",
    "SF3B1": "SF3B1_K700", "U2AF1": "U2AF1_S34",
}


def _mut_frame(mutations, mut_cols):
    """Map calibrated mutation probability dict onto Model A's mut_cols DataFrame,
    supporting exact variant names (FLT3_ITD) and mapping bare sequenced gene symbols
    ONLY to their single primary variant (never broadcasting 1.0 to mutually exclusive alleles)."""
    if not mutations or not mut_cols:
        return None
    mut_upper = {str(k).upper(): float(v) for k, v in mutations.items()
                 if k != "__observed__" and isinstance(v, (int, float))}
    explicit_genes = {k.split("_", 1)[0] for k, v in mut_upper.items() if "_" in k and v >= 0.5}
    row = {}
    for c in mut_cols:
        v = mutations.get(c)
        if not isinstance(v, (int, float)):
            cu = str(c).upper()
            v = mut_upper.get(cu)
            if v is None and "_" in cu:
                gp = cu.split("_", 1)[0]
                if gp not in explicit_genes and gp in mut_upper and mut_upper[gp] >= 0.99:
                    if cu == _PRIMARY_VARIANT_BY_GENE.get(gp, "").upper():
                        v = mut_upper[gp]
            elif v is None and "_" not in cu:
                # Map variant-specific token (e.g. SRSF2_P95) back to whole-gene model column (SRSF2) (Round 5 C5)
                prefix_matches = [val for mk, val in mut_upper.items() if mk.startswith(cu + "_")]
                if prefix_matches:
                    v = max(prefix_matches)
        row[c] = float(v) if isinstance(v, (int, float)) else 0.0
    return pd.DataFrame([row])


def run(state_counts=None, n_cells=None, bulk=None, mutations=None, clinical=None,
        model_path=MODEL, top=10, prob_cut=0.35, coverage=DEFAULT_COVERAGE, rank_unreliable=False):
    with open(model_path, "rb") as f:
        mod = pickle.load(f)
    fs = mod.fs
    drugs = list(mod.drug_models)
    bundle = np.load(BUNDLE, allow_pickle=True) if os.path.exists(BUNDLE) else None

    # ---- the whole-sample expression vector, however it arrived ----
    # When BOTH bulk (all-cell pseudobulk) and state_counts (>=20-cell states) are provided,
    # use the full all-cell bulk for Model A so <20-cell states are never dropped (Round 6 M2).
    if bulk is not None:
        vec = pd.DataFrame([bulk.values], index=["bulk"], columns=bulk.index)
    elif state_counts is not None:
        lin = SM.cp10k(state_counts.values.sum(0, keepdims=True))
        vec = pd.DataFrame(lin, index=["bulk"], columns=state_counts.columns)
    else:
        raise SystemExit("need --pseudobulk / --atlas-sample or --bulk")
    is_sc = state_counts is not None
    expr_ref = "sc" if (is_sc and "sc" in fs.ref) else "beataml"
    score_ref = "sc_sample" if (is_sc and "sc_sample" in (getattr(mod, "score_refs", {}) or {})) else "beataml"

    sr = SM.StateResponse(mod)
    Zb, n_shared = sr._z(vec, ref=expr_ref)

    # Refuse to emit 52 ranked drugs from a 0-gene-overlap or constant/all-zero upload (Round 6 H4 / Round 7 H8)
    min_genes = max(500, int(0.10 * len(fs.genes)))
    if int(n_shared) < min_genes:
        raise ValueError(
            "COMPASS-AML requires >=%d matched model genes (got %d/%d — check gene identifiers)"
            % (min_genes, int(n_shared), len(fs.genes))
        )
    v_arr = np.asarray(vec.values, dtype=np.float64)
    if not np.isfinite(v_arr).any() or float(np.nanstd(v_arr)) < 1e-12:
        raise ValueError("COMPASS-AML refused constant or all-zero expression input (zero variance across genes)")

    # Wire clinical metadata & calibrated mutation posteriors into Model A (previously hardcoded None).
    meta_df = _clinical_frame(clinical)
    mut_df = _mut_frame(mutations, getattr(fs, "mut_cols", None))

    # ---- Model A ----
    preds = mod.predict_patient(Zb, mut=mut_df, meta=meta_df, drugs=drugs, ref=score_ref)

    # ---- Model B ----
    state_result = None
    if is_sc:
        state_result = sr.predict(state_counts, n_cells, mut=mut_df, meta=meta_df, drugs=drugs, prob_cut=prob_cut)

    # ---- Model C (works offline via compact embedded mech_refs + state_refs when bundle_data.npz is absent) ----
    mech_refs = getattr(mod, "mech_refs", None) or {}
    state_refs = getattr(mod, "state_refs", None) or {}
    compact_ref = mech_refs.get(expr_ref) or mech_refs.get("beataml")
    sref = state_refs.get(expr_ref) or state_refs.get("beataml")
    mech_ref = None
    if compact_ref is not None:
        mech_model = MC.MechanismModel.from_compact(compact_ref, sym2ens=mod.sym2ens, state_scores_ref=sref)
        ref_source = "embedded"
    elif bundle is not None:
        mech_ref = bundle["sc_X"].astype(float) if is_sc else bundle["ba_X"].astype(float)
        mech_model = MC.MechanismModel(fs.genes, mech_ref, sym2ens=mod.sym2ens, state_scores_ref=sref)
        ref_source = "bundle"
    else:
        mech_model = None
        ref_source = "missing"

    if mech_model is not None:
        # Normalise to CP10k strictly over the 14,237 model genes (matching model.py:attach_mechanism_refs)
        # so bulk tables (20k-60k genes) and scRNA pseudobulk share the exact same CP10k denominator.
        fs_gidx = {str(g): i for i, g in enumerate(fs.genes)}
        x_model_genes = np.zeros(len(fs.genes), dtype=np.float64)
        for g, v in zip(vec.columns, vec.values[0]):
            gs = str(g).strip()
            k = gs if gs in fs_gidx else mod.sym2ens.get(gs)
            if k is None and gs.startswith("ENSG") and "." in gs:
                k = gs.split(".")[0] if gs.split(".")[0] in fs_gidx else None
            if k in fs_gidx and np.isfinite(v) and v > 0:
                x_model_genes[fs_gidx[k]] = float(v)
        v_model_cp10k = MC._cp10k_1d(x_model_genes)
        x_lin = np.zeros(len(mech_model.genes), dtype=np.float64)
        gidx = mech_model.gidx
        for ens_id, v_cp in zip(fs.genes, v_model_cp10k):
            if ens_id in gidx:
                x_lin[gidx[ens_id]] = v_cp
    else:
        x_lin = None
    Sb, snames = fs._state_block(Zb)
    # Use the same expression-derived state_monocytic signature as state_refs so bulk AND scRNA
    # evaluate monocytic differentiation resistance on an identical reference distribution.
    state_scores = {}
    if "state_monocytic" in snames:
        state_scores["monocytic"] = float(Sb[0, snames.index("state_monocytic")])
    mech = {} if mech_model is None else {
        dr: mech_model.evaluate(dr, x_lin, mutations, state_scores or None, already_cp10k=True)
        for dr in drugs
    }

    # ---- OOD + differentiation-state percentile, both against the MATCHED cohort ----
    nb = mod.neighbours(Zb, k=20, cohort=("sc" if is_sc else "beataml"))
    nnb = getattr(mod, "nn", None) or {}
    ood_ref = nnb.get("ood_ref_sc") if (is_sc and "ood_ref_sc" in nnb) else nnb.get("ood_ref")
    ood_dist = None if nb is None else nb["self_distance"]
    ood_q = None if (ood_ref is None or ood_dist is None) else float((ood_ref <= ood_dist).mean())
    axis = float(Sb[0, snames.index("axis_prim_minus_mature")])
    axis_q = None
    axis_refs = getattr(mod, "axis_refs", None) or {}
    aref = axis_refs.get(expr_ref) if expr_ref in axis_refs else axis_refs.get("beataml")
    if aref is not None and len(aref):
        axis_q = float((aref <= axis).mean())
    elif mech_ref is not None:
        Sref, _ = fs._state_block(fs.z(mech_ref, expr_ref))
        axis_q = float((Sref[:, snames.index("axis_prim_minus_mature")] <= axis).mean())

    # ---- utility + agents ----
    oofm = getattr(mod, "oof_metrics", {}) or {}
    oof_inter = getattr(mod, "oof_interaction_metrics", {}) or {}
    tiers = getattr(mod, "drug_tier", {}) or {}
    curve_rel = getattr(mod, "curve_reliance", None)
    scored, abstained, per_ev = {}, [], {}
    resp_agent = AG.drug_response_agent(mod, preds, nb)
    resp_by_drug = {r["inhibitor"]: r for r in resp_agent["evidence"]["all"]}
    rel, rel_tier = getattr(mod, "reliability", {}) or {}, getattr(mod, "reliability_tier", {}) or {}
    for dr in drugs:
        p = preds[dr]
        om = oofm.get(dr) or {}
        im = oof_inter.get(dr) or {}
        auc_oof = om.get("auroc")
        sp_oof = om.get("spearman")
        auc_int = im.get("auroc")
        sp_int = im.get("spearman")
        if not rank_unreliable:
            if dr in EXVIVO_CLINICAL_DISCORDANT:
                abstained.append({
                    "inhibitor": dr,
                    "reason": ("72-hour ex-vivo cell viability assay does not predict in-vivo clinical "
                               "remission for %s (measured BeatAML clinical CR AUROC <= 0.55); use the "
                               "Clinical Regimen Response layer instead of ex-vivo IC50." % dr),
                    "kind": "exvivo_clinical_discordant",
                })
                continue
            if dr in CROSS_ASSAY_DISCORDANT:
                abstained.append({
                    "inhibitor": dr,
                    "reason": ("Cross-assay viability discordance: %s predictions inverted on unseen "
                               "CellTiter-Glo validation (Lee et al. 2018 r = -0.566 vs MTS-trained BeatAML/FIMM); "
                               "quarantined until assay-harmonized." % dr),
                    "kind": "cross_assay_discordant",
                })
                continue
            weak_total = (auc_oof is not None and auc_oof < MIN_OOF_AUROC) or (sp_oof is not None and sp_oof < MIN_OOF_SPEARMAN)
            weak_inter = (auc_int is not None and auc_int < MIN_OOF_INTERACTION_AUROC) or (sp_int is not None and sp_int < MIN_OOF_INTERACTION_SPEARMAN)
            if weak_total or weak_inter:
                abstained.append({
                    "inhibitor": dr,
                    "reason": ("insufficient out-of-fold drug-specific predictive skill for this inhibitor "
                               "(OOF AUROC %s, Spearman %s%s): declined rather than ranked"
                               % ("n/a" if auc_oof is None else "%.2f" % auc_oof,
                                  "n/a" if sp_oof is None else "%.2f" % sp_oof,
                                  "" if auc_int is None else ", interaction AUROC %.2f" % auc_int)),
                    "kind": "weak_predictive_skill",
                })
                continue
        sm_ = (state_result or {}).get("per_drug", {}).get(dr)
        # Do not penalize high-performing unique-mechanism drugs (e.g. Dasatinib) for low family correlation
        s = U.score(dr, p.get("prob_sensitive"), auc_oof, p.get("n_train"),
                    mech_evidence=mech.get(dr), state_metrics=sm_, clinical=clinical,
                    ood_distance=ood_dist, ood_reference=ood_ref,
                    assay_reliability=None, percentile=p.get("percentile"), prob_cut=prob_cut)
        s["same_family_concordance"] = rel.get(dr)
        s["same_family_concordance_tier"] = rel_tier.get(dr)
        s["model_oof_auroc"] = auc_oof
        s["interaction_oof_auroc"] = auc_int
        s["contraindications"] = list((mech.get(dr) or {}).get("contraindications") or [])
        s["mechanistic_flags"] = int((mech.get(dr) or {}).get("resistance_flags") or 0)
        ch = AG.skeptic_agent(mod, dr, p, mech.get(dr), sm_, state_result, ood_q,
                              tiers.get(dr), axis_q, curves=None, curve_reliance=curve_rel)
        s["challenges"] = ch
        if s["components"]["uncertainty"] >= 0.75:
            abstained.append({"inhibitor": dr, "reason": "uncertainty %.2f above the abstention "
                                                         "threshold" % s["components"]["uncertainty"]})
            continue
        pct = p.get("percentile")
        pr = p.get("prob_sensitive")
        if pct is not None:
            s["_confidence"] = abs(float(pct) - 0.5)
        elif pr is not None:
            s["_confidence"] = abs(float(pr) - 0.20)
        else:
            s["_confidence"] = None
        scored[dr] = s
        per_ev[dr] = {"response": resp_by_drug.get(dr), "state": sm_, "mechanism": mech.get(dr),
                      "challenges": ch}

    # ---- coverage-targeted abstention -------------------------------------------------------------
    scored, low_conf = _apply_coverage(scored, coverage)
    for d in low_conf:
        per_ev.pop(d["inhibitor"], None)
    abstained.extend(low_conf)

    ranked = U.rank_by_tier(scored)
    agents = [resp_agent,
              AG.cell_state_agent(state_result),
              AG.mechanism_agent(mech),
              AG.pharmacology_agent(None, drugs, preds=preds, curve_reliance=curve_rel),
              AG.clinical_evidence_agent(drugs, clinical),
              AG.combination_agent(state_result, scored),
              AG.reporting_agent(ranked, per_ev, abstained,
                                 {"genes_shared_with_model": int(n_shared),
                                  "ood_percentile": None if ood_q is None else round(ood_q, 3),
                                  "differentiation_axis_percentile": None if axis_q is None else round(axis_q, 3),
                                  "nearest_beataml_specimens": None if nb is None else nb["specimens"][:10]},
                                 top_per_tier=top)]
    return {"generated": time.strftime("%Y-%m-%d %H:%M"),
            "model_version": M.DrugResponseModel.VERSION,
            "n_drugs_modelled": len(drugs), "n_drugs_reported": len(scored),
            "n_abstained": len(abstained),
            "coverage": {"target": coverage, "n_scored": len(scored), "n_declined": len(abstained),
                         "expected": _expected_error_at(coverage),
                         "expected_approved_aml_full_coverage": _expected_error_at(1.0),
                         "note": ("the least-confident agents within each large tier are declined rather than "
                                  "ranked badly; approved_AML (<=4 eligible drugs) is kept at 100% coverage so "
                                  "FDA-approved AML agents are not evicted by research compounds (see "
                                  "expected_approved_aml_full_coverage for 100%-coverage error rate).")},
            "accuracy_by_tier": _tier_accuracy(mod, drugs),
            "patient": {"genes_shared_with_model": int(n_shared),
                        "ood_distance": ood_dist, "ood_percentile": ood_q,
                        "differentiation_axis_percentile": None if axis_q is None else round(axis_q, 3),
                        "single_cell_states": None if state_result is None else len(state_result["states"]),
                        **({"clinical_encoding_notes": _clinical_encoding_notes(clinical)}
                           if _clinical_encoding_notes(clinical) else {})},
            "reference_bundle": ("present" if mech_model is not None else
                                 "missing: mechanism evidence and the differentiation-axis percentile were not computed"),
            "reference_source": ref_source,
            "model_b": (None if state_result is None else {
                "state_ref_calibrated": state_result.get("state_ref_calibrated"),
                "state_ref_status": state_result.get("state_ref_status"),
                "state_ref_warning": state_result.get("state_ref_warning"),
            }),
            "ranked": ranked, "abstained": abstained, "agents": agents,
            "per_drug": per_ev}


def markdown(rep, title="COMPASS-AML drug prioritisation"):
    L = ["# %s" % title, "",
         "*Predicted **ex-vivo** sensitivity from the BeatAML2 functional screen. This is a "
         "prioritisation for trial matching or laboratory validation, **not** a treatment "
         "recommendation.*", ""]
    p = rep["patient"]
    L += ["- inhibitors modelled: **%d**, reported %d, abstained %d"
          % (rep["n_drugs_modelled"], rep["n_drugs_reported"], rep["n_abstained"]),
          "- genes shared with the model: %d" % p["genes_shared_with_model"],
          "- distance from the BeatAML training distribution: %s percentile"
          % ("%.0fth" % (100 * p["ood_percentile"]) if p["ood_percentile"] is not None else "n/a"),
          "- differentiation axis (primitive - mature): %s percentile of BeatAML"
          % ("%.0fth" % (100 * p["differentiation_axis_percentile"]) if p["differentiation_axis_percentile"] is not None
             else "n/a (reference bundle not present)"),
          "- cell states scored: %s" % (p["single_cell_states"] or "bulk input, none"), ""]
    for tier, blk in rep["ranked"].items():
        if not blk["ranked"]:
            continue
        L += ["## %s  (%d considered)" % (blk["label"], blk["n"]), "",
              "| # | inhibitor | utility | P(sensitive) | model AUROC | blast cov. | LSC cov. | mech | challenges | contraindications |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        tier_contras = []
        for i, r in enumerate(blk["ranked"][:10], 1):
            c = r["components"]
            contras = r.get("contraindications") or []
            name_disp = ("%s **[CONTRAINDICATED]**" % r["inhibitor"]) if contras else r["inhibitor"]
            contra_cell = "; ".join(str(x) for x in contras) if contras else "—"
            if contras:
                tier_contras.append((r["inhibitor"], contra_cell))
            L.append("| %d | %s | %.3f | %s | %s | %s | %s | %s | %d | %s |"
                     % (i, name_disp, r["utility"],
                        _f(c["sensitivity"]), _f((rep["per_drug"].get(r["inhibitor"], {}).get("response") or {}).get("model_oof_auroc")),
                        _f(c["coverage_blast"]), _f(c["coverage_LSC_like"]), _f(c["mechanistic"]),
                        len(r.get("challenges") or []), contra_cell))
        if tier_contras:
            L.append("")
            for inh, msg in tier_contras:
                L.append("> **CONTRAINDICATION — %s:** %s" % (inh, msg))
        L.append("")
    comb = next((a for a in rep["agents"] if a["name"] == "combination"), None)
    if comb and comb["evidence"].get("pairs"):
        L += ["## Combination hypotheses (complementary cell-state coverage)", "",
              "*BeatAML2 measured single agents only; no synergy is claimed.*", "",
              "| pair | pathways | coverage A | coverage B | union | gain |", "|---|---|---|---|---|---|"]
        for c in comb["evidence"]["pairs"]:
            L.append("| %s + %s | %s / %s | %.2f | %.2f | %.2f | +%.2f |"
                     % (c["pair"][0], c["pair"][1], c["pathways"][0], c["pathways"][1],
                        c["coverage_a"], c["coverage_b"], c["coverage_union"], c["gain"]))
        L.append("")
    return "\n".join(L)


def _f(v):
    return "—" if v is None else ("%.3f" % v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--atlas-sample")
    ap.add_argument("--pseudobulk", help="(cell-state x gene) raw-count TSV")
    ap.add_argument("--bulk", help="two-column TSV: gene <tab> value")
    ap.add_argument("--mutations", help="JSON {category: probability}")
    ap.add_argument("--clinical", help="JSON {age:.., prior_lines:..}")
    ap.add_argument("--rank-unreliable", action="store_true",
                    help="also rank the 40 inhibitors whose ex-vivo assay does not reproduce (declined by default)")
    ap.add_argument("-o", "--out", default=os.path.join(ROOT, "deliverables", "drug_report_example.json"))
    a = ap.parse_args()

    sc = nc = bulk = None
    if a.atlas_sample:
        sc, nc = atlas_sample(a.atlas_sample)
    elif a.pseudobulk:
        sc = pd.read_csv(a.pseudobulk, sep="\t", index_col=0)
        nc = pd.Series(1000.0, index=sc.index)
    elif a.bulk:
        b = pd.read_csv(a.bulk, sep="\t", index_col=0)
        bulk = b.iloc[:, 0]
    mut = json.load(open(a.mutations)) if a.mutations else None
    clin = json.load(open(a.clinical)) if a.clinical else None

    rep = run(sc, nc, bulk, mut, clin, rank_unreliable=a.rank_unreliable)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(rep, open(a.out, "w"), indent=1, default=str)
    md = a.out.replace(".json", ".md")
    open(md, "w", encoding="utf-8").write(markdown(rep))
    print(markdown(rep))
    print("\nwrote %s + %s" % (a.out, md))


if __name__ == "__main__":
    main()
