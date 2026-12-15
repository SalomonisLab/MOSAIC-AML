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
    """Keep the most confident `coverage` fraction; decline the rest with the reason stated."""
    if not scored or coverage is None or coverage >= 1.0:
        return scored, []
    rows = [(d, v.get("_confidence")) for d, v in scored.items()]
    rank = sorted([r for r in rows if r[1] is not None], key=lambda r: -r[1])
    keep_n = max(1, int(round(coverage * len(rank))))
    keep = {d for d, _ in rank[:keep_n]}
    exp = _expected_error_at(coverage)
    out, declined = {}, []
    for d, v in scored.items():
        if v.get("_confidence") is None or d in keep:
            v.pop("_confidence", None)
            out[d] = v
        else:
            declined.append({"inhibitor": d, "reason": (
                "declined to reach %.0f%% coverage: this call sits in the least-confident %.0f%% of the "
                "panel, where the measured error rate is materially higher"
                % (100 * coverage, 100 * (1 - coverage))),
                "confidence": round(float(v["_confidence"]), 4)})
    return out, declined


def _tier_accuracy(mod, drugs):
    """Held-out accuracy for the tier the report actually recommends from.

    The all-118 average understates the deployed use case: the product ranks within clinical tier and
    a clinician acts on the approved ones. Computed from the model's own metrics rather than hardcoded,
    so it stays correct across retraining.
    """
    oofm = getattr(mod, "oof_metrics", {}) or {}
    buckets = {}
    for d in drugs:
        a = (oofm.get(d) or {}).get("auroc")
        if a is None:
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
                              "definition": "clinical tier approved_AML or approved_other"}
    if allv:
        out["_all_modelled"] = {"n_drugs": len(allv), "mean_auroc": round(float(np.mean(allv)), 4)}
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
# Coverage the report is scored at. 0.50 is the measured knee: error 0.283 -> 0.167, AUROC
# 0.794 -> 0.880 on 18,919 held-out calls. Set to 1.0 to score every modelled agent.
DEFAULT_COVERAGE = 0.50
# Inhibitors whose replicate wells disagree too much for any model to be trusted (38 'unreliable' + 2 'unmeasurable' of 118;
# the unreliable tier's replicate reliability has median 0.03, max 0.15). They are listed as declined, not ranked. rank_unreliable=True
# restores the old behaviour.
NOT_RANKED_TIERS = ("unreliable", "unmeasurable")


def run(state_counts=None, n_cells=None, bulk=None, mutations=None, clinical=None,
        model_path=MODEL, top=10, prob_cut=0.5, coverage=DEFAULT_COVERAGE, rank_unreliable=False):
    with open(model_path, "rb") as f:
        mod = pickle.load(f)
    fs = mod.fs
    drugs = list(mod.drug_models)
    # The shared bundle holds the cohort expression matrices that Model C (mechanism) and the differentiation-axis
    # percentile are measured against. Without it (e.g. the desktop app, away from the cluster) both are skipped and
    # the report says so; Models A and B and the utility ranking do not need it.
    bundle = np.load(BUNDLE, allow_pickle=True) if os.path.exists(BUNDLE) else None

    # ---- the whole-sample expression vector, however it arrived ----
    if state_counts is not None:
        lin = SM.cp10k(state_counts.values.sum(0, keepdims=True))
        vec = pd.DataFrame(lin, index=["bulk"], columns=state_counts.columns)
    elif bulk is not None:
        vec = pd.DataFrame([bulk.values], index=["bulk"], columns=bulk.index)
    else:
        raise SystemExit("need --pseudobulk / --atlas-sample or --bulk")
    # Which cohort is this sample? Everything downstream -- the expression z-reference, the score
    # percentile reference, the mechanistic percentiles, the OOD distance -- must be matched to it.
    is_sc = state_counts is not None
    expr_ref = "sc" if (is_sc and "sc" in fs.ref) else "beataml"
    score_ref = "sc_sample" if (is_sc and "sc_sample" in (getattr(mod, "score_refs", {}) or {})) else "beataml"

    sr = SM.StateResponse(mod)
    Zb, n_shared = sr._z(vec, ref=expr_ref)

    # ---- Model A ----
    preds = mod.predict_patient(Zb, mut=None, meta=None, drugs=drugs, ref=score_ref)

    # ---- Model B ----
    state_result = None
    if is_sc:
        state_result = sr.predict(state_counts, n_cells, drugs=drugs, prob_cut=prob_cut)

    # ---- Model C ----
    mech_ref = None if bundle is None else (bundle["sc_X"].astype(float) if is_sc else bundle["ba_X"].astype(float))
    mech_model = None if mech_ref is None else MC.MechanismModel(fs.genes, mech_ref, sym2ens=mod.sym2ens)
    x_lin = np.zeros(len(fs.genes))
    gidx = {g: i for i, g in enumerate(fs.genes)}
    for g, v in zip(vec.columns, vec.values[0]):
        g = str(g); k = g if g in gidx else mod.sym2ens.get(g)
        if k in gidx:
            x_lin[gidx[k]] = v
    state_scores = None
    if state_result:
        tot = sum(s["fraction"] for s in state_result["states"]) or 1.0
        state_scores = {}
        for s in state_result["states"]:
            state_scores[s["group"]] = state_scores.get(s["group"], 0.0) + s["fraction"] / tot
    mech = {} if mech_model is None else {dr: mech_model.evaluate(dr, x_lin, mutations, state_scores) for dr in drugs}

    # ---- OOD + differentiation-state percentile, both against the MATCHED cohort ----
    nb = mod.neighbours(Zb, k=20, cohort=("sc" if is_sc else "beataml"))
    nnb = getattr(mod, "nn", None) or {}
    ood_ref = nnb.get("ood_ref_sc") if (is_sc and "ood_ref_sc" in nnb) else nnb.get("ood_ref")
    ood_dist = None if nb is None else nb["self_distance"]
    ood_q = None if (ood_ref is None or ood_dist is None) else float((ood_ref <= ood_dist).mean())
    Sb, snames = fs._state_block(Zb)
    axis = float(Sb[0, snames.index("axis_prim_minus_mature")])
    axis_q = None
    if mech_ref is not None:
        Sref, _ = fs._state_block(fs.z(mech_ref, expr_ref))
        axis_q = float((Sref[:, snames.index("axis_prim_minus_mature")] <= axis).mean())

    # ---- utility + agents ----
    oofm = getattr(mod, "oof_metrics", {}) or {}
    tiers = getattr(mod, "drug_tier", {}) or {}
    scored, abstained, per_ev = {}, [], {}
    resp_agent = AG.drug_response_agent(mod, preds, nb)
    resp_by_drug = {r["inhibitor"]: r for r in resp_agent["evidence"]["all"]}
    rel, rel_tier = getattr(mod, "reliability", {}) or {}, getattr(mod, "reliability_tier", {}) or {}
    for dr in drugs:
        p = preds[dr]
        if not rank_unreliable and rel_tier.get(dr) in NOT_RANKED_TIERS:
            # the ex-vivo measurement itself does not reproduce for this drug, so no prediction of it can be trusted
            r = rel.get(dr)
            abstained.append({"inhibitor": dr, "reason": "ex-vivo assay does not reproduce for this drug (replicate "
                              "reliability %s, tier %s): not ranked" % ("n/a" if r is None else "%.2f" % r, rel_tier[dr]),
                              "kind": "assay_not_reproducible"})
            continue
        sm_ = (state_result or {}).get("per_drug", {}).get(dr)
        s = U.score(dr, p.get("prob_sensitive"), (oofm.get(dr) or {}).get("auroc"), p.get("n_train"),
                    mech_evidence=mech.get(dr), state_metrics=sm_, clinical=clinical,
                    ood_distance=ood_dist, ood_reference=ood_ref,
                    assay_reliability=(getattr(mod, "reliability", {}) or {}).get(dr))
        s["assay_reliability"] = (getattr(mod, "reliability", {}) or {}).get(dr)
        s["assay_reliability_tier"] = (getattr(mod, "reliability_tier", {}) or {}).get(dr)
        ch = AG.skeptic_agent(mod, dr, p, mech.get(dr), sm_, state_result, ood_q,
                              tiers.get(dr), axis_q, curves=None)
        s["challenges"] = ch
        if s["components"]["uncertainty"] >= 0.75:
            abstained.append({"inhibitor": dr, "reason": "uncertainty %.2f above the abstention "
                                                         "threshold" % s["components"]["uncertainty"]})
            continue
        # confidence exactly as the published abstention curve defines it: |P(sensitive) - 0.5|
        pr = p.get("prob_sensitive")
        s["_confidence"] = None if pr is None else abs(float(pr) - 0.5)
        scored[dr] = s
        per_ev[dr] = {"response": resp_by_drug.get(dr), "state": sm_, "mechanism": mech.get(dr),
                      "challenges": ch}

    # ---- coverage-targeted abstention -------------------------------------------------------------
    # Measured on 18,919 held-out calls: withholding the least-confident half takes the error rate from
    # 0.283 to 0.167 and AUROC from 0.794 to 0.880. Before this, the uncertainty>=0.75 rule fired on a
    # median of ZERO drugs, so every report ranked all 118 agents including the ones the model cannot
    # separate. Declining to score a drug is more useful than scoring it badly.
    scored, low_conf = _apply_coverage(scored, coverage)
    for d in low_conf:
        per_ev.pop(d["inhibitor"], None)
    abstained.extend(low_conf)

    ranked = U.rank_by_tier(scored)
    agents = [resp_agent,
              AG.cell_state_agent(state_result),
              AG.mechanism_agent(mech),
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
            # What this report's own abstention buys, from the measured curve rather than an estimate.
            "coverage": {"target": coverage, "n_scored": len(scored), "n_declined": len(abstained),
                         "expected": _expected_error_at(coverage),
                         "note": ("the least-confident agents are declined rather than ranked badly; "
                                  "confidence is |P(sensitive) - 0.5|, the same measure the published "
                                  "abstention curve uses")},
            # Accuracy for the tier this report recommends FROM, not the all-118 average. The product
            # ranks within clinical tier, and the approved agents are both the ones a clinician can act
            # on and the ones the model predicts best.
            "accuracy_by_tier": _tier_accuracy(mod, drugs),
            "patient": {"genes_shared_with_model": int(n_shared),
                        "ood_distance": ood_dist, "ood_percentile": ood_q,
                        "differentiation_axis_percentile": None if axis_q is None else round(axis_q, 3),
                        "single_cell_states": None if state_result is None else len(state_result["states"])},
            "reference_bundle": ("present" if bundle is not None else
                                 "missing: mechanism evidence and the differentiation-axis percentile were not computed"),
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
              "| # | inhibitor | utility | P(sensitive) | model AUROC | blast cov. | LSC cov. | mech | challenges |",
              "|---|---|---|---|---|---|---|---|---|"]
        for i, r in enumerate(blk["ranked"][:10], 1):
            c = r["components"]
            L.append("| %d | %s | %.3f | %s | %s | %s | %s | %s | %d |"
                     % (i, r["inhibitor"], r["utility"],
                        _f(c["sensitivity"]), _f((rep["per_drug"].get(r["inhibitor"], {}).get("response") or {}).get("model_oof_auroc")),
                        _f(c["coverage_blast"]), _f(c["coverage_LSC_like"]), _f(c["mechanistic"]),
                        len(r.get("challenges") or [])))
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
