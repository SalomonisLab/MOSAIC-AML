#!/usr/bin/env python3
"""Runtime inference for MOSAIC-AML's Bulk Fusion-Signature Caller & Bulk Healthy-Marrow Gate.

Loads:
  - `pipeline/bulk_fusion_caller.pkl` (460,961 bytes) — predicts canonical AML fusions & adverse karyotype
    (`t15_17` PML::RARA, `inv16` CBFB::MYH11, `t8_21` RUNX1::RUNX1T1, `kmt2a` KMT2Ar, `complex_or_del7`)
    purely from bulk RNA `rank_probit` transcriptional signatures. Always flagged as PREDICTED
    (requires confirmatory FISH / RT-PCR / karyotype).
  - `pipeline/bulk_control_gate.pkl` (380,102 bytes) — 3-zone cross-platform biological healthy-vs-AML
    control gate (`control` / `indeterminate` / `not_excluded`) for unsorted bulk bone marrow RNA.
"""
from __future__ import annotations

import json
import os
import pickle
import numpy as np
import pandas as pd
from scipy.special import expit, ndtri

HERE = os.path.dirname(os.path.abspath(__file__))
FUSION_PKL = os.path.join(HERE, "bulk_fusion_caller.pkl")
GATE_PKL = os.path.join(HERE, "bulk_control_gate.pkl")

_FUSION_META = {
    "t15_17": {"label": "PML::RARA (t(15;17) APL)", "test": "PML::RARA FISH / RT-PCR — SAME DAY",
               "urgent": True, "threshold": 0.45},
    "inv16": {"label": "CBFB::MYH11 (inv(16))", "test": "CBFB::MYH11 FISH / RT-PCR",
              "urgent": False, "threshold": 0.50},
    "t8_21": {"label": "RUNX1::RUNX1T1 (t(8;21))", "test": "RUNX1::RUNX1T1 FISH / RT-PCR",
              "urgent": False, "threshold": 0.50},
    "kmt2a": {"label": "KMT2A rearrangement (11q23)", "test": "KMT2A break-apart FISH / fusion RNA panel",
              "urgent": False, "threshold": 0.50},
    # "ceiling": the highest word the report may use for this signature. Complex karyotype / -7 / del(7q) (ELN 2022: three or more abnormalities
    # without a class-defining one, -7, del(7q)) is only partly visible in expression: scored by copies built without the cohort, rated "possible" or
    # more it found 17 of 19 TCGA-LAML adults (14 false alarms among 132) and 34 of 119 TARGET-AML children (34 among 1,365, each child counted once); rated "likely" it found
    # 15 of 19 and 2 of 119. It is never called and never rated above "possible"; its threshold is the 20% at which the report first rates it
    # (scripts/accuracy_audit, deliverables/ACCURACY_PLAN.md).
    "complex_or_del7": {"label": "Complex karyotype / -7 / del(7q)", "test": "Conventional karyotype + chr7 FISH",
                        "urgent": False, "threshold": 0.20, "ceiling": "possible"},
}


def _rank_probit_1d(vals: np.ndarray) -> np.ndarray:
    row = np.nan_to_num(np.asarray(vals, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    g = len(row)
    if g == 0:
        return np.zeros(0, dtype=np.float32)
    order = np.argsort(row, kind="mergesort")
    ranks = np.empty(g, dtype=np.float64)
    ranks[order] = (np.arange(g, dtype=np.float64) + 0.5) / float(g)
    zmask = (row == row[order[0]])
    if zmask.sum() > 1:
        ranks[zmask] = (0.5 * zmask.sum()) / float(g)
    return ndtri(np.clip(ranks, 1e-4, 1.0 - 1e-4)).astype(np.float32)


def _series_map(ser: pd.Series) -> dict[str, float]:
    out = {}
    for k, v in ser.items():
        ks = str(k).strip()
        try:
            fv = float(v)
            if np.isfinite(fv):
                out[ks] = fv
                if ks.startswith("ENSG") and "." in ks:
                    out.setdefault(ks.split(".")[0], fv)
                out.setdefault(ks.upper(), fv)
        except (TypeError, ValueError):
            pass
    return out


def predict_bulk_fusions(ser: pd.Series, model_path: str = FUSION_PKL) -> dict:
    """Predict canonical AML cytogenetic fusion signatures from a bulk expression Series."""
    if not os.path.exists(model_path):
        return {"available": False, "reason": "bulk_fusion_caller.pkl not built"}
    with open(model_path, "rb") as f:
        pkg = pickle.load(f)
    smap = _series_map(ser)
    genes_ens = pkg["genes_ens"]
    genes_sym = pkg["genes_sym"]
    vals = np.zeros(len(genes_ens), dtype=np.float64)
    present_mask = np.zeros(len(genes_ens), dtype=bool)
    matched = 0
    for i, (ge, gs) in enumerate(zip(genes_ens, genes_sym)):
        v = smap.get(gs)
        if v is None:
            v = smap.get(ge)
        if v is None:
            v = smap.get(str(gs).upper())
        if v is not None:
            vals[i] = v
            present_mask[i] = True
            matched += 1
    cov = matched / max(len(genes_ens), 1)
    if cov < 0.40:
        return {"available": False, "reason": f"low gene overlap for fusion caller ({cov:.0%}, need >=40%)"}
    if float(np.std(vals[present_mask])) < 1e-12:
        # an all-zero / constant table ranks to a flat profile and would still produce 'absent' calls with
        # calibrated probabilities that read like a negative result: refuse instead
        return {"available": False, "reason": "constant or all-zero expression matrix (zero variance across genes)"}
    # Rank strictly over matched genes so missing IDs never shift rank-probit or create fake eCNV deletions
    rp = np.zeros(len(genes_ens), dtype=np.float32)
    rp[present_mask] = _rank_probit_1d(vals[present_mask])

    # Support v2.0 positional chromosome-arm eCNV + orthogonal fusion contrasts (and stay backward-compatible with v1.0)
    arm_names = pkg.get("arm_names") or []
    arm_to_idx = pkg.get("arm_to_idx") or {}
    fusion_modules = pkg.get("fusion_modules") or {}
    sym_to_j = {str(s): j for j, s in enumerate(genes_sym)}

    def _extras_1d(rp_vec: np.ndarray, ref_med: np.ndarray) -> np.ndarray:
        dev = rp_vec - ref_med
        shift = float(np.mean(dev[present_mask])) if present_mask.any() else 0.0
        dev_c = np.where(present_mask, dev - shift, np.nan)
        arm_vals = []
        for arm in arm_names:
            v = float(np.nanmean(dev_c[arm_to_idx[arm]]))
            arm_vals.append(0.0 if not np.isfinite(v) else v)
        A_raw = np.asarray(arm_vals, dtype=np.float32)
        if len(A_raw) > 0:
            A = A_raw - float(np.median(A_raw))
            arm_lu = {arm: float(A[idx_a]) for idx_a, arm in enumerate(arm_names)}
            sA = np.sort(A)
            min_arm = float(sA[0])
            second_min = float(sA[1]) if len(sA) >= 2 else min_arm
            max_arm = float(sA[-1])
            aneu_l2 = float(np.sqrt(np.mean(A ** 2)))
            n_lost = float(np.sum(A < -0.18))
            n_gained = float(np.sum(A > 0.18))
            del7_sc = -(0.7 * arm_lu.get("chr7q", 0.0) + 0.3 * arm_lu.get("chr7p", 0.0))
            del5_sc = -arm_lu.get("chr5q", 0.0)
            del17p_sc = -arm_lu.get("chr17p", 0.0)
            ec_sum = np.asarray([
                min_arm, second_min, max_arm, aneu_l2, n_lost, n_gained,
                del7_sc, del5_sc, del17p_sc, arm_lu.get("chr8q", 0.0), arm_lu.get("chr11q", 0.0),
            ], dtype=np.float32)
        else:
            A = A_raw
            ec_sum = np.zeros(0, dtype=np.float32)
        mvals = {}
        mcols = []
        for mn, gs in fusion_modules.items():
            idxs = [sym_to_j[g] for g in gs if g in sym_to_j]
            v = float(np.mean(rp_vec[idxs])) if idxs else 0.0
            mvals[mn] = v
            mcols.append(v)
        M = np.asarray(mcols, dtype=np.float32)
        if mvals:
            C = np.asarray([
                mvals.get("apl_core", 0.0) - mvals.get("apl_neg", 0.0),
                mvals.get("kmt2a_pos", 0.0) - mvals.get("hoxb_npm1", 0.0),
                mvals.get("inv16_core", 0.0) - mvals.get("hoxb_npm1", 0.0),
                mvals.get("t821_core", 0.0) - mvals.get("hoxb_npm1", 0.0),
                mvals.get("evi1_mecom", 0.0) - mvals.get("tp53_complex", 0.0),
            ], dtype=np.float32)
        else:
            C = np.zeros(0, dtype=np.float32)
        return np.concatenate([A * 3.0, ec_sum * 4.0, M * 3.0, C * 4.0]).astype(np.float32)

    preds = []
    for cat, m in pkg["models"].items():
        if "ref_med" in m and (arm_names or fusion_modules):
            rp_c = rp.copy()
            rp_c[~present_mask] = m["ref_med"][~present_mask]
            x_full = np.concatenate([rp_c, _extras_1d(rp_c, m["ref_med"])])
            z = np.clip((x_full - m["mu"]) / m["sd"], -5.0, 5.0)
            z[:len(genes_ens)][~present_mask] = 0.0
        else:
            z = np.clip((rp - m["mu"]) / m["sd"], -5.0, 5.0)
            z[~present_mask] = 0.0
        dec = float(np.dot(z, m["coef"]) + m["intercept"])
        prob = float(expit(m["platt_a"] * dec + m["platt_b"]))
        pct = float(np.searchsorted(m["oof_sorted"], dec, side="right") / max(len(m["oof_sorted"]), 1))
        meta = _FUSION_META.get(cat, {"label": cat, "test": "Karyotype + FISH", "urgent": False, "threshold": 0.50})
        ceiling = meta.get("ceiling")
        called = prob >= meta["threshold"] and not ceiling        # a signature with a word ceiling is a lead, never a call
        preds.append({
            "fusion": cat,
            "label": meta["label"],
            "call": "present" if called else "absent",
            "calibrated_probability": round(prob, 4),
            "cohort_percentile": round(pct, 4),
            "cv_auroc": m.get("cv_auroc"),
            "external_fimm_auroc": (m.get("external_fimm") or {}).get("auroc"),
            "urgent_apl_screen": bool(called and meta["urgent"]),
            "word_ceiling": ceiling,
            "confirmatory_test": meta["test"],
            "source": "bulk_rna_fusion_signature (predicted — confirm by FISH/RT-PCR)",
        })
    preds.sort(key=lambda r: -(r["calibrated_probability"] or 0.0))
    return {
        "available": True,
        "version": pkg.get("version"),
        "gene_overlap": round(cov, 3),
        "predictions": preds,
        "called_fusions": [p["fusion"] for p in preds if p["call"] == "present"],
        "suspected_apl": any(p["urgent_apl_screen"] for p in preds),
        "note": pkg.get("note"),
    }


def _external_rnaseq():
    """What the check did on healthy and AML bone marrow it was never fitted on, from public RNA-seq cohorts (scripts/accuracy_audit/score_healthy.py, recorded in
    deliverables/validation_amlcg.json): the whole healthy marrows of two cohorts (the 8 CD34+ normal cell samples of a third are kept apart and are not counted as healthy marrow)
    and the AML samples of two. An absent file gives None."""
    try:
        with open(os.path.join(os.path.dirname(HERE), "deliverables", "validation_amlcg.json"), encoding="utf-8") as f:
            r = json.load(f)["healthy_vs_aml_check"]["rnaseq_marrow"]
        h, a, d = r["healthy_marrow"], r["aml_marrow"], r["non_aml_disease_marrow"]
        return {"n_healthy": h["n"], "healthy_control": h["control"], "healthy_indeterminate": h["indeterminate"], "healthy_not_excluded": h["not_excluded"],
                "n_aml": a["n"], "aml_not_excluded": a["not_excluded"], "aml_indeterminate": a["indeterminate"], "aml_control": a["control"],
                "n_cmml_mds": d["n"], "cmml_mds_control": d["control"],
                "healthy_cohorts": sorted(c for c, v in r["cohorts"].items() if "healthy" in v)}
    except Exception:
        return None


def score_bulk_control_gate(ser: pd.Series, model_path: str = GATE_PKL) -> dict:
    """3-zone biological healthy-vs-AML control gate for bulk RNA uploads."""
    if not os.path.exists(model_path):
        return {"available": False, "reason": "bulk_control_gate.pkl not built"}
    with open(model_path, "rb") as f:
        pkg = pickle.load(f)
    # Compute rank_probit over ALL genes supplied in the bulk profile (exact match to training!)
    # Also map ENSG IDs -> HGNC symbols via bulk_fusion_caller / clinical_response_model / bulk_mutation_predictor if needed.
    ens2sym = {}
    if any(str(g).startswith("ENSG") for g in ser.index):
        try:
            if os.path.exists(FUSION_PKL):
                with open(FUSION_PKL, "rb") as _f:
                    fp = pickle.load(_f)
                for ge, gs in zip(fp.get("genes_ens") or [], fp.get("genes_sym") or []):
                    if ge and gs:
                        ens2sym[str(ge).split(".")[0]] = str(gs)
            crm = os.path.join(HERE, "clinical_response_model.pkl")
            if os.path.exists(crm):
                import sys as _sys
                if HERE not in _sys.path:
                    _sys.path.insert(0, HERE)
                with open(crm, "rb") as _f:
                    cp = pickle.load(_f)
                for ge, gs in (cp.get("ens2sym") or {}).items():
                    ens2sym.setdefault(str(ge).split(".")[0], str(gs))
            bmp = os.path.join(HERE, "bulk_mutation_predictor.pkl")
            if os.path.exists(bmp):
                with open(bmp, "rb") as _f:
                    bp = pickle.load(_f)
                # BulkMutationPredictor exposes sym2ens (dict[sym -> ens]); invert it cleanly (Round 6 M8)
                s2e = getattr(bp, "sym2ens", None) or (bp.get("sym2ens") if isinstance(bp, dict) else None) or {}
                for gs, ge in s2e.items():
                    if ge and gs:
                        ens2sym.setdefault(str(ge).split(".")[0], str(gs))
        except Exception:
            pass
    # Restrict rank_probit strictly to the stored 14,237 protein-coding training gene universe
    # so 60k-row GENCODE uploads (with ~40k zero-count lncRNAs/pseudogenes) do NOT shift module
    # rank_probit scores upward by +0.8-1.2 SD relative to training (Round 4 C3 fix).
    u_ens = pkg.get("universe_ens") or []
    u_sym = pkg.get("universe_sym") or []
    if u_ens and u_sym and len(u_ens) == len(u_sym):
        val_by_key = {}
        for g, v in zip(ser.index, ser.values):
            gs = str(g).strip()
            fv = float(v) if np.isfinite(v) else 0.0
            val_by_key[gs] = fv
            # strip a version suffix from Ensembl IDs only: a symbol such as AC09.1 must not collide with AC09
            g0 = gs.split(".")[0] if gs.startswith("ENS") else gs
            val_by_key.setdefault(g0, fv)
            val_by_key.setdefault(gs.upper(), fv)
            if g0 in ens2sym:
                sym = ens2sym[g0]
                val_by_key.setdefault(sym, fv)
                val_by_key.setdefault(sym.upper(), fv)
        matched_syms, matched_vals = [], []
        for ge, gs in zip(u_ens, u_sym):
            val = val_by_key.get(ge)
            if val is None:
                val = val_by_key.get(gs)
            if val is None:
                val = val_by_key.get(gs.upper())
            if val is not None:
                matched_syms.append(gs)
                matched_vals.append(val)
        if len(matched_vals) >= 1000:
            mv_arr = np.asarray(matched_vals, dtype=np.float64)
            if not np.isfinite(mv_arr).any() or float(np.nanstd(mv_arr)) < 1e-12:
                return {"available": False, "reason": "constant or all-zero expression matrix (zero variance across genes)"}
            rp_sub = _rank_probit_1d(mv_arr)
            rp_map = {}
            for gs, rv in zip(matched_syms, rp_sub):
                fv = float(rv)
                rp_map[gs] = fv
                rp_map.setdefault(gs.upper(), fv)
        else:
            raw_arr = np.asarray(ser.values, dtype=np.float64)
            if not np.isfinite(raw_arr).any() or float(np.nanstd(raw_arr)) < 1e-12:
                return {"available": False, "reason": "constant or all-zero expression matrix (zero variance across genes)"}
            idx_names = [str(g).strip() for g in ser.index]
            rp_all = _rank_probit_1d(raw_arr)
            rp_map = {}
            for g, v in zip(idx_names, rp_all):
                fv = float(v)
                rp_map[g] = fv
                rp_map.setdefault(g.upper(), fv)
                g0 = g.split(".")[0]
                if g0 in ens2sym:
                    sym = ens2sym[g0]
                    rp_map.setdefault(sym, fv)
                    rp_map.setdefault(sym.upper(), fv)
    else:
        raw_arr = np.asarray(ser.values, dtype=np.float64)
        if not np.isfinite(raw_arr).any() or float(np.nanstd(raw_arr)) < 1e-12:
            return {"available": False, "reason": "constant or all-zero expression matrix (zero variance across genes)"}
        idx_names = [str(g).strip() for g in ser.index]
        rp_all = _rank_probit_1d(raw_arr)
        rp_map = {}
        for g, v in zip(idx_names, rp_all):
            fv = float(v)
            rp_map[g] = fv
            rp_map.setdefault(g.upper(), fv)
            g0 = g.split(".")[0]
            if g0 in ens2sym:
                sym = ens2sym[g0]
                rp_map.setdefault(sym, fv)
                rp_map.setdefault(sym.upper(), fv)

    bio_sigs = pkg["bio_sigs"]
    sig_names = pkg["sig_names"]
    means = {}
    matched_sigs = 0
    for k in sig_names:
        vals = [rp_map[g] for g in bio_sigs[k] if g in rp_map]
        if not vals:
            vals = [rp_map[g.upper()] for g in bio_sigs[k] if g.upper() in rp_map]
        if vals:
            matched_sigs += 1
            means[k] = float(np.mean(vals))
        else:
            means[k] = 0.0
    if matched_sigs < 8:
        return {"available": False, "reason": f"insufficient marrow signature genes ({matched_sigs}/{len(sig_names)})"}

    feats = [means[k] for k in sig_names] + [
        means["blast_prim"] - means["mature_neut"],
        means["lsc17_core"] - means["mature_neut"],
        means["myeloblast"] - means["sec_granule"],
        means["hox_leuk"] - means["mature_neut"],
        means["prolif"] - means["mature_t_nk"],
        max(means["blast_prim"], means["myeloblast"]) - max(means["mature_neut"], means["mature_eryth"]),
    ]
    x = np.asarray(feats, dtype=np.float32)
    z = np.clip((x - pkg["mu"]) / pkg["sd"], -5.0, 5.0)
    dec = float(np.dot(z, pkg["coef"]) + pkg["intercept"])
    p_aml = float(expit(pkg["platt_a"] * dec + pkg["platt_b"]))

    t_ctrl = float(pkg["t_control"])
    t_aml = float(pkg["t_aml"])
    if p_aml < t_ctrl:
        call = "control"
        note = "Bulk RNA biological marrow signature resembles healthy unsorted bone marrow rather than overt AML; verify specimen before interpreting AML models."
    elif p_aml < t_aml:
        call = "indeterminate"
        note = "Bulk RNA falls in the indeterminate zone (could be low-blast AML, remission, MDS, or healthy marrow); confirm diagnosis clinically."
    else:
        call = "not_excluded"
        note = "Bulk RNA biological signature is consistent with AML blast expansion (note: purified healthy CD34+ cells can also score high)."

    # Progenitor-sorted warning (high normal HSC/CD34 + low mature neutrophil + low myeloblast/HOX)
    hsc_hi = means.get("blast_prim", 0.0) > 1.2 and means.get("mature_neut", 0.0) < -0.2 and means.get("hox_leuk", 0.0) < 0.2
    prog_warn = (
        "This profile resembles CD34+/progenitor-enriched marrow (high primitive stemness, low mature neutrophils, "
        "low HOX/leukemic signature). Sorted healthy CD34+ cells cannot be reliably separated from AML blasts by "
        "this unsorted-marrow bulk gate — verify specimen sorting/diagnosis before interpreting AML models."
        if hsc_hi else None
    )
    cv_auc = pkg.get("cv_auroc")
    return {
        "available": True,
        "modality": "bulk_rna_bio_signatures",
        "call": call,
        "p_diseased": round(p_aml, 4),
        "thresholds": {"control_below": t_ctrl, "aml_above": t_aml},
        "cv_auc": cv_auc,
        "cv_auroc": cv_auc,
        "external_gse114868_auroc": (pkg.get("external_gse114868") or {}).get("auroc"),
        # The numbers a reader needs next to the AUROC: how many healthy marrows the gate called healthy, and how many
        # it called AML (GSE114868, 20 healthy marrows), and how it does on sorted healthy CD34+ cells (it does not).
        "external_gse114868_n_healthy": (pkg.get("external_gse114868") or {}).get("n_healthy"),
        "external_gse114868_healthy_specificity": (pkg.get("external_gse114868") or {}).get("healthy_spec_at_0.35"),
        "external_gse114868_false_aml_rate": (pkg.get("external_gse114868") or {}).get("healthy_false_aml_ge_0.65"),
        "external_fimm_auroc": (pkg.get("external_fimm") or {}).get("auroc"),
        "external_rnaseq": _external_rnaseq(),
        "progenitor_enriched_warning": prog_warn,
        "signatures": {k: round(v, 3) for k, v in means.items()},
        "interpretation": note,
        "note": note,
    }
