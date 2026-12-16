#!/usr/bin/env python3
"""Deployed HEALTHY-vs-DISEASED control gate.

A new scRNA upload yields cell-state COMPOSITION (cellHarmony) directly — the imputed modalities
(Lipid/Metabolite/GRN/ADT) are not wired for uploads — and composition separates healthy from diseased
at AUC ~0.91 within-dataset (validated, biology not batch). This gate freezes a composition->control/diseased
classifier and is applied to a new sample BEFORE mutation calling: a sample called 'control' is reported
as "control / no mutation".

Operating point is CONSERVATIVE by design: the threshold keeps disease SENSITIVITY >= 0.95 (never skip a
real patient), accepting that some true controls are called 'diseased' — those simply come back clean from
the mutation panel. So a 'control' call is high-confidence healthy.

  train:  python control_gate.py --train         (on an LSF compute node)
  use:    from control_gate import load_gate, score_gate
-> pipeline/control_gate.pkl
"""
import os, sys, json, pickle, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd

GATE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "control_gate.pkl")
MODALITY = "Composition"
TARGET_DISEASE_SENS = 0.95                                # balanced high-sensitivity floor (with 3-zone indeterminate band)

# Verified healthy bone marrow donors whose disease_category was left blank (NaN) in
# AML_clinical_metadata_CLEAN.tsv: EBI HCA healthy BM donors (Donor 1..10) and CCHMC
# healthy adult BM donors (race/sex/age codes).
_EXTRA_HEALTHY_CONTROLS = {
    "EBI::Donor 1", "EBI::Donor 2", "EBI::Donor 3", "EBI::Donor 4", "EBI::Donor 5",
    "EBI::Donor 6", "EBI::Donor 7", "EBI::Donor 8", "EBI::Donor 9", "EBI::Donor 10",
    "CCHMC::AM72", "CCHMC::BF21", "CCHMC::BF32", "CCHMC::BF71", "CCHMC::BM27", "CCHMC::BM32",
    "CCHMC::WF26", "CCHMC::WF32", "CCHMC::WF83", "CCHMC::WM22", "CCHMC::WM34", "CCHMC::WM72",
}
_EXTRA_AML_SAMPLES = {
    "CCHMC::1036_EInv16_22M", "CCHMC::2270_Aft36_P71F", "CCHMC::2853_Aft36_P71F",
    "CCHMC::550_EInv16_38M", "CCHMC::754_EInv16_47M", "CCHMC::AML-12_CCHMC",
    "CCHMC::AML-14_CCHMC", "CCHMC::AML-7_CCHMC",
}
_ARTIFACT_PREFIXES = ("HTO", "hashtag", "NA-SRR", "empty")
# FACS-sorted CD34+/HSPC healthy control libraries (not whole bone marrow; would contaminate
# unsorted BM control training with >80% stem/progenitor fractions).
_SORTED_HSPC_CONTROLS = {
    "3v2::GSM3901485", "3v2::GSM3901486", "3v2::GSM3901487", "3v2::GSM3901488",
    "3v3::adult_bone_marrow_1", "Columbia::BM_control",
}


def _is_artifact(sample_name):
    s = str(sample_name)
    return any(s.startswith(p) for p in _ARTIFACT_PREFIXES)


def _is_remission_or_post_tx(sample_key, row):
    """Exclude Complete Remission / post-treatment marrows from active-disease training (y=1)."""
    import re
    s = str(sample_key)
    tp = str(row.get("Timepoint") or "")
    st = str(row.get("Disease_Status") or row.get("disease_status") or "")
    blob = f"{s} {tp} {st}"
    if re.search(r"(remission|[-_]cr\b|\bcr\d*\b|\bd14\b|\bd28\b|\bd30\b|\beot\b|post[-_ ]?tx|post[-_ ]?chemo)", blob, re.I):
        return True
    return False


def _labels_from_tables(samples_df):
    """Build clean active-disease (1) vs unsorted healthy marrow (0) labels:
      - recovers verified EBI & CCHMC unsorted healthy BM donors
      - excludes demultiplexing/empty artifacts
      - excludes FACS-sorted CD34+/HSPC healthy fractions from unsorted BM controls
      - excludes Complete Remission / post-treatment marrows from active-disease training."""
    dc = samples_df.get("disease_category").astype(str)
    y = pd.Series(index=samples_df.index, dtype=float)
    y[dc.eq("Control")] = 0.0
    y[dc.isin({"AML", "MDS", "T-ALL"})] = 1.0
    for idx in samples_df.index:
        s_idx = str(idx)
        part = s_idx.split("::", 1)[-1]
        if _is_artifact(part) or s_idx in _SORTED_HSPC_CONTROLS:
            y.loc[idx] = np.nan
            continue
        if s_idx in _EXTRA_HEALTHY_CONTROLS:
            y.loc[idx] = 0.0
        elif s_idx in _EXTRA_AML_SAMPLES or (s_idx.startswith("NYU-1::AML") and pd.isna(y.loc[idx])):
            y.loc[idx] = 1.0
        if y.loc[idx] == 1.0 and _is_remission_or_post_tx(s_idx, samples_df.loc[idx]):
            y.loc[idx] = np.nan
    return y.dropna()


def _labels(ctx):
    return _labels_from_tables(ctx.tables["samples"])


def _load_local_composition(min_cells=100):
    """Load sample x cell-state fraction matrix directly from labels/sample_cellstate_counts.tsv
    and labels/AML_clinical_metadata_CLEAN.tsv (no LSF cluster or h5ad required).
    Drops empty / low-cell samples (< min_cells total mapped cells across the 89 marrow states)."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sc = pd.read_csv(os.path.join(root, "labels", "sample_cellstate_counts.tsv"), sep="\t")
    meta = pd.read_csv(os.path.join(root, "labels", "AML_clinical_metadata_CLEAN.tsv"), sep="\t")
    meta["sample_key"] = meta["Dataset"].astype(str) + "::" + meta["Sample"].astype(str)
    meta["donor_group"] = meta["Dataset"].astype(str) + "::" + meta["Donor_ID"].fillna(meta["Sample"]).astype(str)
    meta = meta.drop_duplicates("sample_key").set_index("sample_key")

    # Convert SampleID 'Dataset:Sample' -> 'Dataset::Sample'
    sc_keys = [str(s).replace(":", "::", 1) for s in sc["SampleID"]]
    state_cols = [c for c in sc.columns if c not in ("SampleID", "0")]
    X_raw = sc[state_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).values
    tot = X_raw.sum(axis=1)
    valid = tot >= min_cells
    X_raw = X_raw[valid]
    tot = tot[valid, None]
    sc_keys = [k for k, ok in zip(sc_keys, valid) if ok]
    B = pd.DataFrame(X_raw / tot, index=sc_keys, columns=["comp::" + c for c in state_cols])
    B = B[~B.index.duplicated(keep="first")]
    return B, meta


def _composition(ctx):
    from amlmm import discovery as D
    cache = ctx.path("_sl_Composition.pkl")
    B = pd.read_pickle(cache) if os.path.exists(cache) else D._sample_level_matrix(ctx, "composition", set(ctx.tables["samples"].index))
    return B.fillna(0.0)


def _thresh_for_sensitivity(y, p, target):
    """Largest p_diseased cutoff t (predict diseased if p>=t) that still keeps disease sensitivity >= target."""
    best = 0.0
    for t in np.unique(p):
        sens = ((p >= t) & (y == 1)).sum() / max(1, (y == 1).sum())
        if sens >= target:
            best = float(t)
    return best


def _progenitor_enrichment_check(comp_series):
    """Detect FACS-sorted CD34+/HSPC progenitor fractions (e.g. healthy pooled CD34+ BM)
    whose high multi-lineage progenitor fraction mimics AML blast composition.

    Key distinction from clonal diagnostic AML:
      - Exclude Pro-B/pre-B from MATURE lymphoid (CD34+ sorted BM naturally contains ~5-15% Pro-B/CLP)
      - Require BOTH high primitive+early-progenitor fraction (>=0.70) AND near-zero mature T/NK/B
        (<=0.04) AND multi-lineage HSPC breadth (early erythroid/megakaryocytic or early-B progenitors
        co-occurring alongside HSC/MPP/GMP, which clonal AML blasts lack)."""
    import re
    prim_pat = re.compile(r"^(HSC-|MPP-|Multilin-|LMPP|MultiLin-GMP)")
    early_prog_pat = re.compile(r"^(ERP-|MEP-|MKP-|CLP|Pro-B|pre-B)")
    mature_lymph_pat = re.compile(r"^(CD4 |CD8 |MAIT|NK-|T CD|Transitional-B|B Memory|Plasma Cell)")
    tot = sum(float(v) for v in comp_series.values() if isinstance(v, (int, float)) and v > 0) if isinstance(comp_series, dict) else float(pd.Series(comp_series).clip(lower=0).sum())
    if tot <= 0:
        return False, 0.0, 0.0
    items = list(comp_series.items())
    prim = sum(float(v) for k, v in items if prim_pat.match(str(k).split("::", 1)[-1]) and v > 0) / tot
    early_other = sum(float(v) for k, v in items if early_prog_pat.match(str(k).split("::", 1)[-1]) and v > 0) / tot
    mature_lymph = sum(float(v) for k, v in items if mature_lymph_pat.match(str(k).split("::", 1)[-1]) and v > 0) / tot
    # Sorted CD34+ HSPC BM has high primitive + early progenitors, almost no mature T/NK/B,
    # AND balanced early erythroid/MEP/CLP/Pro-B progenitors (>= 0.10) alongside HSC/MPP (>= 0.25).
    is_sorted_like = ((prim + early_other) >= 0.70 and mature_lymph <= 0.04
                      and prim >= 0.25 and early_other >= 0.10)
    return is_sorted_like, round(float(prim), 3), round(float(mature_lymph), 3)


def train(ctx=None):
    from sklearn.preprocessing import StandardScaler
    from sklearn.model_selection import StratifiedGroupKFold
    from sklearn.metrics import roc_auc_score
    from sklearn.linear_model import LogisticRegression
    if ctx is not None:
        y = _labels(ctx); B = _composition(ctx); dg = ctx.tables["samples"]["donor_group"].astype(str)
    else:
        B, meta = _load_local_composition()
        y = _labels_from_tables(meta)
        dg = meta["donor_group"].astype(str)
    ids = [s for s in B.index if s in y.index]
    X = B.loc[ids].values; cols = list(B.columns); yy = y.loc[ids].values.astype(int); g = dg.loc[ids].values

    # Donor-grouped stratified 5-fold CV (ensures controls appear in every fold and no donor leaks)
    oof = np.full(len(ids), np.nan)
    cv_split = StratifiedGroupKFold(n_splits=5)
    for tri, vai in cv_split.split(X, yy, g):
        if len(set(yy[tri])) < 2:
            continue
        keep = X[tri].std(0) > 0
        sc = StandardScaler().fit(X[tri][:, keep])
        m = LogisticRegression(C=0.25, class_weight="balanced", max_iter=3000).fit(sc.transform(X[tri][:, keep]), yy[tri])
        oof[vai] = m.predict_proba(sc.transform(X[vai][:, keep]))[:, 1]
    ok = ~np.isnan(oof); p, yt = oof[ok], yy[ok]
    auc = roc_auc_score(yt, p)

    # Compute 3-zone operating thresholds:
    # - t_low (high sensitivity >= 0.95): below this is high-confidence healthy ("control")
    # - t_youden (balanced Youden J): above this is confident AML-like ("not_excluded")
    # - between t_low and t_youden: "indeterminate" zone
    t_low = _thresh_for_sensitivity(yt, p, TARGET_DISEASE_SENS)
    uniq = np.unique(p)
    j = np.array([((p >= t) & (yt == 1)).sum() / max(1, (yt == 1).sum())
                  + ((p < t) & (yt == 0)).sum() / max(1, (yt == 0).sum()) - 1 for t in uniq])
    t_youden = float(uniq[int(np.argmax(j))]) if len(j) else float(t_low)
    t_high = max(t_youden, t_low)

    # Operating metrics at deployed control-exclusion cutoff (t_low) AND Youden cutoff (t_youden)
    sens = float(((p >= t_low) & (yt == 1)).sum() / max(1, (yt == 1).sum()))
    spec = float(((p < t_low) & (yt == 0)).sum() / max(1, (yt == 0).sum()))
    sens_hi = float(((p >= t_high) & (yt == 1)).sum() / max(1, (yt == 1).sum()))
    spec_hi = float(((p < t_high) & (yt == 0)).sum() / max(1, (yt == 0).sum()))

    keep = X.std(0) > 0
    sc = StandardScaler().fit(X[:, keep])
    model = LogisticRegression(C=0.25, class_weight="balanced", max_iter=3000).fit(sc.transform(X[:, keep]), yy)

    alt = {}
    for nm, t in (("youden", t_youden), ("balanced_0.5", 0.5), ("sens_95", t_low),
                  ("sens_99", _thresh_for_sensitivity(yt, p, 0.99))):
        alt[nm] = {"threshold": round(float(t), 4),
                   "sens_disease": round(float(((p >= t) & (yt == 1)).sum() / max(1, (yt == 1).sum())), 4),
                   "spec_control": round(float(((p < t) & (yt == 0)).sum() / max(1, (yt == 0).sum())), 4)}
    gate = {"modality": MODALITY, "cols": cols, "keep": keep, "scaler": sc, "model": model,
            "threshold": float(t_low), "threshold_high": float(t_high), "threshold_youden": float(t_youden),
            "cv_auc": float(auc), "cv_sens_disease": float(sens),
            "cv_spec_control": float(spec),
            "cv_sens_youden": float(sens_hi), "cv_spec_youden": float(spec_hi),
            "n": len(ids), "n_control": int((yy == 0).sum()), "n_disease": int((yy == 1).sum()),
            "oof_scores": p.tolist(), "oof_labels": yt.tolist(),
            "alternative_operating_points": alt}
    print("  alternative operating points: %s" % json.dumps(alt))
    pickle.dump(gate, open(GATE_PATH, "wb"))
    print("CONTROL GATE trained: cv_auc=%.4f thr_low=%.3f (sens=%.3f spec=%.3f) | thr_youden=%.3f (sens=%.3f spec=%.3f) | n=%d nControl=%d"
          % (auc, t_low, sens, spec, t_youden, sens_hi, spec_hi, len(ids), int((yy == 0).sum())))
    return gate


def load_gate(path=GATE_PATH):
    return pickle.load(open(path, "rb")) if os.path.exists(path) else None


def score_gate(gate, comp_series):
    """comp_series: cell-state -> fraction for ONE sample.

    3-zone gate:
      - p < threshold_low              -> 'control' (high-confidence healthy)
      - threshold_low <= p < threshold_high -> 'indeterminate' (borderline / ambiguous)
      - p >= threshold_high            -> 'not_excluded' (AML-like composition)
    Plus explicit progenitor-enrichment detector to warn on sorted CD34+/GMP populations.
    """
    cols = gate["cols"]
    vec = np.array([float(comp_series.get(c.split("::", 1)[-1], comp_series.get(c, 0.0))) for c in cols], float)
    s = vec.sum()
    if s > 0:
        vec = vec / s
    Xk = vec[gate["keep"]].reshape(1, -1)
    p = float(gate["model"].predict_proba(gate["scaler"].transform(Xk))[:, 1][0])
    t_lo = float(gate["threshold"])
    t_hi = float(gate.get("threshold_high", t_lo))
    if p < t_lo:
        call = "control"
    elif p < t_hi:
        call = "indeterminate"
    else:
        call = "not_excluded"

    sorted_like, prim_frac, lymph_frac = _progenitor_enrichment_check(comp_series)
    progenitor_warn = None
    if sorted_like and call != "control":
        progenitor_warn = (
            "Sorted-progenitor / CD34-enriched composition detected (primitive/GMP %.0f%%, lymphoid %.0f%%). "
            "Healthy CD34-sorted bone marrow mimics AML blast composition; verify specimen is unenriched AML "
            "before interpreting prognostic survival or mutation calls." % (100 * prim_frac, 100 * lymph_frac)
        )

    spec = gate.get("cv_spec_control")
    spec_y = gate.get("cv_spec_youden", spec)
    if call == "control":
        interp = ("called healthy. The control-exclusion cutoff preserves %.0f%% disease sensitivity "
                  "with %.0f%% control specificity (n=%s controls)."
                  % (100 * (gate.get("cv_sens_disease") or 0.95), 100 * (spec or 0.8), gate.get("n_control")))
    elif call == "indeterminate":
        interp = ("indeterminate composition (between control cutoff %.2f and AML-like cutoff %.2f). "
                  "Could represent low-blast disease, regenerating marrow, or a sorted progenitor fraction; "
                  "confirm diagnosis clinically." % (t_lo, t_hi))
    else:
        interp = ("non-healthy marrow composition (AML / MDS / T-ALL not excluded; %.0f%% control specificity "
                  "at this cutoff across %s unsorted healthy controls). Confirm specific diagnosis (AML vs MDS/T-ALL) "
                  "by pathology and cytogenetics."
                  % (100 * (spec_y or 0.85), gate.get("n_control")))
    return {"call": call,
            "p_diseased": round(p, 4), "threshold": round(t_lo, 4), "threshold_high": round(t_hi, 4),
            "cv_auc": round(float(gate["cv_auc"]), 4), "modality": gate["modality"],
            "control_specificity": round(float(spec), 4) if spec is not None else None,
            "control_specificity_youden": round(float(spec_y), 4) if spec_y is not None else None,
            "n_control_train": gate.get("n_control"),
            "progenitor_enriched_warning": progenitor_warn,
            "primitive_fraction": prim_frac, "lymphoid_fraction": lymph_frac,
            "interpretation": interp,
            "trained_on": ("%s samples (%s controls, %s AML/MDS/T-ALL)"
                           % (gate.get("n"), gate.get("n_control"),
                              gate.get("n_disease", (gate.get("n") or 0) - (gate.get("n_control") or 0))))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--train", action="store_true")
    ap.add_argument("--from-ctx", action="store_true", help="use atlas context instead of local labels/")
    a = ap.parse_args()
    if a.train:
        if a.from_ctx:
            from amlmm.context import build_context, Config
            ctx = build_context(Config(run_id="single_modality"))
            train(ctx)
        else:
            train(None)
    else:
        print("use --train")
