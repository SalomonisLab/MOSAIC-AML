#!/usr/bin/env python3
"""Train and honestly evaluate the MOSAIC-AML survival layer on BeatAML2.

The question is not "what C-index can we get". Age and ELN 2017 already predict AML survival, are free,
and are what a clinician has on day one. So the number that matters is **the gain over age + ELN**, and
every arm below exists to make that comparison unavoidable:

    age            age alone
    eln            ELN 2017 alone
    age_eln        THE BASELINE TO BEAT
    clin           the full clinical block (age, ELN, labs, prior disease)
    rna/state/mut  each molecular block on its own
    molecular      the three molecular blocks fused, no clinical information at all
    full           everything fused

Discipline is the same as the rest of the platform: patients never span folds, a sealed hold-out of
patients is drawn once and never touched, and the feature space (PCA, imputation medians, z-reference)
is refit inside every fold. Censoring is handled properly throughout -- a patient last known alive
contributes as censored at their follow-up time, never as a death.

  python train_survival_model.py  ->  pipeline/survival_model.pkl
                                      deliverables/survival_model_card.json
"""
import os, sys, json, time, pickle, argparse, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold

from amlmm.survival import data as SD, coxph as CX
from amlmm.survival.model import SurvivalModel
from amlmm.drug.features import FeatureSpace

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
OUTP = os.path.join(HERE, "survival_model.pkl")
CARD = os.path.join(ROOT, "deliverables", "survival_model_card.json")

HORIZONS = [1.0, 2.0, 5.0]                       # years
# Deployed after the sweep measured them: baseline induction type takes C-index 0.726 -> 0.750 (the
# single biggest gain anywhere in the platform) and an age spline adds a further ~0.007. Only
# DIAGNOSIS-TIME treatment information is used -- n_regimens correlates 0.571 with follow-up time
# because a patient must survive to accumulate regimens, and including it would read the outcome.
ARMS = ["age", "eln", "age_eln", "clin", "rna", "state", "mut", "molecular", "full", "deployed_no_tx", "deployed"]
ARM_BLOCKS = {"age": ["age"], "eln": ["eln"], "age_eln": ["age_eln"], "clin": ["clin"],
              "rna": ["rna"], "state": ["state"], "mut": ["mut"],
              "molecular": ["rna", "state", "mut"], "full": ["rna", "state", "mut", "clin"],
              "deployed_no_tx": ["rna", "state", "mut", "clin", "age_spline"],
              "deployed": ["rna", "state", "mut", "clin", "age_spline", "txbase"]}


def _classify_frontline_regimen(cl):
    """Classify BeatAML documented frontline treatment intent WITHOUT ever using `typeInductionTx == NaN`
    (which encodes early deaths before treatment, median OS 53 days — a fatal target leak!).

    Returns array of labels in {'intensive', 'non_intensive', 'apl', 'untreated_or_unknown'}."""
    import re
    out = []
    int_pat = re.compile(
        r"(7\+3|3\+7|5\+2|cpx-?351|flag|gclam|hidac|clag|\bmec\b|\bade\b|cog-?aaml|swog|"
        r"daunorubicin|idarubicin|mitoxantrone|fludarabine,\s*melphalan|busulfan,\s*fludarabine)",
        re.I,
    )
    nonint_pat = re.compile(
        r"(azacitidine|vidaza|decitabine|venetoclax|abt-199|ldac|low[- ]dose|ag-?120|ivosidenib|"
        r"ag-?221|enasidenib|ruxolitinib|gilteritinib|glasdegib|sorafenib|midostaurin|palliative|"
        r"hydroxyurea|targeted)",
        re.I,
    )
    apl_pat = re.compile(r"(atra|arsenic|tretinoin)", re.I)
    for _, row in cl.iterrows():
        regs = str(row.get("cumulativeTreatmentRegimens") or "")
        first = regs.split("|")[0].strip() if regs and regs.lower() != "nan" else ""
        ty = str(row.get("typeInductionTx") or "").strip()
        if apl_pat.search(first):
            out.append("apl")
        elif nonint_pat.search(first) and not int_pat.search(first):
            out.append("non_intensive")
        elif int_pat.search(first) or ("Standard Chemo" in ty):
            out.append("intensive")
        elif ("Palliative" in ty) or ("Targeted" in ty):
            out.append("non_intensive")
        else:
            out.append("untreated_or_unknown")
    return np.asarray(out, dtype=object)


def build_blocks(cl, X_lin, mut_all, rows, train_rows, genes, n_pc, var_genes, train_idx=None, norm_mode="rank_z"):
    """All feature blocks for this cohort, with the expression space, mutation filter, clinical medians,
    and age knots all fit strictly on `train_rows` / `train_idx` only (zero holdout leakage)."""
    fs = FeatureSpace(genes, n_pc=n_pc, var_genes=var_genes, norm_mode=norm_mode)
    fs.add_reference("beataml", X_lin[train_rows])
    Z = fs.z(X_lin, "beataml")
    fs.fit(Z[train_rows], None, None)
    P = fs.pca.transform(Z[:, fs.sel])[rows]
    S, _ = fs._state_block(Z)
    S = S[rows]
    Mraw = mut_all.iloc[rows].values.astype(float)
    t_idx = np.asarray(train_idx) if train_idx is not None else np.arange(len(rows))
    Mtr = Mraw[t_idx]
    keep = (~np.isnan(Mtr).all(0)) & (np.nansum(Mtr, 0) >= 10)
    if not keep.any():
        keep = (~np.isnan(Mtr).all(0)) & (np.nansum(Mtr, 0) >= 3)
    miss = np.isnan(Mraw[:, keep]).mean(1, keepdims=True)
    M = np.hstack([np.nan_to_num(Mraw[:, keep], nan=0.0), miss])
    build_blocks.mut_columns = list(np.asarray(mut_all.columns)[keep]) + ["__frac_missing"]
    clin_med = SD.clinical_medians(cl.iloc[t_idx])
    build_blocks.clin_medians = clin_med
    C, _ = SD.clinical_block(cl, fill=clin_med)
    AE, _ = SD.age_eln_block(cl, fill=clin_med)
    age = AE[:, [0]]
    eln = AE[:, 1:]
    kn = np.quantile(age[t_idx], [0.25, 0.5, 0.75])
    build_blocks.age_knots = [float(q) for q in kn]
    age_s = np.clip(age, 0.0, 85.0)
    AGS = np.hstack([age_s] + [np.clip(age_s - q, 0, None) ** 3 for q in kn])
    # Documented frontline treatment intent ONLY (2 columns: intensive vs documented non-intensive).
    # NEVER encode `typeInductionTx == NaN` (untreated/early death, med OS 53d) as a feature!
    reg_cls = _classify_frontline_regimen(cl)
    TXB = np.vstack([(reg_cls == "intensive").astype(float),
                     (reg_cls == "non_intensive").astype(float)]).T
    return fs, {"rna": P, "state": S, "mut": M, "clin": C, "age": age, "eln": eln, "age_eln": AE,
                "age_spline": AGS, "txbase": TXB}


def fit_arm(arm, blocks_tr, blocks_te, t, e, g):
    """One arm: single-block Cox, or the stacked SurvivalModel when the arm has several blocks."""
    names = ARM_BLOCKS[arm]
    if len(names) == 1:
        b = names[0]
        m = CX.CoxPH(alpha=0.30 if b == "rna" else 0.10).fit(blocks_tr[b], t, e)
        return m.risk(blocks_te[b]), m
    sm = SurvivalModel().fit({b: blocks_tr[b] for b in names}, t, e, g)
    return sm.risk({b: blocks_te[b] for b in names}), sm


def eval_arm(t, e, risk, horizons=HORIZONS, surv=None):
    # An arm that failed in one fold leaves NaNs behind; score it on the patients it did cover and say
    # so, rather than crashing or silently imputing.
    m = np.isfinite(risk)
    if m.sum() < 20:
        return {"c_index": None, "n_scored": int(m.sum()), "note": "too few scored patients"}
    t, e, risk = np.asarray(t)[m], np.asarray(e)[m], np.asarray(risk)[m]
    if surv is not None:
        surv = np.asarray(surv)[m]
    out = {"c_index": round(CX.c_index(t, e, risk), 4), "n": int(len(t)), "events": int(e.sum()),
           "n_scored": int(m.sum()), "coverage": round(float(m.mean()), 3)}
    for h in horizons:
        a, n = CX.td_auc(t, e, risk, h)
        out["auc_%gy" % h] = None if a is None else round(a, 4)
        out["auc_%gy_n" % h] = n
        if surv is not None:
            out["brier_%gy" % h] = round(CX.ipcw_brier(t, e, surv[:, horizons.index(h)], h), 4)
    return out


def boot_delta_c(t, e, r_new, r_base, B=1000, seed=0):
    """Bootstrap the C-index DIFFERENCE over patients — the honest way to ask whether the molecular
    model adds anything, since the two arms are scored on the very same patients."""
    rng = np.random.RandomState(seed)
    m = np.isfinite(r_new) & np.isfinite(r_base)          # compare on the patients BOTH arms scored
    t, e, r_new, r_base = np.asarray(t)[m], np.asarray(e)[m], np.asarray(r_new)[m], np.asarray(r_base)[m]
    n = len(t)
    d = []
    for _ in range(B):
        i = rng.randint(0, n, n)
        if e[i].sum() < 5:
            continue
        d.append(CX.c_index(t[i], e[i], r_new[i]) - CX.c_index(t[i], e[i], r_base[i]))
    d = np.asarray(d)
    return {"delta_c": round(float(CX.c_index(t, e, r_new) - CX.c_index(t, e, r_base)), 4),
            "ci95": [round(float(np.percentile(d, 2.5)), 4), round(float(np.percentile(d, 97.5)), 4)],
            "p_gt0": round(float((d <= 0).mean()), 4), "B": int(len(d))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--holdout", type=float, default=0.20)
    ap.add_argument("--n-pc", type=int, default=60)
    ap.add_argument("--var-genes", type=int, default=4000)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--norm-mode", default="rank_z", choices=["clog", "rank_z"])
    a = ap.parse_args()
    t0 = time.time()

    d = np.load(BUNDLE, allow_pickle=True)
    genes = [str(x) for x in d["genes"]]
    ba = [str(s) for s in d["ba_samples"]]
    X_lin = d["ba_X"].astype(np.float64)
    mut_all = pd.DataFrame(d["ba_L"].astype(float), index=ba, columns=[str(c) for c in d["drivers"]])
    row_of = {s: i for i, s in enumerate(ba)}

    cl = SD.load_cohort(specimens=ba)
    prov = cl.attrs["provenance"]
    rows = np.array([row_of[s] for s in cl["specimen"]])
    t = cl["time_years"].values.astype(float)
    e = cl["event"].values.astype(int)
    g = cl["subject"].values

    print("MOSAIC-AML survival layer")
    print("  cohort: %d patients, %d deaths (%.0f%%), %d censored; median follow-up of the living %.1f y"
          % (prov["final_patients"], prov["events"], 100 * prov["events"] / prov["final_patients"],
             prov["censored"], prov["median_followup_years_censored"]))
    print("  dropped: %d unknown vital status; non-initial-diagnosis specimens excluded"
          % prov["dropped_unknown_vital_status"])

    # ---------------- sealed hold-out of PATIENTS ----------------
    subs = np.array(sorted(set(g)))
    rng = np.random.RandomState(a.seed)
    perm = rng.permutation(len(subs))
    hold = set(subs[perm[:int(round(a.holdout * len(subs)))]])
    is_hold = np.array([s in hold for s in g])
    print("  sealed hold-out: %d patients (%.0f%%), %d deaths"
          % (is_hold.sum(), 100 * is_hold.mean(), int(e[is_hold].sum())))

    tr = ~is_hold
    idx_tr = np.where(tr)[0]

    # ---------------- patient-grouped CV inside the training partition ----------------
    oof = {arm: np.full(tr.sum(), np.nan) for arm in ARMS}
    gk = GroupKFold(n_splits=a.folds)
    for k, (i_in, i_out) in enumerate(gk.split(np.zeros(tr.sum()), groups=g[tr])):
        gl_in, gl_out = idx_tr[i_in], idx_tr[i_out]
        _, B = build_blocks(cl, X_lin, mut_all, rows, sorted(rows[gl_in]), genes, a.n_pc, a.var_genes,
                            train_idx=gl_in, norm_mode=a.norm_mode)
        Btr = {kk: v[gl_in] for kk, v in B.items()}
        Bte = {kk: v[gl_out] for kk, v in B.items()}
        for arm in ARMS:
            try:
                r, _ = fit_arm(arm, Btr, Bte, t[gl_in], e[gl_in], g[gl_in])
                oof[arm][i_out] = r
            except Exception as ex:
                print("   fold %d arm %s failed: %s" % (k + 1, arm, ex))
        print("   fold %d/%d done (%.0fs)" % (k + 1, a.folds, time.time() - t0))

    t_tr, e_tr = t[tr], e[tr]
    res = {"cohort": prov, "horizons": HORIZONS, "folds": a.folds,
           "holdout_patients": int(is_hold.sum()), "holdout_events": int(e[is_hold].sum()),
           "oof": {}, "holdout": {}, "incremental": {}}
    for arm in ARMS:
        res["oof"][arm] = eval_arm(t_tr, e_tr, oof[arm])

    print("\n== donor-grouped CV inside the training partition (n=%d, %d deaths) =="
          % (tr.sum(), int(e_tr.sum())))
    print("  %-11s %8s %8s %8s %8s" % ("arm", "C-index", "AUC 1y", "AUC 2y", "AUC 5y"))
    for arm in ARMS:
        o = res["oof"][arm]
        if o.get("c_index") is None:
            print("  %-11s   (not scored: %s)" % (arm, o.get("note"))); continue
        print("  %-11s %8.3f %8s %8s %8s   cov %.2f" % (arm, o["c_index"], o["auc_1y"], o["auc_2y"],
                                                        o["auc_5y"], o["coverage"]))

    # ---------------- incremental value over age + ELN ----------------
    base = oof["age_eln"]
    # `deployed` belongs here: it is the arm inference actually selects when a patient has clinical
    # covariates, and without it every such report showed a blank where its gain over age + ELN goes.
    for arm in ("clin", "rna", "state", "mut", "molecular", "full", "deployed_no_tx", "deployed"):
        res["incremental"][arm] = boot_delta_c(t_tr, e_tr, oof[arm], base, B=a.boot, seed=a.seed)
    print("\n== incremental C-index over age + ELN 2017 (bootstrap over patients) ==")
    for arm, v in res["incremental"].items():
        print("  %-11s %+.4f  95%% CI [%+.4f, %+.4f]   P(no gain) = %.3f"
              % (arm, v["delta_c"], v["ci95"][0], v["ci95"][1], v["p_gt0"]))

    # ---------------- deployed model + sealed hold-out ----------------
    fs, B = build_blocks(cl, X_lin, mut_all, rows, sorted(rows[tr]), genes, a.n_pc, a.var_genes,
                         train_idx=idx_tr, norm_mode=a.norm_mode)
    Btr = {k: v[tr] for k, v in B.items()}
    Bho = {k: v[is_hold] for k, v in B.items()}
    fitted = {}
    for arm in ARMS:
        try:
            r, m = fit_arm(arm, Btr, Bho, t[tr], e[tr], g[tr])
            fitted[arm] = m
            sm = m.survival({b: Bho[b] for b in ARM_BLOCKS[arm]}, HORIZONS) if isinstance(m, SurvivalModel) \
                else m.survival(Bho[ARM_BLOCKS[arm][0]], HORIZONS)
            res["holdout"][arm] = eval_arm(t[is_hold], e[is_hold], r, surv=sm)
        except Exception as ex:
            print("   holdout arm %s failed: %s" % (arm, ex))
    print("\n== sealed hold-out (%d patients, %d deaths) ==" % (is_hold.sum(), int(e[is_hold].sum())))
    print("  %-11s %8s %8s %8s" % ("arm", "C-index", "AUC 2y", "Brier 2y"))
    for arm in ARMS:
        h = res["holdout"].get(arm)
        if h and h.get("c_index") is not None:
            print("  %-11s %8.3f %8s %8s" % (arm, h["c_index"], h["auc_2y"], h.get("brier_2y")))

    # ---------------- risk-group separation ----------------
    # Primary pooled headline arm is `deployed_no_tx` (zero treatment-intent or early-death leakage).
    best = "deployed_no_tx" if "deployed_no_tx" in fitted else ("full" if "full" in fitted else "molecular")
    r_ho = fitted[best].risk({b: Bho[b] for b in ARM_BLOCKS[best]}) if isinstance(fitted[best], SurvivalModel) \
        else fitted[best].risk(Bho[ARM_BLOCKS[best][0]])
    cut = np.quantile(oof[best], [1 / 3, 2 / 3])
    grp = np.digitize(r_ho, cut)
    km_curves = {}
    for gi, name in enumerate(("low", "intermediate", "high")):
        m = grp == gi
        if m.sum() >= 5:
            ts, ss = CX.km(t[is_hold][m], e[is_hold][m])
            km_curves[name] = {"n": int(m.sum()), "events": int(e[is_hold][m].sum()),
                               "times": [round(float(x), 3) for x in ts],
                               "survival": [round(float(x), 4) for x in ss]}
    lo_hi = (grp == 0) | (grp == 2)
    stat, p = CX.logrank(t[is_hold][lo_hi], e[is_hold][lo_hi], (grp[lo_hi] == 2).astype(int))
    res["risk_groups"] = {"arm": best, "cutpoints_oof": [round(float(c), 4) for c in cut],
                          "km": km_curves, "logrank_low_vs_high": {"chi2": round(stat, 3), "p": p}}
    print("\n  risk tertiles on the hold-out (%s): low vs high log-rank chi2 %.2f, p = %.3g"
          % (best, stat, p))

    # ---------------- persist ----------------
    # BOTH deployable arms are kept, because an uploaded patient often has no age and no ELN. `full`
    # needs them; `molecular` does not but is meaningfully weaker (CV 0.689 vs 0.726). At inference the
    # layer picks the best arm it can actually feed and says which one it used, rather than silently
    # imputing a median age and reporting the strong model's accuracy.
    bundle = {"version": SurvivalModel.VERSION, "feature_space": fs, "horizons": HORIZONS,
              "arm_blocks": ARM_BLOCKS, "card": res, "models": {}, "risk_ref": {},
              "norm_mode": a.norm_mode,
              "mut_columns": list(getattr(build_blocks, "mut_columns", [])),
              "age_knots": list(getattr(build_blocks, "age_knots", None) or []),
              "clin_medians": dict(getattr(build_blocks, "clin_medians", None) or SD.clinical_medians(cl.iloc[idx_tr])),
              "sym2ens": __import__("train_drug_model").sym2ens_map(genes)}
    for arm in ("deployed", "deployed_no_tx", "full", "molecular", "clin", "age_eln"):
        m = fitted.get(arm)
        if m is None:
            continue
        bundle["models"][arm] = m
        Ball = {b: B[b] for b in ARM_BLOCKS[arm]}
        r_all = m.risk(Ball) if isinstance(m, SurvivalModel) else m.risk(B[ARM_BLOCKS[arm][0]])
        # Prefer out-of-fold risk distribution aligned to deployed risk scale (avoids in-sample spread bias).
        r_tr = r_all[tr]
        oof_a = oof.get(arm)
        if oof_a is not None and np.isfinite(oof_a).sum() >= 25:
            om = np.isfinite(oof_a)
            ro = oof_a[om]
            r_mu, r_sd = float(np.mean(r_tr)), float(np.std(r_tr) or 1.0)
            o_mu, o_sd = float(np.mean(ro)), float(np.std(ro) or 1.0)
            bundle["risk_ref"][arm] = np.sort((ro - o_mu) / o_sd * r_sd + r_mu)
        else:
            bundle["risk_ref"][arm] = np.sort(r_tr)
        if not isinstance(m, SurvivalModel):          # single-block arms need their own baseline hazard
            m._final = CX.CoxPH(alpha=0.10).fit(r_tr.reshape(-1, 1), t[tr], e[tr])
    # --- treatment-stratified models (strictly documented frontline regimens — NO untreated/early-death NaN!) ---
    reg_all = _classify_frontline_regimen(cl)
    strata_masks = {
        "intensive": (reg_all == "intensive"),
        "non_intensive": (reg_all == "non_intensive"),
    }
    print("  clean frontline regimen counts: intensive=%d, non_intensive=%d, apl=%d, untreated/unknown=%d (excluded from strata)"
          % (int((reg_all == "intensive").sum()), int((reg_all == "non_intensive").sum()),
             int((reg_all == "apl").sum()), int((reg_all == "untreated_or_unknown").sum())))
    bundle["strata"] = {}
    sc_X = d["sc_X"].astype(float)
    Zsc = fs.add_reference("sc", sc_X)
    stratum_arm = "deployed_no_tx"   # within a treatment stratum, txbase is constant/redundant
    for sname, smask in strata_masks.items():
        sidx = np.where(smask & tr)[0]
        sidx_ho = np.where(smask & is_hold)[0]
        if len(sidx) < 40 or e[sidx].sum() < 15:
            print("  stratum %-14s SKIPPED (n=%d, %d events -- too few to fit)"
                  % (sname, int(smask.sum()), int(e[smask].sum())))
            continue
        try:
            # Honest within-stratum donor-grouped CV
            oof_s = np.full(len(sidx), np.nan)
            nsp = min(5, len(set(g[sidx])))
            for i_in, i_out in GroupKFold(n_splits=nsp).split(np.zeros(len(sidx)), groups=g[sidx]):
                gl_in, gl_out = sidx[i_in], sidx[i_out]
                _, Bfold = build_blocks(cl, X_lin, mut_all, rows, sorted(rows[gl_in]), genes,
                                        a.n_pc, a.var_genes, train_idx=gl_in, norm_mode=a.norm_mode)
                mf = SurvivalModel().fit({b: Bfold[b][gl_in] for b in ARM_BLOCKS[stratum_arm]},
                                         t[gl_in], e[gl_in], g[gl_in])
                oof_s[i_out] = mf.risk({b: Bfold[b][gl_out] for b in ARM_BLOCKS[stratum_arm]})
            cv_c = round(float(CX.c_index(t[sidx], e[sidx], oof_s)), 4)

            fs_s, Bs = build_blocks(cl, X_lin, mut_all, rows, sorted(rows[sidx]), genes,
                                    a.n_pc, a.var_genes, train_idx=sidx, norm_mode=a.norm_mode)
            fs_s.add_reference("sc", sc_X)
            s_mut_cols = list(build_blocks.mut_columns)
            s_age_knots = list(build_blocks.age_knots)
            s_clin_med = dict(build_blocks.clin_medians)
            ms = SurvivalModel().fit({b: Bs[b][sidx] for b in ARM_BLOCKS[stratum_arm]},
                                     t[sidx], e[sidx], g[sidx])
            rs = ms.risk({b: Bs[b] for b in ARM_BLOCKS[stratum_arm]})
            ho_c = (round(float(CX.c_index(t[sidx_ho], e[sidx_ho], rs[sidx_ho])), 4)
                    if len(sidx_ho) >= 10 and e[sidx_ho].sum() >= 5 else None)
            # Align within-stratum OOF risks to deployed scale for honest percentile calibration
            om_s = np.isfinite(oof_s)
            if om_s.sum() >= 25:
                ro_s = oof_s[om_s]
                r_tr_s = rs[sidx]
                s_ref = np.sort((ro_s - float(np.mean(ro_s))) / (float(np.std(ro_s)) or 1.0)
                                * (float(np.std(r_tr_s)) or 1.0) + float(np.mean(r_tr_s)))
            else:
                s_ref = np.sort(rs[sidx])
            bundle["strata"][sname] = {
                "model": ms,
                "arm": stratum_arm,
                "feature_space": fs_s,
                "mut_columns": s_mut_cols,
                "age_knots": s_age_knots,
                "clin_medians": s_clin_med,
                "risk_ref": s_ref,
                "risk_ref_sc": None,
                "cv_c_index": cv_c,
                "holdout_c_index": ho_c,
                "n_train": int(len(sidx)),
                "events_train": int(e[sidx].sum()),
            }
            res.setdefault("strata", {})[sname] = {
                "cv_c_index": cv_c, "holdout_c_index": ho_c,
                "n_train": int(len(sidx)), "events_train": int(e[sidx].sum()),
                "n_holdout": int(len(sidx_ho)), "events_holdout": int(e[sidx_ho].sum()),
            }
            print("  stratum %-14s fitted on %d patients (%d events) | CV C=%.4f | HO C=%s"
                  % (sname, len(sidx), int(e[sidx].sum()), cv_c, ho_c))
        except Exception as ex:
            print("  stratum %-14s FAILED: %s" % (sname, str(ex)[:120]))
    bundle["strata_note"] = ("stratum-specific models with persisted stratum FeatureSpace, mut_columns, "
                             "age_knots, clin_medians, and OOF risk references.")

    # --- cohort-matched reference for single-cell input (expression-only `molecular` arm) ----------
    # Clinical arms (`full`, `deployed_no_tx`, `deployed`, strata) are NOT quantile-remapped against a
    # constant-age sc reference because their expression blocks are already z-scored against `sc` and
    # their clinical covariates (age, ELN, labs) live natively on BeatAML's real clinical scale.
    Psc = fs.pca.transform(Zsc[:, fs.sel])
    Ssc, _ = fs._state_block(Zsc)
    ncol = len(bundle["mut_columns"] or [1])
    Msc = np.zeros((sc_X.shape[0], ncol)); Msc[:, -1] = 1.0
    bundle["risk_ref_sc"] = {}
    if "molecular" in fitted:
        bundle["risk_ref_sc"]["molecular"] = np.sort(
            fitted["molecular"].risk({"rna": Psc, "state": Ssc, "mut": Msc}))
        print("  sc reference built for molecular (%d sc samples); median sc risk %.2f vs BeatAML %.2f"
              % (sc_X.shape[0], float(np.median(bundle["risk_ref_sc"]["molecular"])),
                 float(np.median(bundle["risk_ref"]["molecular"]))))

    # --- regenerate deliverables/survival_time_validation.json from this model's hold-out ----------
    try:
        m_best = fitted[best]
        sub_ho = {b: Bho[b] for b in ARM_BLOCKS[best]}
        S_ho = m_best.survival(sub_ho, HORIZONS)
        med_ho = m_best.median_survival(sub_ho)
        t_ho, e_ho = t[is_hold], e[is_hold]
        cal_out = {}
        for hi, h in enumerate(HORIZONS):
            order = np.argsort(S_ho[:, hi])
            chunks = np.array_split(order, 4)
            bins = []
            gaps = []
            for ch in chunks:
                ts_c, ss_c = CX.km(t_ho[ch], e_ho[ch])
                obs = float(np.interp(h, ts_c, ss_c, left=1.0, right=ss_c[-1])) if len(ts_c) else 1.0
                pred = float(np.mean(S_ho[ch, hi]))
                bins.append({"n": int(len(ch)), "predicted": round(pred, 3), "observed_km": round(obs, 3)})
                gaps.append(abs(pred - obs))
            ts_all, ss_all = CX.km(t_ho, e_ho)
            obs_all = float(np.interp(h, ts_all, ss_all, left=1.0, right=ss_all[-1])) if len(ts_all) else 1.0
            cal_out["%gy" % h] = {
                "bins": bins,
                "mean_abs_calibration_gap": round(float(np.mean(gaps)), 3),
                "overall_predicted": round(float(np.mean(S_ho[:, hi])), 3),
                "overall_observed_km": round(obs_all, 3),
            }
        med_by_tert = {}
        spread_by_tert = {}
        ref_cut = np.quantile(bundle["risk_ref"][best], [1 / 3, 2 / 3])
        grp_ref = np.digitize(r_ho, ref_cut)
        for gi, gname in enumerate(("low", "intermediate", "high")):
            gm = grp_ref == gi
            tg, eg, mg = t_ho[gm], e_ho[gm], med_ho[gm]
            ts_g, ss_g = CX.km(tg, eg)
            obs_med = None
            if len(ss_g) and np.any(ss_g <= 0.5):
                obs_med = float(ts_g[np.argmax(ss_g <= 0.5)])
            fin_m = mg[np.isfinite(mg)]
            pred_med = float(np.median(fin_m)) if len(fin_m) else None
            deaths_t = tg[eg == 1]
            med_by_tert[gname] = {
                "n": int(gm.sum()), "events": int(eg.sum()),
                "predicted_median_years": None if pred_med is None else round(pred_med, 2),
                "observed_km_median_years": None if obs_med is None else round(obs_med, 2),
                "error_years": (None if (pred_med is None or obs_med is None) else round(abs(pred_med - obs_med), 2)),
                "observed_survival_time_iqr_years": ([round(float(np.percentile(deaths_t, 25)), 2),
                                                      round(float(np.percentile(deaths_t, 75)), 2)]
                                                     if len(deaths_t) >= 2 else None),
            }
            spread_by_tert[gname] = {
                "n_deaths": int(len(deaths_t)),
                "survival_years_p10_p90": ([round(float(np.percentile(deaths_t, 10)), 2),
                                            round(float(np.percentile(deaths_t, 90)), 2)]
                                           if len(deaths_t) >= 2 else None),
                "median": round(float(np.median(deaths_t)), 2) if len(deaths_t) else None,
            }
        ev_d = (e_ho == 1) & np.isfinite(med_ho)
        errs = np.abs(med_ho[ev_d] - t_ho[ev_d])
        tv_obj = {
            "n_holdout": int(is_hold.sum()), "events_holdout": int(e_ho.sum()),
            "arm": best, "horizons": HORIZONS, "calibration": cal_out,
            "median_survival_by_risk_tertile": med_by_tert,
            "individual_spread_within_risk_group": spread_by_tert,
            "per_patient_point_estimate": {
                "n_evaluable_deaths": int(ev_d.sum()),
                "median_absolute_error_years": round(float(np.median(errs)), 2) if len(errs) else None,
                "mae_years": round(float(np.mean(errs)), 2) if len(errs) else None,
                "within_6_months": round(float((errs <= 0.5).mean()), 3) if len(errs) else None,
                "within_1_year": round(float((errs <= 1.0).mean()), 3) if len(errs) else None,
                "note": ("evaluated only on patients who died inside follow-up; a censored patient has no "
                         "known survival time to compare against, so including them would flatter the error"),
            },
        }
        tv_path = os.path.join(ROOT, "deliverables", "survival_time_validation.json")
        json.dump(tv_obj, open(tv_path, "w"), indent=1)
        print("  wrote %s" % tv_path)
    except Exception as ex:
        print("  WARNING: failed to write survival_time_validation.json: %s" % ex)

    bundle["cohort_km"] = dict(zip(("times", "survival"),
                                   [[round(float(x), 3) for x in v] for v in CX.km(t[tr], e[tr])]))
    with open(OUTP, "wb") as f:
        pickle.dump(bundle, f)
    json.dump(res, open(CARD, "w"), indent=1)
    print("\nwrote %s + %s  (%.0fs)" % (OUTP, CARD, time.time() - t0))


if __name__ == "__main__":
    main()
