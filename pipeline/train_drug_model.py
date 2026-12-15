#!/usr/bin/env python3
"""Train and honestly evaluate COMPASS-AML Model A on the BeatAML2 ex-vivo inhibitor screen.

Split discipline, in order of how easy each is to get wrong:

  1. **Patients, never specimens.** 34 BeatAML subjects contributed >1 drug-tested specimen. Splitting
     on specimens would put a patient's diagnosis sample in train and their relapse sample in test.
  2. **A sealed hold-out of >=15% of PATIENTS**, drawn once with a fixed seed and never touched by any
     fitting, feature selection, threshold or calibration step.
  3. **Everything refits inside every fold** -- the cohort z-reference, the PCA, the clinical
     imputation medians, the within-drug normalisation constants and the sensitive/resistant tail
     cut-points. Normalising AUC against the whole cohort before splitting is the subtle leak that
     makes ex-vivo response models look better than they are.

  python train_drug_model.py [--folds 5] [--holdout 0.15] [--blocks rna,state,mut,clin]
      -> pipeline/drug_response_model.pkl
      -> deliverables/drug_model_card.json  (per-drug OOF + sealed-hold-out metrics)
"""
import os, sys, json, time, pickle, argparse, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from scipy.stats import spearmanr

from amlmm.drug import data as D, model as M, features as F, targets as TG

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BUNDLE = os.path.join(os.path.dirname(ROOT), "aml-bakeoff", "bundle_data.npz")
NORM_EXP = os.path.join(ROOT, "data", "external", "beataml", "norm_exp.txt")
OUTP = os.path.join(HERE, "drug_response_model.pkl")
CARD = os.path.join(ROOT, "deliverables", "drug_model_card.json")


def sym2ens_map(genes):
    hdr = pd.read_csv(NORM_EXP, sep="\t", usecols=["stable_id", "display_label"])
    s = {}
    gs = set(genes)
    for e, y in zip(hdr["stable_id"].astype(str), hdr["display_label"].astype(str)):
        if e in gs:
            s.setdefault(y, e)
    return s


def build_space(X_lin_all, train_rows, meta_all, mut_all, n_pc, var_genes, genes, norm_mode="rank_z"):
    """Fit a FeatureSpace on `train_rows` only, then transform every specimen with it."""
    fs = F.FeatureSpace(genes, n_pc=n_pc, var_genes=var_genes, norm_mode=norm_mode)
    fs.add_reference("beataml", X_lin_all[train_rows])          # reference = TRAIN specimens only
    Z = fs.z(X_lin_all, "beataml")
    fs.fit(Z[train_rows], meta_all.iloc[train_rows], mut_all.iloc[train_rows])
    return fs, Z


def interaction_metrics(long_df, pred):
    """Evaluate on the patient-demeaned (interaction-only) target: removes the non-specific
    patient main effect so we measure genuine drug-specific selectivity."""
    df = long_df[["specimen", "inhibitor", "sens"]].copy()
    df["pred"] = pred.values
    df = df.dropna(subset=["sens", "pred"])
    if len(df) < 100:
        return {}
    pm_y = df.groupby("specimen")["sens"].transform("mean")
    pm_p = df.groupby("specimen")["pred"].transform("mean")
    df["sens_int"] = df["sens"] - pm_y
    df["pred_int"] = df["pred"] - pm_p
    out = {}
    for drug, g in df.groupby("inhibitor"):
        if len(g) < 20 or g["sens_int"].std() == 0:
            continue
        r = spearmanr(g["sens_int"], g["pred_int"])
        rec = {"n": int(len(g)), "spearman": round(float(r.statistic), 4)}
        lo, hi = g["sens_int"].quantile(0.20), g["sens_int"].quantile(0.80)
        tail = g[(g["sens_int"] <= lo) | (g["sens_int"] >= hi)]
        yy = (tail["sens_int"] >= hi).astype(int).values
        if len(tail) >= 10 and len(set(yy)) == 2:
            rec["auroc"] = round(float(roc_auc_score(yy, tail["pred_int"].values)), 4)
        out[drug] = rec
    return out


def fit_predict(long_tr, long_te, Z, row_of, drugs, fs, sym2ens, blocks, meta_all, mut_all, tail):
    """One (train -> test) pass: normalise on train, build features, fit, predict test rows."""
    norm = M.fit_norm(long_tr, np.ones(len(long_tr), bool), tail=tail)
    ltr = M.apply_norm(long_tr, norm)
    lte = M.apply_norm(long_te, norm)
    Xp, _, sl = fs.transform(Z, meta=meta_all, mut=mut_all, blocks=blocks)
    mod = M.DrugResponseModel(fs).prepare_targets(Z, sym2ens)
    mod.norm = norm
    mod.sym2ens = sym2ens
    mod.fit(ltr, Xp, row_of, drugs, sl)
    return mod, ltr, lte, mod.predict_rows(lte, Xp, row_of), Xp


def metrics(sub, pred):
    """Continuous + tail-classification metrics for one drug."""
    m = pred.notna()
    y = sub.loc[m, "sens"].astype(float)
    p = pred[m].astype(float)
    out = {"n": int(m.sum())}
    if len(y) >= 10 and y.std() > 0:
        r = spearmanr(y, p)
        out["spearman"] = round(float(r.statistic), 4)
        out["spearman_p"] = float(r.pvalue)
        out["rmse_z"] = round(float(np.sqrt(np.mean((y - p) ** 2))), 4)
    ym = sub.loc[m, "y_sens"]
    k = ym.notna()
    if int(k.sum()) >= 10 and ym[k].nunique() == 2:
        yy = ym[k].astype(int).values
        pp = p[k.values].values
        out["n_tail"] = int(k.sum()); out["n_sensitive"] = int(yy.sum())
        out["auroc"] = round(float(roc_auc_score(yy, pp)), 4)
        out["auprc"] = round(float(average_precision_score(yy, pp)), 4)
        out["auprc_baseline"] = round(float(yy.mean()), 4)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--holdout", type=float, default=0.15)
    ap.add_argument("--tail", type=float, default=0.20)
    ap.add_argument("--n-pc", type=int, default=100)
    ap.add_argument("--var-genes", type=int, default=4000)
    ap.add_argument("--blocks", default="rna,state,mut,clin")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--norm-mode", default="rank_z", choices=["clog", "rank_z"])
    ap.add_argument("--tag", default="")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    blocks = [b for b in a.blocks.split(",") if b]
    t0 = time.time()

    d = np.load(BUNDLE, allow_pickle=True)
    genes = [str(g) for g in d["genes"]]
    ba_samples = [str(s) for s in d["ba_samples"]]
    X_lin = d["ba_X"].astype(np.float64)
    mut_all = pd.DataFrame(d["ba_L"].astype(float), index=ba_samples,
                           columns=[str(c) for c in d["drivers"]])
    row_of = {s: i for i, s in enumerate(ba_samples)}
    sym2ens = sym2ens_map(genes)

    long = D.load(specimens=ba_samples, tail=a.tail)
    summ = D.drug_summary(long)
    elig = D.eligible_drugs(summ)
    drugs = sorted(elig.loc[elig["tier"].isin(["primary", "wave_conditional"]), "inhibitor"])
    long = long[long["inhibitor"].isin(drugs)].reset_index(drop=True)

    meta_all = (long.drop_duplicates("specimen").set_index("specimen")
                .reindex(ba_samples).reset_index())

    subs = np.array(sorted(long["subject"].unique()))
    rng = np.random.RandomState(a.seed)
    perm = rng.permutation(len(subs))
    n_hold = int(round(a.holdout * len(subs)))
    hold_subs = set(subs[perm[:n_hold]])
    train_subs = set(subs[perm[n_hold:]])
    is_hold = long["subject"].isin(hold_subs)

    print("COMPASS-AML Model A  |  blocks=%s" % ",".join(blocks))
    print("  drugs %d | specimens %d | subjects %d | measurements %d"
          % (len(drugs), long["specimen"].nunique(), len(subs), len(long)))
    print("  sealed hold-out: %d subjects (%.1f%%), %d specimens, %d measurements"
          % (len(hold_subs), 100.0 * len(hold_subs) / len(subs),
             long.loc[is_hold, "specimen"].nunique(), int(is_hold.sum())))

    # ---------------- donor-grouped CV inside the training partition ----------------
    tr_long = long[~is_hold].reset_index(drop=True)
    oof = pd.Series(np.nan, index=tr_long.index, dtype=float)
    oof_y = pd.Series(np.nan, index=tr_long.index, dtype=float)
    oof_sens = pd.Series(np.nan, index=tr_long.index, dtype=float)
    gkf = GroupKFold(n_splits=a.folds)
    for k, (tri, tei) in enumerate(gkf.split(tr_long, groups=tr_long["subject"].values)):
        f_tr, f_te = tr_long.iloc[tri], tr_long.iloc[tei]
        rows_tr = sorted({row_of[s] for s in f_tr["specimen"]})
        fs, Z = build_space(X_lin, rows_tr, meta_all, mut_all, a.n_pc, a.var_genes, genes, norm_mode=a.norm_mode)
        mod, ltr, lte, pred, _ = fit_predict(f_tr, f_te, Z, row_of, drugs, fs, sym2ens,
                                             blocks, meta_all, mut_all, a.tail)
        oof.iloc[tei] = pred.values
        oof_y.iloc[tei] = lte["y_sens"].values
        oof_sens.iloc[tei] = lte["sens"].values
        if not a.quiet:
            print("   fold %d/%d  train %d specimens  test %d rows  (%.0fs)"
                  % (k + 1, a.folds, len(rows_tr), len(f_te), time.time() - t0))
    tr_long["y_sens"], tr_long["sens"] = oof_y, oof_sens

    # ---------------- deployed model: all training subjects ----------------
    rows_tr = sorted({row_of[s] for s in tr_long["specimen"]})
    fs, Z = build_space(X_lin, rows_tr, meta_all, mut_all, a.n_pc, a.var_genes, genes, norm_mode=a.norm_mode)
    ho_long = long[is_hold].reset_index(drop=True)
    mod, ltr_full, lho, pred_ho, Xp = fit_predict(tr_long, ho_long, Z, row_of, drugs, fs, sym2ens,
                                                  blocks, meta_all, mut_all, a.tail)
    mod.fit_calibration(tr_long, oof)                      # calibrate on OOF, never on the hold-out
    # Use OOF scores for beataml score_ref so percentiles match OOF Platt calibration (zero in-sample shift).
    mod.set_score_reference(tr_long, oof, name="beataml")
    mod.attach_neighbours(Z[rows_tr], [ba_samples[i] for i in rows_tr], ltr_full)
    # Build single-cell expression & score references (including the 50% MF blend via predict_matrix)
    sc_X = d["sc_X"].astype(np.float64) if "sc_X" in d.files else None
    if sc_X is not None and len(sc_X) >= 20:
        Zsc = fs.add_reference("sc", sc_X)
        sc_mat = mod.predict_matrix(Zsc, drugs=drugs)
        mod.add_score_reference("sc_sample", {dr: sc_mat[dr].values for dr in sc_mat.columns})
        # NOTE: True single-cell state-level pseudobulk expression matrix is not bundled locally;
        # do NOT masquerade sc_sample as a distinct sc_state reference — statemodel falls back to sc_sample transparently.
        Psc = fs.pca.transform(Zsc[:, fs.sel])
        mod.nn["sc_mu"] = Psc.mean(0)
        mod.nn["sc_sd"] = np.where(Psc.std(0) == 0, 1.0, Psc.std(0))
        mod.nn["ood_ref_sc"] = np.sqrt((((Psc - mod.nn["sc_mu"]) / mod.nn["sc_sd"]) ** 2).mean(1))
    # Embed compact Model C refs & curve QC summaries strictly from TRAINING rows (zero holdout leakage!).
    mod.blocks = blocks
    mod.sym2ens = sym2ens
    mod.holdout_subjects = sorted(hold_subs)
    mod.drugs = drugs
    mod.attach_mechanism_refs({"beataml": X_lin[rows_tr], "sc": sc_X}, curves=tr_long)

    # ---------------- metrics (both total and interaction-only) ----------------
    oof_inter = interaction_metrics(tr_long, oof)
    ho_inter = interaction_metrics(lho, pred_ho)
    per = {}
    for drug in drugs:
        s_oof = tr_long[tr_long["inhibitor"] == drug]
        s_ho = lho[lho["inhibitor"] == drug]
        per[drug] = {"oof": metrics(s_oof, oof.loc[s_oof.index]),
                     "holdout": metrics(s_ho, pred_ho.loc[s_ho.index]),
                     "oof_interaction": oof_inter.get(drug, {}),
                     "holdout_interaction": ho_inter.get(drug, {}),
                     "annotation": {k: v for k, v in TG.get(drug).items()
                                    if k in ("family", "family_group", "clinical_tier", "exposure",
                                             "targets", "mechanism", "analogue")},
                     "tier": elig.loc[elig["inhibitor"] == drug, "tier"].iloc[0]}

    def agg(key, metric):
        v = [per[d][key].get(metric) for d in drugs if per[d][key].get(metric) is not None]
        return (round(float(np.mean(v)), 4), len(v)) if v else (None, 0)

    card = {
        "version": M.DrugResponseModel.VERSION,
        "trained": time.strftime("%Y-%m-%d %H:%M"),
        "norm_mode": a.norm_mode,
        "blocks": blocks, "folds": a.folds, "tail": a.tail, "seed": a.seed,
        "n_drugs": len(drugs), "n_specimens": int(long["specimen"].nunique()),
        "n_subjects": int(len(subs)), "n_measurements": int(len(long)),
        "holdout": {"subjects": len(hold_subs), "specimens": int(long.loc[is_hold, "specimen"].nunique()),
                    "measurements": int(is_hold.sum()), "fraction_subjects": round(len(hold_subs) / len(subs), 3)},
        "qc": {"rows_before": long.attrs.get("n_rows_before_qc"),
               "dropped_by_flag": long.attrs.get("qc_dropped_by_flag")},
        "summary": {
            "oof_mean_spearman": agg("oof", "spearman"), "oof_mean_auroc": agg("oof", "auroc"),
            "oof_mean_auprc": agg("oof", "auprc"),
            "oof_interaction_spearman": agg("oof_interaction", "spearman"),
            "oof_interaction_auroc": agg("oof_interaction", "auroc"),
            "holdout_mean_spearman": agg("holdout", "spearman"),
            "holdout_mean_auroc": agg("holdout", "auroc"),
            "holdout_mean_auprc": agg("holdout", "auprc"),
            "holdout_interaction_spearman": agg("holdout_interaction", "spearman"),
            "holdout_interaction_auroc": agg("holdout_interaction", "auroc"),
        },
        "per_drug": per,
        "model": mod.meta,
    }
    # Compute same-family concordance strictly on training rows (zero holdout leakage) and label honestly
    # (measures within-family correlation, NOT an upper bound / theoretical noise ceiling on accuracy).
    rel = D.drug_reliability(tr_long)
    mod.reliability = dict(zip(rel["inhibitor"], rel["reliability"]))
    mod.reliability_tier = dict(zip(rel["inhibitor"], rel["reliability_tier"]))
    card["same_family_concordance"] = rel.round(4).where(rel.notna(), None).to_dict("records")
    card["same_family_concordance_summary"] = rel["reliability_tier"].value_counts().to_dict()
    card["same_family_concordance_note"] = (
        "Within-mechanism-family correlation on training specimens only; NOT a theoretical noise ceiling "
        "(unique-mechanism agents like Venetoclax, Dasatinib, Panobinostat routinely exceed it)."
    )
    mod.oof_metrics = {d: per[d]["oof"] for d in drugs}
    mod.oof_interaction_metrics = oof_inter
    mod.holdout_metrics = {d: per[d]["holdout"] for d in drugs}
    mod.drug_tier = {d: per[d]["tier"] for d in drugs}

    def _clean_json(obj):
        if isinstance(obj, dict):
            return {k: _clean_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_clean_json(v) for v in obj]
        if isinstance(obj, (float, np.floating)):
            return None if not np.isfinite(obj) else float(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        return obj

    tagged = CARD if not a.tag else CARD.replace(".json", "_%s.json" % a.tag)
    json.dump(_clean_json(card), open(tagged, "w"), indent=1, allow_nan=False)
    if not a.tag:
        with open(OUTP, "wb") as f:
            pickle.dump(mod, f)
        # Write deliverables/drug_model_validation.json 100% FROM SCRATCH on this rank_z model
        # (NEVER patch 4 keys into an old file — eliminates Frankenstein contradictions!).
        try:
            from sklearn.metrics import roc_auc_score
            val_path = os.path.join(ROOT, "deliverables", "drug_model_validation.json")
            # 1. Per-drug OOF table directly matching drug_model_card.json
            per_drug_rows = []
            for dr_r in drugs:
                o = per[dr_r]["oof"]
                h = per[dr_r]["holdout"]
                oi = per[dr_r]["oof_interaction"]
                per_drug_rows.append({
                    "inhibitor": dr_r,
                    "clinical_tier": per[dr_r]["annotation"]["clinical_tier"],
                    "n_oof": o.get("n"), "oof_spearman": o.get("spearman"),
                    "oof_spearman_p": o.get("spearman_p"), "oof_auroc": o.get("auroc"),
                    "oof_auprc": o.get("auprc"),
                    "oof_interaction_spearman": oi.get("spearman"), "oof_interaction_auroc": oi.get("auroc"),
                    "n_holdout": h.get("n"), "holdout_spearman": h.get("spearman"),
                    "holdout_auroc": h.get("auroc"),
                })
            oof_sp = [r["oof_spearman"] for r in per_drug_rows if r["oof_spearman"] is not None]
            oof_p = [r["oof_spearman_p"] for r in per_drug_rows if r["oof_spearman_p"] is not None]
            oof_au = [r["oof_auroc"] for r in per_drug_rows if r["oof_auroc"] is not None]
            ho_sp = [r["holdout_spearman"] for r in per_drug_rows if r["holdout_spearman"] is not None]
            ho_au = [r["holdout_auroc"] for r in per_drug_rows if r["holdout_auroc"] is not None]

            # 2. Full-cohort OOF abstention curve (predicting top-20% sensitivity across ALL OOF rows)
            probs_oof, ys_oof = [], []
            for idx_r, row_r in tr_long.iterrows():
                sv = row_r.get("sens")
                sc_v = oof.get(idx_r)
                if pd.isna(sv) or pd.isna(sc_v):
                    continue
                dr_r = row_r["inhibitor"]
                pr_r = mod.calibrated(dr_r, float(sc_v), "beataml")
                if pr_r is None:
                    continue
                probs_oof.append(float(pr_r))
                ys_oof.append(1 if row_r.get("y_sens") == 1 else 0)
            probs_oof = np.asarray(probs_oof, float)
            ys_oof = np.asarray(ys_oof, int)
            # Confidence = distance from base rate (~0.20)
            br = float(ys_oof.mean()) if len(ys_oof) else 0.2
            conf = np.abs(probs_oof - br)
            order = np.argsort(conf)[::-1]
            ab_curve = []
            for cov in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2):
                k = max(20, int(round(cov * len(order))))
                sel = order[:k]
                p_s, y_s = probs_oof[sel], ys_oof[sel]
                err = float(((p_s >= 0.5).astype(int) != y_s).mean())
                brier = float(np.mean((p_s - y_s) ** 2))
                auc_c = float(roc_auc_score(y_s, p_s)) if len(np.unique(y_s)) == 2 else None
                ab_curve.append({
                    "coverage": cov, "n": int(k),
                    "error_rate": round(err, 4), "brier": round(brier, 4),
                    "auroc": None if auc_c is None else round(auc_c, 4),
                })

            # 3. Within-patient ranking Spearman on OOF & sealed holdout
            from scipy.stats import spearmanr as _sp
            def _pat_spearman(df_sub, pred_s):
                rs = []
                for _, grp in df_sub.groupby("specimen"):
                    m = grp["sens"].notna() & pred_s.loc[grp.index].notna()
                    if m.sum() >= 10:
                        r = _sp(grp.loc[m, "sens"].values, pred_s.loc[grp.index][m].values).statistic
                        if np.isfinite(r):
                            rs.append(float(r))
                return round(float(np.mean(rs)), 4) if rs else None, len(rs)
            p_sp_oof, n_p_oof = _pat_spearman(tr_long, oof)
            p_sp_ho, n_p_ho = _pat_spearman(lho, pred_ho)

            val_obj = {
                "generated": time.strftime("%Y-%m-%d %H:%M"),
                "norm_mode": a.norm_mode,
                "calibration_basis": "full-cohort OOF Platt P(top-20% sensitive)",
                "n_drugs": len(drugs),
                "n_specimens_total": int(long["specimen"].nunique()),
                "n_subjects_total": int(len(subs)),
                "n_measurements_total": int(len(long)),
                "external_cohort_validation": None,
                "external_cohort_note": "All metrics below are BeatAML2-internal (donor-grouped OOF and 15% sealed hold-out); no external primary-AML ex-vivo screen has been evaluated yet.",
                "per_drug": {
                    "n_drugs_scored": len(per_drug_rows),
                    "oof_mean_spearman": round(float(np.mean(oof_sp)), 4),
                    "oof_median_spearman": round(float(np.median(oof_sp)), 4),
                    "oof_frac_spearman_p_lt_0.05": round(float(np.mean([p < 0.05 for p in oof_p])), 4),
                    "oof_mean_auroc": round(float(np.mean(oof_au)), 4),
                    "holdout_mean_spearman": round(float(np.mean(ho_sp)), 4),
                    "holdout_mean_auroc": round(float(np.mean(ho_au)), 4),
                    "table": per_drug_rows,
                },
                "per_patient": {
                    "oof_mean_spearman": p_sp_oof, "oof_n_specimens": n_p_oof,
                    "holdout_mean_spearman": p_sp_ho, "holdout_n_specimens": n_p_ho,
                },
                "abstention": ab_curve,
            }
            json.dump(_clean_json(val_obj), open(val_path, "w"), indent=1, allow_nan=False)
            print("  wrote fresh %s (%d full-cohort OOF calls, pat_sp_ho=%s)" % (val_path, len(ys_oof), p_sp_ho))
        except Exception as ex:
            print("  WARNING: failed to write drug_model_validation.json: %s" % ex)

    print("\n== summary (%d drugs) ==" % len(drugs))
    for k, v in card["summary"].items():
        print("  %-26s %s   (n drugs = %s)" % (k, v[0], v[1]))
    top = sorted(drugs, key=lambda d: -(per[d]["oof"].get("auroc") or 0))[:12]
    print("\n%-26s %6s %6s %6s | %6s %6s   %s" % ("drug", "sp_oof", "auc_oof", "n", "sp_ho", "auc_ho", "tier"))
    for dd in top:
        o, h = per[dd]["oof"], per[dd]["holdout"]
        print("%-26s %6s %6s %6s | %6s %6s   %s"
              % (dd[:26], o.get("spearman"), o.get("auroc"), o.get("n"),
                 h.get("spearman"), h.get("auroc"), per[dd]["annotation"]["clinical_tier"]))
    print("\nwrote %s%s  (%.0fs)" % (tagged, "" if a.tag else " + drug_response_model.pkl", time.time() - t0))


if __name__ == "__main__":
    main()
