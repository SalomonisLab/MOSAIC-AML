"""The shipped fusion-signature caller, v4: trained on adults and children together (BeatAML, TCGA-LAML, TARGET-AML, and for two signatures Leucegene); FIMM
stays an external, zero-refit test.

Same features, runtime and cut-offs as v2 (rank-probit over a gene panel, chromosome-arm eCNV, module scores, L2 logistic regression, Platt): only the training data
and the gene panel change. Why (deliverables/ACCURACY_PLAN.md, section 7): trained on the other cohorts, the signatures keep their ranking and gain at the cut-off
in a cohort with more cases (t(8;21) in held-out children: recall 88% to 95% at the same precision).
Recipe, fixed before the evidence was computed:
  * training rows: BeatAML specimens that are not remission specimens and whose bone-marrow blasts are not known to be under 20% (a remission specimen carries the
    patient's label but not the leukaemia), all TCGA-LAML patients, all TARGET-AML primary marrows. The APL signature is the exception: TARGET-AML excluded APL by
    protocol, so its 1,545 children carry no information about APL against other AML and only move the prior (the first full run used them as negatives: the held-out
    adults' ranking was the same, AUROC 0.969 against 0.970, but recall at the same cut-off fell from 14 of 15 to 11 of 15). APL is trained on the adult cohorts only.
  * Leucegene (691 AML specimens, added in version 4) trains the t(8;21) and KMT2A signatures, and no others; the other three are exactly version 3's.
    With it, APL found no more of the cases of the cohorts held out, and inv(16) found one more child (155 against 154, the same 4 false alarms) but two
    BeatAML cases fewer out of fold (exp45, exp47). The
    complex-karyotype signature found about half of the children's cases with it instead of under a third, but raised about twice the false alarms (71 among
    1,365, against 34) and was then right less often than answering "no" for every child; it was left out after those results were seen (a choice made on them).
  * panel: the v2 panel (as far as the 17,912 shared genes allow) plus RUNX1T1; features from the runtime's own code path (bulk_fusion_gate_layer).
  * per signature: C = 0.02 with balanced classes (complex karyotype: C = 0.008, no class weights, as in v2); Platt on donor-grouped out-of-fold scores of the pooled rows.
What this script writes:
  data/fusion_v4_scores.npz                the evidence: for TCGA-LAML, TARGET-AML and Leucegene, scores from a copy trained WITHOUT that cohort (leave-one-cohort-out)
  pipeline/bulk_fusion_caller.pkl          the final models, each trained on every cohort it uses
  deliverables/bulk_fusion_and_gate_validation.json   (the bulk_fusion_caller section: pooled cross-validation and the zero-refit FIMM test)
Run after build_ext.py and build_leucegene_ext.py.  Prints the parity check against the runtime."""
import os, sys, json, time, pickle, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy.special import expit
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
import round2_lib as R
from round2_lib import NAMES, T
from lib_acc import REPO, PIPELINE, D, FUSION_CUT

CONFIG = {"t15_17": (0.02, "balanced"), "inv16": (0.02, "balanced"), "t8_21": (0.02, "balanced"), "kmt2a": (0.02, "balanced"), "complex_or_del7": (0.008, None)}
CUT = FUSION_CUT                                         # the cut-off each signature is counted at (lib_acc)
TRAIN = ["BeatAML", "TCGA-LAML", "TARGET-AML"]
ADDED = {"t8_21": ["Leucegene"], "kmt2a": ["Leucegene"]}     # further cohorts for some signatures (see above)
NOT_FROM = {"t15_17": {"TARGET-AML"}}                   # a cohort that cannot contain the disease is not used for that signature (see above)
VERSION = "4.0-pooled-rank-probit-ecNV"
OUT_PKL = os.path.join(PIPELINE, "bulk_fusion_caller.pkl")
OUT_VAL = os.path.join(REPO, "deliverables", "bulk_fusion_and_gate_validation.json")


def training(cat):
    """The cohorts the shipped signature `cat` is trained on."""
    return [n for n in TRAIN + ADDED.get(cat, []) if n not in NOT_FROM.get(cat, ())]


def labels(cs, name, j):
    return cs[name]["fus"][:, j].copy()


def eligible_beataml(cs):
    stage, blast = R.specimen_table(cs["BeatAML"]["ids"])
    return (stage != "Remission") & ~(blast < 20)


def train(cs, pre, panel, names, j, elig):
    """One signature, trained on the cohorts in `names`. Returns the model arrays and the out-of-fold scores of the training rows."""
    C, cw = CONFIG[NAMES[j]]
    names = [n for n in names if n not in NOT_FROM.get(NAMES[j], ())]
    idx, ys, gs, rps, pms = {}, [], [], [], []
    for n in names:
        y = labels(cs, n, j); ok = np.isfinite(y)
        if n == "BeatAML": ok &= elig
        idx[n] = np.where(ok)[0]
        ys.append(y[ok].astype(int)); gs.append(np.array([n + ":" + str(g) for g in cs[n]["groups"][ok]])); rps.append(pre[n]["rp"][ok])
    ref = np.median(np.vstack(rps), axis=0).astype(np.float32)
    X = np.vstack([panel.feats(rp, pre[n]["pm"], ref) for rp, n in zip(rps, names)]); y = np.concatenate(ys); g = np.concatenate(gs)
    cohort = np.concatenate([[n] * len(a) for n, a in zip(names, ys)])
    mu, sd = R.standardise(X)
    clf = R.fit_lr(np.clip((X - mu) / sd, -5, 5), y, C, cw)
    oof = R.oof_dec(X, y, g, C, cw)
    a, b = R.platt(oof, y)
    return dict(coef=clf.coef_[0].astype(np.float32), intercept=float(clf.intercept_[0]), mu=mu, sd=sd, ref_med=ref, platt_a=float(a), platt_b=float(b), oof=oof, y=y, cohort=cohort)


def predict(m, panel, pre_te):
    Xt = panel.feats(pre_te["rp"], pre_te["pm"], m["ref_med"])
    Z = np.clip((Xt - m["mu"]) / m["sd"], -5.0, 5.0); Z[:, :panel.n][:, ~pre_te["pm"]] = 0.0
    dec = Z @ m["coef"] + m["intercept"]
    return expit(m["platt_a"] * dec + m["platt_b"])


def external_fimm(m, panel, pre_fimm, cat, y, ids):
    """Zero-refit test on FIMM, as v2 reported it, but per patient. FIMM's 163 AML columns are specimens of 130 patients (AML_025_01, AML_025_03 ...);
    counting specimens as patients made 3 t(8;21) patients look like 5 and 17 complex-karyotype patients look like 23. A patient's score is the mean of
    their specimens' scores (their labels are the same); the AUROC over specimens is kept beside it."""
    p = predict(m, panel, pre_fimm); ok = np.isfinite(y)
    pid = np.array(["_".join(str(i).split("_")[:2]) for i in ids])
    patients = sorted(set(pid[ok]))
    pp = np.array([p[ok & (pid == u)].mean() for u in patients]); yy = np.array([y[ok & (pid == u)].max() for u in patients])
    res = {"n": int(len(patients)), "n_pos": int(yy.sum()), "n_specimens": int(ok.sum()), "n_pos_specimens": int(y[ok].sum()),
           "unit": "patients: the mean score of a patient's specimens"}
    if len(np.unique(yy)) == 2:
        res.update(auroc=round(float(roc_auc_score(yy, pp)), 4), auprc=round(float(average_precision_score(yy, pp)), 4), brier=round(float(brier_score_loss(yy.astype(int), pp)), 4),
                   auroc_specimens=round(float(roc_auc_score(y[ok], p[ok])), 4))
    else:
        thr = CUT[cat]; fp = int((pp >= thr).sum()); fps = int((p[ok] >= thr).sum())
        res.update(fpr_at_threshold=round(fp / max(len(patients), 1), 4), n_false_positives=fp, specificity_at_threshold=round(1 - fp / max(len(patients), 1), 4),
                   n_false_positives_specimens=fps, max_prob=round(float(pp.max()), 4), mean_prob=round(float(pp.mean()), 4))
    return res


if __name__ == "__main__":
    t0 = time.time()
    cs = R.load_all(); cs["Leucegene"] = R.load_leucegene(); elig = eligible_beataml(cs)
    every = TRAIN + sorted({c for v in ADDED.values() for c in v})
    print("training cohorts:", {n: len(cs[n]["X"]) for n in every}, "| BeatAML eligible specimens %d of %d | external: FIMM %d" % (elig.sum(), len(elig), len(cs["FIMM"]["X"])), flush=True)
    panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
    print("panel: %d genes, %d chromosome arms | %.0fs" % (panel.n, len(panel.arm_names), time.time() - t0), flush=True)

    # ---- 1. the evidence: leave-one-cohort-out scores for TCGA-LAML, TARGET-AML and Leucegene (a signature that does not use a cohort is already built without it)
    scores = {}
    for te, key in (("TCGA-LAML", "tcga"), ("TARGET-AML", "target"), ("Leucegene", "leucegene")):
        P = np.full((len(cs[te]["X"]), 5), np.nan)
        for j in range(5):
            if te == "TARGET-AML" and NAMES[j] == "t15_17": continue
            m = train(cs, pre, panel, [n for n in training(NAMES[j]) if n != te], j, elig); P[:, j] = predict(m, panel, pre[te])
        scores[key + "_P"] = P; scores[key + "_ids"] = cs[te]["ids"]; scores[key + "_fus"] = cs[te]["fus"]
        scores[key + "_rows"] = cs[te].get("rows", np.arange(len(cs[te]["X"])))         # row positions in the cohort's own cache (tcga.npz, target.npz)
        print("leave-one-cohort-out: %s scored by copies built without it | %.0fs" % (te, time.time() - t0), flush=True)
    np.savez_compressed(os.path.join(D, "fusion_v4_scores.npz"), names=np.array(NAMES), cut=np.array([CUT[n] for n in NAMES]), **scores)
    for key, cname in (("tcga", "TCGA-LAML"), ("target", "TARGET-AML"), ("leucegene", "Leucegene")):
        P = scores[key + "_P"]; F = scores[key + "_fus"]
        for j, n in enumerate(NAMES):
            ok = np.isfinite(F[:, j]) & np.isfinite(P[:, j])
            if ok.sum() == 0 or F[ok, j].sum() == 0: continue
            mt = R.metrics(F[ok, j], P[ok, j], CUT[n])
            print("  %-10s %-16s cases %3d | found %3d, false alarms %3d, precision %5.1f%%, recall %5.1f%%, balanced accuracy %5.1f%%, AUROC %.3f | mean stated likelihood %4.1f%% vs real share %4.1f%%" % (
                cname, n, mt["pos"], mt["tp"], mt["fp"], 100 * mt["precision"] if mt["tp"] + mt["fp"] else float("nan"), 100 * mt["recall"], 100 * mt["bal"], mt["auroc"], 100 * P[ok, j].mean(), 100 * F[ok, j].mean()))

    # ---- 2. the final models, each trained on every cohort it uses
    models = {}; fimm_pre = pre["FIMM"]
    for j, n in enumerate(NAMES):
        m = train(cs, pre, panel, training(n), j, elig); y = m["y"]
        pc = expit(m["platt_a"] * m["oof"] + m["platt_b"])
        m["cv_auroc"] = round(float(roc_auc_score(y, m["oof"])), 4); m["cv_auprc"] = round(float(average_precision_score(y, m["oof"])), 4); m["cv_brier"] = round(float(brier_score_loss(y, pc)), 4)
        m["external_fimm"] = external_fimm(m, panel, fimm_pre, n, cs["FIMM"]["fus"][:, j], cs["FIMM"]["ids"])
        models[n] = m
        by = {c: R.metrics(y[m["cohort"] == c], pc[m["cohort"] == c], CUT[n]) for c in training(n) if y[m["cohort"] == c].sum() > 0}
        print("final %-16s rows %4d (cases %3d) | pooled out-of-fold AUROC %.4f | FIMM external %s | out-of-fold at the cut-off: %s" % (
            n, len(y), int(y.sum()), m["cv_auroc"], m["external_fimm"], "; ".join("%s found %d of %d, %d false" % (c[:6], v["tp"], v["pos"], v["fp"]) for c, v in by.items())), flush=True)
    pkg = {"version": VERSION, "genes_ens": [str(_g) for _g in np.array(R._G)[panel.idx]], "genes_sym": list(panel.sym), "arm_names": panel.arm_names, "arm_to_idx": panel.arm_to_idx,
           "fusion_modules": T.FUSION_MODULES,
           "models": {n: {"coef": m["coef"], "intercept": m["intercept"], "mu": m["mu"], "sd": m["sd"], "ref_med": m["ref_med"], "platt_a": m["platt_a"], "platt_b": m["platt_b"],
                          "oof_sorted": np.sort(m["oof"]).astype(np.float32), "cv_auroc": m["cv_auroc"], "cv_auprc": m["cv_auprc"], "cv_brier": m["cv_brier"],
                          "n_train": int(len(m["y"])), "n_pos": int(m["y"].sum()), "external_fimm": m["external_fimm"]} for n, m in models.items()},
           "training": {"cohorts": every, "by_signature": {n: training(n) for n in NAMES}, "external": ["FIMM"], "not_used_for": {n: sorted(set(every) - set(training(n))) for n in NAMES if set(every) - set(training(n))}, "beataml_specimens": "not remission, bone-marrow blasts not known to be under 20%", "cross_validation": "5-fold, grouped by donor, pooled rows"},
           "note": ("Predicted from bulk RNA transcriptional signatures + positional chromosome-arm eCNV dosage (rank_probit), trained on adults (BeatAML, TCGA-LAML; Leucegene for t(8;21) and KMT2A) and children (TARGET-AML); "
                    "ALWAYS confirm by FISH/RT-PCR/karyotype.")}
    with open(OUT_PKL, "wb") as f: pickle.dump(pkg, f)

    # ---- 3. the validation record (the bulk_fusion_caller section; the healthy-vs-AML check's section stays as it was)
    val = json.load(open(OUT_VAL, encoding="utf-8"))
    val["generated"] = time.strftime("%Y-%m-%d %H:%M"); val["seconds"] = round(time.time() - t0, 1)
    val["bulk_fusion_caller"] = {"version": VERSION, "n_genes": panel.n, "n_ecNV_arms": len(panel.arm_names), "model_size_kb": round(os.path.getsize(OUT_PKL) / 1024.0, 1),
                                 "trained_on": {n: training(n) for n in NAMES}, "external": "FIMM (zero refit)",
                                 "categories": {n: {"n_train": int(len(m["y"])), "n_pos": int(m["y"].sum()), "cv_auroc": m["cv_auroc"], "cv_auprc": m["cv_auprc"], "cv_brier": m["cv_brier"],
                                                    "external_fimm": m["external_fimm"]} for n, m in models.items()}}
    json.dump(val, open(OUT_VAL, "w", encoding="utf-8"), indent=2); open(OUT_VAL, "a", encoding="utf-8").write("\n")

    # ---- 4. parity: the runtime (bulk_fusion_gate_layer) must reproduce these scores from a plain table
    sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
    import importlib; FG = importlib.import_module("bulk_fusion_gate_layer")
    G = R._G; worst = 0.0
    for name, rows in (("TCGA-LAML", [0, 7, 40, 99]), ("TARGET-AML", [0, 50, 500, 1200]), ("Leucegene", [0, 100, 450]), ("FIMM", [0, 20, 100])):
        X = cs[name]["X"]; pm_all = X.max(axis=0) > 0
        for r in rows:
            ser = pd.Series(X[r][pm_all].astype(float), index=np.array(G)[pm_all])                     # only the genes the cohort has, as a user's table would
            out = FG.predict_bulk_fusions(ser, model_path=OUT_PKL)
            for p in out["predictions"]:
                j = NAMES.index(p["fusion"]); mine = predict(models[p["fusion"]], panel, {"rp": pre[name]["rp"][r:r + 1], "pm": pre[name]["pm"]})[0]
                worst = max(worst, abs(mine - p["calibrated_probability"]))
    print("parity with the runtime: largest difference in probability %.5f" % worst)
    assert worst < 1e-3, "the runtime does not reproduce the trained models"
    print("wrote %s (%.0f KB) | %.0fs" % (os.path.relpath(OUT_PKL, REPO).replace(os.sep, "/"), os.path.getsize(OUT_PKL) / 1024, time.time() - t0))
