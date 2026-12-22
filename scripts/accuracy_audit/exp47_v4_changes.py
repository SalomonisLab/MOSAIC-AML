"""DESCRIPTIVE, run after exp45 and exp46 and not a test of anything: what changes, for every signature on every set of patients, if the shipped fusion
caller is retrained with Leucegene added (version 4) - at the app's own cut-offs and words, nothing tuned.

Each set is scored by a model that never saw it: TCGA-LAML, TARGET-AML marrow and Leucegene by copies built without the cohort (the TARGET-AML blood-only
children by the copy without TARGET-AML), BeatAML out of fold (donor-grouped, exp31's way), FIMM and AMLCG by the final models (neither is ever trained on).
Version 3 is retrained by the same code in the same run, so the only difference is the training set. Output: results/exp47_v4_changes.json."""
import os, sys, json, time, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy.special import expit
from sklearn.model_selection import StratifiedGroupKFold, GroupKFold
import round2_lib as R
from round2_lib import NAMES, D, T
import train_fusion_pooled as TP
import exp45_fusion_v4_lib as F45
from lib_acc import PIPELINE, wilson_lower, auroc

SETS = {"v3": ["BeatAML", "TCGA-LAML", "TARGET-AML"], "v4": ["BeatAML", "TCGA-LAML", "TARGET-AML", "Leucegene"]}
CUT = TP.CUT
CEILING = {"complex_or_del7"}                       # never rated above "possible" by the report
t0 = time.time()

cs = R.load_all(); cs["Leucegene"] = F45.leucegene()
elig = TP.eligible_beataml(cs)
panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
pb = np.load(os.path.join(D if os.path.exists(os.path.join(D, "target_pb.npz")) else os.path.join(HERE, "data"), "target_pb.npz"), allow_pickle=True)
rp, pm = panel.rp(pb["X_ext"]); pre_pb = dict(rp=rp, pm=pm)


def beataml_oof(names, j):
    """exp31's out-of-fold scores of every BeatAML specimen for the models trained on `names`."""
    cat = NAMES[j]; C, cw = TP.CONFIG[cat]
    names = [n for n in names if n not in TP.NOT_FROM.get(cat, ())]
    ys, gs, rps, idx = [], [], [], {}
    for n in names:
        y = TP.labels(cs, n, j); ok = np.isfinite(y)
        if n == "BeatAML":
            ok = ok & elig
        idx[n] = np.where(ok)[0]
        ys.append(y[ok].astype(int)); gs.append(np.array([n + ":" + str(g) for g in cs[n]["groups"][ok]])); rps.append(pre[n]["rp"][ok])
    ref = np.median(np.vstack(rps), axis=0).astype(np.float32)
    X = np.vstack([panel.feats(r, pre[n]["pm"], ref) for r, n in zip(rps, names)]); y = np.concatenate(ys); g = np.concatenate(gs)
    n_ba = len(idx["BeatAML"])
    mu, sd = R.standardise(X)
    final = R.fit_lr(np.clip((X - mu) / sd, -5, 5), y, C, cw)
    ns = max(2, min(5, len(set(g[y == 1]))))
    try:
        folds = list(StratifiedGroupKFold(ns, shuffle=True, random_state=0).split(X, y, g))
    except Exception:
        folds = list(GroupKFold(ns).split(X, y, g))
    lab = TP.labels(cs, "BeatAML", j)
    others = np.where(~elig & np.isfinite(lab))[0]
    Xo = panel.feats(pre["BeatAML"]["rp"][others], pre["BeatAML"]["pm"], ref)
    donors = np.array([str(x) for x in cs["BeatAML"]["groups"]])
    oof, dec_o = np.zeros(len(y)), np.full(len(others), np.nan)
    for tri, tei in folds:
        mu_f, sd_f = R.standardise(X[tri])
        est = R.fit_lr(np.clip((X[tri] - mu_f) / sd_f, -5, 5), y[tri], C, cw)
        oof[tei] = est.decision_function(np.clip((X[tei] - mu_f) / sd_f, -5, 5))
        test_groups = set(g[tei])
        sel = [k for k, r in enumerate(others) if ("BeatAML:" + donors[r]) in test_groups]
        if sel:
            Z = np.clip((Xo[sel] - mu_f) / sd_f, -5, 5); Z[:, :panel.n][:, ~pre["BeatAML"]["pm"]] = 0.0
            dec_o[sel] = est.decision_function(Z)
    a, b = R.platt(oof, y)
    left = [k for k in range(len(others)) if not np.isfinite(dec_o[k])]
    if left:
        Z = np.clip((Xo[left] - mu) / sd, -5, 5); Z[:, :panel.n][:, ~pre["BeatAML"]["pm"]] = 0.0
        dec_o[left] = final.decision_function(Z)
    p = np.full(len(lab), np.nan)
    p[idx["BeatAML"]] = expit(a * oof[:n_ba] + b)
    p[others] = expit(a * dec_o + b)
    return p


def package(models, train_names):
    """The runtime's model file, made as train_fusion_pooled.py makes it (used here to score AMLCG through the app's own code)."""
    return {"version": "candidate", "genes_ens": [str(x) for x in np.array(R._G)[panel.idx]], "genes_sym": list(panel.sym), "arm_names": panel.arm_names,
            "arm_to_idx": panel.arm_to_idx, "fusion_modules": T.FUSION_MODULES,
            "models": {n: {"coef": m["coef"], "intercept": m["intercept"], "mu": m["mu"], "sd": m["sd"], "ref_med": m["ref_med"], "platt_a": m["platt_a"], "platt_b": m["platt_b"],
                           "oof_sorted": np.sort(m["oof"]).astype(np.float32), "cv_auroc": 0.0, "cv_auprc": 0.0, "cv_brier": 0.0, "n_train": int(len(m["y"])),
                           "n_pos": int(m["y"].sum()), "external_fimm": {}} for n, m in models.items()},
            "training": {"cohorts": train_names}, "note": "candidate"}


def amlcg_probs(pkl):
    sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
    import bulk_fusion_gate_layer as FG
    z = np.load(os.path.join(D if os.path.exists(os.path.join(D, "amlcg.npz")) else os.path.join(HERE, "data"), "amlcg.npz"), allow_pickle=True)
    X, genes = z["X"], [str(g) for g in z["genes"]]
    P = np.full((len(X), 5), np.nan)
    for i in range(len(X)):
        for p in FG.predict_bulk_fusions(pd.Series(X[i], index=genes), model_path=pkl)["predictions"]:
            P[i, NAMES.index(p["fusion"])] = p["calibrated_probability"]
    # the labels exp32 uses: cytogenetic classes; APL was excluded by the trials
    CYTO = {"inv16": {"inv16/t(16;16)"}, "t8_21": {"t(8;21)"}, "kmt2a": {"t(v;11)(v;q23)", "t(9;11)"}, "complex_or_del7": {"Complex Cytogenetics", "del(7q)/monosomy 7"}}
    cyto = z["cyto"].astype(str); fus = np.full((len(X), 5), np.nan)
    for j, n in enumerate(NAMES):
        if n in CYTO:
            ok = (cyto != "NA") & ~np.isin(cyto, ["del(5q)/monosomie 5"] if n == "complex_or_del7" else [])
            fus[ok, j] = np.isin(cyto[ok], list(CYTO[n])).astype(float)
    return P, fus


def measure(y, p, j):
    ok = np.isfinite(y) & np.isfinite(p)
    y, p = y[ok].astype(int), p[ok]
    if y.sum() == 0:
        return None
    cut = CUT[NAMES[j]]
    call = p >= cut
    tp, fp, fn, tn = int((call & (y == 1)).sum()), int((call & (y == 0)).sum()), int((~call & (y == 1)).sum()), int((~call & (y == 0)).sum())
    q = np.clip(p, 1e-4, 1 - 1e-4)
    likely = (p >= 0.5) & (NAMES[j] not in CEILING)
    possible = (p >= 0.2) & ~likely
    unlikely = p < 0.2
    return {"cases": int(y.sum()), "patients": int(len(y)), "found": tp, "false_alarms": fp, "recall": round(tp / (tp + fn), 4),
            "precision": round(tp / (tp + fp), 4) if tp + fp else None, "recall_low": round(wilson_lower(tp, tp + fn), 4),
            "precision_low": round(wilson_lower(tp, tp + fp), 4) if tp + fp else None, "errors": fp + fn,
            "auroc": round(float(auroc(y, p)), 4) if 0 < y.sum() < len(y) else None,
            "log_loss": round(float(-np.mean(y * np.log(q) + (1 - y) * np.log(1 - q))), 4), "brier": round(float(np.mean((p - y) ** 2)), 4),
            "mean_stated": round(float(p.mean()), 4), "real_share": round(float(y.mean()), 4),
            "words": {w: {"rows": int(m.sum()), "real": int(y[m].sum())} for w, m in (("likely", likely), ("possible", possible), ("unlikely", unlikely))}}


if __name__ == "__main__":
    out = {"note": __doc__.split("\n")[0], "signatures": {}}
    finals = {}
    scores = {}
    for tag, members in SETS.items():
        finals[tag] = {NAMES[j]: TP.train(cs, pre, panel, members, j, elig) for j in range(5)}
        S = scores[tag] = {}
        for j in range(5):
            for te in ("TCGA-LAML", "TARGET-AML", "Leucegene"):
                if te == "TARGET-AML" and NAMES[j] == "t15_17":
                    continue
                m = TP.train(cs, pre, panel, [c for c in members if c != te], j, elig)
                S.setdefault(te, np.full((len(cs[te]["fus"]), 5), np.nan))[:, j] = TP.predict(m, panel, pre[te])
                if te == "TARGET-AML":
                    S.setdefault("TARGET blood", np.full((len(pb["cases"]), 5), np.nan))[:, j] = TP.predict(m, panel, pre_pb)
            S.setdefault("BeatAML", np.full((len(cs["BeatAML"]["fus"]), 5), np.nan))[:, j] = beataml_oof(members, j)
            S.setdefault("FIMM", np.full((len(cs["FIMM"]["fus"]), 5), np.nan))[:, j] = TP.predict(finals[tag][NAMES[j]], panel, pre["FIMM"])
        print("%s scored | %.0fs" % (tag, time.time() - t0), flush=True)
    # AMLCG through the app's runtime, one patient at a time (as score_amlcg.py)
    amlcg_P = {}
    for tag in SETS:
        path = os.path.join(HERE, "data", "fusion_%s_candidate.pkl" % tag)
        with open(path, "wb") as fh:
            pickle.dump(package(finals[tag], SETS[tag]), fh)
        amlcg_P[tag], amlcg_fus = amlcg_probs(path)

    TRUTH = {"TCGA-LAML": cs["TCGA-LAML"]["fus"], "TARGET-AML": cs["TARGET-AML"]["fus"], "Leucegene": cs["Leucegene"]["fus"], "TARGET blood": pb["fus"],
             "BeatAML": cs["BeatAML"]["fus"], "FIMM": cs["FIMM"]["fus"], "AMLCG": amlcg_fus}
    fimm_pid = np.array(["_".join(str(i).split("_")[:2]) for i in cs["FIMM"]["ids"]])
    for j, n in enumerate(NAMES):
        rec = out["signatures"][n] = {}
        for te in list(TRUTH):
            for tag in SETS:
                p = amlcg_P[tag][:, j] if te == "AMLCG" else scores[tag][te][:, j]
                y = np.asarray(TRUTH[te][:, j], float)
                if te == "FIMM":                                    # per patient: the mean of a patient's specimens
                    ids = sorted(set(fimm_pid[np.isfinite(y)]))
                    p = np.array([p[(fimm_pid == u) & np.isfinite(y)].mean() for u in ids]); y = np.array([y[(fimm_pid == u) & np.isfinite(y)].max() for u in ids])
                m = measure(y, p, j)
                if m:
                    rec.setdefault(te, {})[tag] = m
        for te, v in rec.items():
            if "v3" in v and "v4" in v:
                a, b = v["v3"], v["v4"]
                print("%-16s %-13s cases %3d | found %3d -> %3d | false %3d -> %3d | errors %3d -> %3d | log-loss %.4f -> %.4f | AUROC %s -> %s | likely real/rows %d/%d -> %d/%d" % (
                    n, te, a["cases"], a["found"], b["found"], a["false_alarms"], b["false_alarms"], a["errors"], b["errors"], a["log_loss"], b["log_loss"], a["auroc"], b["auroc"],
                    a["words"]["likely"]["real"], a["words"]["likely"]["rows"], b["words"]["likely"]["real"], b["words"]["likely"]["rows"]), flush=True)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "results", "exp47_v4_changes.json"), "w"), indent=1)
    print("wrote results/exp47_v4_changes.json | %.0fs" % (time.time() - t0))
