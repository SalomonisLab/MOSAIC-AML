"""Out-of-fold scores of the shipped fusion signatures (version 4, each on the cohorts train_fusion_pooled.training gives it; donor-grouped 5-fold) for EVERY
BeatAML specimen.

The RNA-read fusion evidence (scripts/rna_reads/fit_fusion_rates.py) is measured on top of these scores, so they must be honest ones.
* An eligible BeatAML specimen (not a remission specimen, blasts not known to be under 20%) is a training row of the pooled models: its score is the out-of-fold
  score of the pooled cross-validation, made with the same folds, features, standardisation and Platt calibration as train_fusion_pooled.py.
* The other BeatAML specimens are not training rows: each is scored by the fold copy that did not see its donor (a donor with no training row at all is scored
  by the final copy).
Writes data/fusion_v4_beataml_oof.npz: ids, donors, eligible, labels (5 signatures, NaN = not labelled), probs (5 signatures), names.
Run after build_ext.py and build_leucegene_ext.py (and train_fusion_pooled.py, whose recipe this repeats)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, GroupKFold
import round2_lib as R
from round2_lib import NAMES, D
import train_fusion_pooled as TF


def main():
    t0 = time.time()
    cs = R.load_all(); cs["Leucegene"] = R.load_leucegene()
    elig = TF.eligible_beataml(cs)
    panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
    pre = R.precompute(cs, panel)
    ba = cs["BeatAML"]
    ids = np.array([str(i) for i in ba["ids"]])
    donors = np.array([str(g) for g in ba["groups"]])
    pm = pre["BeatAML"]["pm"]
    print("BeatAML specimens %d, eligible %d | %.0fs" % (len(ids), elig.sum(), time.time() - t0), flush=True)
    probs = np.full((len(ids), len(NAMES)), np.nan)
    for j, cat in enumerate(NAMES):
        C, cw = TF.CONFIG[cat]
        names = TF.training(cat)
        ys, gs, rps, idx = [], [], [], {}
        for n in names:                                                       # the training rows, exactly as train_fusion_pooled.train builds them
            y = TF.labels(cs, n, j); ok = np.isfinite(y)
            if n == "BeatAML":
                ok = ok & elig
            idx[n] = np.where(ok)[0]
            ys.append(y[ok].astype(int)); gs.append(np.array([n + ":" + str(g) for g in cs[n]["groups"][ok]])); rps.append(pre[n]["rp"][ok])
        ref = np.median(np.vstack(rps), axis=0).astype(np.float32)
        X = np.vstack([panel.feats(rp, pre[n]["pm"], ref) for rp, n in zip(rps, names)]); y = np.concatenate(ys); g = np.concatenate(gs)
        n_ba = len(idx["BeatAML"])                                            # BeatAML is the first cohort of TRAIN, so its rows come first
        mu, sd = R.standardise(X)
        final = R.fit_lr(np.clip((X - mu) / sd, -5, 5), y, C, cw)
        ns = max(2, min(5, len(set(g[y == 1]))))                              # the same folds as round2_lib.oof_dec
        try:
            folds = list(StratifiedGroupKFold(ns, shuffle=True, random_state=0).split(X, y, g))
        except Exception:
            folds = list(GroupKFold(ns).split(X, y, g))
        lab = TF.labels(cs, "BeatAML", j)
        others = np.where(~elig & np.isfinite(lab))[0]                        # BeatAML specimens that are not training rows
        Xo = panel.feats(pre["BeatAML"]["rp"][others], pm, ref)
        oof, dec_o = np.zeros(len(y)), np.full(len(others), np.nan)
        for tri, tei in folds:
            mu_f, sd_f = R.standardise(X[tri])
            est = R.fit_lr(np.clip((X[tri] - mu_f) / sd_f, -5, 5), y[tri], C, cw)
            oof[tei] = est.decision_function(np.clip((X[tei] - mu_f) / sd_f, -5, 5))
            test_groups = set(g[tei])
            sel = [k for k, r in enumerate(others) if ("BeatAML:" + donors[r]) in test_groups]
            if sel:
                Z = np.clip((Xo[sel] - mu_f) / sd_f, -5, 5); Z[:, :panel.n][:, ~pm] = 0.0
                dec_o[sel] = est.decision_function(Z)
        a, b = R.platt(oof, y)
        left = [k for k in range(len(others)) if not np.isfinite(dec_o[k])]  # donors with no training row
        if left:
            Z = np.clip((Xo[left] - mu) / sd, -5, 5); Z[:, :panel.n][:, ~pm] = 0.0
            dec_o[left] = final.decision_function(Z)
        probs[idx["BeatAML"], j] = expit(a * oof[:n_ba] + b)
        probs[others, j] = expit(a * dec_o + b)
        ok = np.isfinite(probs[:, j]) & np.isfinite(lab)
        print("%-16s BeatAML positives %3d | AUROC all %.3f, eligible %.3f | %d other specimens scored (%d by the final copy) | %.0fs" % (
            cat, int(lab[ok].sum()), roc_auc_score(lab[ok], probs[ok, j]), roc_auc_score(lab[ok & elig], probs[ok & elig, j]), len(others), len(left), time.time() - t0), flush=True)
    np.savez_compressed(os.path.join(D, "fusion_v4_beataml_oof.npz"), ids=ids, donors=donors, eligible=elig, labels=np.stack([TF.labels(cs, "BeatAML", j) for j in range(len(NAMES))], axis=1),
                        probs=probs, names=np.array(NAMES))
    print("saved data/fusion_v4_beataml_oof.npz | %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
