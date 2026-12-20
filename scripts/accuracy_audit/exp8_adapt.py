"""Oracle for cohort alignment: score TCGA after re-centering (and optionally re-scaling) each gene on TCGA's own distribution,
instead of BeatAML's. If the shift between cohorts is mostly a reference offset, thresholds learned on BeatAML should then transfer."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from joblib import Parallel, delayed
from sklearn.linear_model import RidgeClassifier
from lib_acc import *
import models_acc as M
B = load_ba(); cats = B["cats"]; L = B["L"]
sc_ba = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc_tc = rank_probit(tc["X"]); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
_z = np.load(os.path.join(D, "oof_sweep.npz"), allow_pickle=True); NAME = "ridge_var6000_a1000"
oofz = {c: _z[NAME + "||" + c] for c in cats if (NAME + "||" + c) in _z.files}

def fit_scores(a, y, b_list, alpha=1000.0, k=6000):
    sel = M.topvar(a, k); A = a[:, sel]; mu = A.mean(0); sd = np.maximum(A.std(0), 0.15)
    A = np.clip((A - mu) / sd, -5, 5)
    est = RidgeClassifier(alpha=alpha, class_weight="balanced").fit(A, y)
    outs = []
    for mode, b in b_list:
        Bm = b[:, sel]
        if mode == "ref":      Bs = np.clip((Bm - mu) / sd, -5, 5)
        elif mode == "center": Bs = np.clip((Bm - Bm.mean(0)) / sd, -5, 5)
        else:                  Bs = np.clip((Bm - Bm.mean(0)) / np.maximum(Bm.std(0), 0.15), -5, 5)
        outs.append(est.decision_function(Bs))
    return outs

def job(j):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if c not in oofz: return None
    r = fit_scores(sc_ba[ok], yv, [("ref", sc_tc), ("center", sc_tc), ("full", sc_tc)])
    return c, yv, oofz[c], r
res = [r for r in Parallel(n_jobs=12)(delayed(job)(j) for j in range(len(cats))) if r]
modes = ["ref", "center", "full"]
print("TCGA scored with the BeatAML-trained ridge (a=1000); per-gene standardisation of TCGA against: ref = BeatAML (deployed), center = TCGA mean only, full = TCGA mean+sd")
print("%-10s %7s | rule-in zones learnt on BeatAML OOF (observed precision >=95%%) applied to TCGA | mean score shift of non-carriers vs BeatAML OOF" % ("mode", "AUROC"))
for mi, mode in enumerate(modes):
    aucs = []; tp = fp = 0; shifts = []
    for c, yv, o, r in res:
        k = tcats.index(c); ty = tL[:, k]; ok = ~np.isnan(ty); tyv = ty[ok].astype(int); ts = r[mi][ok]
        if tyv.sum() >= 5: aucs.append(auroc(tyv, ts))
        order = np.argsort(-o, kind="mergesort"); ys = yv[order]; ss = o[order]; tpc = np.cumsum(ys); kk = np.arange(1, len(ys) + 1)
        last = np.r_[ss[1:] != ss[:-1], True]; cut = None
        for i in np.where(last)[0]:
            if kk[i] >= 3 and tpc[i] / kk[i] >= 0.95 and (cut is None or tpc[i] > cut[1]): cut = (float(ss[i]), int(tpc[i]))
        if cut:
            m = ts >= cut[0]; tp += int((m & (tyv == 1)).sum()); fp += int((m & (tyv == 0)).sum())
        if (tyv == 0).sum() > 10: shifts.append(ts[tyv == 0].mean() - o[yv == 0].mean())
    print("%-10s %7.4f | %2d TP %2d FP (precision %.2f) | mean shift %+.2f (abs mean %.2f)" % (mode, np.mean(aucs), tp, fp, tp / max(tp + fp, 1), np.mean(shifts), np.mean(np.abs(shifts))))
