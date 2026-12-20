import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from joblib import Parallel, delayed
from sklearn.linear_model import RidgeClassifier
from lib_acc import *
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
sc_ba = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc_tc = rank_probit(tc["X"]); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
mb = sc_ba.mean(0); mt = sc_tc.mean(0)
print("genes: %d | mean rank-probit BeatAML vs TCGA correlation %.3f" % (len(mb), np.corrcoef(mb, mt)[0, 1]))
# per-gene cohort stability: difference of cohort means relative to within-cohort sd
sb = sc_ba.std(0); st = sc_tc.std(0)
dz = np.abs(mb - mt) / np.sqrt(0.5 * (sb ** 2 + st ** 2) + 1e-6)
print("per-gene standardized cohort difference |d|: median %.2f, 75th %.2f, 90th %.2f" % (np.median(dz), np.percentile(dz, 75), np.percentile(dz, 90)))
SETS = {"all (deployed)": np.ones(len(mb), bool),
        "expressed in both (mean rp > -1 in each)": (mb > -1.0) & (mt > -1.0),
        "cohort-stable (|d| < 1.0)": dz < 1.0,
        "stable & expressed": (dz < 1.0) & (mb > -1.0) & (mt > -1.0),
        "cohort-stable (|d| < 0.5)": dz < 0.5}
for k, v in SETS.items(): print("  %-44s %5d genes" % (k, int(v.sum())))
def fit_ridge(a, y, b, keep, alpha=1000.0, k=6000):
    ids = np.where(keep)[0]; a2 = a[:, ids]; b2 = b[:, ids]
    sel = np.argsort(a2.var(0))[::-1][:min(k, a2.shape[1])]
    A = a2[:, sel]; mu = A.mean(0); sd = np.maximum(A.std(0), 0.15); A = np.clip((A - mu) / sd, -5, 5); Bm = np.clip((b2[:, sel] - mu) / sd, -5, 5)
    return RidgeClassifier(alpha=alpha, class_weight="balanced").fit(A, y).decision_function(Bm)
def job(j, key):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6: return None
    keep = SETS[key]
    oof = cv_oof(sc_ba[ok], yv, subj[ok], fit_fn=lambda a, yy, b: fit_ridge(a, yy, b, keep))
    s_t = fit_ridge(sc_ba[ok], yv, sc_tc, keep)
    return c, yv, oof, s_t
print("\n%-44s %8s %8s | %-14s | %s" % ("feature set", "BA OOF", "TCGA", "rule-in on TCGA", "TCGA bal-acc at Youden cut (from BA OOF)"))
for key in SETS:
    res = [r for r in Parallel(n_jobs=12)(delayed(job)(j, key) for j in range(len(cats))) if r]
    ao, at = [], []; tp = fp = 0; bal = []
    for c, yv, o, s in res:
        ao.append(auroc(yv, o)); k = tcats.index(c); ty = tL[:, k]; ok = ~np.isnan(ty); tyv = ty[ok].astype(int); ts = s[ok]
        if tyv.sum() >= 5: at.append(auroc(tyv, ts))
        order = np.argsort(-o, kind="mergesort"); ys = yv[order]; ss = o[order]; tpc = np.cumsum(ys); kk = np.arange(1, len(ys) + 1); last = np.r_[ss[1:] != ss[:-1], True]; cut = None
        for i in np.where(last)[0]:
            if kk[i] >= 3 and tpc[i] / kk[i] >= 0.95 and (cut is None or tpc[i] > cut[1]): cut = (float(ss[i]), int(tpc[i]))
        if cut:
            m = ts >= cut[0]; tp += int((m & (tyv == 1)).sum()); fp += int((m & (tyv == 0)).sum())
        if tyv.sum() >= 5:
            P_ = yv.sum(); N_ = len(yv) - P_; srt = np.argsort(-o); tpa = np.cumsum(yv[srt]); fpa = np.cumsum(1 - yv[srt]); jj = np.argmax(tpa / P_ - fpa / N_); t = o[srt][jj]
            pr = ts >= t; sens = (pr & (tyv == 1)).sum() / tyv.sum(); spec = (~pr & (tyv == 0)).sum() / (tyv == 0).sum(); bal.append(0.5 * (sens + spec))
    print("%-44s %8.4f %8.4f | %2d TP %2d FP     | %.3f" % (key, np.mean(ao), np.mean(at), tp, fp, np.mean(bal)))
