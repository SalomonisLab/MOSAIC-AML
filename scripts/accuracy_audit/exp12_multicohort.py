"""Learning-curve across cohorts: how much does adding labelled TCGA samples to BeatAML training help HELD-OUT TCGA samples?
5-fold CV over the 151 TCGA patients (each patient is its own donor). For each category with >=5 TCGA carriers:
 A  BeatAML only (control, same fits)    B  BeatAML + TCGA-train (weight w)    C  TCGA-train only."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from joblib import Parallel, delayed
from sklearn.linear_model import RidgeClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import average_precision_score
from lib_acc import *
B = load_ba(); cats = B["cats"]; L = B["L"]
sc_ba = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc_tc = rank_probit(tc["X"]); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
def fit_ridge_w(A, y, w, Bm, alpha=1000.0, k=6000):
    sel = np.argsort(A.var(0))[::-1][:k]
    a = A[:, sel]; mu = a.mean(0); sd = np.maximum(a.std(0), 0.15); a = np.clip((a - mu) / sd, -5, 5); b = np.clip((Bm[:, sel] - mu) / sd, -5, 5)
    return RidgeClassifier(alpha=alpha, class_weight="balanced").fit(a, y, sample_weight=w).decision_function(b)
CONFIG = [("A BeatAML only", 0.0), ("B BeatAML + TCGA-train w=1", 1.0), ("B BeatAML + TCGA-train w=3", 3.0), ("B BeatAML + TCGA-train w=10", 10.0), ("C TCGA-train only (121)", None)]
def job(c, seed):
    j = cats.index(c); y = L[:, j]; ok = ~np.isnan(y); yb = y[ok].astype(int); Xb = sc_ba[ok]
    k = tcats.index(c); ty = tL[:, k]; tok = ~np.isnan(ty); idx = np.where(tok)[0]; yt = ty[tok].astype(int); Xt = sc_tc[tok]
    out = {}
    skf = StratifiedKFold(5, shuffle=True, random_state=seed)
    for name, w in CONFIG:
        oof = np.full(len(yt), np.nan)
        for tri, tei in skf.split(Xt, yt):
            if w is None:
                if len(set(yt[tri])) < 2: continue
                oof[tei] = fit_ridge_w(Xt[tri], yt[tri], np.ones(len(tri)), Xt[tei])
            else:
                A = np.vstack([Xb, Xt[tri]]) if w > 0 else Xb
                yy = np.r_[yb, yt[tri]] if w > 0 else yb
                ww = np.r_[np.ones(len(yb)), np.full(len(tri), w)] if w > 0 else np.ones(len(yb))
                oof[tei] = fit_ridge_w(A, yy, ww, Xt[tei])
        out[name] = oof
    return c, yt, out
ev = [c for c in cats if c in tcats and np.nansum(tL[:, tcats.index(c)]) >= 5]
print("evaluable categories (>=5 TCGA carriers): %d" % len(ev))
SEEDS = [0, 1, 2]
res = Parallel(n_jobs=12)(delayed(job)(c, s) for c in ev for s in SEEDS)
tab = {name: {c: [] for c in ev} for name, _ in CONFIG}; tabap = {name: {c: [] for c in ev} for name, _ in CONFIG}
for c, yt, out in res:
    for name, o in out.items():
        m = ~np.isnan(o)
        if m.sum() == len(yt): tab[name][c].append(auroc(yt, o)); tabap[name][c].append(average_precision_score(yt, o))
print("\nmean over %d categories x %d CV seeds" % (len(ev), len(SEEDS)))
print("%-34s %8s %8s" % ("training set", "AUROC", "AP"))
for name, _ in CONFIG:
    a = np.mean([np.mean(v) for v in tab[name].values() if v]); p = np.mean([np.mean(v) for v in tabap[name].values() if v])
    print("%-34s %8.4f %8.4f" % (name, a, p))
print("\nper category AUROC (A vs B w=3 vs C):")
for c in ev:
    print("  %-22s n_pos %3d | %.3f | %.3f | %.3f" % (c, int(np.nansum(tL[:, tcats.index(c)])), np.mean(tab["A BeatAML only"][c]), np.mean(tab["B BeatAML + TCGA-train w=3"][c]), np.mean(tab["C TCGA-train only (121)"][c]) if tab["C TCGA-train only (121)"][c] else float("nan")))
