"""Does one global correction for the cohort shift (a slope and intercept on the log-odds) fix the TCGA-LAML overconfidence?
Fitted on half of TCGA-LAML, tested on the other half (twice, swapping), compared with the likelihood as the report shows it."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from lib_acc import *
import json
mod = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True); tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
cats = [str(c) for c in ts["cats"]]; tcats = [str(c) for c in tc["cats"]]; CAL = ts["CAL"]; L = tc["L"]
P, Y, G = [], [], []
for j, c in enumerate(cats):
    k = tcats.index(c); ok = ~np.isnan(L[:, k]) & ~np.isnan(CAL[:, j])
    P.append(CAL[ok, j]); Y.append(L[ok, k]); G.append(np.where(ok)[0])
P = np.concatenate(P); Y = np.concatenate(Y).astype(int); G = np.concatenate(G)                  # G: the patient each row belongs to
lg = lambda p: np.log(np.clip(p, 1e-4, 1 - 1e-4) / (1 - np.clip(p, 1e-4, 1 - 1e-4)))
brier = lambda p, y: float(np.mean((p - y) ** 2))
print("rows", len(P), "mutated %.3f" % Y.mean(), "| Brier as shown %.4f" % brier(P, Y))
full = LogisticRegression(C=1e6).fit(lg(P).reshape(-1, 1), Y)
print("pooled recalibration: slope %.3f intercept %.3f" % (full.coef_[0][0], full.intercept_[0]))
rng = np.random.RandomState(0); pats = np.unique(G); res = []
for rep in range(20):
    perm = rng.permutation(pats); half = set(perm[: len(pats) // 2])
    a = np.array([g in half for g in G])
    for tr, te in ((a, ~a), (~a, a)):
        m = LogisticRegression(C=1e6).fit(lg(P[tr]).reshape(-1, 1), Y[tr])
        p2 = m.predict_proba(lg(P[te]).reshape(-1, 1))[:, 1]
        res.append((brier(P[te], Y[te]), brier(p2, Y[te])))
res = np.array(res)
print("split-half (patients), 20 repeats x 2: Brier as shown %.4f -> recalibrated %.4f (smaller is better)" % (res[:, 0].mean(), res[:, 1].mean()))
top = P >= 0.5
print("rows shown >= 50%%: %d, really mutated %.1f%%; after the global correction the same rows would read on average %.0f%% instead of %.0f%%" % (top.sum(), 100 * Y[top].mean(), 100 * full.predict_proba(lg(P[top]).reshape(-1, 1))[:, 1].mean(), 100 * P[top].mean()))
