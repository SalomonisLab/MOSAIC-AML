"""Quick screen: does a second-level model that sees ALL 50 first-level out-of-fold scores beat the first-level score alone?
(standard stacking evaluation: level-2 CV over level-1 OOF predictions; slightly optimistic, used only to decide whether to run the full nested version)"""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
z = np.load(os.path.join(D, "oof_sweep.npz"), allow_pickle=True)
name = sys.argv[1] if len(sys.argv) > 1 else "ridge_var6000"
n = L.shape[0]
S = np.full((n, len(cats)), np.nan)
valid = []
for j, c in enumerate(cats):
    k = name + "||" + c
    if k not in z.files: continue
    ok = ~np.isnan(L[:, j]); S[np.where(ok)[0], j] = z[k]; valid.append(j)
S = S[:, valid]; vc = [cats[j] for j in valid]
colmean = np.nanmean(S, 0); S = np.where(np.isnan(S), colmean, S)
S = (S - S.mean(0)) / (S.std(0) + 1e-9)
tot1 = tot2 = 0; res = []
for jj, j in enumerate(valid):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int); g = subj[ok]
    if yv.sum() < 8: continue
    a1 = auroc(yv, S[ok, jj])
    oof2 = np.full(len(yv), np.nan)
    splitter = StratifiedGroupKFold(5, shuffle=True, random_state=1).split(np.zeros(len(yv)), yv, g)
    for tr, te in splitter:
        m = LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000).fit(S[ok][tr], yv[tr])
        oof2[te] = m.decision_function(S[ok][te])
    a2 = auroc(yv, oof2)
    res.append((c, int(yv.sum()), a1, a2))
print("%-36s %4s %7s %7s %7s" % ("category", "npos", "level-1", "stacked", "diff"))
for c, p, a1, a2 in res: print("%-36s %4d %7.3f %7.3f %+7.3f" % (c, p, a1, a2, a2 - a1))
print("mean level-1 %.4f | mean stacked %.4f | categories improved: %d of %d" % (np.mean([r[2] for r in res]), np.mean([r[3] for r in res]), sum(1 for r in res if r[3] > r[2]), len(res)))
