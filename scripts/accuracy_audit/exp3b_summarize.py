import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from sklearn.metrics import average_precision_score
from lib_acc import *
z = np.load(os.path.join(D, "oof_sweep.npz"), allow_pickle=True)
cats = sorted({k.split("||")[1] for k in z.files if k.startswith("_y||")})
models = sorted({k.split("||")[0] for k in z.files if not k.startswith("_y")})
Y = {c: z["_y||" + c] for c in cats}
def stats(get):
    aucs, aps, r95, r90, P = [], [], 0, 0, 0
    for c in cats:
        y = Y[c]; s = get(c)
        if s is None: return None
        aucs.append(auroc(y, s)); aps.append(average_precision_score(y, s))
        r95 += committed_profile(y, s, 0.95, 0.0)["in_tp"]; r90 += committed_profile(y, s, 0.90, 0.0)["in_tp"]; P += int(y.sum())
    return np.mean(aucs), np.mean(aps), r95, r90, P
def zs(s): return (s - s.mean()) / (s.std() + 1e-9)
print("%-34s %7s %7s %10s %10s" % ("model", "AUROC", "meanAP", "rec@95%", "rec@90%"))
for m in models:
    st = stats(lambda c: z.get(m + "||" + c) if (m + "||" + c) in z.files else None)
    if st: print("%-34s %7.4f %7.4f %4d(%4.1f%%) %4d(%4.1f%%)" % (m, st[0], st[1], st[2], 100 * st[2] / st[4], st[3], 100 * st[3] / st[4]))
# ensembles of two/three of the strongest candidates
cand = [m for m in ["ridge_var6000", "ridge_var6000_a300", "ridge_var6000_a1000", "svm_var6000", "et_sup1500", "lr_var6000_C0.1", "lr_all14k_C0.01", "centroid_var6000", "lda_shr0.9"] if m in models]
print("\nensembles (mean of z-scored out-of-fold scores):")
for r in (2, 3):
    for combo in itertools.combinations(cand, r):
        st = stats(lambda c: np.mean([zs(z[m + "||" + c]) for m in combo], axis=0))
        if st and (st[0] > 0.84 or st[2] / st[4] > 0.17): print("%-70s %7.4f %7.4f %4d(%4.1f%%) %4d(%4.1f%%)" % (" + ".join(combo), st[0], st[1], st[2], 100 * st[2] / st[4], st[3], 100 * st[3] / st[4]))
