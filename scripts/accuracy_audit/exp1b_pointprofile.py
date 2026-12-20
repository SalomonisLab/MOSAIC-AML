import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from lib_acc import *
z = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
cats = sorted({k.split("__")[0] for k in z.files})

def rule_in_point(y, s, target=0.95, min_calls=3):
    y = np.asarray(y).astype(int); s = np.asarray(s, float)
    o = np.argsort(-s, kind="mergesort"); ys = y[o]; ss = s[o]
    tp = np.cumsum(ys); k = np.arange(1, len(ys) + 1)
    last = np.r_[ss[1:] != ss[:-1], True]
    best = None
    for i in np.where(last)[0]:
        if k[i] >= min_calls and tp[i] / k[i] >= target and (best is None or tp[i] > best[0]):
            best = (int(tp[i]), int(k[i]), float(ss[i]))
    return best

print("%-36s %4s %6s | rule-in (observed precision >= 95%%, >=3 calls)       | rule-in at precision >= 90%%" % ("category", "npos", "AUROC"))
rows = []
for c in cats:
    y = z[c + "__y"]; s = z[c + "__oof"]; P = int(y.sum())
    b95 = rule_in_point(y, s, 0.95); b90 = rule_in_point(y, s, 0.90)
    a = auroc(y, s)
    rows.append((c, P, a, b95, b90))
    f = lambda b: ("recall %5.2f (%3d/%3d calls, prec %.3f, Wilson LB %.2f)" % (b[0] / P, b[0], b[1], b[0] / b[1], wilson_lower(b[0], b[1]))) if b else "none"
    print("%-36s %4d %6.3f | %-58s | %s" % (c, P, a, f(b95), ("recall %.2f (%d/%d)" % (b90[0] / P, b90[0], b90[1])) if b90 else "none"))
tp95 = sum(r[3][0] for r in rows if r[3]); P_all = sum(r[1] for r in rows)
print("\ncategories with any rule-in zone at 95%%: %d/%d | recall>=50%%: %d | recall>=25%%: %d | pooled carriers recovered %d/%d (%.1f%%)" % (
    sum(1 for r in rows if r[3]), len(rows), sum(1 for r in rows if r[3] and r[3][0] / r[1] >= 0.5), sum(1 for r in rows if r[3] and r[3][0] / r[1] >= 0.25), tp95, P_all, 100 * tp95 / P_all))
