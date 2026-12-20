import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys, json, time
import numpy as np
from joblib import Parallel, delayed
from lib_acc import *
t0 = time.time()
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
ship = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
sc = rank_probit(B["X"])
print("scaled", sc.shape, "%.0fs" % (time.time() - t0))
np.save(os.path.join(D, "ba_rankprobit.npy"), sc.astype(np.float32))

def one(j):
    c = cats[j]
    y = L[:, j]; ok = ~np.isnan(y)
    yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6:
        return c, None
    oof = cv_oof(sc[ok], yv, subj[ok])
    return c, (np.where(ok)[0], oof, yv)

res = Parallel(n_jobs=12)(delayed(one)(j) for j in range(len(cats)))
rows = []; store = {}
for c, r in res:
    if r is None:
        continue
    idx, oof, yv = r
    a = auroc(yv, oof)
    s = ship.get(c)
    rows.append((c, int(yv.sum()), a, s["cv_auroc"] if s else None))
    store[c] = dict(idx=idx, oof=oof, y=yv)
print("%-38s %4s %7s %7s" % ("category", "npos", "mine", "shipped"))
diffs = []
for c, n, a, sa in rows:
    print("%-38s %4d %7.3f %7s" % (c, n, a, sa))
    if sa is not None:
        diffs.append(abs(a - sa))
print("categories", len(rows), "mean AUROC mine %.4f" % np.mean([r[2] for r in rows if r[3] is not None]), "shipped %.4f" % np.mean([r[3] for r in rows if r[3] is not None]),
      "| max |diff| %.4f, median %.4f" % (max(diffs), np.median(diffs)))
np.savez_compressed(os.path.join(D, "oof_shipped.npz"), **{c + "__" + k: v for c, d in store.items() for k, v in d.items()})
print("done %.0fs" % (time.time() - t0))
