import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["MKL_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time, json
import numpy as np
from joblib import Parallel, delayed
from lib_acc import *
import models_acc as M
t0 = time.time()
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
sc = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
names = sys.argv[1].split(",") if len(sys.argv) > 1 else list(M.REGISTRY)
out_path = os.path.join(D, "oof_sweep.npz")
store = dict(np.load(out_path, allow_pickle=True)) if os.path.exists(out_path) else {}

def job(j, name):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6: return None
    oof = cv_oof(sc[ok], yv, subj[ok], fit_fn=M.REGISTRY[name])
    return j, oof, yv

summ = {}
for name in names:
    if name not in M.REGISTRY: print("unknown", name); continue
    t1 = time.time()
    res = Parallel(n_jobs=12)(delayed(job)(j, name) for j in range(len(cats)))
    aucs = []; tp95 = 0; P = 0
    for r in res:
        if r is None: continue
        j, oof, yv = r
        c = cats[j]; store[name + "||" + c] = oof
        store["_y||" + c] = yv
        a = auroc(yv, oof); aucs.append(a)
        p = committed_profile(yv, oof, target=0.95, z=0.0)
        tp95 += p["in_tp"]; P += int(yv.sum())
    summ[name] = (np.mean(aucs), tp95, P)
    print("%-28s mean AUROC %.4f | carriers recovered at precision>=95%%: %4d of %d (%.1f%%) | %.0fs" % (name, np.mean(aucs), tp95, P, 100 * tp95 / P, time.time() - t1), flush=True)
    np.savez_compressed(out_path, **store)
print("done %.0fs" % (time.time() - t0))
