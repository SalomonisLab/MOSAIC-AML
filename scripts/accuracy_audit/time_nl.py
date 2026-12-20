import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
import models_acc as M
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
sc = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
j = cats.index("NPM1_exon12_frameshift"); y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
tr = np.arange(len(yv))[: int(len(yv) * 0.8)]; te = np.arange(len(yv))[int(len(yv) * 0.8):]
for name in ["ridge_var6000", "hgb_sup300", "et_sup1500"]:
    t = time.time(); s = M.REGISTRY[name](sc[ok][tr], yv[tr], sc[ok][te]); print(name, "%.1fs" % (time.time() - t), "AUROC %.3f" % auroc(yv[te], s), flush=True)
