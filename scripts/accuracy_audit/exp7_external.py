"""Train a candidate recipe on ALL 671 BeatAML AML samples (per category) and score the 151 TCGA-LAML tables.
Scores are mapped to the BeatAML OUT-OF-FOLD reference distribution (the way the deployed predictor makes its percentile), thresholds for
the rule-in zone come from BeatAML OOF alone, then TCGA is the untouched outside check.  usage: exp7_external.py <model-name> [<model-name> ...]
(several names -> mean of z-scored scores, z-scored within the BeatAML OOF reference and TCGA respectively is NOT used: each model's scores are
standardised with the BeatAML OOF mean/sd of that model so the ensemble is defined on the reference scale)."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, json
from joblib import Parallel, delayed
from lib_acc import *
import models_acc as M
names = sys.argv[1:]
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
sc_ba = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
sc_tc = rank_probit(tc["X"]); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
_z = np.load(os.path.join(D, "oof_sweep.npz"), allow_pickle=True)
oofz = {k: _z[k] for k in _z.files if k.split("||")[0] in set(names)}
tag = "+".join(n.split(" ")[0] for n in names)

def job(j):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6: return None
    outs = []
    for n in names:
        o = oofz[n + "||" + c]
        s_t = M.REGISTRY[n](sc_ba[ok], yv, sc_tc)           # fit on all BeatAML rows with a label, score TCGA
        outs.append((o, s_t))
    # reference scale per model = BeatAML OOF mean/sd
    o_all = np.mean([(o - o.mean()) / (o.std() + 1e-9) for o, _ in outs], axis=0)
    t_all = np.mean([(s - o.mean()) / (o.std() + 1e-9) for o, s in outs], axis=0)
    return c, yv, o_all, t_all
res = [r for r in Parallel(n_jobs=12)(delayed(job)(j) for j in range(len(cats))) if r]
out = {}
for c, yv, o, t in res:
    out[c + "||y"] = yv; out[c + "||oof"] = o; out[c + "||tcga"] = t
np.savez_compressed(os.path.join(D, "ext_%s.npz" % tag.replace("/", "_")), **out)
# report
print("model:", names)
print("%-36s %4s %6s %6s | TCGA pos %4s %6s | precision>=95%% rule-in learnt on BeatAML OOF -> TCGA (calls TP/FP)" % ("category", "npos", "OOFauc", "", "", "AUROC"))
tot = [0, 0]; aucs_o = []; aucs_t = []
for c, yv, o, t in res:
    k = tcats.index(c); ty = tL[:, k]; tok = ~np.isnan(ty); tyv = ty[tok].astype(int); ts = t[tok]
    a_o = auroc(yv, o); aucs_o.append(a_o)
    a_t = auroc(tyv, ts) if 0 < tyv.sum() < len(tyv) else float("nan")
    if a_t == a_t and tyv.sum() >= 5: aucs_t.append(a_t)
    # rule-in cut on BeatAML OOF scale (observed precision >= 95%, >=3 calls)
    srt = np.sort(o)[::-1]; order = np.argsort(-o, kind="mergesort"); ys = yv[order]; ss = o[order]; tp = np.cumsum(ys); kk = np.arange(1, len(ys) + 1)
    last = np.r_[ss[1:] != ss[:-1], True]; cut = None
    for i in np.where(last)[0]:
        if kk[i] >= 3 and tp[i] / kk[i] >= 0.95 and (cut is None or tp[i] > cut[1]): cut = (float(ss[i]), int(tp[i]), int(kk[i]))
    line = ""
    if cut:
        m = ts >= cut[0]; rtp = int((m & (tyv == 1)).sum()); rfp = int((m & (tyv == 0)).sum()); tot[0] += rtp; tot[1] += rfp
        line = "OOF %d/%d  -> TCGA %d calls (%d/%d)" % (cut[1], cut[2], rtp + rfp, rtp, rfp)
    print("%-36s %4d %6.3f        | %4d %6.3f | %s" % (c, int(yv.sum()), a_o, int(tyv.sum()), a_t, line))
print("mean OOF AUROC %.4f | mean TCGA AUROC over categories with >=5 TCGA carriers (n=%d): %.4f | pooled rule-in calls on TCGA: %d TP, %d FP (precision %.3f)" % (
    np.mean(aucs_o), len(aucs_t), np.mean(aucs_t), tot[0], tot[1], tot[0] / max(tot[0] + tot[1], 1)))
