import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tcats = [str(c) for c in tc["cats"]]; tL = tc["L"]
def op_points(y, s):
    """Candidate cut-offs on out-of-fold scores: F1-max (the deployed kind), Youden J (max sensitivity+specificity-1), and a 'specific' one with specificity >= 0.95."""
    o = np.argsort(-s, kind="mergesort"); ys = y[o]; ss = s[o]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys); P = ys.sum(); N = len(ys) - P
    last = np.r_[ss[1:] != ss[:-1], True]
    idx = np.where(last)[0]
    sens = tp[idx] / P; spec = 1 - fp[idx] / N; prec = tp[idx] / (tp[idx] + fp[idx]); f1 = 2 * prec * sens / (prec + sens + 1e-12)
    cuts = ss[idx]
    out = {"f1": cuts[np.argmax(f1)], "youden": cuts[np.argmax(sens + spec - 1)]}
    ok = np.where(spec >= 0.95)[0]
    out["spec95"] = cuts[ok[np.argmax(sens[ok])]] if len(ok) else np.inf
    return out
def metrics(y, s, t):
    pred = s >= t; tp = int((pred & (y == 1)).sum()); fp = int((pred & (y == 0)).sum()); fn = int((~pred & (y == 1)).sum()); tn = int((~pred & (y == 0)).sum())
    return tp, fp, fn, tn
for tag in ["lr_var6000_C0.02", "ridge_var6000_a1000"]:
    z = np.load(os.path.join(D, "ext_%s.npz" % tag), allow_pickle=True); cats = sorted({k.split("||")[0] for k in z.files})
    print("\n=====", tag, "=====  (cut-offs chosen on BeatAML out-of-fold scores only)")
    for rule in ["f1", "youden", "spec95"]:
        agg_o = np.zeros(4); agg_t = np.zeros(4); ba_acc = []; ba_bal = []; tc_acc = []; tc_bal = []
        for c in cats:
            yb = z[c + "||y"]; sb = z[c + "||oof"]; st = z[c + "||tcga"]; k = tcats.index(c); ty = tL[:, k]; ok = ~np.isnan(ty); yt = ty[ok].astype(int); stt = st[ok]
            t = op_points(yb, sb)[rule]
            mo = metrics(yb, sb, t); agg_o += mo
            ba_acc.append((mo[0] + mo[3]) / len(yb)); ba_bal.append(0.5 * (mo[0] / max(mo[0] + mo[2], 1) + mo[3] / max(mo[3] + mo[1], 1)))
            if yt.sum() >= 5:
                mt = metrics(yt, stt, t); agg_t += mt
                tc_acc.append((mt[0] + mt[3]) / len(yt)); tc_bal.append(0.5 * (mt[0] / max(mt[0] + mt[2], 1) + mt[3] / max(mt[3] + mt[1], 1)))
        def summ(a): tp, fp, fn, tn = a; return "sens %.2f spec %.3f prec %.2f" % (tp / (tp + fn), tn / (tn + fp), tp / max(tp + fp, 1))
        print("%-7s BeatAML OOF: %s | mean plain acc %.3f, mean balanced acc %.3f || TCGA (21 cats with >=5 carriers): %s | mean plain acc %.3f, mean balanced acc %.3f" % (rule, summ(agg_o), np.mean(ba_acc), np.mean(ba_bal), summ(agg_t), np.mean(tc_acc), np.mean(tc_bal)))
