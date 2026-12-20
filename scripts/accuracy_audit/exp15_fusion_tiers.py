import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
z = np.load(os.path.join(D, "tcga_fusion_gate_scores.npz"), allow_pickle=True); t = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
P = z["P"]; CALL = z["CALL"]; names = [str(n) for n in z["names"]]; F = t["fus"]
out = {}
print("%-16s %3s | deployed call: %-26s | p>=50%% (likely)      | 20-50%% (possible)   | <20%% (unlikely)   | AUROC" % ("signature", "pos", "TP/found  FP  precision"))
agg = {k: [0, 0] for k in ("likely", "possible", "unlikely")}
for j, n in enumerate(names):
    y = F[:, j].astype(int); p = P[:, j]; c = CALL[:, j].astype(bool)
    tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    def tier(lo, hi):
        m = (p >= lo) & (p < hi); return int(m.sum()), int(y[m].sum())
    lk, ps, ul = tier(0.5, 1.01), tier(0.2, 0.5), tier(-1, 0.2)
    for k, v in (("likely", lk), ("possible", ps), ("unlikely", ul)): agg[k][0] += v[0]; agg[k][1] += v[1]
    out[n] = dict(n=int(len(y)), positives=int(y.sum()), called_tp=tp, called_fp=fp, missed_fn=fn, true_neg=tn, likely=dict(rows=lk[0], really=lk[1]), possible=dict(rows=ps[0], really=ps[1]), unlikely=dict(rows=ul[0], really=ul[1]), auroc=float(auroc(y, p)))
    print("%-16s %3d | %2d TP  %2d FP  found %2d of %2d   prec %-5s | %3d rows, %3d real   | %3d rows, %3d real | %3d rows, %3d real | %.3f" % (n, y.sum(), tp, fp, tp, y.sum(), ("%.0f%%" % (100 * tp / (tp + fp))) if tp + fp else "-", lk[0], lk[1], ps[0], ps[1], ul[0], ul[1], auroc(y, p)))
print("\nall five signatures pooled (755 rows):", {k: ("%d rows, %d real (%.0f%%)" % (v[0], v[1], 100 * v[1] / max(v[0], 1))) for k, v in agg.items()})
json.dump(out, open(os.path.join(D, "fusion_tiers.json"), "w"), indent=1)
