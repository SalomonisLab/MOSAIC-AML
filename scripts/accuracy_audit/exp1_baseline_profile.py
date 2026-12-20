import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from lib_acc import *
z = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ship = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
cats = sorted({k.split("__")[0] for k in z.files})
rows = []
tot = dict(P=0, N=0, in_tp=0, in_calls=0, out_neg=0, out_miss=0)
print("%-36s %4s %5s %6s | %-27s | %-31s | %s" % ("category", "npos", "prev", "AUROC", "RULE-IN (precision LB>=95%)", "RULE-OUT (misses <=5% carriers)", "acc@F1thr"))
for c in cats:
    y = z[c + "__y"]; s = z[c + "__oof"]
    p = committed_profile(y, s)
    a = auroc(y, s)
    # plain accuracy at the deployed F1-max rule (percentile threshold)
    srt = np.sort(s); pct = np.searchsorted(srt, s, side="right") / len(s)
    thr = ship[c]["threshold"]; pred = (pct >= thr).astype(int)
    acc = float((pred == y).mean())
    rows.append((c, p, a, acc))
    print("%-36s %4d %5.3f %6.3f | recall %5.2f (%2d/%2d calls, prec %.2f) | spec %5.2f (cleared %3d, missed %d)    | %.3f" % (
        c, p["P"], p["prevalence"], a, p["in_recall"], p["in_tp"], p["in_calls"], p["in_prec"] if p["in_calls"] else float("nan"),
        p["out_spec"], p["out_neg"], p["out_miss"], acc))
n95 = [r for r in rows if r[1]["in_recall"] >= 0.5]
print("\ncategories with a rule-in zone (precision LB>=95%%): %d of %d; with recall >= 50%%: %d; recall >= 25%%: %d" % (
    sum(1 for r in rows if r[1]["in_calls"] > 0), len(rows), len(n95), sum(1 for r in rows if r[1]["in_recall"] >= 0.25)))
print("pooled over categories: carriers recovered at precision-LB>=95%%: %d of %d (%.1f%%)" % (
    sum(r[1]["in_tp"] for r in rows), sum(r[1]["P"] for r in rows), 100 * sum(r[1]["in_tp"] for r in rows) / sum(r[1]["P"] for r in rows)))
print("mean plain accuracy at deployed rule: %.3f; min %.3f" % (np.mean([r[3] for r in rows]), min(r[3] for r in rows)))
print("mean rule-out specificity (clear non-carriers at <=5%% carriers missed): %.3f" % np.mean([r[1]["out_spec"] for r in rows]))
