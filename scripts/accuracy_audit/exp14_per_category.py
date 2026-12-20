import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
m = json.load(open(os.path.join(D, "shipped_model.json"))); mod = m["models"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
cats = [str(c) for c in ts["cats"]]; CAL = ts["CAL"]; DEC = ts["D"]
sig = lambda x: 1 / (1 + np.exp(-np.clip(x, -20, 20)))
rows = []
for c in cats:
    mm = mod[c]; ca = mm["cv_auroc"]
    rated = ca is not None and ca >= 0.65 and mm.get("platt") and mm["platt"].get("a", 0) > 0
    o = oof[c + "__oof"]; y = oof[c + "__y"]; ok = ~np.isnan(o); yb = y[ok].astype(int); ob = o[ok]
    r = dict(cat=c, rated=bool(rated), ba_n=int(len(yb)), ba_pos=int(yb.sum()), ba_auroc=float(auroc(yb, ob)))
    if rated:
        p = sig(mm["platt"]["a"] * (ob - ob.mean()) / ob.std() + mm["platt"]["b"]); lk = p >= 0.5
        r.update(ba_likely=int(lk.sum()), ba_likely_right=int(yb[lk].sum()))
    k = tcats.index(c); ty = tL[:, k]; tok = ~np.isnan(ty); tyv = ty[tok].astype(int); td = DEC[tok, cats.index(c)].astype(float)
    r.update(tc_n=int(len(tyv)), tc_pos=int(tyv.sum()), tc_auroc=float(auroc(tyv, td)) if 3 <= tyv.sum() < len(tyv) else None)
    if rated:
        tp_ = CAL[tok, cats.index(c)].astype(float); lk = tp_ >= 0.5
        r.update(tc_likely=int(lk.sum()), tc_likely_right=int(tyv[lk].sum()))
    rows.append(r)
json.dump(rows, open(os.path.join(D, "per_category.json"), "w"), indent=1)
print("%-36s %5s %5s %6s | %-11s | %5s %6s | %-11s" % ("category", "rated", "BApos", "BAauc", "BA likely", "TCpos", "TCauc", "TC likely"))
for r in sorted(rows, key=lambda r: -(r["ba_auroc"] or 0)):
    f = lambda a, b: ("%d/%d" % (b, a)) if a else "-"
    print("%-36s %5s %5d %6.3f | %-11s | %5d %6s | %-11s" % (r["cat"][:36], "yes" if r["rated"] else "NO", r["ba_pos"], r["ba_auroc"], f(r.get("ba_likely", 0), r.get("ba_likely_right", 0)) if r["rated"] else "-", r["tc_pos"], ("%.3f" % r["tc_auroc"]) if r["tc_auroc"] is not None else "-", f(r.get("tc_likely", 0), r.get("tc_likely_right", 0)) if r["rated"] else "-"))
