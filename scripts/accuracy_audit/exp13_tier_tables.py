"""How often did each word the app now uses ("likely" >=50%, "possible" 20-50%, "unlikely" <20%) turn out right?
Rows = (patient, mutation category) for categories the model rates (CV AUROC >= 0.65, Platt slope > 0), exactly as the Mutations table lists them."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
m = json.load(open(os.path.join(D, "shipped_model.json"))); mod = m["models"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
cats = [str(c) for c in ts["cats"]]; CAL = ts["CAL"]
def sig(x): return 1 / (1 + np.exp(-np.clip(x, -20, 20)))
rated = [c for c in cats if mod[c]["cv_auroc"] is not None and mod[c]["cv_auroc"] >= 0.65 and mod[c].get("platt") and mod[c]["platt"].get("a", 0) > 0]
print("categories the model rates: %d of %d" % (len(rated), len(cats)))
rows_ba, rows_tc = [], []
per_cat = {}
for c in rated:
    pl = mod[c]["platt"]; o = oof[c + "__oof"]; y = oof[c + "__y"]; ok = ~np.isnan(o)
    d_std = (o[ok] - o[ok].mean()) / o[ok].std()
    p = sig(pl["a"] * d_std + pl["b"])
    rows_ba.append((c, p, y[ok].astype(int)))
    k = tcats.index(c); ty = tL[:, k]; tok = ~np.isnan(ty); tp = CAL[tok, cats.index(c)].astype(float)
    rows_tc.append((c, tp, ty[tok].astype(int)))
def tiers(rows, label):
    P = np.concatenate([r[1] for r in rows]); Y = np.concatenate([r[2] for r in rows])
    n_pat = None
    out = {}
    print("\n%s: %d rows, %d truly mutated (%.1f%%)" % (label, len(P), Y.sum(), 100 * Y.mean()))
    for name, lo, hi in [("likely  (>=50%)", 0.5, 1.01), ("possible (20-50%)", 0.2, 0.5), ("unlikely (<20%)", -1, 0.2)]:
        m_ = (P >= lo) & (P < hi); n = int(m_.sum()); k = int(Y[m_].sum())
        print("  %-18s rows %6d  mutated %5d  -> right %5.1f%% of the time; mean stated likelihood %.0f%%" % (name, n, k, 100 * k / max(n, 1), 100 * P[m_].mean() if n else 0))
        out[name.split()[0]] = dict(rows=n, mutated=k, mean_stated=float(P[m_].mean()) if n else None)
    # share of true mutations that reach each tier
    for name, lo in [("likely", 0.5), ("possible-or-better", 0.2)]:
        print("  true mutations reaching '%s': %d of %d (%.0f%%)" % (name, int(((P >= lo) & (Y == 1)).sum()), int(Y.sum()), 100 * ((P >= lo) & (Y == 1)).sum() / Y.sum()))
    return out
tb = tiers(rows_ba, "BeatAML cross-validation (out-of-fold)")
tt = tiers(rows_tc, "TCGA-LAML external (151 patients, nothing refit)")
# per-patient burden on TCGA
Pt = np.stack([r[1] for r in rows_tc], 1); Yt = np.stack([r[2] for r in rows_tc], 1)
print("\nTCGA per patient: mean #likely rows %.2f (of which truly mutated %.2f); mean #possible rows %.2f; mean true mutated among rated %.2f" % (
    (Pt >= .5).sum(1).mean(), ((Pt >= .5) & (Yt == 1)).sum(1).mean(), ((Pt >= .2) & (Pt < .5)).sum(1).mean(), Yt.sum(1).mean()))
# 95% zone view: what share of rows stated >=90% were right
for thr in (0.7, 0.8, 0.9, 0.95):
    for lab, rows in (("BA", rows_ba), ("TCGA", rows_tc)):
        P = np.concatenate([r[1] for r in rows]); Y = np.concatenate([r[2] for r in rows]); m_ = P >= thr
        print("  stated >= %.0f%% in %-4s: %4d rows, right %5.1f%%" % (100 * thr, lab, m_.sum(), 100 * Y[m_].mean() if m_.sum() else float("nan")))
json.dump({"beataml_cv": tb, "tcga": tt}, open(os.path.join(D, "tier_tables.json"), "w"), indent=1)
