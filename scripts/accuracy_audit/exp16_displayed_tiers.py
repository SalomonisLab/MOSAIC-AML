"""Tier tables for the probabilities the app DISPLAYS (BeatAML OOF Platt, replaced by the stored external Platt for the 8 gene-matched categories),
produced by running the app's own calibrate_predictions() over the out-of-fold BeatAML and TCGA scores."""
import os, sys, json, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from lib_acc import *
WT = REPO
spec = importlib.util.spec_from_file_location("calibration_utils", WT + "/pipeline/amlmm/calibration_utils.py"); CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
cal = CU.load_calibration_json(WT + "/desktop/engine/calibration.json")
m = json.load(open(os.path.join(D, "shipped_model.json"))); mod = m["models"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
cats = [str(c) for c in ts["cats"]]; CAL = ts["CAL"]; PC = ts["PC"]
sig = lambda x: 1 / (1 + np.exp(-np.clip(x, -20, 20)))
SRC = "bulk_rna (BeatAML-trained, rank_z)"
def displayed(c, q, p_oof):
    ca = mod[c]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": c, "source": SRC, "probability": float(q), "calibrated_probability": None if (weak or p_oof is None) else float(p_oof),
         "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], cal, units=({}, {}))
    return r
rows = {"cv": [], "tcga": []}
for c in cats:
    mm = mod[c]; pl = mm.get("platt")
    o = oof[c + "__oof"]; y = oof[c + "__y"]; ok = ~np.isnan(o); ob = o[ok]; yb = y[ok].astype(int)
    srt = np.sort(ob); q = np.searchsorted(srt, ob, side="right") / len(srt)
    p_oof = sig(pl["a"] * (ob - ob.mean()) / ob.std() + pl["b"]) if pl and pl.get("a", 0) > 0 else np.full(len(ob), np.nan)
    k = tcats.index(c); ty = tL[:, k]; tok = ~np.isnan(ty); tyv = ty[tok].astype(int); j = cats.index(c)
    for tag, qq, pp, yy in (("cv", q, p_oof, yb), ("tcga", PC[tok, j].astype(float), CAL[tok, j].astype(float), tyv)):
        scope = None; disp = np.full(len(yy), np.nan)
        for i in range(len(yy)):
            r = displayed(c, qq[i], None if np.isnan(pp[i]) else pp[i])
            disp[i] = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]; scope = r.get("calibration_scope")
        rows[tag].append(dict(cat=c, scope=scope, p=disp, y=yy))
scopes = {r["cat"]: r["scope"] for r in rows["cv"]}
print("calibration scope per category:", {s: sum(1 for v in scopes.values() if v == s) for s in set(scopes.values())})
ext_cats = [c for c, s in scopes.items() if s == "external"]; print("externally calibrated (TCGA used to fit):", ext_cats)
def table(sel, tag, label):
    R = [r for r in rows[tag] if sel(r) and not np.all(np.isnan(r["p"]))]
    P = np.concatenate([r["p"] for r in R]); Y = np.concatenate([r["y"] for r in R]); ok = ~np.isnan(P); P, Y = P[ok], Y[ok]
    out = {}
    s = "%-9s %-34s rows %6d, mutated %4d (%.1f%%) |" % (tag, label, len(P), Y.sum(), 100 * Y.mean())
    for name, lo, hi in (("likely", .5, 1.01), ("possible", .2, .5), ("unlikely", -1, .2)):
        mk = (P >= lo) & (P < hi); n = int(mk.sum()); k = int(Y[mk].sum()); out[name] = dict(rows=n, mutated=k, mean_stated=round(float(P[mk].mean()), 4) if n else None)
        s += " %s %d/%d=%.0f%% (said %.0f%%) |" % (name, k, n, 100 * k / max(n, 1), 100 * P[mk].mean() if n else 0)
    print(s); return out
ALL = lambda r: True; EXT = lambda r: r["scope"] == "external"; NOEXT = lambda r: r["scope"] != "external"
res = {}
for tag in ("cv", "tcga"):
    res[tag] = {"all": table(ALL, tag, "all rated categories"), "calibrated_on_tcga": table(EXT, tag, "8 calibrated with TCGA"), "not_calibrated_on_tcga": table(NOEXT, tag, "39 not calibrated with TCGA")}
json.dump(dict(res=res, external_categories=ext_cats), open(os.path.join(D, "tier_tables_displayed.json"), "w"), indent=1)
# per-category displayed-likely counts for the evidence file
per = []
for rc, rt in zip(rows["cv"], rows["tcga"]):
    d = dict(category=rc["cat"], scope=rc["scope"])
    for tag, r in (("cv", rc), ("external", rt)):
        P = r["p"]; Y = r["y"]; ok = ~np.isnan(P)
        d[tag + "_rows"] = int(ok.sum()); d[tag + "_carriers"] = int(Y.sum()); lk = ok & (P >= .5)
        d[tag + "_likely_rows"] = int(lk.sum()); d[tag + "_likely_mutated"] = int(Y[lk].sum())
    per.append(d)
json.dump(per, open(os.path.join(D, "per_category_displayed.json"), "w"), indent=1)
