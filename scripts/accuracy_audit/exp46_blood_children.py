"""CONFIRMATORY.  Written and committed before these children were scored by anything.  Do the fusion cut-offs hold in children never used before?

The set: TARGET-AML children whose only primary diagnostic RNA-seq is peripheral blood (build_target_pb.py).  No model, experiment or cut-off has ever touched
them.  Blood is a harder sample than marrow (fewer blasts in some children).

Fixed beforehand:
  * copies of the fusion caller trained WITHOUT TARGET-AML: v4 (BeatAML, TCGA-LAML, Leucegene), and v3 (BeatAML, TCGA-LAML) for comparison; same code as exp45;
  * the deciding cut-off is the caller's own fixed cut-off (train_fusion_pooled.CUT: 0.50 for inv(16), t(8;21) and KMT2A, set on 2026-12-16, before any TARGET data
    was touched; complex / -7's 0.20 was set later with TARGET results in view, so complex is reported only); exp45's training-row cut-offs are beside it;
  * counting rule: inv(16) or t(8;21) counts as meeting the plan's rule only if (a) v4 meets it in exp45's marrow children at the shipped cut-off (lower bounds 0.90
    for recall and precision, Leucegene points 0.90) AND (b) these children show recall AND precision of 0.90 or more (point estimates) at that cut-off.  This
    replaces nothing: it is stricter than the plan's rule, because exp45 had named another cut-off as deciding;
  * secondary: the same table for children with 20% or more blasts in the blood.
Also reported, without any change to the models: the shipped mutation model (never trained on any child) on these children for NPM1 and FLT3-ITD, at the app's own
words.  Output: results/exp46_blood_children.json."""
import os, sys, json, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from scipy.special import expit
import round2_lib as R
from round2_lib import NAMES
import train_fusion_pooled as TP
import exp45_fusion_v4_lib as F45
from lib_acc import D, REPO, PIPELINE, wilson_lower, wilson_upper, auroc
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))

cs = R.load_all(); cs["Leucegene"] = F45.leucegene()
elig = TP.eligible_beataml(cs)
panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
z = np.load(os.path.join(HERE, "data", "target_pb.npz"), allow_pickle=True)
rp, pm = panel.rp(z["X_ext"]); pb = dict(rp=rp, pm=pm)
blasts_pb = z["blasts"][:, 1]
SETS = {"v4": ["BeatAML", "TCGA-LAML", "Leucegene"], "v3": ["BeatAML", "TCGA-LAML"]}
out = {"children": int(len(z["cases"])), "signatures": {}, "mutations": {}}
for j, n in enumerate(NAMES):
    if n == "t15_17":
        continue                                                            # APL was excluded from TARGET-AML by protocol
    y = z["fus"][:, j]; rec = out["signatures"][n] = {}
    for tag, train in SETS.items():
        m = TP.train(cs, pre, panel, train, j, elig)
        pc = expit(m["platt_a"] * m["oof"] + m["platt_b"]); t45, _ = F45.cut_off(pc, m["y"])
        p = TP.predict(m, panel, pb)
        for sub, keep in (("all", np.isfinite(y)), ("blood_blasts_20", np.isfinite(y) & (blasts_pb >= 20))):
            yy = y[keep].astype(int)
            r = F45.measure(yy, p[keep], TP.CUT[n]); r["cut_off"] = TP.CUT[n]; r["at_training_row_cut"] = F45.measure(yy, p[keep], t45); r["training_row_cut"] = round(t45, 4)
            r["auroc"] = round(float(auroc(yy, p[keep])), 4)
            rec.setdefault(sub, {})[tag] = r
            print("  %-16s %-16s %s: cases %3d of %3d | at %.2f: found %3d, false %2d | recall %.1f%% precision %s | at %.3f: found %3d, false %2d | AUROC %.3f" % (
                n, sub, tag, r["cases"], r["cases"] + r["without"], TP.CUT[n], r["found"], r["false_alarms"], 100 * r["recall"],
                "-" if r["precision"] is None else "%.1f%%" % (100 * r["precision"]), t45, r["at_training_row_cut"]["found"], r["at_training_row_cut"]["false_alarms"], r["auroc"]))

# ---- the shipped mutation model on the same children (no model change) ----
from amlmm.bulk_predictor import BulkMutationPredictor as BMP
P = BMP.load(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"))
spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
CALJ = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
genes = list(P.genes)
shown = {"NPM1": [], "FLT3_ITD": []}
for i in range(len(z["cases"])):
    res = P.predict(dict(zip(genes, z["X"][i].astype(float))), ref="beataml")
    for g, cat in (("NPM1", "NPM1_exon12_frameshift"), ("FLT3_ITD", "FLT3_ITD")):
        r = dict(res[cat], mutation=cat, source="bulk_rna (BeatAML-trained, rank_z)")
        CU.calibrate_predictions([r], CALJ, units=({}, {}))
        shown[g].append(np.nan if r["calibrated_probability"] is None else r["calibrated_probability"])
for g in shown:
    p = np.array(shown[g]); y = z["lab_" + g]; ok = np.isfinite(y) & np.isfinite(p); yy = y[ok].astype(int); pp = p[ok]
    lk = pp >= 0.5; ps = (pp >= 0.2) & ~lk; ul = pp < 0.2
    out["mutations"][g] = {"carriers": int(yy.sum()), "children": int(ok.sum()), "auroc": round(float(auroc(yy, pp)), 4),
                           "likely": {"rows": int(lk.sum()), "real": int(yy[lk].sum())}, "possible": {"rows": int(ps.sum()), "real": int(yy[ps].sum())},
                           "unlikely": {"rows": int(ul.sum()), "real": int(yy[ul].sum())}}
    o = out["mutations"][g]
    print("  %-9s carriers %d of %d | AUROC %.3f | likely %d/%d real, possible %d/%d, unlikely %d/%d" % (g, o["carriers"], o["children"], o["auroc"], o["likely"]["real"], o["likely"]["rows"],
          o["possible"]["real"], o["possible"]["rows"], o["unlikely"]["real"], o["unlikely"]["rows"]))
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp46_blood_children.json"), "w"), indent=1)
print("wrote results/exp46_blood_children.json")
