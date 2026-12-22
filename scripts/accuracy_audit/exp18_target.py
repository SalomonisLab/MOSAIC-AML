"""The third cohort: TARGET-AML (children, GDC open access). 1,546 primary marrows with clinical labels, 355 normal (remission) marrows.
Nothing here was used to build or calibrate any shipped model. Fusion signatures at their own cut-offs, the healthy-vs-AML check on normal marrow,
and the mutation models for the genes TARGET reports."""
import os, sys, json, math, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from lib_acc import D, REPO, PIPELINE, auroc, wilson_lower, wilson_upper, fusion_heldout, one_row_per_child

LIKELY, POSSIBLE = 0.5, 0.2
z = np.load(os.path.join(D, "target.npz"), allow_pickle=True); s = np.load(os.path.join(D, "target_scores.npz"), allow_pickle=True)
# one row per child (lib_acc.one_row_per_child): the counts below are children, not case records
rows_tum = z["kind"] == "tumour"
tum = one_row_per_child(z["cases"], rows_tum); nor = one_row_per_child(z["cases"], z["kind"] == "normal")
names = [str(n) for n in z["fus_names"]]; cats = [str(c) for c in s["cats"]]
FP, FCALL = s["FP"], s["FCALL"]
H = fusion_heldout()
if H:                                   # version 3: the caller was trained on these children, so they are scored by a copy built without them
    assert [str(n) for n in H["names"]] == names
    FP = np.full(s["FP"].shape, np.nan); FP[H["target"]["rows"]] = H["target"]["P"]
    FCALL = (FP >= H["cut"][None, :]).astype(int)                       # the signature's own cut-off (the report's display ceilings do not change what the signature flags)
out = {"cohort": {"name": "TARGET-AML (children)", "tumours": int(tum.sum()), "normal_marrow": int(nor.sum()), "median_age_years": round(float(np.nanmedian(z["age"][tum])), 1)}}
pc = lambda k, n: "%.0f%%" % (100 * k / n) if n else "-"
ci = lambda k, n: "%.0f-%.0f%%" % (100 * wilson_lower(k, n), 100 * wilson_upper(k, n)) if n else "-"

print("TARGET-AML: %d primary marrows with labels, %d normal marrows; median age %.1f years\n" % (tum.sum(), nor.sum(), out["cohort"]["median_age_years"]))
print("FUSION SIGNATURES at their own cut-offs (labels: TARGET cytogenetics; APL was excluded from TARGET-AML)%s" % ("; scored by copies built without TARGET-AML" if H else ""))
print("%-16s %5s %5s | %5s %5s | %-17s %-17s %6s | %-24s | %s" % ("signature", "n", "pos", "found", "false", "recall (95% CI)", "precision (95% CI)", "acc", "rated likely: right / rows", "AUROC"))
out["fusions"] = {}
for j, n in enumerate(names):
    y = z["fus"][:, j]; ok = one_row_per_child(z["cases"], rows_tum & np.isfinite(y) & np.isfinite(FP[:, j]))
    if ok.sum() == 0 or np.nansum(y[ok]) == 0:
        print("%-16s no labelled cases" % n); continue
    yy = y[ok].astype(int); p = FP[ok, j]; c = FCALL[ok, j].astype(bool)
    tp = int((c & (yy == 1)).sum()); fp = int((c & (yy == 0)).sum()); fn = int((~c & (yy == 1)).sum()); tn = int((~c & (yy == 0)).sum())
    lk = p >= LIKELY; ps = (p >= POSSIBLE) & ~lk; ul = p < POSSIBLE
    r = dict(patients=int(len(yy)), positives=int(yy.sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
             recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
             precision=round(tp / max(tp + fp, 1), 4), precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
             specificity=round(tn / max(tn + fp, 1), 4), accuracy=round((tp + tn) / len(yy), 4), accuracy_if_never_present=round(1 - yy.mean(), 4),
             balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4), auroc=round(float(auroc(yy, p)), 4),
             likely=dict(rows=int(lk.sum()), real=int(yy[lk].sum())), possible=dict(rows=int(ps.sum()), real=int(yy[ps].sum())), unlikely=dict(rows=int(ul.sum()), real=int(yy[ul].sum())))
    out["fusions"][n] = r
    print("%-16s %5d %5d | %5d %5d | %-17s %-17s %6.3f | %5d / %-5d  (%-4s)        | %.3f" % (n, len(yy), yy.sum(), tp, fp, "%s (%s)" % (pc(tp, tp + fn), ci(tp, tp + fn)), "%s (%s)" % (pc(tp, tp + fp), ci(tp, tp + fp)) if tp + fp else "-", r["accuracy"], r["likely"]["real"], r["likely"]["rows"], pc(r["likely"]["real"], r["likely"]["rows"]), r["auroc"]))
for n, r in out["fusions"].items():
    print("   %-16s balanced accuracy %.3f | accuracy %.3f vs %.3f if it always said no | unlikely rows that were real: %d of %d" % (n, r["balanced_accuracy"], r["accuracy"], r["accuracy_if_never_present"], r["unlikely"]["real"], r["unlikely"]["rows"]))

print("\nHEALTHY-VS-AML CHECK: primary marrows (AML) vs 'bone marrow normal' (remission marrow of treated children; not healthy donors)")
g = s["GCALL"]; gp = s["GP"]
def share(mask, call): return int((g[mask] == call).sum())
gate = dict(tumours=int(tum.sum()), normals=int(nor.sum()),
            tumour_calls={k: share(tum, k) for k in ("not_excluded", "indeterminate", "control")}, normal_calls={k: share(nor, k) for k in ("not_excluded", "indeterminate", "control")},
            auroc_p_diseased=round(float(auroc(np.r_[np.ones(tum.sum()), np.zeros(nor.sum())].astype(int), np.r_[gp[tum], gp[nor]])), 4))
out["gate"] = gate
print("  AML marrows:    ", gate["tumour_calls"], "-> AML not excluded %s" % pc(gate["tumour_calls"]["not_excluded"], tum.sum()))
print("  normal marrows: ", gate["normal_calls"], "-> called control %s, indeterminate %s, called AML %s" % (pc(gate["normal_calls"]["control"], nor.sum()), pc(gate["normal_calls"]["indeterminate"], nor.sum()), pc(gate["normal_calls"]["not_excluded"], nor.sum())))
print("  AUROC (p_diseased, AML vs normal marrow): %.3f" % gate["auroc_p_diseased"])

# ---- mutations: the genes TARGET reports (gene level; the variant is not given) ----
spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py")); CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
CAL = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
shipped = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
MAP = {"FLT3_ITD": ["FLT3_ITD"], "NPM1": ["NPM1_exon12_frameshift"], "WT1": ["WT1_LOF"], "KIT_exon17": ["KIT_D816"], "FLT3_point": ["FLT3_TKD_D835/I836"],
       "CEBPA": ["CEBPA_bZIP", "CEBPA_Nterminal_frameshift/nonsense", "CEBPA_biallelic_or_double"]}
print("\nMUTATIONS (gene-level labels from TARGET's clinical testing; the model's category is the closest match)")
print("%-12s %-30s %5s %5s | %-6s | displayed likelihood: likely right/rows | possible | unlikely (really mutated)" % ("TARGET", "model category", "n", "pos", "AUROC"))
out["mutations"] = {}
for lab, cs in MAP.items():
    y = z["lab_" + lab]; ok = one_row_per_child(z["cases"], rows_tum & np.isfinite(y)); yy = y[ok].astype(int)
    if len(cs) == 1:
        c = cs[0]; j = cats.index(c); score = s["D"][ok, j]
        disp = []
        for q, pcal in zip(s["PC"][ok, j], s["CAL"][ok, j]):
            r = {"mutation": c, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(q), "calibrated_probability": None if np.isnan(pcal) else float(pcal),
                 "confidence": "abstain: weak" if (shipped[c]["cv_auroc"] or 0) < 0.65 else "ok"}
            CU.calibrate_predictions([r], CAL, units=({}, {})); disp.append(np.nan if r["calibrated_probability"] is None else r["calibrated_probability"])
        disp = np.array(disp); scope = r.get("calibration_scope")
        t = lambda lo, hi: (lambda m: (int(m.sum()), int(yy[m].sum())))((disp >= lo) & (disp < hi))
        lk, ps, ul = t(LIKELY, 1.01), t(POSSIBLE, LIKELY), t(-1, POSSIBLE)
        out["mutations"][lab] = dict(category=c, patients=int(len(yy)), positives=int(yy.sum()), auroc=round(float(auroc(yy, score)), 4), calibration_scope=scope,
                                     likely=dict(rows=lk[0], real=lk[1]), possible=dict(rows=ps[0], real=ps[1]), unlikely=dict(rows=ul[0], real=ul[1]))
        print("%-12s %-30s %5d %5d | %.3f  | %3d/%-4d (%s)  | %3d/%-4d (%s) | %3d/%-5d (%s)   [%s]" % (lab, c, len(yy), yy.sum(), out["mutations"][lab]["auroc"], lk[1], lk[0], pc(lk[1], lk[0]), ps[1], ps[0], pc(ps[1], ps[0]), ul[1], ul[0], pc(ul[1], ul[0]), scope))
    else:
        score = np.max([s["PC"][ok, cats.index(c)] for c in cs], axis=0)
        out["mutations"][lab] = dict(category=" | ".join(cs), patients=int(len(yy)), positives=int(yy.sum()), auroc=round(float(auroc(yy, score)), 4), note="highest percentile of the three CEBPA categories")
        print("%-12s %-30s %5d %5d | %.3f  | (any CEBPA mutation vs the highest of the three CEBPA scores)" % (lab, "CEBPA x3 (max)", len(yy), yy.sum(), out["mutations"][lab]["auroc"]))
json.dump(out, open(os.path.join(D, "target_eval.json"), "w"), indent=1)
