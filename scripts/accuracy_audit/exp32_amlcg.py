"""The fourth cohort: AMLCG (246 adults, GEO GSE146173). What the SHIPPED models do on patients that trained nothing.

Fixed before any mutation or fusion score of this cohort was looked at (the gate's call counts were printed by score_amlcg.py first):
  * words: likely 50% or more, possible 20% to 50%, unlikely under 20%, on the app's own calibrated probability; the fusion signatures at their own cut-off;
  * a cohort label is a gene-level flag, so a gene's score is the highest calibrated probability among the model categories of that gene (MAP below);
  * a label is compared with a score only for the genes and classes in MAP; del(5q) / monosomy 5 patients are left out of the complex test, because the
    signature (complex or -7 / del(7q)) does not model that abnormality and they are neither real cases nor real non-cases of it; patients without a
    karyotype are left out of every fusion test; the cohort has no APL (the trials excluded it), so that signature is not tested;
  * nothing is refitted, recalibrated or re-cut on these patients.
Prints the tables the plan uses for the other cohorts and writes results/exp32_amlcg.json."""
import os, sys, json, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import D, auroc, wilson_lower, wilson_upper, committed_profile, FUSION_CUT

LIKELY, POSSIBLE = 0.5, 0.2
MAP = {   # AMLCG flag -> model categories of that gene (highest probability among them is the gene's score)
    "NPM1": ["NPM1_exon12_frameshift"], "FLT3_ITD": ["FLT3_ITD"], "FLT3_TKD": ["FLT3_TKD_D835/I836"], "IDH1": ["IDH1_R132"],
    "IDH2": ["IDH2_R140", "IDH2_R172"], "DNMT3A": ["DNMT3A_R882", "DNMT3A_nonR882"], "RUNX1": ["RUNX1_LOF"], "TET2": ["TET2"], "ASXL1": ["ASXL1"],
    "EZH2": ["EZH2"], "TP53": ["TP53_hotspot_DBD", "TP53_LOF/splice/frameshift"], "SRSF2": ["SRSF2"],
    "CEBPA": ["CEBPA_bZIP", "CEBPA_Nterminal_frameshift/nonsense", "CEBPA_biallelic_or_double"],
    "U2AF1": ["U2AF1_S34", "U2AF1_Q157/R156"], "U2AF1_S34F": ["U2AF1_S34"], "SF3B1": ["SF3B1_K700", "SF3B1_K666"], "SF3B1_K700E": ["SF3B1_K700"]}
SUBFLAGS = {"U2AF1_S34F": "U2AF1", "SF3B1_K700E": "SF3B1"}   # hotspot flags inside a gene flag: listed in the table, not pooled (the same mutations would be counted twice)
CALIBRATED_ON_TCGA = {"NPM1", "FLT3_ITD", "IDH1", "SRSF2", "TET2", "ASXL1"}      # their probability curve was fitted with TCGA-LAML too; AMLCG is new to all of them
CYTO = {"inv16": {"inv16/t(16;16)"}, "t8_21": {"t(8;21)"}, "kmt2a": {"t(v;11)(v;q23)", "t(9;11)"}, "complex_or_del7": {"Complex Cytogenetics", "del(7q)/monosomy 7"}}
LEFT_OUT = {"complex_or_del7": {"del(5q)/monosomie 5"}}
MIN_AUROC = 10          # carriers needed to print an AUROC

z = np.load(os.path.join(D, "amlcg.npz"), allow_pickle=True); s = np.load(os.path.join(D, "amlcg_shipped_scores.npz"), allow_pickle=True)
f = np.load(os.path.join(D, "amlcg_fusion_gate_scores.npz"), allow_pickle=True)
G = z["G"]; gcols = [str(c) for c in z["gene_cols"]]; cyto = z["cyto"].astype(str); cats = [str(c) for c in s["cats"]]
CAL_RAW, CALL = s["CAL"], s["CALL"]
# the probability the REPORT shows is the predictor's calibrated probability after the app's own calibration step (desktop/engine/calibration.json: 8 mutations carry a curve
# fitted with TCGA-LAML), exactly as make_evidence.py does for the other cohorts; AMLCG is new to all of them
import importlib.util
from lib_acc import REPO, PIPELINE
_spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(CU)
CALJ = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
MOD = json.load(open(os.path.join(D, "shipped_model.json")))["models"]


def displayed(cat, q, p):
    ca = MOD[cat]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": cat, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(q), "calibrated_probability": None if (weak or np.isnan(p)) else float(p),
         "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], CALJ, units=({}, {}))
    return np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]


CAL = np.array([[displayed(c, s["PC"][i, j], CAL_RAW[i, j]) for j, c in enumerate(cats)] for i in range(len(cyto))])
print("probabilities shown by the report differ from the predictor's own calibrated ones in %d of %d rows (the 8 categories calibrated with TCGA-LAML)" % (int((np.nan_to_num(CAL, nan=-1) != np.nan_to_num(CAL_RAW, nan=-1)).sum()), CAL.size))
n_pat = len(cyto)
pc = lambda k, n: "%.0f%%" % (100 * k / n) if n else "-"
ci = lambda k, n: "%.0f-%.0f%%" % (100 * wilson_lower(k, n), 100 * wilson_upper(k, n)) if n else "-"
rng = np.random.default_rng(0)
out = {"cohort": {"name": "AMLCG (adults, GEO GSE146173)", "patients": int(n_pat), "source": "Bamopoulos et al. 2020, PMID 32358566"}}


def boot_auroc(y, p, reps=1000):
    idx = np.arange(len(y)); v = []
    for _ in range(reps):
        b = rng.choice(idx, len(idx))
        if 0 < y[b].sum() < len(b):
            v.append(auroc(y[b], p[b]))
    return [round(float(np.percentile(v, 2.5)), 3), round(float(np.percentile(v, 97.5)), 3)] if v else [None, None]


# ---------------- mutations ----------------
print("AMLCG: %d adults (median age %.0f)\n" % (n_pat, np.nanmedian(pd.read_csv(os.path.join(D, "amlcg_clin.csv"))["age"])))
print("MUTATIONS: gene-level flags of the cohort against the shipped model's categories of that gene (calibrated probability, highest of the categories)")
print("%-12s %-30s %4s %5s | %6s | %-26s | %-26s | %-26s | %s" % ("flag", "categories", "n", "carr", "AUROC", "likely: real/rows", "possible: real/rows", "unlikely: real/rows", "app calls present: found/false"))
out["mutations"] = {}; pool = dict(likely=[0, 0], possible=[0, 0], unlikely=[0, 0]); pool_y = []; pool_p = []
for g, cs in MAP.items():
    j = [cats.index(c) for c in cs if c in cats and np.isfinite(CAL[:, cats.index(c)]).any()]
    if not j:
        continue
    y = G[:, gcols.index(g)]; ok = np.isfinite(y)
    p = np.nanmax(CAL[:, j], axis=1)[ok]; yy = y[ok].astype(int); present = (CALL[:, j].max(1) > 0)[ok]
    n, k = int(ok.sum()), int(yy.sum())
    lk = p >= LIKELY; ps = (p >= POSSIBLE) & ~lk; ul = p < POSSIBLE
    r = dict(categories=cs, patients=n, carriers=k, likely=dict(rows=int(lk.sum()), real=int(yy[lk].sum())), possible=dict(rows=int(ps.sum()), real=int(yy[ps].sum())),
             unlikely=dict(rows=int(ul.sum()), real=int(yy[ul].sum())), present=dict(found=int((present & (yy == 1)).sum()), false=int((present & (yy == 0)).sum())),
             calibrated_on_tcga=g in CALIBRATED_ON_TCGA)
    if k >= MIN_AUROC and n - k >= MIN_AUROC:
        r["auroc"] = round(auroc(yy, p), 3); r["auroc_ci95"] = boot_auroc(yy, p)
    out["mutations"][g] = r
    if g not in SUBFLAGS:
        for w, m in (("likely", lk), ("possible", ps), ("unlikely", ul)):
            pool[w][0] += int(yy[m].sum()); pool[w][1] += int(m.sum())
        pool_y.append(yy); pool_p.append(p)
    print("%-12s %-30s %4d %5d | %6s | %2d / %-3d (%-4s)            | %2d / %-3d (%-4s)            | %3d / %-4d (%-4s)          | %d / %d%s" %
          (g, ",".join(c[:14] for c in cs)[:30], n, k, ("%.3f" % r["auroc"]) if "auroc" in r else "-", r["likely"]["real"], r["likely"]["rows"], pc(r["likely"]["real"], r["likely"]["rows"]),
           r["possible"]["real"], r["possible"]["rows"], pc(r["possible"]["real"], r["possible"]["rows"]), r["unlikely"]["real"], r["unlikely"]["rows"],
           pc(r["unlikely"]["real"], r["unlikely"]["rows"]), r["present"]["found"], r["present"]["false"], "  *" if g in CALIBRATED_ON_TCGA else ""))
print("   (* = its probability curve was also fitted with TCGA-LAML; AMLCG took no part in any of them)")
tot_real = sum(v[0] for v in pool.values()); tot_rows = sum(v[1] for v in pool.values())
out["mutation_words"] = {w: dict(real=v[0], rows=v[1]) for w, v in pool.items()}
out["mutation_words"]["all_real"] = tot_real; out["mutation_words"]["all_rows"] = tot_rows
out["mutation_genes"] = [g for g in out["mutations"] if g not in SUBFLAGS]
print("\nWHAT EACH WORD WAS WORTH, pooled over the %d genes above (the %d hotspot sub-flags are listed, not pooled; %d rows, %d real mutations; always 'no mutation' is right for %.1f%% of the rows)" % (len(out["mutation_genes"]), len(SUBFLAGS), tot_rows, tot_real, 100 * (1 - tot_real / tot_rows)))
for w in ("likely", "possible", "unlikely"):
    k, n = pool[w]
    print("  %-9s really mutated %s (%d of %d; %s); holds %s of the real mutations" % (w, pc(k, n), k, n, ci(k, n), pc(k, tot_real)))
Y = np.concatenate(pool_y); Pp = np.concatenate(pool_p)
print("  pooled AUROC %.3f" % auroc(Y, Pp))
out["mutation_pooled_auroc"] = round(auroc(Y, Pp), 3)
edges = [0, 0.05, 0.2, 0.5, 0.8, 1.0001]
print("  reliability (probability shown -> share really mutated):")
out["reliability"] = []
for a, b in zip(edges[:-1], edges[1:]):
    m = (Pp >= a) & (Pp < b)
    if m.sum():
        out["reliability"].append(dict(lo=a, hi=min(b, 1.0), rows=int(m.sum()), mean_shown=round(float(Pp[m].mean()), 3), real=int(Y[m].sum())))
        print("     %.2f to %.2f: %5d rows, mean shown %4.1f%%, really mutated %4.1f%% (%d)" % (a, min(b, 1.0), m.sum(), 100 * Pp[m].mean(), 100 * Y[m].mean(), Y[m].sum()))

# a 95% zone, counting the interval: is there any score range in which the lower bound of precision reaches 95%?
print("\nA 95% ZONE (lower bound of precision >= 95% among the patients at or above a cut-off; score = calibrated probability):")
out["zones"] = {}
for g, r in out["mutations"].items():
    if r["carriers"] < MIN_AUROC:
        continue
    j = [cats.index(c) for c in r["categories"] if c in cats and np.isfinite(CAL[:, cats.index(c)]).any()]
    y = G[:, gcols.index(g)]; ok = np.isfinite(y)
    cp = committed_profile(y[ok].astype(int), np.nanmax(CAL[:, j], axis=1)[ok], target=0.95)
    out["zones"][g] = {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in cp.items() if k.startswith("in_")}
    print("  %-12s carriers %3d: %s" % (g, r["carriers"], ("%d of the %d carriers in %d calls, observed precision %.1f%%, lower bound %.1f%%" % (cp["in_tp"], cp["P"], cp["in_calls"], 100 * cp["in_prec"], 100 * cp["in_lb"])) if cp["in_calls"] else "none"))

# ---------------- fusion signatures ----------------
names = [str(n) for n in f["names"]]; FP = f["P"]
# Counted at the cut-off every other cohort's record uses (train_fusion_pooled.CUT): the call cut-off, except for the complex signature, which the report never
# calls and first rates at 20% ("possible"). Until v0.2.11 this cohort alone counted the app's call flag for it, which is never set for a signature with a
# word ceiling, so its line read "found 0" whatever the probabilities were.
print("\nFUSION SIGNATURES at their own cut-offs (labels: the cohort's cytogenetics class; shipped caller, which never saw this cohort)")
print("%-16s %5s %5s | %5s %5s | %-17s %-17s %6s | %s" % ("signature", "n", "pos", "found", "false", "recall (95% CI)", "precision (95% CI)", "bal.acc", "likely real/rows | possible | unlikely | AUROC"))
out["fusions"] = {}
for n_, classes in CYTO.items():
    j = names.index(n_)
    ok = (cyto != "NA") & ~np.isin(cyto, list(LEFT_OUT.get(n_, set())))
    y = np.isin(cyto, list(classes))[ok].astype(int); p = FP[ok, j]; c = p >= FUSION_CUT[n_]
    tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    lk = p >= LIKELY; ps = (p >= POSSIBLE) & ~lk; ul = p < POSSIBLE
    r = dict(patients=int(len(y)), positives=int(y.sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
             recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
             precision=round(tp / max(tp + fp, 1), 4), precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
             specificity=round(tn / max(tn + fp, 1), 4), accuracy=round((tp + tn) / len(y), 4), accuracy_if_never_present=round(1 - y.mean(), 4),
             balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4), auroc=round(auroc(y, p), 4),
             likely=dict(rows=int(lk.sum()), real=int(y[lk].sum())), possible=dict(rows=int(ps.sum()), real=int(y[ps].sum())), unlikely=dict(rows=int(ul.sum()), real=int(y[ul].sum())))
    out["fusions"][n_] = r
    print("%-16s %5d %5d | %5d %5d | %-17s %-17s %6.3f | %d/%d | %d/%d | %d/%d | %.3f" % (n_, len(y), y.sum(), tp, fp, "%s (%s)" % (pc(tp, tp + fn), ci(tp, tp + fn)),
          ("%s (%s)" % (pc(tp, tp + fp), ci(tp, tp + fp))) if tp + fp else "-", r["balanced_accuracy"], r["likely"]["real"], r["likely"]["rows"], r["possible"]["real"], r["possible"]["rows"],
          r["unlikely"]["real"], r["unlikely"]["rows"], r["auroc"]))
for n_, r in out["fusions"].items():
    print("   %-16s accuracy %.3f vs %.3f if it always said no; real cases rated unlikely: %d of %d" % (n_, r["accuracy"], r["accuracy_if_never_present"], r["unlikely"]["real"], r["positives"]))

# ---------------- the healthy-vs-AML check ----------------
g_ = f["GCALL"].astype(str)
gate = {k: int((g_ == k).sum()) for k in sorted(set(g_))}
out["gate"] = dict(calls=gate, aml_not_excluded=gate.get("not_excluded", 0), patients=int(n_pat),
                   not_excluded_ci=[round(wilson_lower(gate.get("not_excluded", 0), n_pat), 4), round(wilson_upper(gate.get("not_excluded", 0), n_pat), 4)])
print("\nHEALTHY-VS-AML CHECK (all %d are AML): %s -> AML not excluded %s (%s)" % (n_pat, gate, pc(gate.get("not_excluded", 0), n_pat), ci(gate.get("not_excluded", 0), n_pat)))
json.dump(out, open(os.path.join(HERE, "results", "exp32_amlcg.json"), "w"), indent=1)
print("\nwrote results/exp32_amlcg.json")
