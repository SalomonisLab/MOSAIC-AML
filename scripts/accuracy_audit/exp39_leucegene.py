"""The fifth cohort: Leucegene (691 AML specimens, GEO GSE232130). What the SHIPPED models do on specimens that trained nothing.

Fixed, and committed, before any model was run on these specimens (`score_leucegene.py` scores them; this script only compares):
  * words: likely 50% or more, possible 20% to 50%, unlikely under 20%, on the app's own calibrated probability; the fusion signatures at their own cut-off;
  * fusion classes from the cell bank's cytogenetic group (table S1 of Spinella et al. 2026): PML::RARA fusion, CBFB::MYH11 fusion, RUNX1::RUNX1T1 fusion,
    KMT2A rearranged; complex karyotype / -7 = "Complex karyotype" or "-7/del(7q) (not complex)", with the "-5/del(5q) (not complex)" group left out (the
    signature does not model it); "Other/Undetermined" is left out of every fusion test; every other group counts as not having the class;
  * mutations from table 4 of Metois et al. 2025: NPM1 and FLT3-ITD against the model category of that name, DNMT3A against the higher of the
    probabilities of its two categories; specimens whose status is NA are left out of that test;
  * the main result is all 691 specimens; the two sequencing batches are shown beside it, and nothing is chosen by them;
  * nothing is refitted, recalibrated or re-cut on these specimens.
Writes results/exp39_leucegene.json and prints the tables. No specimen identifier is written anywhere."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import importlib.util
import numpy as np, pandas as pd
from lib_acc import D, REPO, PIPELINE, auroc, wilson_lower, wilson_upper, committed_profile

LIKELY, POSSIBLE = 0.5, 0.2
CYTO = {"t15_17": ["PML::RARA fusion"], "inv16": ["CBFB::MYH11 fusion"], "t8_21": ["RUNX1::RUNX1T1 fusion"], "kmt2a": ["KMT2A rearranged"],
        "complex_or_del7": ["Complex karyotype", "-7/del(7q) (not complex)"]}
LEFT_OUT = {"complex_or_del7": ["-5/del(5q) (not complex)"]}
NEVER = ["Other/Undetermined"]
MUT = {"NPM1": ("mut_npm1", ["NPM1_exon12_frameshift"]), "FLT3_ITD": ("mut_flt3itd", ["FLT3_ITD"]), "DNMT3A": ("mut_dnmt3a", ["DNMT3A_R882", "DNMT3A_nonR882"])}

clin = pd.read_csv(os.path.join(D, "leucegene_clin.csv"))
s = np.load(os.path.join(D, "leucegene_shipped_scores.npz"), allow_pickle=True)
f = np.load(os.path.join(D, "leucegene_fusion_gate_scores.npz"), allow_pickle=True)
assert list(s["cases"].astype(str)) == list(clin["id"].astype(str)) == list(f["cases"].astype(str)), "scores and labels are in different orders"
cats = [str(c) for c in s["cats"]]

_spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(CU)
CALJ = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
MOD = json.load(open(os.path.join(D, "shipped_model.json")))["models"]


def displayed(cat, q, p):
    """The probability the report shows: the predictor's calibrated one after the app's own calibration step (as in exp32_amlcg.py)."""
    ca = MOD[cat]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": cat, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(q),
         "calibrated_probability": None if (weak or np.isnan(p)) else float(p), "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], CALJ, units=({}, {}))
    return np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]


used = sorted({c for _, cs in MUT.values() for c in cs})
CAL = {c: np.array([displayed(c, s["PC"][i, cats.index(c)], s["CAL"][i, cats.index(c)]) for i in range(len(clin))]) for c in used}
CALL = {c: s["CALL"][:, cats.index(c)] for c in used}
rng = np.random.default_rng(0)
pc = lambda k, n: "%.0f%%" % (100 * k / n) if n else "-"
ci = lambda k, n: "%.0f-%.0f%%" % (100 * wilson_lower(k, n), 100 * wilson_upper(k, n)) if n else "-"


def boot(fn, n, reps=2000):
    v = []
    for _ in range(reps):
        b = rng.integers(0, n, n)
        x = fn(b)
        if x is not None:
            v.append(x)
    return [round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4)]


def boot_auroc(y, p):
    return boot(lambda b: auroc(y[b], p[b]) if 0 < y[b].sum() < len(b) else None, len(y))


def binary(y, c, p):
    tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    lk = p >= LIKELY; ps = (p >= POSSIBLE) & ~lk; ul = p < POSSIBLE
    if y.sum() == 0:       # a signature with no positive in a subset (APL among the NovaSeq specimens): only its false alarms can be counted
        return dict(specimens=int(len(y)), positives=0, found=0, missed=0, false_alarms=fp, true_negatives=tn)
    r = dict(specimens=int(len(y)), positives=int(y.sum()), found=tp, missed=fn, false_alarms=fp, true_negatives=tn,
             recall=round(tp / max(tp + fn, 1), 4), recall_ci=[round(wilson_lower(tp, tp + fn), 4), round(wilson_upper(tp, tp + fn), 4)],
             precision=round(tp / (tp + fp), 4) if tp + fp else None,
             precision_ci=[round(wilson_lower(tp, tp + fp), 4), round(wilson_upper(tp, tp + fp), 4)] if tp + fp else None,
             accuracy=round((tp + tn) / len(y), 4), accuracy_if_never_present=round(1 - float(y.mean()), 4),
             balanced_accuracy=round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4),
             balanced_accuracy_ci=boot(lambda b: (0.5 * (c[b][y[b] == 1].mean() + (~c[b][y[b] == 0]).mean())) if 0 < y[b].sum() < len(b) else None, len(y)),
             auroc=round(auroc(y, p), 4), auroc_ci=boot_auroc(y, p),
             likely=dict(rows=int(lk.sum()), real=int(y[lk].sum())), possible=dict(rows=int(ps.sum()), real=int(y[ps].sum())),
             unlikely=dict(rows=int(ul.sum()), real=int(y[ul].sum())))
    return r


subsets = {"all": np.ones(len(clin), bool), "hiseq_2000": (clin["platform"] == "GPL11154").values, "novaseq_6000": (clin["platform"] == "GPL24676").values}
out = {"cohort": {"name": "Leucegene (adults, GEO GSE232130)", "specimens": int(len(clin)), "source": "Quebec Leukemia Cell Bank; labels from PMC13178563 (cytogenetics) and PMC11995633 (mutations)"}}
for sub, m in subsets.items():
    o = out[sub] = {"specimens": int(m.sum()), "mutations": {}, "fusions": {}}
    print("\n=== %s: %d specimens" % (sub, m.sum()))
    print("MUTATIONS (shipped mutation model, displayed probability)")
    for g, (col, cs) in MUT.items():
        lab = clin[col].values
        ok = m & np.isfinite(lab)
        y = lab[ok].astype(int); p = np.nanmax(np.column_stack([CAL[c] for c in cs]), axis=1)[ok]; present = np.column_stack([CALL[c] for c in cs]).max(1)[ok] > 0
        r = binary(y, p >= LIKELY, p)
        r["present_calls"] = dict(found=int((present & (y == 1)).sum()), false=int((present & (y == 0)).sum()))
        cp = committed_profile(y, p, target=0.95)
        r["zone95"] = dict(found=int(cp["in_tp"]), calls=int(cp["in_calls"]), precision_lower_bound=None if not cp["in_calls"] else round(float(cp["in_lb"]), 4))
        o["mutations"][g] = r
        print("  %-9s n=%d carriers=%d | AUROC %.3f (%.3f-%.3f) | likely %d/%d (%s), possible %d/%d, unlikely %d/%d | at 50%%: recall %s (%s), precision %s | 95%% zone: %d calls, %d real" %
              (g, len(y), y.sum(), r["auroc"], *r["auroc_ci"], r["likely"]["real"], r["likely"]["rows"], pc(r["likely"]["real"], r["likely"]["rows"]),
               r["possible"]["real"], r["possible"]["rows"], r["unlikely"]["real"], r["unlikely"]["rows"], pc(r["found"], r["found"] + r["missed"]),
               ci(r["found"], r["found"] + r["missed"]), pc(r["found"], r["found"] + r["false_alarms"]), r["zone95"]["calls"], r["zone95"]["found"]))
    print("FUSION SIGNATURES at their own cut-offs (shipped caller, which never saw this cohort)")
    names = [str(n) for n in f["names"]]; FP, FCALL = f["P"], f["CALL"]
    groups = clin["cyto_group"].values.astype(str)
    for n_, classes in CYTO.items():
        j = names.index(n_)
        ok = m & ~np.isin(groups, LEFT_OUT.get(n_, []) + NEVER)
        y = np.isin(groups[ok], classes).astype(int); p = FP[ok, j]; c = FCALL[ok, j].astype(bool)
        r = binary(y, c, p)
        o["fusions"][n_] = r
        if not r["positives"]:
            print("  %-16s n=%d pos=0 | false alarms %d" % (n_, len(y), r["false_alarms"]))
            continue
        print("  %-16s n=%d pos=%d | found %d, false alarms %d | recall %s (%s) precision %s (%s) | bal.acc %.3f | accuracy %.3f vs %.3f always no | AUROC %.3f" %
              (n_, len(y), y.sum(), r["found"], r["false_alarms"], pc(r["found"], r["found"] + r["missed"]), ci(r["found"], r["found"] + r["missed"]),
               pc(r["found"], r["found"] + r["false_alarms"]), ci(r["found"], r["found"] + r["false_alarms"]), r["balanced_accuracy"], r["accuracy"],
               r["accuracy_if_never_present"], r["auroc"]))
    g_ = f["GCALL"].astype(str)[m]
    calls = {k: int((g_ == k).sum()) for k in sorted(set(g_))}
    o["gate"] = dict(calls=calls, aml_not_excluded=calls.get("not_excluded", 0), specimens=int(m.sum()))
    print("HEALTHY-VS-AML CHECK (all AML): %s" % calls)

json.dump(out, open(os.path.join(HERE, "results", "exp39_leucegene.json"), "w"), indent=1)
print("\nwrote results/exp39_leucegene.json")
