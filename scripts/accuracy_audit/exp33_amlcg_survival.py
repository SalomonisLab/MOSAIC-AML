"""AMLCG: how well does the SHIPPED survival model order the survival of 246 adults it never saw, and are its stated survival probabilities right?

The survival model was fitted on BeatAML 2.0 alone (444 initial-diagnosis patients, `pipeline/survival_model.pkl`); AMLCG (GEO GSE146173, intensive 7+3-type
induction in the AMLCG-1999 and AMLCG-2008 trials) took no part in it. Nothing is refitted, recalibrated or re-referenced here: each patient is scored one at a time against the frozen
BeatAML reference (the app's n = 1 regime), with the mutation caller's calibrated probabilities as the mutation inputs, exactly as `ingest_patient.py` passes them.

Fixed before looking at any outcome: C-index (Harrell) for overall survival, 95% intervals from 1,000 resamples of patients, paired differences against the age + ELN 2017 arm of the same
model bundle; ELN 2017 is the cohort's own label (8 patients have none: the model fills the middle tier, as it does in the app); the predicted risk group is the app's (a tertile of the BeatAML
reference), and each group's stated survival is compared with the Kaplan-Meier survival of the patients in it.

Writes results/exp33_amlcg_survival.txt and results/exp33_amlcg_survival.json."""
import sys, os, json, pickle, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, HERE); sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
import numpy as np, pandas as pd
import survival_layer as SL
from amlmm.survival.coxph import c_index
from lib_acc import auroc

OUT = os.path.join(HERE, "results")
z = np.load(os.path.join(HERE, "data", "amlcg.npz"), allow_pickle=True)
X = z["X"]; genes = [str(g) for g in z["genes"]]; cases = z["cases"].astype(str)
clin = pd.read_csv(os.path.join(HERE, "data", "amlcg_clin.csv"))
assert list(clin["sample"].astype(str)) == list(cases), "the clinical table is not in the cohort matrix order"
t = clin["os_days"].values.astype(float); e = clin["dead"].values.astype(float)
P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
b = SL._load()
H = list(b["horizons"])

ELN = {"favorable": "Favorable", "intermediate": "Intermediate", "adverse": "Adverse"}
DX = clin["diagnosis"].astype(str).values

def clinical(i, with_eln=True):
    eln = ELN.get(str(clin["eln2017"].iloc[i]).lower()) if with_eln else None
    return {"age": float(clin["age"].iloc[i]), "eln": eln, "sex": str(clin["gender"].iloc[i]),
            "wbc": float(clin["wbc"].iloc[i]) / 1000.0,            # cells per microlitre -> 10^9 per litre, the units BeatAML's wbcCount is in
            "is_denovo": bool(DX[i] == "primary_AML"), "is_transformed": bool(DX[i] == "secondary_AML"),
            "is_relapse": False}

ARMS = ["molecular", "full", "deployed_no_tx", "age_eln", "clin"]
risk = {a: np.full(len(cases), np.nan) for a in ARMS}
app = {"risk_group_with": [], "risk_group_without": [], "surv_with": [], "surv_without": [], "arm_with": [], "arm_without": [], "genes": []}
for i in range(len(cases)):
    vec = X[i].astype(float)
    ser = pd.Series(vec, index=genes)
    Z, n = SL.align_and_z(b, ser, cohort="beataml")
    app["genes"].append(n)
    out = P.predict(dict(zip(P.genes, vec)), ref="beataml")
    preds = [{"category": c, "call": r["call"], "calibrated_probability": r["calibrated_probability"],
              "confidence": "abstain" if r["calibrated_probability"] is None else "ok"} for c, r in out.items()]
    mut = SL._mut_probs(preds, None)
    cl = clinical(i)
    blocks_c = SL._blocks_for(b, Z, mut, cl)
    blocks_n = SL._blocks_for(b, Z, mut, None)
    for a in ARMS:
        blocks = blocks_n if a == "molecular" else blocks_c
        m = b["models"][a]; names = b["arm_blocks"][a]
        sub = {k: blocks[k] for k in names}
        risk[a][i] = float((m.risk(sub) if hasattr(m, "stack_blocks") else m.risk(sub[names[0]]))[0])
    # the app's own path, with and without the clinical inputs
    r1 = SL.run_for_sample(ser, cohort="beataml", mut_preds=preds, observed=None, clinical=cl, specimen_class="not_excluded")
    r0 = SL.run_for_sample(ser, cohort="beataml", mut_preds=preds, observed=None, clinical=None, specimen_class="not_excluded")
    app["risk_group_with"].append(r1["risk_group"]); app["risk_group_without"].append(r0["risk_group"])
    app["surv_with"].append(r1["survival_probability"]); app["surv_without"].append(r0["survival_probability"])
    app["arm_with"].append(r1["arm"]); app["arm_without"].append(r0["arm"])
    if i % 50 == 0:
        print("scored", i, "of", len(cases), flush=True)

age = clin["age"].values.astype(float)
eln_ord = clin["eln2017"].map({"favorable": 0.0, "Intermediate": 1.0, "Adverse": 2.0}).fillna(1.0).values
risk["age_alone"] = age
risk["eln_alone"] = eln_ord

rng = np.random.default_rng(0)
B = 1000
idx = [rng.integers(0, len(t), len(t)) for _ in range(B)]

def ci_c(r):
    pt = c_index(t, e, r)
    bs = np.array([c_index(t[j], e[j], r[j]) for j in idx])
    return pt, float(np.nanpercentile(bs, 2.5)), float(np.nanpercentile(bs, 97.5)), bs

import hashlib
sha = lambda f: hashlib.sha256(open(os.path.join(APP, f), "rb").read()).hexdigest()
# the files these numbers were measured on: test/validation.test.mjs fails if either changes without this script being run again
res = {"n": int(len(t)), "deaths": int(e.sum()), "median_age": float(np.median(age)), "arms": {}, "gain_over_age_eln": {}, "genes_matched_min": int(min(app["genes"])), "horizons_years": H,
       "model": {"pipeline/" + f: sha(f) for f in ("survival_model.pkl", "bulk_mutation_predictor.pkl")}}
boot = {}
for a in ARMS + ["age_alone", "eln_alone"]:
    pt, lo, hi, bs = ci_c(risk[a]); boot[a] = bs
    res["arms"][a] = {"c_index": round(pt, 4), "ci95": [round(lo, 4), round(hi, 4)]}
for a in ("molecular", "full", "deployed_no_tx", "clin"):
    d = boot[a] - boot["age_eln"]
    res["gain_over_age_eln"][a] = {"delta_c": round(res["arms"][a]["c_index"] - res["arms"]["age_eln"]["c_index"], 4),
                                   "ci95": [round(float(np.percentile(d, 2.5)), 4), round(float(np.percentile(d, 97.5)), 4)]}
# a sensitivity: the 41 AMLCG-1999 patients entered this set because their disease was resistant, so the same orderings without them (their own resamples)
keep1999 = clin["study"].astype(str).values != "AMLCG-1999"
rng2 = np.random.default_rng(1); t2, e2 = t[keep1999], e[keep1999]
idx2 = [rng2.integers(0, len(t2), len(t2)) for _ in range(B)]
res["without_amlcg1999"] = {"n": int(keep1999.sum()), "deaths": int(e2.sum()), "arms": {}}
for a in ARMS + ["age_alone", "eln_alone"]:
    r2 = risk[a][keep1999]
    bs = np.array([c_index(t2[j], e2[j], r2[j]) for j in idx2])
    res["without_amlcg1999"]["arms"][a] = {"c_index": round(float(c_index(t2, e2, r2)), 4), "ci95": [round(float(np.nanpercentile(bs, 2.5)), 4), round(float(np.nanpercentile(bs, 97.5)), 4)]}
# the one the app uses when age is supplied is deployed_no_tx; its 2- and 5-year ranking quality
def auc_at(r, yrs):
    d = yrs * 365.25
    keep = (t > d) | (e == 1) & (t <= d)               # alive beyond d, or dead by d; the censored before d are left out
    y = ((e == 1) & (t <= d))[keep].astype(int)
    return auroc(y, r[keep]), int(y.sum()), int(keep.sum())
res["auc"] = {}
for a in ("molecular", "deployed_no_tx", "age_eln"):
    res["auc"][a] = {}
    for yrs in (1, 2, 5):
        v, k, n_ = auc_at(risk[a], yrs)
        res["auc"][a]["%dy" % yrs] = {"auroc": round(float(v), 4), "deaths_by_then": k, "patients": n_}

# ---- are the stated survival probabilities right? KM of the patients in each predicted risk group, against the mean stated survival ----
def km_at(tt, ee, d):
    o = np.argsort(tt); tt, ee = tt[o], ee[o]
    S = 1.0; n = len(tt)
    for k, (ti, ei) in enumerate(zip(tt, ee)):
        if ti > d: break
        if ei: S *= 1.0 - 1.0 / (n - k)
    return S
res["groups"] = {}
for tag in ("with", "without"):
    grp = np.array(app["risk_group_" + tag])
    res["groups"][tag] = {"arm": sorted(set(app["arm_" + tag]))}
    for g in ("low", "intermediate", "high"):
        m = grp == g
        if m.sum() < 5: continue
        rec = {"patients": int(m.sum()), "deaths": int(e[m].sum())}
        for h in H:
            stated = float(np.mean([app["surv_" + tag][i]["%gy" % h] for i in np.where(m)[0]]))
            d = h * 365.25
            if t[m].max() >= d * 0.9:
                rec["%gy" % h] = {"stated": round(stated, 3), "observed_km": round(km_at(t[m], e[m], d), 3)}
        res["groups"][tag][g] = rec
res["agreement_of_risk_group_with_eln"] = None

with open(os.path.join(OUT, "exp33_amlcg_survival.json"), "w") as f:
    json.dump(res, f, indent=1)
L = []
L.append("AMLCG survival: the shipped model (BeatAML-trained, frozen BeatAML reference, n = 1 regime) on %d adults, %d deaths, median age %.0f" % (res["n"], res["deaths"], res["median_age"]))
L.append("")
L.append("%-16s %-8s %-18s" % ("arm", "C-index", "95% interval"))
for a in ARMS + ["age_alone", "eln_alone"]:
    r = res["arms"][a]; L.append("%-16s %.3f    %.3f to %.3f" % (a, r["c_index"], r["ci95"][0], r["ci95"][1]))
L.append("")
w = res["without_amlcg1999"]
L.append("without the 41 AMLCG-1999 patients, who entered the set because their disease was resistant (%d patients, %d deaths):" % (w["n"], w["deaths"]))
for a in ARMS + ["age_alone", "eln_alone"]:
    r = w["arms"][a]; L.append("  %-16s %.3f    %.3f to %.3f" % (a, r["c_index"], r["ci95"][0], r["ci95"][1]))
L.append("")
L.append("gain over the age + ELN 2017 arm (paired resamples of patients):")
for a, r in res["gain_over_age_eln"].items():
    L.append("  %-16s %+.3f   (%.3f to %.3f)" % (a, r["delta_c"], r["ci95"][0], r["ci95"][1]))
L.append("")
L.append("AUROC of dying by 1, 2 and 5 years (patients censored before then left out):")
for a, d in res["auc"].items():
    L.append("  %-16s " % a + "   ".join("%s %.3f (%d dead of %d)" % (k, v["auroc"], v["deaths_by_then"], v["patients"]) for k, v in d.items()))
L.append("")
for tag in ("with", "without"):
    L.append("stated vs observed survival by the app's predicted risk group (%s age and ELN supplied; arm %s):" % (tag, "/".join(res["groups"][tag]["arm"])))
    for g in ("low", "intermediate", "high"):
        r = res["groups"][tag].get(g)
        if not r: continue
        L.append("  %-13s %3d patients, %3d deaths: " % (g, r["patients"], r["deaths"]) + "; ".join("%s stated %.0f%% observed %.0f%%" % (k, 100 * v["stated"], 100 * v["observed_km"]) for k, v in r.items() if isinstance(v, dict)))
open(os.path.join(OUT, "exp33_amlcg_survival.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
