"""Score the healthy, CMML, MDS and AML marrows of `build_healthy.py` with the SHIPPED healthy-vs-AML check, as it is (no refit, no new cut-offs).
The check is a logistic regression on 18 biological-signature features, and has three zones: control (p < 0.35), indeterminate, AML not excluded (p >= 0.65 is "called AML").

Writes data/healthy_gate_scores.npz and results/score_healthy.txt."""
import sys, os, collections, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
import numpy as np, pandas as pd
import bulk_fusion_gate_layer as FG

z = np.load(os.path.join(DATA, "healthy_marrow.npz"), allow_pickle=True)
cohorts = sorted({k.split("__")[0] for k in z.files})
rows = []
for c in cohorts:
    X = z[c + "__X"]; genes = [str(g) for g in z[c + "__genes"]]; samples = z[c + "__samples"].astype(str); labels = z[c + "__labels"].astype(str)
    for i in range(len(samples)):
        r = FG.score_bulk_control_gate(pd.Series(X[i].astype(float), index=genes))
        rows.append((c, samples[i], labels[i], r.get("p_diseased", np.nan) if r.get("available") else np.nan, r["call"] if r.get("available") else "unavailable:" + str(r.get("reason"))[:60]))
    print("scored", c, len(samples), flush=True)
# AMLCG, scored earlier by score_amlcg.py
a = np.load(os.path.join(DATA, "amlcg_fusion_gate_scores.npz"), allow_pickle=True)
for s, p, cl in zip(a["cases"].astype(str), a["GP"], a["GCALL"].astype(str)):
    rows.append(("AMLCG", s, "AML_diagnosis", float(p), cl))
df = pd.DataFrame(rows, columns=["cohort", "sample", "label", "p", "call"])
np.savez_compressed(os.path.join(DATA, "healthy_gate_scores.npz"), **{c: df[c].values for c in df.columns})

L = ["The shipped healthy-vs-AML check on marrows that trained nothing (zones as in the app: control p < 0.35, AML not excluded otherwise).", ""]
L.append("%-10s %-14s %5s | %-8s %-13s %-14s | %s" % ("cohort", "label", "n", "control", "indeterminate", "not excluded", "median p"))
for (c, lb), g in df.groupby(["cohort", "label"], sort=True):
    cnt = collections.Counter(g["call"])
    L.append("%-10s %-14s %5d | %3d %4.0f%% %3d %4.0f%%     %4d %4.0f%%      | %.2f" % (c, lb, len(g), cnt["control"], 100 * cnt["control"] / len(g), cnt["indeterminate"], 100 * cnt["indeterminate"] / len(g),
                                                                                 cnt["not_excluded"], 100 * cnt["not_excluded"] / len(g), g["p"].median()))
h = df[df["label"] == "healthy"]
c34 = df[df["label"] == "CD34_normal"]
L.append("")
L.append("all %d healthy marrows: control %d (%.1f%%), indeterminate %d, not excluded %d" % (len(h), (h["call"] == "control").sum(), 100 * (h["call"] == "control").mean(), (h["call"] == "indeterminate").sum(), (h["call"] == "not_excluded").sum()))
L.append("the %d CD34+ normal marrow cell samples of GSE327386 (sorted progenitors, not whole marrow, so not counted as healthy marrow): control %d, indeterminate %d, not excluded %d" % (
    len(c34), (c34["call"] == "control").sum(), (c34["call"] == "indeterminate").sum(), (c34["call"] == "not_excluded").sum()))
aml = df[df["label"].str.startswith("AML")]
L.append("all %d AML samples (AMLCG: bone marrow or blood, not told apart by its submitter; GSE327386: bone marrow): not excluded %d (%.1f%%), indeterminate %d, control %d" % (len(aml), (aml["call"] == "not_excluded").sum(), 100 * (aml["call"] == "not_excluded").mean(), (aml["call"] == "indeterminate").sum(), (aml["call"] == "control").sum()))
open(os.path.join(HERE, "results", "score_healthy.txt"), "w").write("\n".join(L) + "\n")
import json, hashlib
cnt_ = lambda g: {"n": int(len(g)), "control": int((g["call"] == "control").sum()), "indeterminate": int((g["call"] == "indeterminate").sum()), "not_excluded": int((g["call"] == "not_excluded").sum())}
rec = {"model": {"pipeline/bulk_control_gate.pkl": hashlib.sha256(open(os.path.join(APP, "bulk_control_gate.pkl"), "rb").read()).hexdigest()},
       "zones": {"control_below": 0.35, "called_aml_from": 0.65},
       "cohorts": {c: {lb: cnt_(g) for lb, g in d.groupby("label")} for c, d in df.groupby("cohort")},
       "sample_types": {"AMLCG": "bone marrow or peripheral blood mononuclear cells (the submitter does not say which)", "GSE249547": "bone marrow aspirate",
                       "GSE264117": "bone marrow mononuclear cells",
                       "GSE327386": "bone marrow for the AML samples; its 8 normal controls are CD34+ normal bone marrow cells (series summary), sorted progenitors and not whole marrow"},
       "healthy_marrow": cnt_(h), "cd34_normal_progenitors": cnt_(c34), "aml_marrow": cnt_(aml), "non_aml_disease_marrow": cnt_(df[df["label"].isin(["CMML", "MDS"])])}
json.dump(rec, open(os.path.join(HERE, "results", "score_healthy.json"), "w"), indent=1)
print("\n".join(L))
