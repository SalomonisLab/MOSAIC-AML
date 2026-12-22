"""Score the 691 Leucegene specimens with the SHIPPED models, as they are: the mutation predictor, the fusion caller (version 3) and the
healthy-vs-AML check. No model is refitted, recalibrated or given a new cut-off here, and Leucegene took no part in fitting any of them.

Writes data/leucegene_shipped_scores.npz (mutation: cohort percentile, calibrated probability, call, cut-off) and
data/leucegene_fusion_gate_scores.npz (fusion: calibrated probability, call; gate: p_diseased and call). The comparison with labels is
exp39_leucegene.py's job, and its rules were written first."""
import sys, os, collections, pickle, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
import numpy as np, pandas as pd
import bulk_fusion_gate_layer as FG

z = np.load(os.path.join(DATA, "leucegene.npz"), allow_pickle=True)
X = z["X"].astype(float); cases = z["cases"].astype(str); genes = [str(g) for g in z["genes"]]

# ---- mutation predictor ----
P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
assert list(P.genes) == genes, "the cohort matrix is not in the shipped gene order"
cats = list(P.categories)
PC = np.full((len(cases), len(cats)), np.nan); CAL = PC.copy(); CALL = np.zeros(PC.shape, int); THR = np.zeros(len(cats))
for i in range(len(cases)):
    out = P.predict(dict(zip(P.genes, X[i])), ref="beataml")
    for j, c in enumerate(cats):
        r = out[c]
        PC[i, j] = r["cohort_percentile"]; CAL[i, j] = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]
        CALL[i, j] = 1 if r["call"] == "present" else 0; THR[j] = r["threshold"]
    if (i + 1) % 100 == 0:
        print("mutation: %d of %d" % (i + 1, len(cases)), flush=True)
np.savez_compressed(os.path.join(DATA, "leucegene_shipped_scores.npz"), PC=PC, CAL=CAL, CALL=CALL, THR=THR, cats=np.array(cats), cases=cases)
print("mutation: scored", CAL.shape)

# ---- fusion signatures and the healthy-vs-AML check ----
names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
FP = np.full((len(cases), 5), np.nan); FCALL = np.zeros(FP.shape, int)
GP = np.full(len(cases), np.nan); GCALL = []; cov = []
for i in range(len(cases)):
    ser = pd.Series(X[i], index=genes)
    r = FG.predict_bulk_fusions(ser)
    if not r.get("available"):
        print("fusion unavailable", r.get("reason")); continue
    cov.append(r["gene_overlap"])
    for p in r["predictions"]:
        j = names.index(p["fusion"]); FP[i, j] = p["calibrated_probability"]; FCALL[i, j] = 1 if p["call"] == "present" else 0
    g = FG.score_bulk_control_gate(ser)
    if g.get("available"):
        GP[i] = g["p_diseased"]; GCALL.append(g["call"])
    else:
        GCALL.append("unavailable:" + str(g.get("reason")))
    if (i + 1) % 100 == 0:
        print("fusion and gate: %d of %d" % (i + 1, len(cases)), flush=True)
print("fusion gene overlap mean %.3f min %.3f" % (np.mean(cov), np.min(cov)))
np.savez_compressed(os.path.join(DATA, "leucegene_fusion_gate_scores.npz"), P=FP, CALL=FCALL, names=np.array(names), GP=GP, GCALL=np.array(GCALL), cases=cases)
print("wrote data/leucegene_shipped_scores.npz and data/leucegene_fusion_gate_scores.npz")
