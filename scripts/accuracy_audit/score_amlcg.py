"""Score the 246 AMLCG patients with the SHIPPED models, as they are: the mutation predictor, the fusion caller (version 3) and the healthy-vs-AML check.
No model is refitted, recalibrated or given a new cut-off here. AMLCG took no part in building any of them, so unlike TCGA-LAML and TARGET-AML (which
trained the fusion caller, so they are scored by copies built without them) the shipped caller itself is the held-out test.

Writes data/amlcg_shipped_scores.npz (mutation: decision score, cohort percentile, calibrated probability, call, cut-off) and
data/amlcg_fusion_gate_scores.npz (fusion: calibrated probability, percentile, call; gate: p_diseased and call)."""
import sys, os, collections, pickle, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
import numpy as np, pandas as pd
import bulk_fusion_gate_layer as FG

z = np.load(os.path.join(DATA, "amlcg.npz"), allow_pickle=True)
X = z["X"]; cases = z["cases"].astype(str); genes = [str(g) for g in z["genes"]]

# ---- mutation predictor ----
P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
assert list(P.genes) == genes, "the cohort matrix is not in the shipped gene order"
cats = list(P.categories)
D = np.full((len(cases), len(cats)), np.nan); PC = D.copy(); CAL = D.copy(); CALL = np.zeros(D.shape, int); THR = np.zeros(len(cats))
for i in range(len(cases)):
    vec = X[i].astype(float)
    zz = P._z(P._scale(vec), "beataml")
    out = P.predict(dict(zip(P.genes, vec)), ref="beataml")
    for j, c in enumerate(cats):
        m = P.models[c]
        D[i, j] = float(m["est"].decision_function(zz[m["sel"]].reshape(1, -1))[0])
        r = out[c]
        PC[i, j] = r["cohort_percentile"]; CAL[i, j] = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]
        CALL[i, j] = 1 if r["call"] == "present" else 0; THR[j] = r["threshold"]
np.savez_compressed(os.path.join(DATA, "amlcg_shipped_scores.npz"), D=D, PC=PC, CAL=CAL, CALL=CALL, THR=THR, cats=np.array(cats), cases=cases)
print("mutation: scored", D.shape, "mean calls present per patient: %.2f" % CALL.sum(1).mean())

# ---- fusion signatures and the healthy-vs-AML check ----
names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
FP = np.full((len(cases), 5), np.nan); FPCT = FP.copy(); FCALL = np.zeros(FP.shape, int)
GP = np.full(len(cases), np.nan); GCALL = []; cov = []
for i in range(len(cases)):
    ser = pd.Series(X[i], index=genes)
    r = FG.predict_bulk_fusions(ser)
    if not r.get("available"):
        print("fusion unavailable", cases[i], r.get("reason")); continue
    cov.append(r["gene_overlap"])
    for p in r["predictions"]:
        j = names.index(p["fusion"]); FP[i, j] = p["calibrated_probability"]; FPCT[i, j] = p["cohort_percentile"]; FCALL[i, j] = 1 if p["call"] == "present" else 0
    g = FG.score_bulk_control_gate(ser)
    if g.get("available"):
        GP[i] = g["p_diseased"]; GCALL.append(g["call"])
    else:
        GCALL.append("unavailable:" + str(g.get("reason")))
print("fusion gene overlap mean %.3f min %.3f" % (np.mean(cov), np.min(cov)))
print("gate calls:", dict(collections.Counter(GCALL)))
np.savez_compressed(os.path.join(DATA, "amlcg_fusion_gate_scores.npz"), P=FP, PCT=FPCT, CALL=FCALL, names=np.array(names), GP=GP, GCALL=np.array(GCALL), cases=cases)
