import sys, os, json, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
import numpy as np, pandas as pd
import bulk_fusion_gate_layer as FG
z = np.load(os.path.join(DATA, "tcga.npz"), allow_pickle=True)
X = z["X"]; cases = z["cases"].astype(str); genes = [str(g) for g in z["genes"]]
names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
P = np.full((len(cases), 5), np.nan); PCT = P.copy(); CALL = np.zeros(P.shape, int)
GP = np.full(len(cases), np.nan); GCALL = []
cov = []
for i in range(len(cases)):
    ser = pd.Series(X[i], index=genes)
    r = FG.predict_bulk_fusions(ser)
    if not r.get("available"):
        print("fusion unavailable", cases[i], r.get("reason")); continue
    cov.append(r["gene_overlap"])
    for p in r["predictions"]:
        j = names.index(p["fusion"]); P[i, j] = p["calibrated_probability"]; PCT[i, j] = p["cohort_percentile"]; CALL[i, j] = 1 if p["call"] == "present" else 0
    g = FG.score_bulk_control_gate(ser)
    if g.get("available"):
        GP[i] = g["p_diseased"]; GCALL.append(g["call"])
    else:
        GCALL.append("unavailable:" + str(g.get("reason")))
print("fusion gene overlap mean %.3f min %.3f" % (np.mean(cov), np.min(cov)))
import collections; print("gate calls:", collections.Counter(GCALL))
np.savez_compressed(os.path.join(DATA, "tcga_fusion_gate_scores.npz"), P=P, PCT=PCT, CALL=CALL, names=np.array(names), GP=GP, GCALL=np.array(GCALL), cases=cases)
