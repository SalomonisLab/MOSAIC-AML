"""Score the 151 TCGA-LAML tables with the SHIPPED mutation predictor (the app's own pickle + bundled Python)."""
import sys, os, json, pickle, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, APP)
import numpy as np
P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
z = np.load(os.path.join(DATA, "tcga.npz"), allow_pickle=True)
X = z["X"]; cases = z["cases"].astype(str)
cats = list(P.categories)
D = np.full((len(cases), len(cats)), np.nan); PC = D.copy(); CAL = D.copy(); CALL = np.zeros(D.shape, int); THR = np.zeros(len(cats))
for i in range(len(cases)):
    vec = X[i].astype(float)
    scaled = P._scale(vec); zz = P._z(scaled, "beataml")
    out = P.predict(dict(zip(P.genes, vec)), ref="beataml")
    for j, c in enumerate(cats):
        m = P.models[c]
        D[i, j] = float(m["est"].decision_function(zz[m["sel"]].reshape(1, -1))[0])
        r = out[c]
        PC[i, j] = r["cohort_percentile"]; CAL[i, j] = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]
        CALL[i, j] = 1 if r["call"] == "present" else 0; THR[j] = r["threshold"]
np.savez_compressed(os.path.join(DATA, "tcga_shipped_scores.npz"), D=D, PC=PC, CAL=CAL, CALL=CALL, THR=THR, cats=np.array(cats), cases=cases)
print("scored", D.shape, "mean calls present per patient: %.2f" % CALL.sum(1).mean())
