"""Score the TARGET-AML tables with the SHIPPED models: mutation predictor (BeatAML reference), fusion signatures, healthy-vs-AML check.
Same calls as score_tcga_shipped.py / score_tcga_fusion_gate.py, in parallel because there are 1,900 of them."""
import os, sys, pickle, warnings
HERE = os.path.dirname(os.path.abspath(__file__)); APP = os.path.abspath(os.path.join(HERE, "..", "..", "pipeline"))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
import numpy as np
from joblib import Parallel, delayed
NAMES = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]


def chunk(Xc, genes):
    warnings.filterwarnings("ignore")
    sys.path.insert(0, APP); sys.path.insert(0, os.path.join(APP, "amlmm"))
    import pandas as pd
    import bulk_fusion_gate_layer as FG
    P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
    cats = list(P.categories); n = len(Xc)
    D = np.full((n, len(cats)), np.nan); PC = D.copy(); CAL = D.copy(); CALL = np.zeros(D.shape, int)
    FP = np.full((n, 5), np.nan); FCALL = np.zeros((n, 5), int); GP = np.full(n, np.nan); GCALL = []
    for i in range(n):
        vec = Xc[i].astype(float)
        zz = P._z(P._scale(vec), "beataml")
        out = P.predict(dict(zip(P.genes, vec)), ref="beataml")
        for j, c in enumerate(cats):
            m = P.models[c]; r = out[c]
            D[i, j] = float(m["est"].decision_function(zz[m["sel"]].reshape(1, -1))[0])
            PC[i, j] = r["cohort_percentile"]; CAL[i, j] = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]
            CALL[i, j] = 1 if r["call"] == "present" else 0
        ser = pd.Series(vec, index=genes)
        f = FG.predict_bulk_fusions(ser)
        if f.get("available"):
            for p in f["predictions"]:
                j = NAMES.index(p["fusion"]); FP[i, j] = p["calibrated_probability"]; FCALL[i, j] = 1 if p["call"] == "present" else 0
        g = FG.score_bulk_control_gate(ser)
        if g.get("available"):
            GP[i] = g["p_diseased"]; GCALL.append(g["call"])
        else:
            GCALL.append("unavailable")
    return cats, D, PC, CAL, CALL, FP, FCALL, GP, GCALL


if __name__ == "__main__":
    z = np.load(os.path.join(DATA, "target.npz"), allow_pickle=True)
    X = z["X"]; genes = [str(g) for g in z["genes"]]
    parts = np.array_split(np.arange(len(X)), 24)
    res = Parallel(n_jobs=12)(delayed(chunk)(X[ix], genes) for ix in parts)
    cats = res[0][0]
    cat = lambda k: np.concatenate([r[k] for r in res])
    np.savez_compressed(os.path.join(DATA, "target_scores.npz"), cats=np.array(cats), D=cat(1), PC=cat(2), CAL=cat(3), CALL=cat(4), FP=cat(5), FCALL=cat(6), GP=cat(7),
                        GCALL=np.array(sum([r[8] for r in res], [])), cases=z["cases"], kind=z["kind"])
    print("scored", len(X), "tables")
