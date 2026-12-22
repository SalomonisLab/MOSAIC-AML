"""Dump the shipped mutation predictor's gene list, per-category stats, and thresholds (runs in the app's bundled Python)."""
import os, sys, json, pickle, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_acc import D as DATA
APP = os.path.join(HERE, "..", "..", "pipeline")
sys.path.insert(0, APP)
import numpy as np
P = pickle.load(open(os.path.join(APP, "bulk_mutation_predictor.pkl"), "rb"))
out = {"genes": list(P.genes), "categories": list(P.categories), "norm_mode": P.norm_mode, "meta": {k: str(v) for k, v in P.meta.items()},
       "refs": list(P.refs), "models": {}}
for c in P.categories:
    m = P.models[c]
    out["models"][c] = {"cv_auroc": m["cv_auroc"], "n_pos": m["n_pos"], "n_total": m["n_total"], "threshold": m["threshold"],
                         "platt": m["platt"], "n_sel": int(len(m["sel"]))}
os.makedirs(DATA, exist_ok=True)
json.dump(out, open(os.path.join(DATA, "shipped_model.json"), "w"))
print(len(P.genes), len(P.categories), P.meta)
print("mean cv auroc", np.mean([m["cv_auroc"] for m in P.models.values()]))
import sklearn; print("sklearn in app:", sklearn.__version__)
