"""Rebuild the BeatAML training matrix + labels exactly like the shipped recipe: shipped 14,237-gene space,
AML-only (rna_control == 'No') samples, labels from pipeline/bulk_external.py rules. Saves ba.npz in ./data."""
import os, sys, json, time
t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import PIPELINE, BEATAML_DIR
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
import bulk_external as BE
BE.BA = BEATAML_DIR                               # data/external/beataml, or MOSAIC_BEATAML_DIR

shipped = json.load(open(os.path.join(HERE, "data", "shipped_model.json")))
genes = shipped["genes"]; cats_shipped = shipped["categories"]
X, lab, sym2ens = BE.load_beataml()              # X: samples x ENSG linear (2^log2), lab: samples x DRIVERS
print("loaded", X.shape, lab.shape, "%.0fs" % (time.time() - t0))
mp = pd.read_excel(os.path.join(BE.BA, "beataml_waves1to4_sample_mapping.xlsx"))
mp = mp.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
ctrl = mp["rna_control"].reindex(X.index).astype(str)
subj = mp["dbgap_subject_id"].reindex(X.index).astype(str)
print("control values:", ctrl.value_counts(dropna=False).to_dict())
aml = (ctrl == "No").values
print("AML samples:", int(aml.sum()))
missing = [g for g in genes if g not in X.columns]
print("shipped genes missing from BeatAML matrix:", len(missing))
Xg = X.loc[:, genes].values.astype(np.float64)
cats = [c for c in BE.DRIVERS]
L = lab[cats].values.astype(float)
np.savez_compressed(os.path.join(HERE, "data", "ba.npz"), X=Xg[aml], L=L[aml], samples=np.array(X.index[aml]), subjects=np.array(subj.values[aml]),
                    genes=np.array(genes), cats=np.array(cats), ctrl_all=np.array(ctrl.values), samples_all=np.array(X.index))
# also keep the control (healthy) samples for the gate experiments
np.savez_compressed(os.path.join(HERE, "data", "ba_controls.npz"), X=Xg[~aml], samples=np.array(X.index[~aml]), ctrl=np.array(ctrl.values[~aml]), genes=np.array(genes))
print("saved; positives per category (AML only):")
Lm = L[aml]
for j, c in enumerate(cats):
    n = int((Lm[:, j] == 1).sum()); k = int(np.isfinite(Lm[:, j]).sum())
    sh = shipped["models"].get(c)
    print("  %-38s %3d/%3d  shipped n_pos=%s n_total=%s" % (c, n, k, sh and sh["n_pos"], sh and sh["n_total"]))
print("done %.0fs" % (time.time() - t0))
