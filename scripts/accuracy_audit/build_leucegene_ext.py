"""Leucegene's counts on the 17,912 genes the fusion caller's cohorts share (build_ext.py), for training and testing the fusion signatures.
Run after build_leucegene.py (it reads the count files that one downloaded).  Writes data/ext_leucegene.npz."""
import os, sys, gzip, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import D, LEUCEGENE_DIR

genes = [str(x) for x in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
gidx = {g: i for i, g in enumerate(genes)}
clin = pd.read_csv(os.path.join(HERE, "data", "leucegene_clin.csv"))
files = {n.split("_")[0]: n for n in os.listdir(os.path.join(LEUCEGENE_DIR, "counts")) if n.endswith("_readcount.txt.gz")}
# the sample sheet maps specimen -> GEO accession; build_leucegene.py wrote the specimens in the sheet's order, so read the sheet again
MATRICES = ["GSE232130-GPL11154_series_matrix.txt.gz", "GSE232130-GPL24676_series_matrix.txt.gz"]
gsm_of = {}
for m in MATRICES:
    rows = {}
    with gzip.open(os.path.join(LEUCEGENE_DIR, m), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] in ("!Sample_title", "!Sample_geo_accession"):
                rows[parts[0]] = parts[1:]
            elif parts[0] == "!series_matrix_table_begin":
                break
    for t, g in zip(rows["!Sample_title"], rows["!Sample_geo_accession"]):
        gsm_of[t.replace(" [re-analysis]", "").strip()] = g

X = np.zeros((len(clin), len(genes)), float)
hit = np.zeros(len(genes), bool)
for k, (sid, strand) in enumerate(zip(clin["id"].astype(str), clin["strand_used"].astype(str))):
    t = pd.read_csv(os.path.join(LEUCEGENE_DIR, "counts", files[gsm_of[sid]]), sep="\t", header=None, names=["gene", "unstranded", "forward", "reverse"])
    t = t[~t["gene"].str.startswith("N_")]
    for g, v in zip(t["gene"].str.split(".").str[0].values, t[strand].values.astype(float)):
        j = gidx.get(g)
        if j is not None:
            X[k, j] = max(X[k, j], v); hit[j] = True
np.savez_compressed(os.path.join(HERE, "data", "ext_leucegene.npz"), X=X.astype(np.float32), ids=clin["id"].values.astype(str))
print("ext matrix %s; shared genes found %d of %d (%.1f%%)" % (X.shape, hit.sum(), len(genes), 100 * hit.mean()))
