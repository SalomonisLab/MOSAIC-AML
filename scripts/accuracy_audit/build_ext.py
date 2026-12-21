"""Round 2 data: every cohort on the same representation and a much larger gene set, straight from counts.

The shipped fusion caller was trained on BeatAML's normalised file and on a 14,237-gene list that lacks RUNX1T1 (the marker of t(8;21)).
Here BeatAML (raw counts file), TCGA-LAML (GDC STAR counts), TARGET-AML (the UCSC Xena copy of the GDC STAR counts, log2(count+1) undone) and
FIMM (CPM) are all read as counts on the 17,912 genes the four files share, so that models can be trained and tested across cohorts.
Needs the files build_ba.py, build_tcga.py and build_target.py already made (data/ba.npz, tcga.npz, target.npz); downloads the Xena file (320 MB) if missing."""
import os, sys, glob, json, gzip, time, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import D, REPO, BEATAML_DIR, TCGA_DIR
import numpy as np, pandas as pd

EXT = os.environ.get("MOSAIC_EXTERNAL_DIR", os.path.join(os.path.dirname(REPO), "mosaic-external-data"))   # FIMM and GSE114868 files (see README)
FIMM_CSV = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML", "File_7_RNA_seq_CPM_163S_4Healthy.csv")
BA_COUNTS = os.path.join(BEATAML_DIR, "beataml_waves1to4_counts_dbgap.txt")
XENA = os.path.join(D, "TARGET-AML.star_counts.tsv.gz")
XENA_URL = "https://gdc.xenahubs.net/download/TARGET-AML.star_counts.tsv.gz"
t0 = time.time()
if not os.path.exists(XENA):
    print("downloading", XENA_URL, flush=True)
    urllib.request.urlretrieve(XENA_URL, XENA)

# ---- the gene set: FIMM's genes (the smallest list) that BeatAML's counts file also has
fimm = pd.read_csv(FIMM_CSV, index_col=0)
fimm.index = fimm.index.astype(str).str.split(".").str[0]; fimm = fimm[~fimm.index.duplicated(keep="first")]
ba = pd.read_csv(BA_COUNTS, sep="\t", index_col=0)
ba.index = ba.index.astype(str).str.split(".").str[0]; ba = ba[~ba.index.duplicated(keep="first")]
U = [g for g in fimm.index if g in ba.index and g.startswith("ENSG")]
uidx = {g: i for i, g in enumerate(U)}
sym = ba.loc[U, "display_label"].astype(str).values
print("shared genes: %d | %.0fs" % (len(U), time.time() - t0), flush=True)

# ---- BeatAML: the AML specimens of ba.npz and the control specimens of ba_controls.npz
zb = np.load(os.path.join(D, "ba.npz"), allow_pickle=True); zc = np.load(os.path.join(D, "ba_controls.npz"), allow_pickle=True)
aml_s = [str(s) for s in zb["samples"]]; ctl_s = [str(s) for s in zc["samples"]]
Xba = ba.loc[U, aml_s].values.T.astype(np.float32); Xbc = ba.loc[U, ctl_s].values.T.astype(np.float32)
del ba

# ---- TCGA-LAML: the 151 STAR files, in the case order of tcga.npz
zt = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
man = json.load(open(os.path.join(TCGA_DIR, "manifest_star.json")))["data"]["hits"]
fid2case = {h["file_id"]: h["cases"][0]["submitter_id"] for h in man}
rows = {}
for f in sorted(glob.glob(os.path.join(TCGA_DIR, "star", "*.tsv"))):
    df = pd.read_csv(f, sep="\t", comment="#", usecols=["gene_id", "unstranded"]); df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
    v = np.zeros(len(U), dtype=np.float32)
    for g, c in zip(df["gene_id"].astype(str).str.split(".").str[0].values, df["unstranded"].values):
        j = uidx.get(g)
        if j is not None and c > v[j]: v[j] = c
    rows[fid2case[os.path.basename(f).split("__")[0]]] = v
Xtc = np.stack([rows[str(c)] for c in zt["cases"]])
print("TCGA", Xtc.shape, "%.0fs" % (time.time() - t0), flush=True)

# ---- TARGET-AML from the Xena copy of the GDC STAR counts
zg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
samples = [str(s) for s in zg["sample"]]
with gzip.open(XENA, "rt") as f: hdr = f.readline().rstrip("\n").split("\t")
col_of = {s: i for i, s in enumerate(hdr)}
found = np.array([s in col_of for s in samples])
print("TARGET samples in the Xena matrix: %d of %d" % (found.sum(), len(samples)), flush=True)
pos = {s: i for i, s in enumerate(samples)}
Xtg = np.zeros((len(samples), len(U)), dtype=np.float32)
for chunk in pd.read_csv(XENA, sep="\t", usecols=[0] + [col_of[s] for s in samples if s in col_of], chunksize=5000, compression="gzip"):
    ids = chunk.iloc[:, 0].astype(str).str.split(".").str[0].values
    keep = [i for i, g in enumerate(ids) if g in uidx]
    if not keep: continue
    vals = np.maximum(np.power(2.0, chunk.iloc[keep, 1:].values.astype(np.float64)) - 1.0, 0.0)
    rr = np.array([pos[nm] for nm in chunk.columns[1:]]); js = np.array([uidx[ids[i]] for i in keep])
    Xtg[np.ix_(rr, js)] = np.maximum(Xtg[np.ix_(rr, js)], vals.T.astype(np.float32))
print("TARGET done | %.0fs" % (time.time() - t0), flush=True)

# ---- FIMM (log2(CPM + 1) undone)
Xf = np.maximum(np.power(2.0, fimm.loc[U].values.T.astype(np.float64)) - 1.0, 0.0).astype(np.float32)

np.savez_compressed(os.path.join(D, "ext_genes.npz"), genes=np.array(U), sym=sym)
np.savez_compressed(os.path.join(D, "ext_ba.npz"), X=Xba, samples=np.array(aml_s), Xc=Xbc, ctl_samples=np.array(ctl_s), ctl=zc["ctrl"])
np.savez_compressed(os.path.join(D, "ext_tcga.npz"), X=Xtc, cases=np.array([str(c) for c in zt["cases"]]))
np.savez_compressed(os.path.join(D, "ext_target.npz"), X=Xtg, samples=np.array(samples), found=found)
np.savez_compressed(os.path.join(D, "ext_fimm.npz"), X=Xf, ids=np.array(list(fimm.columns)))
print("saved data/ext_*.npz | %.0fs" % (time.time() - t0))
