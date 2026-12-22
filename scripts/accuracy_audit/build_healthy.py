"""Healthy and non-AML bone-marrow RNA-seq from three public GEO cohorts, to test the healthy-vs-AML check on marrows it never saw.

  GSE249547  Munich Leukemia Laboratory (PMID 38064663): 64 healthy-control bone-marrow aspirates and 226 CMML marrows (NovaSeq, gene counts)
  GSE264117  MDS microenvironment study (PMID 42046464): 19 healthy-donor bone-marrow mononuclear cell samples and 460 MDS marrows (NextSeq, gene counts)
  GSE327386  paired diagnosis / relapse AML study with healthy controls: 83 AML marrows (38 at diagnosis, 45 at relapse; 4 more libraries of the counts file whose names the series file does not match are left out),
             35 blood samples (left out) and 8 "normal bone marrow controls" which the series summary says are derived from CD34+ normal bone marrow cells: sorted progenitors, not whole marrow,
             so they are labelled "CD34_normal" and never counted as healthy marrow (their profile is blast-like; see the check in score_healthy.py)

None of them took part in building, calibrating or choosing a cut-off for any shipped model. The labels are the cohorts' own ("Control" and "Donor" for healthy marrow, "NBM" for the CD34+ cells;
the sample names for CMML, MDS and AML). This script downloads the three count files (about 63 MB) into MOSAIC_HEALTHY_DIR (default: a folder beside the repository), reads
them and writes data/healthy_marrow.npz: for every cohort the counts as float32 (samples x genes), the gene keys (gene symbols, or Ensembl ids for GSE264117 whose
file gives both), the sample names and a label per sample ("healthy", "CD34_normal", "CMML", "MDS", "AML_diagnosis", "AML_relapse").
No expression is normalised here: the models rank genes within each sample."""
import os, sys, io, gzip, tarfile, re, urllib.request, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import REPO, D as DATA
import numpy as np, pandas as pd

DIR = os.environ.get("MOSAIC_HEALTHY_DIR", os.path.join(os.path.dirname(REPO), "healthy_marrow_geo"))
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
FILES = {"GSE249547_RAW.tar": GEO + "GSE249nnn/GSE249547/suppl/GSE249547_RAW.tar",
         "GSE264117_COUNTS_YH.csv.gz": GEO + "GSE264nnn/GSE264117/suppl/GSE264117_COUNTS_YH.csv.gz",
         "GSE327386_raw_count_matrix.txt.gz": GEO + "GSE327nnn/GSE327386/suppl/GSE327386_raw_count_matrix.txt.gz",
         "GSE327386_series_matrix.txt.gz": GEO + "GSE327nnn/GSE327386/matrix/GSE327386_series_matrix.txt.gz"}
os.makedirs(DIR, exist_ok=True)
for name, url in FILES.items():
    dest = os.path.join(DIR, name)
    if not os.path.exists(dest):
        print("downloading", url, flush=True)
        req = urllib.request.Request(url, headers={"User-Agent": "mosaic-accuracy-audit/1.0"})
        with urllib.request.urlopen(req, timeout=600) as r, open(dest + ".part", "wb") as fh:
            fh.write(r.read())
        os.replace(dest + ".part", dest)

out = {}

# ---- GSE249547: one counts file per sample, the label is in the file name ----
names, labels, cols, genes = [], [], [], None
with tarfile.open(os.path.join(DIR, "GSE249547_RAW.tar")) as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        mt = re.match(r"(GSM\d+)_(Control|MD-CMML|MP-CMML|WHO-ICC|WHO)_(\d+)\.gene\.counts\.txt\.gz$", m.name)
        assert mt, "unexpected file in GSE249547_RAW.tar: " + m.name
        df = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), sep="\t", header=None, names=["gene", "n"])
        if genes is None: genes = df["gene"].astype(str).tolist()
        assert df["gene"].astype(str).tolist() == genes, "gene order differs between samples"
        cols.append(df["n"].values.astype(np.float32)); names.append(mt.group(1)); labels.append("healthy" if mt.group(2) == "Control" else "CMML")
out["GSE249547"] = dict(X=np.vstack(cols), genes=np.array(genes), samples=np.array(names), labels=np.array(labels))

# ---- GSE264117: a counts matrix, Donor* = healthy donors, MDS* = MDS patients (the T, S, R and Myeloid columns are left out) ----
df = pd.read_csv(os.path.join(DIR, "GSE264117_COUNTS_YH.csv.gz"), compression="gzip")
df = df[df["gene_biotype"] == "protein_coding"]
keep = [c for c in df.columns[3:] if re.match(r"(Donor|MDS)\d+$", c)]
out["GSE264117"] = dict(X=df[keep].values.T.astype(np.float32), genes=df["ensemblId"].astype(str).values, samples=np.array(keep),
                        labels=np.array(["healthy" if c.startswith("Donor") else "MDS" for c in keep]))

# ---- GSE327386: a counts matrix; the marrow or blood source of each library is in the series matrix ----
lines = gzip.open(os.path.join(DIR, "GSE327386_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="replace").read().split("\n")
desc = [p.strip('"').replace("Library name:", "").strip() for p in next(l for l in lines if l.startswith("!Sample_description")).split("\t")[1:]]
src = [p.strip('"') for p in next(l for l in lines if l.startswith("!Sample_source_name_ch1")).split("\t")[1:]]
source = dict(zip(desc, src))
cm = pd.read_csv(os.path.join(DIR, "GSE327386_raw_count_matrix.txt.gz"), sep="\t", index_col=0)
cm = cm[~cm.index.duplicated(keep="first")]
sel, lab = [], []
for c in cm.columns:
    s = source.get(c)
    if s != "Bone Marrow": continue
    if c.startswith("NBM_"): sel.append(c); lab.append("CD34_normal")   # CD34+ normal marrow cells (series summary), not whole marrow: not "healthy"
    elif c.endswith("_Dx"): sel.append(c); lab.append("AML_diagnosis")
    elif c.endswith("_Rel"): sel.append(c); lab.append("AML_relapse")
out["GSE327386"] = dict(X=cm[sel].values.T.astype(np.float32), genes=cm.index.astype(str).values, samples=np.array(sel), labels=np.array(lab))

flat = {}
for k, v in out.items():
    for kk, vv in v.items(): flat["%s__%s" % (k, kk)] = vv
    print(k, v["X"].shape, dict(collections.Counter(v["labels"])), "median counts per sample %.1fM" % (np.median(v["X"].sum(1)) / 1e6))
np.savez_compressed(os.path.join(DATA, "healthy_marrow.npz"), **flat)
print("wrote data/healthy_marrow.npz")
