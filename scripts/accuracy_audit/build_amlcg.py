"""The fourth cohort: AMLCG, 246 adults with AML treated in the AMLCG-2008 and AMLCG-1999 trials (Munich), GEO GSE146173
(Herold et al., Leukemia 2020, PMID 32358566). Public: the gene counts and the cohort's own per-patient labels (cytogenetics class, ELN 2010 and 2017
risk, 20 mutation flags, overall survival, response to induction), both from GEO. Nothing in it was used to build, calibrate or choose a cut-off for any
shipped model, so it is a cohort that trained nothing.

This script downloads the two files (about 16 MB), puts the counts in the shipped mutation model's gene space (Ensembl ids, version suffix dropped, as
`build_tcga.py` does) and writes `data/amlcg.npz` and `data/amlcg_clin.csv`. The labels are copied as the cohort gives them; how a label is compared
with a model output is decided in `exp32_amlcg.py`, which was written before any model was run on these patients.

Counts are Salmon estimates from the cohort's own pipeline (Cutadapt, Trimmomatic, STAR for alignment, Salmon on Ensembl GRCh37 genes), not the STAR
integer counts of TCGA-LAML and TARGET-AML. Both models rank genes within each sample, so the unit does not matter (`exp25_input_units.py`).
"""
import os, sys, gzip, json, urllib.request, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import AMLCG_DIR
import numpy as np, pandas as pd

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146173/"
FILES = {"GSE146173_GEO_raw_gene_counts.txt.gz": BASE + "suppl/GSE146173_GEO_raw_gene_counts.txt.gz",
         "GSE146173_series_matrix.txt.gz": BASE + "matrix/GSE146173_series_matrix.txt.gz"}
os.makedirs(AMLCG_DIR, exist_ok=True)
for name, url in FILES.items():
    dest = os.path.join(AMLCG_DIR, name)
    if not os.path.exists(dest):
        print("downloading", url)
        req = urllib.request.Request(url, headers={"User-Agent": "mosaic-accuracy-audit/1.0"})
        with urllib.request.urlopen(req, timeout=300) as r, open(dest + ".part", "wb") as fh:
            fh.write(r.read())
        os.replace(dest + ".part", dest)

shipped = json.load(open(os.path.join(HERE, "data", "shipped_model.json"))); genes = shipped["genes"]; gidx = {g: i for i, g in enumerate(genes)}

# ---- the cohort's own labels (GEO series matrix) ----
lines = gzip.open(os.path.join(AMLCG_DIR, "GSE146173_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="replace").read().split("\n")
title = [p.strip('"') for p in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
gsm = [p.strip('"') for p in next(l for l in lines if l.startswith("!Sample_geo_accession")).split("\t")[1:]]
sample = [t.split(":")[0].strip() for t in title]
lab = collections.OrderedDict()
for l in lines:
    if l.startswith("!Sample_characteristics_ch1"):
        vals = [p.strip('"') for p in l.split("\t")[1:]]
        key = vals[0].split(":")[0].strip().lower()
        lab[key] = [v.partition(":")[2].strip() for v in vals]
assert len(sample) == len(set(sample)) == 246 and all(len(v) == 246 for v in lab.values()), "unexpected series matrix layout"

# ---- expression: Salmon gene counts -> the shipped gene space ----
cnt = pd.read_csv(os.path.join(AMLCG_DIR, "GSE146173_GEO_raw_gene_counts.txt.gz"), sep="\t", index_col=0)
assert list(cnt.columns) == sample or set(cnt.columns) == set(sample), "count columns do not match the label table"
cnt = cnt[sample]
base_ids = cnt.index.astype(str).str.split(".").str[0].values
X = np.zeros((len(sample), len(genes)))
hit = np.zeros(len(genes), bool)
vals = cnt.values.astype(float)
for k, g in enumerate(base_ids):
    j = gidx.get(g)
    if j is not None:
        X[:, j] = np.maximum(X[:, j], vals[k])      # an id that appears twice keeps the larger count, as in build_tcga.py
        hit[j] = True
print("expression %s; shipped genes found %d of %d (%.1f%%); counts per patient: median %.1fM, min %.1fM" %
      (X.shape, hit.sum(), len(genes), 100 * hit.mean(), np.median(X.sum(1)) / 1e6, X.sum(1).min() / 1e6))

# ---- labels, kept as the cohort gives them ----
flag = lambda key: np.array([1.0 if v.upper() == "YES" else 0.0 if v.upper() == "NO" else np.nan for v in lab[key]])
gene_cols = {"NPM1": "npm1", "FLT3_ITD": "flt3-itd", "FLT3_TKD": "flt3-tkd", "IDH1": "idh1", "IDH2": "idh2", "DNMT3A": "dnmt3a", "RUNX1": "runx1",
             "TET2": "tet2", "ASXL1": "asxl1", "EZH2": "ezh2", "TP53": "tp53", "CEBPA": "cebpa", "SRSF2": "srsf2", "SRSF2_P95": "srsf2(p95h)",
             "U2AF1": "u2af1", "U2AF1_S34F": "u2af1(s34f)", "SF3B1": "sf3b1", "SF3B1_K700E": "sf3b1(k700e)"}
G = np.column_stack([flag(k) for k in gene_cols.values()])
cyto = np.array(lab["cytogenetics"])
num = lambda key: pd.to_numeric(pd.Series(lab[key]).replace({"NA": np.nan, "": np.nan}), errors="coerce").values
clin = pd.DataFrame({"sample": sample, "gsm": gsm, "study": lab["study"], "diagnosis": lab["diagnosis"], "gender": lab["gender"], "age": num("age_(years)"),
                     "cytogenetics": cyto, "mrc": lab["mrc"], "eln2010": lab["eln2010"], "eln2017": lab["eln2017"], "fab": lab["fab"],
                     "os_days": num("overall_survival_(days)"), "dead": [1.0 if v == "dead" else 0.0 if v == "alive" else np.nan for v in lab["life_status"]],
                     "efs_days": num("event-free_survival_(days)"), "efs_event": [1.0 if v.upper() == "YES" else 0.0 if v.upper() == "NO" else np.nan for v in lab["event_efs"]],
                     "response": lab["resonse_to_induction_treatment"], "wbc": num("wbc"), "ldh": num("ldh"), "hb": num("haemoglobin"), "platelets": num("platelets")})
clin = pd.concat([clin, pd.DataFrame(G, columns=["mut_" + c for c in gene_cols])], axis=1)
np.savez_compressed(os.path.join(HERE, "data", "amlcg.npz"), X=X, genes=np.array(genes), cases=np.array(sample), G=G, gene_cols=np.array(list(gene_cols)), cyto=cyto)
clin.to_csv(os.path.join(HERE, "data", "amlcg_clin.csv"), index=False)
print("cytogenetics:", dict(collections.Counter(cyto)))
print("age: median %.0f (range %.0f to %.0f); deaths %d of %d; response: %s" % (np.nanmedian(clin["age"]), np.nanmin(clin["age"]), np.nanmax(clin["age"]),
      int(np.nansum(clin["dead"])), len(clin), dict(collections.Counter(clin["response"]))))
print("mutation flags (carriers / labelled):", {c: "%d/%d" % (int(np.nansum(G[:, i])), int(np.isfinite(G[:, i]).sum())) for i, c in enumerate(gene_cols)})
