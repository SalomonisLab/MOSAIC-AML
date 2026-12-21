"""The fifth cohort: Leucegene, 691 AML specimens of the Quebec Leukemia Cell Bank, RNA-seq (GEO GSE232130: Illumina HiSeq 2000 and NovaSeq 6000).
No model of the app was fitted on it. (367 Leucegene specimens did serve, in July 2026, as a cross-cohort check while the recipe of the mutation
models was chosen: deliverables/bulk_matrix.tsv. The fusion signatures and the healthy-vs-AML check had never been run on the cohort.)

This script downloads the cohort's public files (about 0.4 GB) and writes `data/leucegene.npz` and `data/leucegene_clin.csv`:
  * per-specimen STAR gene counts from each sample's GEO record, in the shipped mutation model's gene space (Ensembl ids, version suffix dropped, as
    `build_tcga.py` does). Which of the three count columns to use (unstranded, forward, reverse) is decided from the counts themselves and checked
    against the strand GEO states for the HiSeq samples;
  * cytogenetic group of every specimen, "Provided by the Quebec Leukemia Cell Bank" (Spinella et al., Sci Adv 2026, PMC13178563, table S1);
  * NPM1, FLT3-ITD and DNMT3A status of every specimen (Metois et al., Biomark Res 2025, PMC11995633, supplement table 4). The paper does not say
    for each specimen whether a status came from clinical testing or from the RNA reads, so it is a comparison label, not a blind DNA truth.
The labels are copied as the publications give them; how a label is compared with a model output is decided in `exp39_leucegene.py`, which was
written before any model was run on these specimens.
"""
import os, re, sys, gzip, json, time, zipfile, io, collections, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import LEUCEGENE_DIR
import numpy as np, pandas as pd

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/%s/supplementaryFiles?includeInlineImage=false"
MATRICES = ["GSE232130-GPL11154_series_matrix.txt.gz", "GSE232130-GPL24676_series_matrix.txt.gz"]
SUPPLEMENTS = {"PMC13178563": "sciadv_supp.zip", "PMC11995633": "biomark_supp.zip"}
os.makedirs(os.path.join(LEUCEGENE_DIR, "counts"), exist_ok=True)


def get(url, dest, tries=5, timeout=600):
    """Download to a temporary name and rename, so a file is either whole or absent."""
    if os.path.exists(dest):
        return dest
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mosaic-accuracy-audit/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(dest + ".part", "wb") as fh:
                while True:
                    block = r.read(1 << 20)
                    if not block:
                        break
                    fh.write(block)
            os.replace(dest + ".part", dest)
            return dest
        except Exception as e:                                    # a dropped connection is retried
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


# ---- the sample sheet (GEO series matrices) ----
samples = []
for m in MATRICES:
    get("%s/series/GSE232nnn/GSE232130/matrix/%s" % (GEO, m), os.path.join(LEUCEGENE_DIR, m))
    rows = {}
    chars = []
    with gzip.open(os.path.join(LEUCEGENE_DIR, m), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] in ("!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"):
                rows[parts[0]] = parts[1:]
            elif parts[0] == "!Sample_characteristics_ch1":
                chars.append(parts[1:])
            elif parts[0] == "!series_matrix_table_begin":
                break
    n = len(rows["!Sample_title"])
    for i in range(n):
        ch = dict(c[i].split(":", 1) for c in chars if i < len(c) and ":" in c[i])
        title = rows["!Sample_title"][i]
        samples.append(dict(id=title.replace(" [re-analysis]", "").strip(), gsm=rows["!Sample_geo_accession"][i], platform=rows["!Sample_platform_id"][i],
                            reanalysis=title.endswith("[re-analysis]"), tissue=ch.get("tissue", "").strip(), geo_strand=ch.get("strand orientation", "").strip()))
assert len(samples) == len({s["id"] for s in samples}) == 691, "unexpected sample sheet: %d" % len(samples)

# ---- per-specimen counts ----
get("%s/series/GSE232nnn/GSE232130/suppl/filelist.txt" % GEO, os.path.join(LEUCEGENE_DIR, "filelist.txt"))
names = [l.split("\t")[1] for l in open(os.path.join(LEUCEGENE_DIR, "filelist.txt"), encoding="utf-8") if l.startswith("File")]
files = {n.split("_")[0]: n for n in names if n.endswith("_readcount.txt.gz")}
assert all(s["gsm"] in files for s in samples), "a specimen has no count file"


def fetch(s):
    name = files[s["gsm"]]
    dest = os.path.join(LEUCEGENE_DIR, "counts", name)
    get("%s/samples/%snnn/%s/suppl/%s" % (GEO, s["gsm"][:-3], s["gsm"], name), dest, timeout=300)
    gzip.open(dest).read()                                          # a truncated file must fail here, not later
    s["file"] = dest
    return s


with ThreadPoolExecutor(6) as ex:
    for k, _ in enumerate(ex.map(fetch, samples)):
        if (k + 1) % 100 == 0:
            print("counts: %d of %d files" % (k + 1, len(samples)), flush=True)

# ---- the counts in the shipped gene space ----
shipped = json.load(open(os.path.join(HERE, "data", "shipped_model.json")))["genes"]
gidx = {g: i for i, g in enumerate(shipped)}
X = np.zeros((len(samples), len(shipped)), float)
hit = np.zeros(len(shipped), bool)
for k, s in enumerate(samples):
    t = pd.read_csv(s["file"], sep="\t", header=None, names=["gene", "unstranded", "forward", "reverse"])
    t = t[~t["gene"].str.startswith("N_")]
    s3, s4 = t["forward"].sum(), t["reverse"].sum()
    share = s4 / max(s3 + s4, 1)
    col = "reverse" if share > 0.9 else "forward" if share < 0.1 else "unstranded"
    s["strand_used"] = col
    s["reverse_share"] = round(float(share), 3)
    s["reads_counted"] = int(t[col].sum())
    base = t["gene"].str.split(".").str[0].values
    vals = t[col].values.astype(float)
    for g, v in zip(base, vals):
        j = gidx.get(g)
        if j is not None:
            X[k, j] = max(X[k, j], v)                              # an id that appears twice keeps the larger count, as in build_tcga.py
            hit[j] = True
check = collections.Counter((s["geo_strand"], s["strand_used"]) for s in samples if s["geo_strand"])
print("strand GEO states -> column used:", dict(check))
print("expression %s; shipped genes found %d of %d (%.1f%%); counted reads per specimen: median %.1fM, min %.1fM" %
      (X.shape, hit.sum(), len(shipped), 100 * hit.mean(), np.median([s["reads_counted"] for s in samples]) / 1e6,
       min(s["reads_counted"] for s in samples) / 1e6))

# ---- labels: cytogenetic group (cell bank) and three mutation statuses (publication table) ----
for pmc, name in SUPPLEMENTS.items():
    get(EPMC % pmc, os.path.join(LEUCEGENE_DIR, name), timeout=900)
import openpyxl
with zipfile.ZipFile(os.path.join(LEUCEGENE_DIR, SUPPLEMENTS["PMC13178563"])) as z:
    inner = zipfile.ZipFile(io.BytesIO(z.read([i for i in z.namelist() if i.endswith(".zip")][0])))
    wb = openpyxl.load_workbook(io.BytesIO(inner.read([i for i in inner.namelist() if i.endswith(".xlsx")][0])), read_only=True, data_only=True)
    s1 = [r for r in wb["Sup. Table S1"].iter_rows(values_only=True)][3:]
cyto = {str(r[0]).strip(): str(r[1]).strip() for r in s1 if r and r[0]}

from pypdf import PdfReader
with zipfile.ZipFile(os.path.join(LEUCEGENE_DIR, SUPPLEMENTS["PMC11995633"])) as z:
    pdf = PdfReader(io.BytesIO(z.read([i for i in z.namelist() if i.endswith(".pdf")][0])))
ROW = re.compile(r"^(\d{2}H\d{3})\s+(NA|[01])\s+(NA|[01])\s+(NA|[01])\s+(.+?)\s+(favorable|intermediate|adverse|Undetermined|NA)\s*$")
muts, unread = {}, []
for page in pdf.pages:
    for line in (page.extract_text() or "").split("\n"):
        line = line.strip()
        m = ROW.match(line)
        if m:
            muts[m.group(1)] = dict(npm1=m.group(2), flt3itd=m.group(3), dnmt3a=m.group(4), group_table4=m.group(5), risk=m.group(6))
        elif re.match(r"^\d{2}H\d{3}\b", line):
            unread.append(line)
print("labels: cytogenetic group for %d specimens (table S1), mutation statuses for %d (table 4); table-4 lines not read: %d" % (len(cyto), len(muts), len(unread)))
for line in unread[:5]:
    print("   not read:", line[:100])
assert len(cyto) == 691 and all(s["id"] in cyto for s in samples), "a specimen has no cytogenetic group"

val = {"1": 1.0, "0": 0.0, "NA": np.nan}
for s in samples:
    s["cyto_group"] = cyto[s["id"]]
    m = muts.get(s["id"], {})
    for k in ("npm1", "flt3itd", "dnmt3a"):
        s["mut_" + k] = val.get(m.get(k, "NA"), np.nan)
    s["group_table4"] = m.get("group_table4", "")
    s["risk_table4"] = m.get("risk", "")

# the two publications' cytogenetic groups must agree where both say what a specimen is
SAME = [("KMT2A rearranged", "KMT2A rearranged"), ("PML::RARA fusion", "PML-RARA"), ("CBFB::MYH11 fusion", "CBFB"), ("RUNX1::RUNX1T1 fusion", "RUNX1"),
        ("Complex karyotype", "Complex"), ("Normal karyotype", "Normal karyotype")]
for a, b in SAME:
    n_a = sum(s["cyto_group"] == a for s in samples)
    n_both = sum(s["cyto_group"] == a and b in s["group_table4"] for s in samples)
    print("   %-24s table S1 %3d, of which table 4 agrees %3d" % (a, n_a, n_both))

clin = pd.DataFrame([{k: s[k] for k in ("id", "platform", "reanalysis", "tissue", "geo_strand", "strand_used", "reverse_share", "reads_counted",
                                          "cyto_group", "group_table4", "risk_table4", "mut_npm1", "mut_flt3itd", "mut_dnmt3a")} for s in samples])
np.savez_compressed(os.path.join(HERE, "data", "leucegene.npz"), X=X.astype(np.float32), genes=np.array(shipped), cases=clin["id"].values.astype(str))
clin.to_csv(os.path.join(HERE, "data", "leucegene_clin.csv"), index=False)
for k in ("npm1", "flt3itd", "dnmt3a"):
    v = clin["mut_" + k]
    print("%-8s mutated %d, not mutated %d, unknown %d" % (k, (v == 1).sum(), (v == 0).sum(), v.isna().sum()))
print("cytogenetic groups:", dict(collections.Counter(clin["cyto_group"])))
print("wrote data/leucegene.npz and data/leucegene_clin.csv")
