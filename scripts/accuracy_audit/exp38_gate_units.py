"""Is part of the healthy-marrow failure of the shipped healthy-vs-AML check a mismatch of units between its training data and an upload?

The check was trained on BeatAML's normalised expression file (norm_exp.txt): log-scale values with no exact zeros and a gene-specific offset from log2(CPM + 1) (sd 1.05) that
fits a gene-length normalisation (FPKM or TPM). The public RNA-seq cohorts of this folder are raw gene counts, and the engine feeds the check whatever it is given. The check ranks
genes within a sample, which makes it blind to a per-sample factor (library size) but not to a per-gene factor (gene length).

Test, fixed before it was run and not tuned: divide every gene's counts by its length (counts per kilobase; the ranks within a sample equal those of FPKM and TPM) and score every set with
the SHIPPED check, unchanged, in both forms. Gene lengths are the effective lengths implied by the GDC STAR files of TCGA-LAML (counts / TPM, median over samples, as exp25 does); a gene
without one keeps the median length. What would support the explanation, written first: (1) the means of the 18 features of the BeatAML training samples move closer to the means the shipped check
stored (`mu`) when the counts are divided by length; (2) healthy marrow is cleared more often; (3) AML is not cleared more often.
Nothing is fitted. Needs the same MOSAIC_* environment as exp34, and MOSAIC_TCGA_DIR for the STAR files. Output: results/exp38_gate_units.txt."""
import os, sys, glob, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import TCGA_DIR
import lib_gate as LG

L = []
# ---- gene lengths from the TCGA-LAML STAR files
files = sorted(glob.glob(os.path.join(TCGA_DIR, "star", "*.tsv")))[:60]
assert files, "no TCGA STAR files under " + TCGA_DIR
ratios = {}
for f in files:
    df = pd.read_csv(f, sep="\t", comment="#", usecols=["gene_id", "unstranded", "tpm_unstranded"])
    df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
    g = df["gene_id"].astype(str).str.split(".").str[0].values; c = df["unstranded"].values.astype(float); t = df["tpm_unstranded"].values.astype(float)
    ok = (c >= 30) & (t > 0)
    for gi, r in zip(g[ok], c[ok] / t[ok]): ratios.setdefault(gi, []).append(r)
glen = {g: float(np.median(v)) for g, v in ratios.items() if len(v) >= 10}
med = float(np.median(list(glen.values())))
sym2ens = {}
for e, s in zip(LG.U_ENS, LG.U_SYM): sym2ens.setdefault(s, e); sym2ens.setdefault(s.upper(), e)
have = sum(1 for e in LG.U_ENS if e in glen)
L.append("gene lengths implied by %d TCGA-LAML STAR files: %d of the gate's %d genes have one (the others keep the median)" % (len(files), have, len(LG.U_ENS)))


def lengths(keys, kind):
    out = np.empty(len(keys))
    for i, k in enumerate(keys):
        k = str(k); e = k.split(".")[0] if kind == "ens" else sym2ens.get(k) or sym2ens.get(k.upper())
        out[i] = glen.get(e, med)
    return out


def zones(p): return 100 * (p < 0.35).mean(), 100 * ((p >= 0.35) & (p < 0.65)).mean(), 100 * (p >= 0.65).mean()


mu = np.asarray(LG.pkg["mu"]); sd = np.asarray(LG.pkg["sd"])
rows = []; ba = {}
for name, X, keys, kind, y, g in LG.iter_sets():
    F1 = LG.feats(X, keys, kind)
    F2 = LG.feats(X / lengths(keys, kind)[None, :], keys, kind)
    rows.append((name, y, len(F1), zones(LG.shipped_p(F1)), zones(LG.shipped_p(F2))))
    if name in ("BA_aml", "BA_healthy_MNC"): ba[name] = (F1, F2)
    print("done", name, flush=True)

Xb1 = np.vstack([ba["BA_aml"][0], ba["BA_healthy_MNC"][0]]); Xb2 = np.vstack([ba["BA_aml"][1], ba["BA_healthy_MNC"][1]])
L.append("")
L.append("(1) the 690 BeatAML training samples: how far the mean of each of the 18 features is from the mean the shipped check stored (mu), in units of the stored sd")
L.append("    raw counts          : mean |difference| %.2f, largest %.2f" % (np.mean(np.abs(Xb1.mean(0) - mu) / sd), np.max(np.abs(Xb1.mean(0) - mu) / sd)))
L.append("    counts / gene length: mean |difference| %.2f, largest %.2f" % (np.mean(np.abs(Xb2.mean(0) - mu) / sd), np.max(np.abs(Xb2.mean(0) - mu) / sd)))
L.append("")
L.append("(2) the shipped check, unchanged, on counts and on counts / gene length: share of each set in the control zone (p < 0.35) / indeterminate / AML not excluded-and-called (p >= 0.65)")
L.append("%-26s %-9s %5s | %-26s | %-26s" % ("set", "is AML", "n", "raw counts", "counts / gene length"))
for name, y, n, z1, z2 in rows:
    L.append("%-26s %-9s %5d | %5.1f%% %5.1f%% %5.1f%%    | %5.1f%% %5.1f%% %5.1f%%" % (name, "AML" if y else "not AML", n, *z1, *z2))
open(os.path.join(HERE, "results", "exp38_gate_units.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
