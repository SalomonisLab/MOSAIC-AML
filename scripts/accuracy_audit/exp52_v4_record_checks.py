"""Two figures the plan quotes about the version 4 fusion caller, so that each can be rebuilt. Nothing is fitted or chosen here.

1. Balanced accuracy of the children (TARGET-AML, each once) with a 95% interval, on the held-out scores, at each signature's own cut-off. The interval resamples
   patients, as in exp30 (the four cells of the 2x2 table as one multinomial).
2. The same held-out copies (built without TARGET-AML) given the children's counts as TPM: every gene divided by its length, the exon-union length in GENCODE
   v36 (the annotation GDC counts and computes TPM with; a gene not in it keeps the median length). The signatures learned from read counts and rank genes
   within a sample, so the gene length is what a TPM upload changes.

Run after train_fusion_pooled.py (needs data/fusion_v4_scores.npz). Downloads the GENCODE v36 annotation (about 40 MB) into the data folder the first time.
Output: results/exp52_v4_record_checks.txt."""
import gzip
import io
import os
import sys
import urllib.request
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np

import round2_lib as R
import train_fusion_pooled as TF
from lib_acc import D, fusion_heldout, one_row_per_child
from round2_lib import NAMES

LABEL = {"inv16": "inv(16)", "t8_21": "t(8;21)", "kmt2a": "KMT2A", "complex_or_del7": "Complex / -7"}
OUT = []


def say(line):
    OUT.append(line)
    print(line, flush=True)


def cells(y, call):
    return (int((call & (y == 1)).sum()), int((~call & (y == 1)).sum()), int((call & (y == 0)).sum()), int((~call & (y == 0)).sum()))


def balanced(tp, fn, fp, tn, rng, n=20000):
    total = tp + fn + fp + tn
    d = rng.multinomial(total, np.array([tp, fn, fp, tn], float) / total, size=n).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        ba = 0.5 * (d[:, 0] / (d[:, 0] + d[:, 1]) + d[:, 3] / (d[:, 3] + d[:, 2]))
    return 100 * 0.5 * (tp / (tp + fn) + tn / (tn + fp)), 100 * np.nanpercentile(ba, 2.5), 100 * np.nanpercentile(ba, 97.5)


def gene_lengths(genes):
    """Exon-union length (bases) in GENCODE v36 of each gene of `genes` (Ensembl ids without version)."""
    path = os.path.join(D, "gencode_v36", "gencode.v36.annotation.gtf.gz")
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        urllib.request.urlretrieve("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/gencode.v36.annotation.gtf.gz", path)
    exons = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] != "exon":
                continue
            gene = f[8].split('gene_id "', 1)[1].split('"', 1)[0]
            if "_PAR_" not in gene:
                exons.setdefault(gene.split(".")[0], []).append((int(f[3]), int(f[4])))
    length = {}
    for gene, spans in exons.items():
        total, end = 0, 0
        for lo, hi in sorted(spans):
            if hi > end:
                total += hi - max(lo - 1, end)
                end = hi
        length[gene] = total
    median = float(np.median(list(length.values())))
    out = np.array([length.get(str(g).split(".")[0], median) for g in genes], float)
    say("gene lengths from GENCODE v36 exons: %d of %d shared genes have one" % (sum(str(g).split(".")[0] in length for g in genes), len(genes)))
    return out


def main():
    held = fusion_heldout()
    assert held and held["version"].startswith("4"), "needs the version 4 held-out scores (run train_fusion_pooled.py)"
    P, Y, ids = held["target"]["P"].astype(float), held["target"]["fus"].astype(float), held["target"]["ids"]
    cut = {n: float(c) for n, c in zip(held["names"], held["cut"])}
    rng = np.random.default_rng(20261221)

    say("1. BALANCED ACCURACY, children each once (held-out copies, each signature at its own cut-off)")
    for j, n in enumerate(held["names"]):
        ok = one_row_per_child(ids, np.isfinite(Y[:, j]))
        y = Y[ok, j].astype(int)
        if y.sum() == 0:
            continue
        tp, fn, fp, tn = cells(y, P[ok, j] >= cut[n])
        ba, low, high = balanced(tp, fn, fp, tn, rng)
        say("   %-13s found %3d of %3d, false alarms %3d of %4d | balanced accuracy %.1f%% (%.1f to %.1f)" % (LABEL[n], tp, tp + fn, fp, fp + tn, ba, low, high))

    say("2. THE SAME CHILDREN GIVEN AS TPM (held-out copies built without TARGET-AML; counts, then TPM)")
    cs = R.load_all()
    cs["Leucegene"] = R.load_leucegene()
    elig = TF.eligible_beataml(cs)
    panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
    pre = R.precompute(cs, panel)
    length = gene_lengths([str(g) for g in R._G])
    target = cs["TARGET-AML"]
    tpm = dict(target, X=(target["X"].astype(np.float64) / length[None, :]).astype(np.float32))
    pre_tpm = R.precompute({"TARGET-AML": tpm}, panel)["TARGET-AML"]
    for j, n in enumerate(NAMES):
        if n == "t15_17":
            continue
        m = TF.train(cs, pre, panel, [c for c in TF.training(n) if c != "TARGET-AML"], j, elig)
        y_all = target["fus"][:, j]
        ok = one_row_per_child(target["ids"], np.isfinite(y_all))
        y = y_all[ok].astype(int)
        counts = cells(y, TF.predict(m, panel, pre["TARGET-AML"])[ok] >= TF.CUT[n])
        given = cells(y, TF.predict(m, panel, pre_tpm)[ok] >= TF.CUT[n])
        say("   %-13s found %3d of %3d as counts, %3d as TPM | false alarms %3d as counts, %3d as TPM" % (LABEL[n], counts[0], counts[0] + counts[1], given[0], counts[2], given[2]))

    with io.open(os.path.join(HERE, "results", "exp52_v4_record_checks.txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
