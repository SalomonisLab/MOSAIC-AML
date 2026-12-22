"""Per-gene factors that put RNA-seq read counts on the unit the mutation model learned from.

The model was fitted to BeatAML 2.0's normalized expression (norm_exp: log2, adjusted for each gene's length and GC content). Read counts, and counts per
million, are not adjusted, so a long gene ranks higher in a count upload than the model expects, and the rank transform within a sample does not remove a
per-gene factor. The factor of a gene is the median, over BeatAML's 671 AML specimens with 20 or more reads for it, of log2(normalized) minus log2(counts per
total) of the same specimen; counts times 2^factor then lands on the training unit. It is learned from BeatAML's own two files: no mutation label is read.

Also written: the mean rank transform of the same specimens in each of the two units, to tell which unit an upload is in (label-free). The margin is the
correlation of a sample's rank transform with the count profile minus its correlation with the normalized profile: positive means length-biased like counts.

Writes pipeline/bulk_count_unit.npz (nothing uses it unless the engine is told to). Run after build_ba.py."""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import D, PIPELINE, BEATAML_DIR
sys.path.insert(0, PIPELINE)
from amlmm.bulk_predictor import BulkMutationPredictor as BMP

OUT = os.path.join(PIPELINE, "bulk_count_unit.npz")
MIN_READS = 20


def beataml_counts(samples, genes):
    """BeatAML's raw counts of `samples` on the model's genes (a gene the counts file does not have stays 0)."""
    t = pd.read_csv(os.path.join(BEATAML_DIR, "beataml_waves1to4_counts_dbgap.txt"), sep="\t")
    ens = t["stable_id"].astype(str).str.split(".").str[0].values
    at = {}
    for i, e in enumerate(ens):
        at.setdefault(e, i)
    have = np.array([g in at for g in genes])
    M = t.loc[:, list(samples)].values.astype(float)
    X = M[np.array([at.get(g, 0) for g in genes]), :].T
    X[:, ~have] = 0.0
    return X, have


def factors(counts, normalized):
    """2^offset per gene, scaled so that the median factor is 1 (a common factor changes no rank)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where((counts >= MIN_READS) & (normalized > 0), np.log2(normalized) - np.log2(np.maximum(counts, 1)), np.nan) + np.log2(counts.sum(1))[:, None]
        off = np.nanmedian(r, axis=0)
    have = np.isfinite(off)
    off = np.where(have, off, np.median(off[have]))
    return 2.0 ** (off - np.median(off)), have


def profile(X):
    return np.mean([BMP._rank_probit(x) for x in X], axis=0)


def margin(x, ref_counts, ref_normalized):
    s = BMP._rank_probit(x)
    return float(np.corrcoef(s, ref_counts)[0, 1] - np.corrcoef(s, ref_normalized)[0, 1])


def main():
    z = np.load(os.path.join(D, "ba.npz"), allow_pickle=True)
    Xn = z["X"].astype(float); genes = [str(g) for g in z["genes"]]; samples = [str(s) for s in z["samples"]]
    Xc, found = beataml_counts(samples, genes)
    fac, have = factors(Xc, Xn)
    ref_c, ref_n = profile(Xc), profile(Xn)
    np.savez_compressed(OUT, genes=np.array(genes), factor=fac.astype(np.float32), ref_counts=ref_c.astype(np.float32), ref_normalized=ref_n.astype(np.float32),
                        specimens=np.array(len(samples)), min_reads=np.array(MIN_READS))
    print("counts found for %d of %d model genes; a factor from the specimens for %d (the others take the median)" % (found.sum(), len(genes), have.sum()))
    q = np.percentile(np.log2(fac), [1, 25, 50, 75, 99])
    print("log2 factor, percentiles 1/25/50/75/99: %s" % " ".join("%.2f" % v for v in q))
    mc = np.array([margin(x, ref_c, ref_n) for x in Xc]); mn = np.array([margin(x, ref_c, ref_n) for x in Xn])
    print("unit margin on BeatAML itself: counts %.3f to %.3f, normalized %.3f to %.3f" % (mc.min(), mc.max(), mn.min(), mn.max()))
    print("wrote pipeline/bulk_count_unit.npz (%.0f KB)" % (os.path.getsize(OUT) / 1024))


if __name__ == "__main__":
    main()
