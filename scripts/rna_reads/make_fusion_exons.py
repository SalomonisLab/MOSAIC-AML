"""Exons and exon sequences of the genes of the fusion-junction scan -> data/fusion_exons_hg38.tsv.

Public inputs only: the GENCODE v44 basic annotation (GRCh38) and the GRCh38 reference sequence (a FASTA with a .fai index next to it).
For every gene the canonical transcript is used: the MANE Select transcript, else the Ensembl canonical one, else the longest. Exons are numbered in
transcript order (the first exon of a minus-strand gene is the one with the highest coordinate); the sequence is in transcript orientation.

usage: python make_fusion_exons.py gencode.v44.basic.annotation.gtf.gz GRCh38.fa [data/fusion_exons_hg38.tsv]
"""
import collections
import gzip
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# genes of the four fusion categories of the report's fusion screen: inv(16), t(8;21), t(15;17) and the KMT2A rearrangements with their common partners
GENES = ["CBFB", "MYH11", "RUNX1", "RUNX1T1", "PML", "RARA", "KMT2A", "MLLT3", "AFF1", "MLLT10", "MLLT1", "ELL", "AFDN", "MLLT6", "SEPTIN9", "MLLT11",
         "TET1", "ARHGEF12", "GAS7", "EPS15"]
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_COMP)[::-1]


class Fasta(object):
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(path + ".fai") as fh:
            for line in fh:
                p = line.split("\t")
                self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))

    def get(self, chrom, start, end):
        """1-based inclusive."""
        if chrom not in self.idx and chrom.startswith("chr"):
            chrom = chrom[3:]
        _length, off, line_bases, line_width = self.idx[chrom]
        pos, out = start - 1, []
        while pos < end:
            col = pos % line_bases
            take = min(line_bases - col, end - pos)
            self.fh.seek(off + (pos // line_bases) * line_width + col)
            out.append(self.fh.read(take))
            pos += take
        return b"".join(out).decode("ascii").upper()


def canonical_exons(gtf):
    want = set(GENES)
    tx = collections.defaultdict(lambda: {"exons": [], "tags": set(), "gene": None, "strand": None, "chrom": None})
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] not in ("exon", "transcript"):
                continue
            m = re.search(r'gene_name "([^"]+)"', p[8])
            if not m or m.group(1) not in want:
                continue
            d = tx[re.search(r'transcript_id "([^"]+)"', p[8]).group(1)]
            d["gene"], d["strand"], d["chrom"] = m.group(1), p[6], p[0]
            if p[2] == "exon":
                d["exons"].append((int(p[3]), int(p[4])))
            else:
                d["tags"].update(re.findall(r'tag "([^"]+)"', p[8]))
    by_gene = collections.defaultdict(list)
    for t, d in tx.items():
        by_gene[d["gene"]].append((t, d))
    out = {}
    for g in GENES:
        if g not in by_gene:
            raise SystemExit("gene %s is not in the annotation" % g)
        t, d = sorted(by_gene[g], key=lambda td: (0 if "MANE_Select" in td[1]["tags"] else 1 if "Ensembl_canonical" in td[1]["tags"] else 2,
                                                  -sum(e - s + 1 for s, e in td[1]["exons"])))[0]
        out[g] = (t, d["strand"], d["chrom"], sorted(d["exons"], reverse=(d["strand"] == "-")))
    return out


def main():
    gtf, ref = sys.argv[1], sys.argv[2]
    dest = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "data", "fusion_exons_hg38.tsv")
    fa = Fasta(ref)
    with open(dest, "w", newline="\n") as fh:
        fh.write("gene\ttranscript\tstrand\tchrom\texon\tstart\tend\tsequence\n")
        for g, (t, strand, chrom, exons) in canonical_exons(gtf).items():
            for k, (s, e) in enumerate(exons, 1):
                seq = fa.get(chrom, s, e)
                fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\n" % (g, t, strand, chrom, k, s, e, seq if strand == "+" else revcomp(seq)))
            print(g, t, strand, chrom, len(exons), "exons")
    print("wrote", dest)


if __name__ == "__main__":
    main()
