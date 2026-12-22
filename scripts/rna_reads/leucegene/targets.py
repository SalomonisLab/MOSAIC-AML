#!/usr/bin/env python3
"""The DNA regions the exome step needs: the NPM1 gene (to pick read pairs), 500 bases around every catalogued hotspot site, and FLT3 exons 13-15
(where its tandem duplications lie; kept for a later, separately written analysis).

usage: python3 targets.py <catalogue.json> <out_dir>   writes regions.txt (for `samtools faidx -r`) and sites.bed (for `samtools view -L`)"""
import json
import os
import sys

FLANK = 500
NPM1_GENE = ("chr5", 171386000, 171413000)


def merge(spans):
    out = []
    for chrom, lo, hi in sorted(spans):
        if out and out[-1][0] == chrom and lo <= out[-1][2] + 1:
            out[-1][2] = max(out[-1][2], hi)
        else:
            out.append([chrom, lo, hi])
    return out


def main():
    with open(sys.argv[1], encoding="utf-8") as fh:
        catalogue = json.load(fh)
    out = sys.argv[2]
    sites = [(s["hg38"][0], int(s["hg38"][1]), len(s["hg38"][2])) for s in catalogue["hotspots"]]
    itd = (catalogue["flt3"]["chrom"], catalogue["flt3"]["window"][0] - FLANK, catalogue["flt3"]["window"][1] + FLANK)
    regions = merge([NPM1_GENE, itd] + [(c, p - FLANK, p + n + FLANK) for c, p, n in sites])
    with open(os.path.join(out, "regions.txt"), "w", newline="\n") as fh:
        fh.writelines("%s:%d-%d\n" % tuple(r) for r in regions)
    exon12 = ("chr5", catalogue["npm1"]["window"][0], catalogue["npm1"]["window"][1])
    bed = merge([exon12, itd] + [(c, p - 10, p + n + 10) for c, p, n in sites])
    with open(os.path.join(out, "sites.bed"), "w", newline="\n") as fh:
        fh.writelines("%s\t%d\t%d\n" % (c, lo - 1, hi) for c, lo, hi in bed)


if __name__ == "__main__":
    main()
