#!/usr/bin/env python3
"""Compare the pure-Python BAM reader's allele counts (pipeline/amlmm/modalities/bam_reader.pileup) with samtools mpileup -q20 -Q20 -B
(pile.sh) at the same positions, BAM by BAM: bases by strand and the number of insertion-carrying reads must be identical.
usage: validate_reader.py <list.tsv: id, path> <regions.bed> <folder of pile.sh tables> <number of BAMs> [first]"""
import collections
import glob
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(HERE))), "pipeline", "amlmm", "modalities"))
import bam_reader as B

lst, bed, outdir, nb = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
first = int(sys.argv[5]) if len(sys.argv) > 5 else 0
bams = [l.rstrip("\n").split("\t") for l in open(lst)][first:first + nb]
regions = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(bed) if l.strip()]
want = {b[0] for b in bams}
ref = {}
for f in glob.glob(os.path.join(outdir, "*.tsv")):
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if p[0] in want:
            ref[(p[0], p[1], int(p[2]))] = p


def insertion_reads(field):
    return sum(int(kv.rsplit(":", 1)[1]) for kv in field.split(";")) if field != "." else 0


total = same = 0
diff = []
t0 = time.time()
for ident, path in bams:
    with B.BamFile(path) as bam:
        names = {c: bam.resolve_name(c) for c in {r[0] for r in regions}}
        for chrom, s, e in regions:
            pile = B.pileup(bam, names[chrom], s, e)
            for pos0 in range(s, e):
                key = (ident, chrom, pos0 + 1)
                if key not in ref:
                    continue
                p = ref[key]
                sc = pile.get(pos0)
                expected = [int(x) for x in p[4:12]]
                got = list(sc.bases) if sc else [0] * 8
                got_ins = sc.insertion_reads() if sc else 0
                total += 1
                if expected == got and insertion_reads(p[14]) == got_ins:
                    same += 1
                else:
                    diff.append((ident[:8], chrom, pos0 + 1, expected, got, (insertion_reads(p[14]), got_ins)))
print("BAMs", len(bams), "positions compared", total, "identical", same, "different", len(diff), "seconds", round(time.time() - t0, 1))
spread = collections.Counter(sum(abs(a - b) for a, b in zip(d[3], d[4])) for d in diff)
print("sum of absolute base-count differences per differing position:", sorted(spread.items()))
for d in diff[:25]:
    print(d)
