#!/usr/bin/env python3
"""Reads `samtools mpileup` text on stdin (one BAM) and prints one line per position: allele counts by strand, deletions, skips, insertions.
usage: pile_parse.py <label> < mpileup.txt"""
import sys, re
label = sys.argv[1]
INDEL = re.compile(r"[+-](\d+)")
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    if len(f) < 5:
        continue
    chrom, pos, ref, depth, bases = f[0], f[1], f[2], f[3], f[4]
    cnt = {}
    for b in "ACGT":
        cnt[b] = [0, 0]
    dele = 0; skip = 0; ins = {}; dels = {}
    i = 0; n = len(bases)
    while i < n:
        c = bases[i]
        if c == "^":
            i += 2; continue
        if c == "$":
            i += 1; continue
        if c in "+-":
            m = INDEL.match(bases, i)
            k = int(m.group(1)); j = m.end()
            seq = bases[j:j + k].upper(); i = j + k
            d = ins if c == "+" else dels
            d[seq] = d.get(seq, 0) + 1
            continue
        u = c.upper()
        if u in "ACGT":
            cnt[u][0 if c.isupper() else 1] += 1
        elif c == "*":
            dele += 1
        elif c in "<>":
            skip += 1
        i += 1
    row = [label, chrom, pos, depth]
    for b in "ACGT":
        row += [str(cnt[b][0]), str(cnt[b][1])]
    row += [str(dele), str(skip), ";".join("%s:%d" % kv for kv in sorted(ins.items())) or ".", ";".join("%s:%d" % kv for kv in sorted(dels.items())) or "."]
    sys.stdout.write("\t".join(row) + "\n")
