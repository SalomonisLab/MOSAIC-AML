#!/usr/bin/env python3
"""NPM1 exon 12 status from a patient's tumour exome (DNA), written independently of the app's counter. The rules are in README.md.

usage: samtools view -F 0xD04 <exome.bam> chr5:171410500-171410580 | python3 truth.py <out.json>"""
import json
import os
import re
import sys

WINDOW = (171410520, 171410570)      # reference positions whose inserted minus deleted bases are summed
SPAN = (171410530, 171410560)        # a read counts when its alignment spans these
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
MIN_MAPQ = 20


def read(line):
    """(spans the site, net inserted bases) of one SAM line, or None when the read is not counted."""
    f = line.split("\t")
    flag, pos, mapq, cigar = int(f[1]), int(f[3]), int(f[4]), f[5]
    if flag & 0xD04 or mapq < MIN_MAPQ or cigar == "*":
        return None
    ref, net = pos, 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op == "I" and WINDOW[0] <= ref <= WINDOW[1]:
            net += n
        elif op == "D":
            net -= max(0, min(ref + n - 1, WINDOW[1]) - max(ref, WINDOW[0]) + 1)
        if op in "MDN=X":
            ref += n
    return pos <= SPAN[0] and ref - 1 >= SPAN[1], net


def status(carriers, depth):
    if depth < 20:                        # too few reads to determine either way
        return "not determined"
    if carriers >= 5 and carriers >= 0.05 * depth:
        return "mutant"
    if carriers <= 1:
        return "wild-type"
    return "not determined"


def main():
    counted = [r for r in (read(line) for line in sys.stdin if line.strip()) if r is not None and r[0]]
    depth = len(counted)
    carriers = sum(net == 4 for _, net in counted)
    rec = {"status": status(carriers, depth), "carrying_reads": carriers, "spanning_reads": depth, "vaf": round(carriers / depth, 4) if depth else None,
           "other_net_indels": sum(net not in (0, 4) for _, net in counted)}
    with open(sys.argv[1] + ".tmp", "w", encoding="utf-8") as fh:
        json.dump(rec, fh)
    os.replace(sys.argv[1] + ".tmp", sys.argv[1])


if __name__ == "__main__":
    main()
