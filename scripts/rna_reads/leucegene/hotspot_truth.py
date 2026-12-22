#!/usr/bin/env python3
"""Each hotspot category's status in a patient's tumour exome (DNA), written independently of the app's counter. The rules are in README.md.

usage: samtools view -F 0xD04 -q 20 -L sites.bed <exome.bam> | python3 hotspot_truth.py <catalogue.json> <out.json>"""
import json
import os
import re
import sys

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
MIN_MAPQ, MIN_BASEQ = 20, 20


def parse(line):
    """{reference position: (base, quality)} of the aligned bases, the deletions as {(first deleted position, length)}, and the aligned span."""
    f = line.rstrip("\n").split("\t")
    flag, chrom, pos, mapq, cigar, seq, qual = int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9], f[10]
    if flag & 0xD04 or mapq < MIN_MAPQ or cigar == "*":
        return None
    bases, dels, ref, q = {}, set(), pos, 0
    for n, op in CIGAR.findall(cigar):
        n = int(n)
        if op in "M=X":
            for i in range(n):
                bases[ref + i] = (seq[q + i], ord(qual[q + i]) - 33 if qual != "*" else 0)
        if op == "D":
            dels.add((ref, n))
        if op in "MDN=X":
            ref += n
        if op in "MIS=X":
            q += n
    return chrom, pos, ref - 1, bases, dels


def site_status(alt, depth):
    if depth < 20:                        # too few reads to determine either way
        return "not determined"
    if alt >= 5 and alt >= 0.05 * depth:
        return "mutant"
    if alt <= 1:
        return "wild-type"
    return "not determined"


def count(site, reads):
    """(reads showing the change, reads that show the site) for one catalogued site."""
    chrom, pos, ref_allele, alt_allele = site["hg38"][0], int(site["hg38"][1]), site["hg38"][2], site["hg38"][3]
    alt = depth = 0
    for r_chrom, start, end, bases, dels in reads:
        if r_chrom != chrom:
            continue
        if site.get("kind") == "deletion":
            if start <= pos - 5 and end >= pos + len(ref_allele) + 5:
                depth += 1
                length = len(ref_allele) - len(alt_allele)
                alt += any(n == length and pos - 3 <= p <= pos + len(ref_allele) + 3 for p, n in dels)
        else:
            base = bases.get(pos)
            if base and base[1] >= MIN_BASEQ:
                depth += 1
                alt += base[0].upper() == alt_allele.upper()
    return alt, depth


def categories(catalogue, reads):
    out = {}
    for site in catalogue["hotspots"]:
        alt, depth = count(site, reads)
        out.setdefault(site["category"], []).append({"site": "%s:%d" % (site["hg38"][0], int(site["hg38"][1])), "alt": alt, "depth": depth, "status": site_status(alt, depth)})
    res = {}
    for cat, sites in out.items():
        states = [s["status"] for s in sites]
        # every site of the category must be determined before the category counts either way
        status = "not determined" if "not determined" in states else "mutant" if "mutant" in states else "wild-type"
        best = max(sites, key=lambda s: (s["status"] == "mutant", s["alt"]))
        res[cat] = {"status": status, "alt_reads": best["alt"], "depth": best["depth"], "vaf": round(best["alt"] / best["depth"], 4) if best["depth"] else None, "sites": sites}
    return res


def main():
    with open(sys.argv[1], encoding="utf-8") as fh:
        catalogue = json.load(fh)
    reads = [r for r in (parse(line) for line in sys.stdin if line.strip()) if r is not None]
    with open(sys.argv[2] + ".tmp", "w", encoding="utf-8") as fh:
        json.dump(categories(catalogue, reads), fh)
    os.replace(sys.argv[2] + ".tmp", sys.argv[2])


if __name__ == "__main__":
    main()
