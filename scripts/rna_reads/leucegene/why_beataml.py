"""The BeatAML numbers quoted in README.md, "FLT3 tandem duplications": where the counter and the clinical FLT3-ITD field disagree, do the reads show a
duplication at all? A read "shows" one when its second piece along the coding sequence re-reads at least 6 bases of its first piece, inside the
juxtamembrane window. Exploratory, and not independent evidence: it reads the same reads as the counter.

usage: python why_beataml.py <rna_reads_catalogue.json> <specimens.tsv: uuid, y (clinical field), status (counter)> <dir of <uuid>.sam.gz slices>"""
import collections
import csv
import gzip
import json
import sys

K = 16
cat_path, table_path, slices = sys.argv[1:4]
flt3 = json.load(open(cat_path, encoding="utf-8"))["flt3"]
exons = sorted((int(s), int(e), seq.upper()) for s, e, seq in flt3["exons"])
CDNA = "".join(x[2] for x in exons)                                      # the listed exons joined, on the genome's forward strand


def to_cdna(g):
    before = 0
    for s, e, seq in exons:
        if s <= g <= e:
            return before + g - s
        before += len(seq)
    raise ValueError(g)


JM_LO, JM_HI = to_cdna(flt3["jm"][0]), to_cdna(flt3["jm"][1])
index = {}
for i in range(len(CDNA) - K + 1):
    index[CDNA[i:i + K]] = None if CDNA[i:i + K] in index else i         # only words that occur once


def pieces(seq):
    """Runs of at least two neighbouring k-mers on one diagonal: [first read position, last read position, diagonal]."""
    out = []
    for p in range(len(seq) - K + 1):
        i = index.get(seq[p:p + K])
        if i is None:
            continue
        if out and out[-1][2] == i - p and p - out[-1][1] <= K + 2:
            out[-1][1] = p
        else:
            out.append([p, p, i - p])
    return [s for s in out if s[1] > s[0]]


counts = collections.Counter()
for row in csv.DictReader(open(table_path, encoding="utf-8"), delimiter="\t"):
    clinical, counter = row["y"] == "1", row["status"] == "positive"
    if clinical == counter:
        continue
    sizes, pairs = collections.defaultdict(set), set()
    with gzip.open("%s/%s.sam.gz" % (slices, row["uuid"]), "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            f = line.split("\t")
            runs = pieces(f[9].upper())
            if any(a + d <= JM_HI and b + K - 1 + d >= JM_LO for a, b, d in runs):
                pairs.add(f[0])
            for a, b in zip(runs, runs[1:]):
                jump, left_end, right_start = a[2] - b[2], a[1] + K - 1 + a[2], b[0] + b[2]
                if 3 <= jump <= 400 and left_end - right_start + 1 >= 6 and right_start <= JM_HI and left_end >= JM_LO:
                    sizes[jump].add(f[0])
                    break
    top_size, top = max(((s, len(n)) for s, n in sizes.items()), key=lambda x: x[1], default=(0, 0))
    group = "counter only" if counter else "clinical field only"
    counts[group, "all"] += 1
    counts[group, "no duplication in any read"] += top == 0
    counts[group, "in-frame duplication on 1% or more of read pairs"] += bool(top and top_size % 3 == 0 and top >= 0.01 * len(pairs))
for key in sorted(counts):
    print("%-22s %-48s %d" % (key[0], key[1], counts[key]))
