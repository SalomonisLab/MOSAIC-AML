"""Find the candidates (truncating, missense and in-frame) that recur across a cohort and write data/recurrent_candidates.tsv.

A real somatic loss-of-function variant is rarely seen in more than a few specimens of a cohort at one exact position; a change that shows up
in 1 percent or more of them (at 10 percent of reads or more) is an alignment artefact (splice-site mismatches are the commonest) or a
polymorphism the population database does not list. The extractor is run on every BAM of the cohort with --candidates, and this script
counts, for each candidate, the share of specimens that carry it. The same list is used for the missense and in-frame scan (v0.2.8), where it applies to
every site with no exception for a hotspot (the hotspot categories are read at their own sites by another rule).

usage: python build_cohort_filter.py <folder of per-BAM evidence json files> [fraction=0.01] [min vaf=0.10]
"""
import glob
import json
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    folder = sys.argv[1]
    frac = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
    min_vaf = float(sys.argv[3]) if len(sys.argv) > 3 else 0.10
    seen, n = Counter(), 0
    for f in sorted(glob.glob(os.path.join(folder, "*.json"))):
        ev = json.load(open(f))
        if "denovo_candidates" not in ev:
            continue
        n += 1
        keys = set()
        for g, d in ev["denovo_candidates"].items():
            for c in d["candidates"]:
                if c[1] >= min_vaf:
                    keys.add(c[3])
        seen.update(keys)
    out = os.path.join(HERE, "data", "recurrent_candidates.tsv")
    rows = sorted(((k, c) for k, c in seen.items() if c / float(n) >= frac), key=lambda t: (-t[1], t[0]))
    with open(out, "w", newline="\n") as fh:
        fh.write("# candidates seen at >= %.0f%% of reads in >= %.1f%% of %d specimens (alignment artefacts and unlisted polymorphisms)\n" % (100 * min_vaf, 100 * frac, n))
        for k, c in rows:
            fh.write("%s\t%d\t%.4f\n" % (k, c, c / float(n)))
    print("%d specimens, %d distinct candidates, %d recurrent (>= %.1f%%) written to %s" % (n, len(seen), len(rows), 100 * frac, out))


if __name__ == "__main__":
    main()
