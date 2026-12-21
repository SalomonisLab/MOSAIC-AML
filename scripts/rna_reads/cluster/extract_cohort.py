#!/usr/bin/env python3
"""Count the RNA-read evidence in a range of the BAMs listed in a two-column file (id, path), one JSON file per BAM.
Used on the lab's cluster; needs only Python 3.8+ (no samtools, no packages).
usage: extract_cohort.py <list.tsv> <first> <count> <out_dir> <catalogue.json> [--candidates] [--sources hotspot,npm1,itd,denovo,fusion]
(<first> is 1-based, like a line number. `--candidates` keeps every truncating candidate and the fragments of every fusion junction, which is how the
cohort filters are built.)"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rna_reads as R


def main():
    lst, first, count, out, cat = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
    keep = "--candidates" in sys.argv
    kw = {"sources": tuple(sys.argv[sys.argv.index("--sources") + 1].split(","))} if "--sources" in sys.argv else {}
    os.makedirs(out, exist_ok=True)
    rows = [l.rstrip("\n").split("\t") for l in open(lst) if l.strip()][first - 1:first - 1 + count]
    catalogue = R.load_catalogue(cat)
    for ident, path in rows:
        dest = os.path.join(out, ident + ".json")
        if os.path.exists(dest):
            continue
        try:
            ev = R.extract_evidence(path, catalogue=catalogue, keep_candidates=keep, **kw)
            ev["id"] = ident
        except Exception as exc:                       # keep going; the failure is recorded
            ev = {"id": ident, "error": "%s: %s" % (type(exc).__name__, exc)}
        with open(dest + ".tmp", "w") as fh:
            json.dump(ev, fh, separators=(",", ":"))
        os.replace(dest + ".tmp", dest)
        print(ident, ev.get("seconds"), ev.get("error", ""), flush=True)


if __name__ == "__main__":
    main()
