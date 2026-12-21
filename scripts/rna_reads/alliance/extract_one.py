#!/usr/bin/env python3
"""Count one Alliance sample's RNA-read evidence with the app's own extractor (rna_reads.py, unchanged), twice over:

  * `shipped`: `extract_evidence` exactly as the app calls it. These reads are 50 bases, under the 75 the app asks for, so it runs the hotspot counter
    and the fusion-junction scan and skips the NPM1, FLT3-duplication and gene scans (it says so in its notes).
  * `npm1`, `itd`, `denovo`, `missense`: the app's own counting functions for those scans, called directly, which is what the test is about
    (README.md in this folder). Nothing is fitted or changed.
usage: python3 extract_one.py <sorted.indexed.bam> <out.json> <catalogue.json>"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bam_reader as B
import rna_reads as R


def main():
    bam_path, out, catalogue_path = sys.argv[1], sys.argv[2], sys.argv[3]
    catalogue = R.load_catalogue(catalogue_path)
    rec = {"shipped": R.extract_evidence(bam_path, catalogue=catalogue)}
    cat = R._prepare(catalogue)
    with B.BamFile(bam_path) as bam:
        rec["npm1"] = R._npm1_evidence(bam, cat)
        rec["itd"] = R._itd_evidence(bam, cat)
        found = R._denovo_candidates(bam, cat)
        rec["denovo"] = R._denovo_calls(found, cat)
        rec["missense"] = R._missense_calls(found, cat)
    with open(out + ".tmp", "w") as fh:
        json.dump(rec, fh, separators=(",", ":"))
    os.replace(out + ".tmp", out)


if __name__ == "__main__":
    main()
