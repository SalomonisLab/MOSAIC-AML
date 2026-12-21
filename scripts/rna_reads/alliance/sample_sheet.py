"""Sample sheet of GEO GSE137851 (CALGB/Alliance, younger adults with cytogenetically normal AML, total RNA-seq), from public metadata only.

Writes two files next to each other: `samples.tsv` (GSM, run accessions, NPM1 status as the series gives it) and `jobs.tsv` (GSM and run
accessions only, in a fixed random order) - the cluster jobs read `jobs.tsv`, so the labels never go near the alignment or the counting.
usage: python sample_sheet.py <series_matrix.txt.gz> <out_dir>
"""
import gzip
import io
import json
import os
import random
import re
import sys
import urllib.request

ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA573666&result=read_run"
       "&fields=run_accession,experiment_accession,sample_alias,library_layout,read_count,base_count,sra_bytes&format=json")
SEED = 20261221


def series(path):
    """GSM -> dict(title, cell type, npm1 status, srx)."""
    rows, chars, rel = {}, [], []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] in ("!Sample_title", "!Sample_geo_accession"):
                rows[parts[0]] = parts[1:]
            elif parts[0] == "!Sample_characteristics_ch1":
                chars.append(parts[1:])
            elif parts[0] == "!Sample_relation":
                rel.append(parts[1:])
    out = {}
    for i, gsm in enumerate(rows["!Sample_geo_accession"]):
        d = {"title": rows["!Sample_title"][i]}
        for row in chars:
            if ":" in row[i]:
                k, v = row[i].split(":", 1)
                d[k.strip().lower()] = v.strip()
        d["srx"] = sorted({m for row in rel for m in re.findall(r"SRX\d+", row[i])})
        out[gsm] = d
    return out


def main():
    matrix, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    meta = series(matrix)
    runs = json.load(urllib.request.urlopen(urllib.request.Request(ENA, headers={"User-Agent": "mosaic-accuracy-audit/1.0"}), timeout=300))
    by_srx = {}
    for r in runs:
        by_srx.setdefault(r["experiment_accession"], []).append(r)
    kept, left = [], {}
    for gsm, d in sorted(meta.items()):
        if d.get("cell type") != "AML patient blasts":
            left["not a patient sample"] = left.get("not a patient sample", 0) + 1
            continue
        status = d.get("npm1 status")
        if status not in ("mutant", "wild-type"):
            left["NPM1 status not known"] = left.get("NPM1 status not known", 0) + 1
            continue
        rr = sorted((r for x in d["srx"] for r in by_srx.get(x, [])), key=lambda r: r["run_accession"])
        if not rr:
            left["no run in the read archive"] = left.get("no run in the read archive", 0) + 1
            continue
        assert all(r["library_layout"] == "PAIRED" for r in rr), gsm
        kept.append({"gsm": gsm, "runs": ",".join(r["run_accession"] for r in rr), "npm1": status,
                     "read_pairs": sum(int(r["read_count"]) for r in rr),
                     "read_length": round(sum(int(r["base_count"]) for r in rr) / (2 * sum(int(r["read_count"]) for r in rr)))})
    with io.open(os.path.join(out, "samples.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("gsm\truns\tnpm1\tread_pairs\tread_length\n")
        for k in kept:
            fh.write("%s\t%s\t%s\t%d\t%d\n" % (k["gsm"], k["runs"], k["npm1"], k["read_pairs"], k["read_length"]))
    order = [(k["gsm"], k["runs"]) for k in kept]
    random.Random(SEED).shuffle(order)
    with io.open(os.path.join(out, "jobs.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        for gsm, rr in order:
            fh.write("%s\t%s\n" % (gsm, rr))
    n_mut = sum(k["npm1"] == "mutant" for k in kept)
    print("kept %d samples: %d NPM1-mutant, %d wild-type | left out: %s" % (len(kept), n_mut, len(kept) - n_mut, left))
    lengths = sorted(k["read_length"] for k in kept)
    print("read length: min %d median %d max %d | read pairs: median %.1f M, total %.1f G" % (
        lengths[0], lengths[len(lengths) // 2], lengths[-1], sorted(k["read_pairs"] for k in kept)[len(kept) // 2] / 1e6, sum(k["read_pairs"] for k in kept) / 1e9))


if __name__ == "__main__":
    main()
