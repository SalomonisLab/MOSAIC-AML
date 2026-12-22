"""The Leucegene patients with both a public tumour exome and public RNA-seq reads, from public metadata only (no label is read).

Writes `patients.tsv` (patient, exome run, RNA GEO sample, RNA series, RNA runs) and `jobs.tsv` (kind, patient, runs; fixed random order), which the
cluster jobs read.
usage: python sample_sheet.py <out_dir>
"""
import csv
import gzip
import io
import os
import random
import re
import sys
import urllib.request

EXOME_PROJECT = "PRJNA358716"
RNA = {"GSE49642": "SRP028594", "GSE52656": "SRP033266", "GSE62190": "SRP048759", "GSE66917": "SRP056197"}
RUNINFO = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=%s"
MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/matrix/%s_series_matrix.txt.gz"
SEED = 20261222
PATIENT = re.compile(r"\d{2}H\d{3}")


def fetch(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=300).read()


def runinfo(accession):
    return list(csv.DictReader(io.StringIO(fetch(RUNINFO % accession).decode("utf-8"))))


def titles(series):
    """GEO sample accession -> patient id, from the series matrix."""
    rows = {}
    with gzip.open(io.BytesIO(fetch(MATRIX % (series[:-3], series, series))), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] in ("!Sample_title", "!Sample_geo_accession"):
                rows[parts[0]] = parts[1:]
    return {g: PATIENT.search(t).group(0) for g, t in zip(rows["!Sample_geo_accession"], rows["!Sample_title"])}


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    exome = {}
    for r in runinfo(EXOME_PROJECT):
        exome.setdefault(PATIENT.match(r["SampleName"]).group(0), []).append(r["Run"])
    rna = {}
    for series, project in RNA.items():
        patient_of = titles(series)
        for r in runinfo(project):
            pid = patient_of[r["SampleName"]]
            rna.setdefault(pid, {}).setdefault((r["SampleName"], series), []).append(r["Run"])
    both = sorted(set(exome) & set(rna))
    assert all(len(exome[p]) == 1 for p in both) and all(len(rna[p]) == 1 for p in both), "a patient has more than one exome run or RNA library"
    patients = []
    for p in both:
        (gsm, series), runs = next(iter(rna[p].items()))
        patients.append((p, exome[p][0], gsm, series, ",".join(sorted(runs))))
    with open(os.path.join(out, "patients.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("patient\texome_run\trna_gsm\trna_series\trna_runs\n")
        fh.writelines("\t".join(row) + "\n" for row in patients)
    jobs = [("exome", row[0], row[1]) for row in patients] + [("rna", row[0], row[4]) for row in patients]
    random.Random(SEED).shuffle(jobs)
    with open(os.path.join(out, "jobs.tsv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines("\t".join(j) + "\n" for j in jobs)
    print("patients with a public exome %d, with RNA reads %d, both %d; jobs %d" % (len(exome), len(rna), len(both), len(jobs)))


if __name__ == "__main__":
    main()
