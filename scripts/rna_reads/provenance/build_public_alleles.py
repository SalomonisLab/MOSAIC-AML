"""Alleles of the hotspot categories that public AML cohorts (not BeatAML) carry: writes data/public_alleles.tsv.

Why: the catalogue of hotspot sites was read off the BeatAML exome table, so it holds only the alleles BeatAML happened to carry (PTPN11 E76Q but not E76K, one of
the two Q61H alleles of KRAS, ...). This table counts, for the same categories, the patients of four public cohorts that did not use BeatAML:
  aml_target_2018_pub, aml_target_gdc  TARGET-AML (children and young adults; the two releases share patients, which are counted once)
  aml_stjude_2024                      St. Jude paediatric AML
  mnm_washu_2016                       WashU myeloid neoplasms
TCGA-LAML (laml_tcga_pub) is left out on purpose: it is the one other cohort with RNA alignments and labels, so the alleles must not be chosen from it.
The table is used twice (build_catalogue.py, fit_rates.py): an allele that two or more of these patients share is added to the catalogue, and a catalogue site that
only one BeatAML donor carries but that two or more of them share is not hidden from that donor in the cross-validation (the site would be in the catalogue
without that donor).

Only the public mutation calls of cBioPortal's study endpoints are read; a request carries a gene symbol or id and a study id and nothing else. The table holds
counts and coordinates, no patient or sample identifier.

usage: python build_public_alleles.py --chain hg19ToHg38.over.chain.gz --cache <folder for the raw answers> [--out ../data/public_alleles.tsv] [--offline]
(--offline reads only the cached answers)"""
import argparse
import csv
import json
import os
import sys
import urllib.request
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "pipeline"))
from liftlite import Lifter  # noqa: E402
from amlmm.modalities.vcf_fusion_ingest import model_categories_for_variant  # noqa: E402

API = "https://www.cbioportal.org/api"
STUDIES = ("aml_target_2018_pub", "aml_target_gdc", "aml_stjude_2024", "mnm_washu_2016")
GENES = ("DNMT3A", "FLT3", "IDH1", "IDH2", "NRAS", "KRAS", "PTPN11", "SF3B1", "U2AF1", "KIT", "JAK2", "TP53", "SRSF2")
MIN_PATIENTS_TO_COUNT = 1                    # every allele seen is written; the consumers apply their own minimum (PUBLIC_MIN_PATIENTS)
COMP = str.maketrans("ACGT", "TGCA")
HEAD = ["kind", "category", "chrom_hg38", "pos_hg38", "ref_hg38", "alt_hg38", "chrom_hg19", "pos_hg19", "ref_hg19", "alt_hg19", "protein", "patients", "studies"]


def get(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.loads(r.read().decode())


def cached(folder, name, fetch, offline):
    path = os.path.join(folder, name + ".json")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    if offline:
        raise SystemExit("%s is not in the cache and --offline was given" % path)
    value = fetch()
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(value, fh)
    return value


def calls(folder, offline):
    """[{gene, study, patient, build, chrom, pos, ref, alt, protein, type, variant_type}] of the genes of the hotspot categories in the four cohorts."""
    os.makedirs(folder, exist_ok=True)
    entrez = {g: cached(folder, "gene_" + g, lambda g=g: get("%s/genes/%s" % (API, g)), offline)["entrezGeneId"] for g in GENES}
    out = []
    for study in STUDIES:
        for gene in GENES:
            rows = cached(folder, "%s__%s" % (study, gene), lambda study=study, gene=gene: get(
                "%s/molecular-profiles/%s_mutations/mutations?sampleListId=%s_all&entrezGeneId=%d&projection=SUMMARY" % (API, study, study, entrez[gene])), offline)
            for x in rows:
                out.append({"gene": gene, "study": study, "patient": x.get("patientId") or x.get("sampleId"), "build": x.get("ncbiBuild"), "chrom": "chr%s" % x.get("chr"),
                            "pos": x.get("startPosition"), "ref": x.get("referenceAllele"), "alt": x.get("variantAllele"), "protein": x.get("proteinChange"),
                            "type": x.get("mutationType"), "variant_type": x.get("variantType")})
    return out


def hotspot_categories():
    """The categories that have substitution sites in the BeatAML table (the hotspot categories of the catalogue)."""
    with open(os.path.join(DATA, "hotspot_sites.tsv"), newline="", encoding="utf-8") as fh:
        return {r["category"] for r in csv.DictReader(fh, delimiter="\t")}


def alleles(rows, lifter, categories):
    """({(category, chrom38, pos38, ref38, alt38): {patients, studies, hg19, protein counts}}, {(category, protein): {patients, studies}} for in-frame indels, skipped counts)."""
    snv = defaultdict(lambda: {"patients": set(), "studies": set(), "hg19": None, "protein": defaultdict(int)})
    indel = defaultdict(lambda: {"patients": set(), "studies": set()})
    skipped = defaultdict(int)
    for r in rows:
        if not r["protein"]:
            skipped["no protein change"] += 1
            continue
        in_frame = r["type"] in ("In_Frame_Del", "In_Frame_Ins")
        if not in_frame and not (r["variant_type"] == "SNP" and r["type"] == "Missense_Mutation"):
            skipped["not a missense substitution or an in-frame indel"] += 1
            continue
        cats = model_categories_for_variant(r["gene"], "p." + r["protein"], "missense_variant")
        if not cats or cats[0] not in categories:
            skipped["not in a hotspot category"] += 1
            continue
        if in_frame:
            e = indel[(cats[0], r["protein"])]
            e["patients"].add(r["patient"])
            e["studies"].add(r["study"])
            continue
        chrom, pos, ref, alt = r["chrom"], int(r["pos"]), r["ref"], r["alt"]
        if r["build"] == "GRCh37":
            lifted = lifter.lift(chrom, pos)
            if lifted is None:
                skipped["not lifted to hg38"] += 1
                continue
            chrom38, pos38, strand = lifted
            ref38, alt38 = (ref.translate(COMP), alt.translate(COMP)) if strand == "-" else (ref, alt)
            hg19 = (chrom, pos, ref, alt)
        elif r["build"] == "GRCh38":
            chrom38, pos38, ref38, alt38, hg19 = chrom, pos, ref, alt, None
        else:
            skipped["other build %s" % r["build"]] += 1
            continue
        e = snv[(cats[0], chrom38, pos38, ref38, alt38)]
        e["patients"].add(r["patient"])
        e["studies"].add(r["study"])
        e["protein"][r["protein"]] += 1
        if hg19 and not e["hg19"]:
            e["hg19"] = hg19
    return snv, indel, dict(skipped)


def table(snv, indel):
    rows = []
    for (cat, chrom, pos, ref, alt), e in snv.items():
        if len(e["patients"]) < MIN_PATIENTS_TO_COUNT:
            continue
        h = e["hg19"] or ("", "", "", "")
        rows.append(["snv", cat, chrom, pos, ref, alt, h[0], h[1], h[2], h[3], max(e["protein"], key=lambda k: (e["protein"][k], k)), len(e["patients"]),
                     ",".join(sorted(e["studies"]))])
    for (cat, protein), e in indel.items():
        rows.append(["indel", cat, "", "", "", "", "", "", "", "", protein, len(e["patients"]), ",".join(sorted(e["studies"]))])
    rows.sort(key=lambda r: (r[0], r[1], r[2], int(r[3]) if r[3] != "" else 0, r[4], r[5], r[10]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True, help="UCSC hg19ToHg38.over.chain.gz")
    ap.add_argument("--cache", required=True, help="folder for the raw answers of the public API")
    ap.add_argument("--out", default=os.path.join(DATA, "public_alleles.tsv"))
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args()
    rows = calls(a.cache, a.offline)
    snv, indel, skipped = alleles(rows, Lifter(a.chain), hotspot_categories())
    out = table(snv, indel)
    with open(a.out, "w", newline="\n", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(HEAD)
        w.writerows(out)
    print("%d calls read (%s); skipped %s" % (len(rows), ", ".join("%s %d" % (s, sum(1 for r in rows if r["study"] == s)) for s in STUDIES), skipped))
    print("wrote %s: %d substitution alleles (%d seen in 2 or more patients), %d in-frame indel proteins" % (
        a.out, sum(1 for r in out if r[0] == "snv"), sum(1 for r in out if r[0] == "snv" and r[11] >= 2), sum(1 for r in out if r[0] == "indel")))


if __name__ == "__main__":
    main()
