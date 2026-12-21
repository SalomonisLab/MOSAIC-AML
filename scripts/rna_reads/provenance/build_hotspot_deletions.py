"""Build ../data/hotspot_deletions.tsv: every in-frame deletion that the BeatAML exome table puts in a hotspot category of the mutation model, lifted from hg19 to hg38, with
how many donors and RNA specimens carry it and how many patients of the public AML cohorts (public_alleles.tsv) carry the same protein change.

The hotspot sites of the catalogue are substitutions (hotspot_sites.tsv). FLT3 I836del (c.2505_2507del, VCF-style CATG>C at hg38 chr13:28018497) is the one in-frame deletion
that is both common (5 of the 31 BeatAML carriers of the category FLT3_TKD_D835/I836 and 9 of the 90 patients with a change in codons 835 and 836 in the public cohorts) and visible
in STAR alignments. Which of these deletions the catalogue scans is decided in build_catalogue.py (DELETION_HOTSPOTS); the others are listed here only so the decision can be read:
SRSF2 P95_R102del gave no deletion event in any of the 510 BeatAML BAMs although 6 specimens carry it (STAR probably writes the 24-base deletion as a shifted splice junction).

Inputs and arguments are those of build_hotspot_sites.py (the BeatAML tables, the UCSC chain file), plus ../data/public_alleles.tsv.

usage: python build_hotspot_deletions.py --chain hg19ToHg38.over.chain.gz [--beataml <folder>] [--out ../data/hotspot_deletions.tsv]
"""
import argparse
import collections
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "pipeline"))
from build_hotspot_sites import HOT  # noqa: E402

COLUMNS = ["category", "name", "chrom_hg38", "pos_hg38", "ref_hg38", "alt_hg38", "chrom_hg19", "pos_hg19", "ref_hg19", "alt_hg19", "donors", "specimens", "public_patients"]


def is_deletion(ref, alt):
    """An anchored in-frame deletion, VCF style: the alternative allele is the base before the deleted bases and a multiple of 3 bases are deleted."""
    ref, alt = str(ref), str(alt)
    return len(alt) == 1 and len(ref) > 1 and ref[0] == alt and (len(ref) - 1) % 3 == 0 and ref.isalpha() and alt.isalpha()


def carriers(variants):
    """{(category, name, chrom, pos, ref, alt): set of RNA specimens}. `variants` yields (categories, protein name such as 'I836del', chrom, pos, ref, alt, rna specimen or None)."""
    out = collections.defaultdict(set)
    for cats, name, chrom, pos, ref, alt, rna in variants:
        if not cats or not isinstance(rna, str) or not is_deletion(ref, alt):
            continue
        for c in cats:
            if c in HOT:
                out[(c, name, str(chrom), int(pos), str(ref), str(alt))].add(rna)
    return out


def public_counts(path):
    """{(category, protein name): patients} of the in-frame indels of public_alleles.tsv."""
    out = {}
    if os.path.exists(path):
        with open(path, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["kind"] == "indel":
                    out[(r["category"], r["protein"])] = int(r["patients"])
    return out


def deletion_table(found, lifter, donor_of, public):
    """The rows of hotspot_deletions.tsv. The anchor base is lifted; a deletion on the minus strand of the chain is left out (none in these categories)."""
    rows, unlifted = [], 0
    for key in sorted(found):
        cat, name, ch, pos, ref, alt = key
        lifted = lifter.lift(ch, pos)
        if lifted is None or lifted[2] != "+":
            unlifted += 1
            continue
        c38, p38, _ = lifted
        specimens = found[key]
        donors = {donor_of.get(s, s) for s in specimens}
        rows.append((cat, name, c38, p38, ref, alt, ch if str(ch).startswith("chr") else "chr" + str(ch), pos, ref, alt, len(donors), len(specimens), public.get((cat, name), 0)))
    return rows, unlifted


def protein_name(hgvsp_short):
    m = re.match(r"^p\.(.+)$", hgvsp_short if isinstance(hgvsp_short, str) else "")
    return m.group(1) if m else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True, help="hg19ToHg38.over.chain.gz")
    ap.add_argument("--beataml", default=os.environ.get("MOSAIC_BEATAML_DIR", os.path.join(REPO, "data", "external", "beataml")))
    ap.add_argument("--out", default=os.path.join(DATA, "hotspot_deletions.tsv"))
    args = ap.parse_args()
    import pandas as pd
    from liftlite import Lifter
    from amlmm.modalities.vcf_fusion_ingest import model_categories_for_variant

    mut = pd.read_csv(os.path.join(args.beataml, "mutations.txt"), sep="\t", low_memory=False)
    cl = pd.read_excel(os.path.join(args.beataml, "clinical.xlsx"), "summary")
    d2r = {str(d): str(r) for d, r in zip(cl["dbgap_dnaseq_sample"], cl["dbgap_rnaseq_sample"]) if pd.notna(r)}
    mp = pd.read_excel(os.path.join(args.beataml, "beataml_waves1to4_sample_mapping.xlsx"))
    mp = mp.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample")
    donor_of = {str(r): str(s) for r, s in zip(mp["dbgap_rnaseq_sample"], mp["dbgap_subject_id"])}

    rna = mut["dbgap_sample_id"].astype(str).map(d2r)
    names = [protein_name(h) for h in mut["hgvsp_short"]]
    cats = [model_categories_for_variant(s, h if isinstance(h, str) else "", v if isinstance(v, str) else "")
            for s, h, v in zip(mut["symbol"], mut["hgvsp_short"], mut["variant_classification"])]
    found = carriers(zip(cats, names, mut["seqnames"], mut["pos_start"], mut["ref"], mut["alt"], rna))
    rows, unlifted = deletion_table(found, Lifter(args.chain), donor_of, public_counts(os.path.join(DATA, "public_alleles.tsv")))
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("wrote %s: %d in-frame deletion alleles of the hotspot categories (%d did not lift)" % (args.out, len(rows), unlifted))


if __name__ == "__main__":
    main()
