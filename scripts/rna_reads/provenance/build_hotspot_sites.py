"""Build ../data/hotspot_sites.tsv: every substitution that the BeatAML exome table puts in a hotspot category of the mutation model, lifted from hg19 to hg38, with
how many donors and how many RNA specimens carry it.

`donors` is the number of distinct BeatAML donors (dbgap_subject_id) with an RNA specimen whose exome calls list the change; `specimens` is the number of those RNA specimens.
They differ when a donor has more than one specimen (a diagnosis and a relapse sample). The fit (`../fit_rates.py`, `singleton_sites`) treats a site that exactly one donor
carries as not found when that donor is the one measured: the catalogue lists the site only because the donor has it. That has to count donors, not specimens: until v0.2.8 this
column counted specimens, so four sites carried by two or three specimens of one donor (KRAS G13 chr12:25245348 C>G, TP53 chr17:7673773 G>A, 7673823 C>A and 7674230 C>T) were
not hidden from that donor's own rows.

Inputs (public): the BeatAML tables (`mutations.txt`, `clinical.xlsx`, `beataml_waves1to4_sample_mapping.xlsx`, from https://github.com/biodev/beataml2.0_data, in
data/external/beataml or the folder MOSAIC_BEATAML_DIR names) and the UCSC chain file hg19ToHg38.over.chain.gz
(https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz). The NPM1 insertion anchor is not in this table (`../data/rna_windows_hg38.tsv`).

usage: python build_hotspot_sites.py --chain hg19ToHg38.over.chain.gz [--beataml <folder>] [--out ../data/hotspot_sites.tsv]
"""
import argparse
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "pipeline"))

# the hotspot categories of the mutation model that have substitution sites
HOT = ["DNMT3A_R882", "IDH1_R132", "IDH2_R140", "IDH2_R172", "NRAS_G12", "NRAS_G13", "NRAS_Q61", "KRAS_G12", "KRAS_G13",
       "KRAS_Q61", "SRSF2", "U2AF1_S34", "U2AF1_Q157/R156", "SF3B1_K700", "SF3B1_K666", "JAK2_V617F", "KIT_D816",
       "FLT3_TKD_D835/I836", "PTPN11_E76", "PTPN11_D61", "PTPN11_A72", "TP53_hotspot_DBD", "FLT3_N676"]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
COLUMNS = ["category", "chrom_hg38", "pos_hg38", "ref_hg38", "alt_hg38", "chrom_hg19", "pos_hg19", "ref_hg19", "alt_hg19", "donors", "specimens"]


def carriers(variants):
    """{(category, chrom, pos, ref, alt): set of RNA specimens} for the substitutions of the hotspot categories. `variants` yields
    (categories, chrom, pos, ref, alt, is_snv, rna specimen or None)."""
    out = collections.defaultdict(set)
    for cats, chrom, pos, ref, alt, is_snv, rna in variants:
        if not cats or not isinstance(rna, str) or not is_snv:
            continue
        for c in cats:
            if c in HOT:
                out[(c, str(chrom), int(pos), str(ref), str(alt))].add(rna)
    return out


def site_table(found, lifter, donor_of):
    """The rows of hotspot_sites.tsv: one per (category, hg19 substitution) that lifts to hg38, in the order of the sorted keys. A specimen the donor table does not
    know counts as a donor of its own (the count can then only be too high, which keeps the site in the set that is not hidden)."""
    rows, unlifted = [], 0
    for key in sorted(found):
        cat, ch, pos, ref, alt = key
        lifted = lifter.lift(ch, pos)
        if lifted is None:
            unlifted += 1
            continue
        c38, p38, strand = lifted
        if strand == "-":
            ref38, alt38 = COMP[ref], COMP[alt]
        else:
            ref38, alt38 = ref, alt
        specimens = found[key]
        donors = {donor_of.get(s, s) for s in specimens}
        rows.append((cat, c38, p38, ref38, alt38, ch if str(ch).startswith("chr") else "chr" + str(ch), pos, ref, alt, len(donors), len(specimens)))
    return rows, unlifted


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True, help="hg19ToHg38.over.chain.gz")
    ap.add_argument("--beataml", default=os.environ.get("MOSAIC_BEATAML_DIR", os.path.join(REPO, "data", "external", "beataml")))
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "data", "hotspot_sites.tsv"))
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
    snv = (mut["ref"].astype(str).str.len() == 1) & (mut["alt"].astype(str).str.len() == 1) & (mut["ref"] != "-") & (mut["alt"] != "-")
    cats = [model_categories_for_variant(s, h if isinstance(h, str) else "", v if isinstance(v, str) else "")
            for s, h, v in zip(mut["symbol"], mut["hgvsp_short"], mut["variant_classification"])]
    found = carriers(zip(cats, mut["seqnames"], mut["pos_start"], mut["ref"], mut["alt"], snv, rna))
    rows, unlifted = site_table(found, Lifter(args.chain), donor_of)
    unknown = {s for k in found for s in found[k] if s not in donor_of}
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("wrote %s: %d sites (%d substitutions did not lift), %d with more than one specimen but one donor, %d specimens without a donor in the mapping" % (
        args.out, len(rows), unlifted, sum(1 for r in rows if r[9] == 1 and r[10] > 1), len(unknown)))


if __name__ == "__main__":
    main()
