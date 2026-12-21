"""Build pipeline/rna_reads_catalogue.json: everything the RNA-read counter needs to know about the genome.

Inputs (all in scripts/rna_reads/data/, derived from public resources; see README.md there):
  hotspot_sites.tsv       the substitution sites of the hotspot categories (hg38 and hg19), from the BeatAML exome table
  gene_models_hg38.json   canonical transcript (GENCODE) exons and coding exons of the driver genes
  cds_seq.fa              GRCh38 sequence of every coding exon with 3 bases of flank on each side
  gnomad_cds_af.tsv.gz    gnomAD v4.0 genome allele frequencies inside those coding exons
  rna_windows_hg38.tsv    NPM1 exon 12 window and the FLT3 exons used to recognise a tandem duplication
  recurrent_candidates.tsv  (optional) changes seen in many BeatAML specimens (truncating, missense and in-frame), built by build_cohort_filter.py
  fusion_exons_hg38.tsv   exons and exon sequences of the genes of the fusion screen's four categories, built by make_fusion_exons.py
  fusion_excluded_pairs.tsv  (optional) junction pairs that are background in BeatAML, built by build_fusion_background.py

usage: python build_catalogue.py [output.json]
"""
import csv
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
REPO = os.path.dirname(os.path.dirname(HERE))

# the four fusion categories of the report's fusion screen and the junctions (5' gene > 3' gene, in transcript order) that stand for each
FUSION_CATEGORIES = {
    "inv16": ["CBFB>MYH11", "MYH11>CBFB"],
    "t8_21": ["RUNX1>RUNX1T1", "RUNX1T1>RUNX1"],
    "t15_17": ["PML>RARA", "RARA>PML"],
    "kmt2a": ["KMT2A>MLLT3", "KMT2A>AFF1", "KMT2A>MLLT10", "KMT2A>MLLT1", "KMT2A>ELL", "KMT2A>AFDN", "KMT2A>MLLT6", "KMT2A>SEPTIN9", "KMT2A>MLLT11",
              "KMT2A>TET1", "KMT2A>ARHGEF12", "KMT2A>GAS7", "KMT2A>EPS15", "MLLT3>KMT2A", "AFF1>KMT2A", "MLLT10>KMT2A"],
}

# category of the expression model that a truncating variant in each gene counts for
GENE_CATEGORY = {
    "TET2": "TET2", "ASXL1": "ASXL1", "STAG2": "STAG2", "BCOR": "BCOR", "GATA2": "GATA2", "PHF6": "PHF6", "EZH2": "EZH2", "NF1": "NF1",
    "RAD21": "RAD21", "CBL": "CBL", "BCORL1": "BCORL1", "SMC3": "SMC3", "SMC1A": "SMC1A", "ZRSR2": "ZRSR2", "IKZF1": "IKZF1",
    "CSF3R": "CSF3R", "SUZ12": "SUZ12", "SETBP1": "SETBP1", "ETV6": "ETV6", "CREBBP": "CREBBP", "RUNX1": "RUNX1_LOF", "WT1": "WT1_LOF",
    "KMT2D": "MLL2_KMT2D_mutation", "DNMT3A": "DNMT3A_nonR882", "TP53": "TP53_LOF/splice/frameshift",
}
# What counts as a missense or in-frame finding (the scan of the whole coding sequence of the loss-of-function genes), per category: every category above, and the DNA-binding
# domain of TP53, which is the category the hotspot sites of TP53 belong to. A missense change of TP53 counts there, so its truncating category takes only the in-frame and
# stop-lost ones; DNMT3A R882 is a hotspot category of its own and is left out of DNMT3A_nonR882.
MISSENSE_KINDS = ["missense", "inframe_ins", "inframe_del", "stop_lost"]
TP53_DBD = [94, 312]


def missense_categories():
    spec = {cat: {"gene": gene, "kinds": list(MISSENSE_KINDS)} for gene, cat in GENE_CATEGORY.items()}
    spec["DNMT3A_nonR882"]["exclude_codons"] = [882]
    spec["TP53_LOF/splice/frameshift"]["kinds"] = ["inframe_ins", "inframe_del", "stop_lost"]
    spec["TP53_hotspot_DBD"] = {"gene": "TP53", "kinds": ["missense"], "codons": list(TP53_DBD)}        # a codon limit leaves out the changes that have no amino-acid position
    return spec


# U2AF1 sits next to its paralog U2AF1L5: reads of the real gene often map with quality 0
MAPQ0_CATEGORIES = {"U2AF1_S34", "U2AF1_Q157/R156"}

RULE = {
    "min_mapq": 20,
    "min_baseq": 20,
    "validated_profile": {"build": "hg38", "aligner": "star", "min_read_length": 75, "min_paired_fraction": 0.5},
    "hotspot": {"min_alt": 3, "min_vaf": 0.05, "min_depth": 8},
    "npm1": {"min_alt": 3, "min_vaf": 0.01, "min_depth": 20},
    "itd": {"min_reads": 3, "min_fraction": 0.005, "min_depth": 30, "ignore_lengths": [73]},
    "denovo": {"min_alt": 3, "min_vaf": 0.10, "min_depth": 10, "both_strands": True, "splice_min_alt": 5, "splice_min_vaf": 0.20,
               "min_gene_depth": 20, "population_af": 0.001, "cohort_fraction": 0.01},
    # A junction is looked for in reads soft-clipped by at least min_clip bases. A read that contains the k bases centred on the junction of the spliced
    # transcripts, or those bases shifted by 2 either way (so that at least min_clip = 8 bases lie on each side of the junction), on either strand, is a
    # candidate; it counts when the whole read then agrees with the junction transcript over `span` bases around the junction with at most max_mismatches
    # different bases. A finding is found_min_fragments distinct fragments or more of one junction that is not background (a pair seen in more than
    # background_rate of the specimens without any fusion is left out; with the whole-read check no pair is: scripts/rna_reads/data/fusion_excluded_pairs.tsv).
    "fusion": {"k": 20, "shifts": [-2, 0, 2], "min_clip": 8, "max_mismatches": 2, "span": 150, "found_min_fragments": 5, "background_rate": 0.01},
}


def hotspots():
    out = []
    with open(os.path.join(DATA, "hotspot_sites.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            site = {"category": r["category"], "kind": "snv",
                    "hg38": [r["chrom_hg38"], int(r["pos_hg38"]), r["ref_hg38"], r["alt_hg38"]],
                    "hg19": [r["chrom_hg19"], int(r["pos_hg19"]), r["ref_hg19"], r["alt_hg19"]], "donors": int(r["donors"])}
            if r["category"] in MAPQ0_CATEGORIES:
                site["min_mapq"] = 0
            out.append(site)
    return out


def windows():
    npm1, flt3 = None, []
    with open(os.path.join(DATA, "rna_windows_hg38.tsv")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 5:
                continue
            if f[0] == "npm1":
                npm1 = (f[1], int(f[2]), int(f[3]))
            elif f[0].startswith("flt3x"):
                flt3.append([int(f[2]), int(f[3]), f[4].upper()])
    chrom = [r for r in open(os.path.join(DATA, "rna_windows_hg38.tsv")) if r.startswith("flt3x1")][0].split("\t")[1]
    return npm1, chrom, flt3


def coding_sequences():
    seqs, name, buf = {}, None, []
    for line in open(os.path.join(DATA, "cds_seq.fa")):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line.upper())
    if name:
        seqs[name] = "".join(buf)
    out = {}
    for k, v in seqs.items():
        m = re.match(r"(\w+):(\d+)-(\d+)$", k)
        out[("chr" + m.group(1), int(m.group(2)), int(m.group(3)))] = v
    return out


def denovo_genes():
    models = json.load(open(os.path.join(DATA, "gene_models_hg38.json")))
    seqs = coding_sequences()
    genes = {}
    for g, cat in GENE_CATEGORY.items():
        m = models[g]
        cds = []
        for s, e in sorted(m["cds"]):
            seq = seqs[(m["chr"], s - 3, e + 3)]
            assert len(seq) == e - s + 7, (g, s, e, len(seq))
            cds.append([s, e, seq])
        genes[g] = {"chrom": m["chr"], "strand": m["strand"], "exons": sorted(m["exons"]), "cds": cds, "transcript": m.get("tid")}
    return genes


def fusions():
    """Exons and exon sequences of the fusion genes, the junctions that stand for each category, and the junctions that are background."""
    genes = {}
    with open(os.path.join(DATA, "fusion_exons_hg38.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = genes.setdefault(r["gene"], {"chrom": r["chrom"], "strand": r["strand"], "transcript": r["transcript"], "exons": []})
            g["exons"].append([int(r["exon"]), int(r["start"]), int(r["end"]), r["sequence"].upper()])
    for g in genes.values():
        g["exons"].sort()
    specs = {spec for lst in FUSION_CATEGORIES.values() for spec in lst}
    need = {x for spec in specs for x in spec.split(">")}
    missing = need - set(genes)
    assert not missing, "no exons for %s" % sorted(missing)
    excluded = []
    path = os.path.join(DATA, "fusion_excluded_pairs.tsv")
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    pair = line.split("\t")[0]
                    a, b = pair.split("|")
                    if "%s>%s" % (a.split(":")[0], b.split(":")[0]) in specs:
                        excluded.append(pair)
    return {"genes": genes, "categories": FUSION_CATEGORIES, "excluded": sorted(set(excluded))}


def population_exclusions(af_min):
    out = []
    with gzip.open(os.path.join(DATA, "gnomad_cds_af.tsv.gz"), "rt") as fh:
        for line in fh:
            c, p, ref, alts, afs, _ac, _an = line.rstrip("\n").split("\t")
            for alt, af in zip(alts.split(","), afs.split(",")):
                try:
                    v = float(af)
                except ValueError:
                    v = 0.0
                if v >= af_min:
                    out.append("snv:%s:%s:%s>%s" % (c, p, ref, alt))
    return sorted(set(out))


def cohort_blacklist():
    p = os.path.join(DATA, "recurrent_candidates.tsv")
    if not os.path.exists(p):
        return []
    with open(p) as fh:
        return sorted({line.split("\t")[0] for line in fh if line.strip() and not line.startswith("#")})


def build():
    npm1, fchrom, flt3 = windows()
    sites = hotspots()
    hot = sorted({"%s:%d" % (s["hg38"][0], s["hg38"][1]) for s in sites})
    return {
        "version": 3,
        "description": "Sites, gene models and filters for counting mutation and fusion-junction evidence in RNA reads (BeatAML exome table, GENCODE "
                       "canonical transcripts, GRCh38, gnomAD v4.0 genomes). Built by scripts/rna_reads/build_catalogue.py.",
        "rule": RULE,
        "hotspots": sites,
        "npm1": {"category": "NPM1_exon12_frameshift", "chrom": npm1[0], "window": [npm1[1], npm1[2]], "anchors": [npm1[1] + 36, npm1[1] + 52],
                 "insertion_length": 4},
        "flt3": {"category": "FLT3_ITD", "chrom": fchrom, "exons": flt3, "jm": [28033900, 28034330], "window": [28033800, 28036100]},
        "denovo": {"genes": denovo_genes(), "categories": GENE_CATEGORY, "exclude": population_exclusions(RULE["denovo"]["population_af"]),
                   "blacklist": cohort_blacklist(), "hot_positions": hot, "missense": {"categories": missense_categories()}},
        "fusions": fusions(),
    }


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "pipeline", "rna_reads_catalogue.json")
    cat = build()
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cat, fh, separators=(",", ":"), sort_keys=True)
    print("wrote %s (%d bytes): %d hotspot sites, %d genes, %d population exclusions, %d cohort-filter entries, %d fusion genes, %d background junctions" % (
        out, os.path.getsize(out), len(cat["hotspots"]), len(cat["denovo"]["genes"]), len(cat["denovo"]["exclude"]), len(cat["denovo"]["blacklist"]),
        len(cat["fusions"]["genes"]), len(cat["fusions"]["excluded"])))
