"""Does the app's sequencing reader mark the same mutation categories as the label rule?

The 151 TCGA-LAML patients each get a MAF built from their cBioPortal mutations (the same construction as the public demo pack:
nothing invented, blank where cBioPortal has no value). The MAF goes through the app's own reader (parse_maf_variants ->
build_genetic_witness_result -> _preserve_sequenced_variants) and then through the app's own rule that turns those tokens into
the per-category "sequenced" flag of the Mutations table (ingest_patient._supplied_flags). The flags are compared with the label
of the same category (build_tcga.py: bulk_external._fine, the rule that also labelled BeatAML).

Run twice over the same files: with the rule as it was before (a bare gene token marks every category of the gene) and with
the rule as it is now (a variant that says where it is marks the category it falls in).

What this measures: whether the reader's flags follow the label rule on real sequencing data, a code check on the one route that
can reach 95% for carriers. What it does not measure: the truth behind the labels; both rules start from the same cBioPortal calls.
"""
import os, sys, json, argparse, collections, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import *
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
import ingest_patient as IP

OUT = os.path.join(D, "exp26_reader_agreement.json")
MAF_COLS = ["Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome", "Start_Position", "End_Position", "Strand",
            "Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
            "Tumor_Sample_Barcode", "Mutation_Status", "Validation_Status", "HGVSp_Short", "RefSeq",
            "t_alt_count", "t_ref_count", "n_alt_count", "n_ref_count"]

tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
cases = [str(c) for c in tc["cases"]]; L = tc["L"]; lab_cats = [str(c) for c in tc["cats"]]
model_cats = [str(c) for c in np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)["cats"]]
scored = [c for c in model_cats if c in lab_cats]
muts = json.load(open(os.path.join(TCGA_DIR, "clinical", "cbio_laml_tcga_pub_mutations.json")))
by = collections.defaultdict(list)
for m in muts:
    by[m["patientId"]].append(m)


def cnt(m, k):
    v = m.get(k)
    return "" if v is None else str(int(v))


def maf_rows(case):
    rows = []
    for m in by.get(case, []):
        pc = str(m.get("proteinChange") or "")
        rows.append([m["gene"]["hugoGeneSymbol"], m["entrezGeneId"], m.get("center", ""), m["ncbiBuild"], m["chr"], m["startPosition"], m["endPosition"], "+",
                     m["mutationType"], m["variantType"], m["referenceAllele"], m["referenceAllele"], m["variantAllele"],
                     m["sampleId"], m.get("mutationStatus", ""), m.get("validationStatus", ""), ("p." + pc) if pc else "", m.get("refseqMrnaId", ""),
                     cnt(m, "tumorAltCount"), cnt(m, "tumorRefCount"), cnt(m, "normalAltCount"), cnt(m, "normalRefCount")])
    return rows


tmp = tempfile.mkdtemp(prefix="exp26_maf_")
flags = {"before": {}, "after": {}}
for case in cases:
    rows = maf_rows(case)
    toks, summ = [], None
    if rows:
        p = os.path.join(tmp, case + ".maf")
        pd.DataFrame(rows, columns=MAF_COLS).to_csv(p, sep="\t", index=False, lineterminator="\n")
        toks, eln, wit, summ = IP._load_sequencing_files(argparse.Namespace(vcf=None, maf=p, fusions=None))
    present = IP.normalize_mutations(list(toks))[0]
    sequenced = list(IP._preserve_sequenced_variants(list(toks), present))
    flags["before"][case] = IP._supplied_flags(scored, sequenced, None)
    flags["after"][case] = IP._supplied_flags(scored, sequenced, IP._supplied_evidence([], summ))

report = {}
for tag in ("before", "after"):
    res, tot = {}, dict(tp=0, fp=0, fn=0, tn=0)
    for c in scored:
        y = L[:, lab_cats.index(c)]
        tp = fp = fn = tn = 0; fp_cases, fn_cases = [], []
        for i, case in enumerate(cases):
            if np.isnan(y[i]): continue
            said = flags[tag][case][c]; truth = bool(y[i] == 1)
            if said and truth: tp += 1
            elif said: fp += 1; fp_cases.append(case)
            elif truth: fn += 1; fn_cases.append(case)
            else: tn += 1
        res[c] = dict(tp=tp, fp=fp, fn=fn, tn=tn, fp_cases=fp_cases, fn_cases=fn_cases)
        for k, v in dict(tp=tp, fp=fp, fn=fn, tn=tn).items(): tot[k] += v
    report[tag] = dict(totals=tot, per_category=res)
    n = sum(tot.values())
    print("== %s: %d patients x %d categories = %d cells" % (tag.upper(), len(cases), len(scored), n))
    print("   cells agreeing %d (%.2f%%); marked sequenced but the label says absent: %d; label present but not marked: %d" % (
        tot["tp"] + tot["tn"], 100 * (tot["tp"] + tot["tn"]) / n, tot["fp"], tot["fn"]))
    print("   marked sequenced: %d, the label agrees for %d (%.1f%%);  labelled carriers: %d, marked: %d (%.1f%%)\n" % (
        tot["tp"] + tot["fp"], tot["tp"], 100 * tot["tp"] / max(tot["tp"] + tot["fp"], 1), tot["tp"] + tot["fn"], tot["tp"], 100 * tot["tp"] / max(tot["tp"] + tot["fn"], 1)))

print("categories where a patient was marked sequenced and the label says absent (before -> after):")
for c in scored:
    b, a = report["before"]["per_category"][c], report["after"]["per_category"][c]
    if b["fp"] or a["fp"]:
        print("  %-38s %2d -> %2d   after: %s" % (c, b["fp"], a["fp"], ",".join(a["fp_cases"]) or "-"))
print("\ncategories where a labelled carrier was not marked (after; the reader keeps variants of uncertain significance and non-hotspot variants out of the flag by design):")
for c in sorted(scored, key=lambda c: -report["after"]["per_category"][c]["fn"]):
    a = report["after"]["per_category"][c]
    if a["fn"]:
        print("  %-38s missed %2d of %2d carriers" % (c, a["fn"], a["tp"] + a["fn"]))
json.dump(report, open(OUT, "w"), indent=1)
