"""Write desktop/src/lib/readsEvidence.js: the few numbers the report quotes about RNA-read evidence, taken from
deliverables/rna_reads_evidence.json (which fit_rates.py and fit_fusion_rates.py write). desktop/test/reads-evidence.test.mjs fails when this file, that
record and the shipped rates and catalogue disagree.

usage: python make_evidence.py"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(ROOT, "deliverables", "rna_reads_evidence.json")
OUT = os.path.join(ROOT, "desktop", "src", "lib", "readsEvidence.js")


def slim(w):
    return {"rows": w["rows"], "carriers": w["carriers"], "likely": w["likely"], "possible": w["possible"], "unlikely": w["unlikely"]}


def span(seeds, key):
    v = [s[key] for s in seeds.values()]
    return [min(v), max(v)]


FUSION_ORDER = ("t15_17", "inv16", "t8_21", "kmt2a")


def fusions_block(fz):
    """The fusion-junction numbers: per category the signature alone beside the signature with reads (BeatAML, out-of-fold scores), the reads alone, and the
    mutation table's KMT2A fusion row."""
    cross = fz["cross_fit"]["all"]
    cats = []
    for c in FUSION_ORDER:
        r, rate = cross[c], fz["categories"][c]
        cats.append({"category": c, "label": rate["label"], "cases": r["signature"]["cases"], "n": r["signature"]["n"],
                     "signature": {"found": r["signature"]["found"], "false_alarms": r["signature"]["false_alarms"], "unlikely_real": r["signature"]["unlikely_real"]},
                     "reads": {"found": r["with_reads"]["found"], "false_alarms": r["with_reads"]["false_alarms"], "unlikely_real": r["with_reads"]["unlikely_real"]},
                     "reads_only": {"found_carriers": r["reads_only"]["found_carriers"], "found_non_carriers": r["reads_only"]["found_non_carriers"]}})
    out = {"specimens": fz["specimens"], "found_min_fragments": fz["settings"]["found_min_fragments"], "categories": cats}
    m = fz.get("mutation_table_kmt2a_row")
    if m:
        out["mutation_row"] = {"cases": m["expression_only"]["cases"], "expression": {"found": m["expression_only"]["found"], "false_alarms": m["expression_only"]["false_alarms"],
                                                                                      "unlikely_real": m["expression_only"]["unlikely_real"]},
                               "reads": {"found": m["with_reads"]["found"], "false_alarms": m["with_reads"]["false_alarms"], "unlikely_real": m["with_reads"]["unlikely_real"]}}
    return out


def main():
    e = json.load(open(SRC, encoding="utf-8"))
    b, t = e["beataml"], e.get("tcga")
    grade = e["settings"]["grade"]
    f = e["findings_by_source"].values()
    doc = {
        "generated": e["generated"],
        "files": e["files"],
        "grade": {"alt_reads": grade["strong_min_alt_reads"], "share": grade["strong_min_share"]},
        "beataml": {"name": "BeatAML cross-validation", "specimens": b["specimens"], "donors": b["donors"], "categories": b["categories_evaluated"],
                    "categories_with_reads": b["categories_with_reads"], "reads_alone": list(b["reads_alone_categories"]), "expression": slim(b["expression_only"]), "reads": slim(b["reads"]),
                    "hotspot": {"categories": len(b["hotspot_categories"]["categories"]), "expression": slim(b["hotspot_categories"]["expression_only"]),
                                "reads": slim(b["hotspot_categories"]["reads"])},
                    "panel": {"categories": b["whole_panel"]["categories"], "without_reads": len(b["whole_panel"]["without_read_source"]),
                              "expression": slim(b["whole_panel"]["expression_only"]), "reads": slim(b["whole_panel"]["reads"])},
                    "findings": {"strong": {"real": sum(x["found_strong"] for x in f), "not_mutated": sum(x["false_strong"] for x in f)},
                                 "weak": {"real": sum(x["found_weak"] for x in f), "not_mutated": sum(x["false_weak"] for x in f)}},
                    "donor_folds": {"likely_real": span(e["donor_fold_seeds"], "likely_real"), "unlikely_real": span(e["donor_fold_seeds"], "unlikely_real"),
                                    "false_likely": span(e["donor_fold_seeds"], "false_likely")}},
    }
    ms = e.get("missense_scan")
    if ms:
        # the findings of the scan on its own: a missense or in-frame change in a category where nothing else was found (the state "M")
        doc["beataml"]["missense"] = {"categories": ms["categories"], "ceiling": e["settings"]["missense_only_ceiling"],
                                      "only": {"real": ms["carriers_found_only_by_the_scan"], "not_mutated": ms["non_carriers_found_only_by_the_scan"]}}
    if t:
        doc["tcga"] = {"name": "TCGA-LAML", "cases": t["cases"], "expression": slim(t["before"]), "reads": slim(t["after_positive_only"]),
                       "findings": {"strong": {"real": t["findings_by_grade"]["strong"]["real"], "not_mutated": t["findings_by_grade"]["strong"]["not_mutated"]},
                                    "weak": {"real": t["findings_by_grade"]["weak"]["real"], "not_mutated": t["findings_by_grade"]["weak"]["not_mutated"]}}}
    if e.get("fusions"):
        doc["fusions"] = fusions_block(e["fusions"])
    head = ("// GENERATED by scripts/rna_reads/make_evidence.py from deliverables/rna_reads_evidence.json. Do not edit by hand:\n"
            "// test/reads-evidence.test.mjs fails when this file, that record or the shipped rates and catalogue disagree.\n"
            "// What the report quotes about the RNA-read evidence: the same words as the Mutations table, on the BeatAML specimens that have an RNA BAM\n"
            "// (cross-validated, expression alone beside expression with reads) and on TCGA-LAML (hotspot categories, positive findings only).\n")
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(head + "export const READS_EVIDENCE = " + json.dumps(doc, indent=2) + ";\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
