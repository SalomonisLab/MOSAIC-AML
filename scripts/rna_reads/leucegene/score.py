"""The one analysis of the Leucegene NPM1 test, written before any read was processed (README.md in this folder); amended before any result was read.

usage: python score.py <patients.tsv> <dir with the RNA <patient>.json files> <dir with the DNA <patient>.json files> <out.json> <leucegene_clin.csv>
                       [<reviewed_failures.tsv>] [--examined]"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "alliance"))
from score import CATEGORY, STRONG_MIN_ALT, STRONG_MIN_VAF, check_counted, missing_is_explained, precision_at, table      # the Alliance test's definitions

MIN_PUBLISHED_MUTANTS_SEEN_IN_DNA = 0.80      # below this the exomes are not leukaemia DNA, and there is no verdict


def load(folder, patient):
    path = os.path.join(folder, patient + ".json")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def hotspot_rows(patients, rna_dir, dna_dir):
    """The secondary analysis: every patient x hotspot category whose catalogued alleles the DNA determines, against the app's own result for the RNA."""
    rows = []
    for p in patients:
        rna, dna = load(rna_dir, p), load(dna_dir, p + ".hotspots")
        if rna is None or dna is None:
            continue
        for cat, d in sorted(dna.items()):
            if d["status"] == "not determined":
                continue
            e = rna["shipped"]["categories"].get(cat) or {}
            rows.append({"patient": p, "category": cat, "mutant": d["status"] == "mutant", "found": e.get("status") == "positive",
                         "covered": e.get("status") in ("positive", "negative"), "dna_alt_reads": d.get("alt_reads"), "dna_depth": d.get("depth")})

    def block(part):
        return table([r["mutant"] for r in part], [r["found"] for r in part])

    per = {c: {k: block([r for r in rows if r["category"] == c])[k] for k in ("found", "missed", "false_alarms", "true_negatives")} for c in sorted({r["category"] for r in rows})}
    return {"note": "catalogued alleles only: a mutation of the category at another position counts on neither side",
            "all_rows": block(rows), "rows_with_enough_rna_reads": block([r for r in rows if r["covered"]]), "rows": len(rows),
            "rows_without_enough_rna_reads": sum(not r["covered"] for r in rows), "always_no_mutation": table([r["mutant"] for r in rows], [False] * len(rows)),
            "per_category_catalogued_alleles": per,
            "disagreements": [{k: r[k] for k in ("patient", "category", "mutant", "found", "covered", "dna_alt_reads", "dna_depth")} for r in rows if r["mutant"] != r["found"]]}


def main():
    args = [a for a in sys.argv[1:] if a != "--examined"]
    sheet, rna_dir, dna_dir, out, published_path = args[:5]
    with open(published_path, encoding="utf-8") as fh:
        published = {r["id"]: r["mut_npm1"] for r in csv.DictReader(fh)}
    patients = [l.rstrip("\n").split("\t")[0] for l in open(sheet, encoding="utf-8")][1:]
    done, left_out = [], {"rna_not_processed": [], "exome_not_processed": [], "dna_not_determined": []}
    for p in patients:
        rna, dna = load(rna_dir, p), load(dna_dir, p)
        if rna is None:
            left_out["rna_not_processed"].append(p)
        else:
            check_counted(p, rna)
        if dna is None:
            left_out["exome_not_processed"].append(p)
        elif dna["status"] == "not determined":
            left_out["dna_not_determined"].append(p)
        if rna is None or dna is None or dna["status"] == "not determined":
            continue
        e = rna["npm1"].get(CATEGORY) or {}
        found = e.get("status") == "positive"
        done.append({"patient": p, "mutant": dna["status"] == "mutant", "found": found,
                     "strong": bool(found and (e.get("alt_reads") or 0) >= STRONG_MIN_ALT and (e.get("vaf") or 0) >= STRONG_MIN_VAF),
                     "low_coverage": e.get("status") == "low_coverage", "rna_alt_reads": e.get("alt_reads"), "rna_depth": e.get("depth"), "rna_vaf": e.get("vaf"),
                     "dna_carrying_reads": dna["carrying_reads"], "dna_spanning_reads": dna["spanning_reads"], "dna_vaf": dna["vaf"],
                     "shipped_ran_npm1": CATEGORY in rna["shipped"]["categories"]})
    missing_is_explained(sorted(set(left_out["rna_not_processed"]) | set(left_out["exome_not_processed"])), len(patients),
                         args[5] if len(args) > 5 else None, "--examined" in sys.argv)
    truth = [d["mutant"] for d in done]
    primary = table(truth, [d["found"] for d in done])
    r, p = primary["recall"], primary["precision"]
    seen = [load(dna_dir, pid) for pid in patients if published.get(pid) == "1.0"]
    seen = [d["status"] == "mutant" for d in seen if d is not None and d["status"] != "not determined"]
    exomes_are_leukaemia = bool(seen) and sum(seen) / len(seen) >= MIN_PUBLISHED_MUTANTS_SEEN_IN_DNA
    res = {"patients_in_sheet": len(patients), "patients_scored": len(done), "left_out": left_out, "share_mutant": round(sum(truth) / max(1, len(truth)), 4),
           "published_mutants_seen_in_dna": [sum(seen), len(seen)],
           "primary_any_grade": primary, "secondary_strong_grade": table(truth, [d["strong"] for d in done]),
           "agrees_as_second_cohort": bool(r and p and r["value"] >= 0.90 and p["value"] >= 0.90) if exomes_are_leukaemia else None,
           "precision_at_typical_prevalence": precision_at(primary),
           "low_coverage_samples": sum(d["low_coverage"] for d in done), "app_as_shipped_ran_npm1_scan": sum(d["shipped_ran_npm1"] for d in done),
           "baselines": {"always_mutant": table(truth, [True] * len(truth)), "always_wild_type": table(truth, [False] * len(truth))},
           "disagreements": [{k: d[k] for k in ("patient", "mutant", "found", "rna_alt_reads", "rna_depth", "rna_vaf", "dna_carrying_reads", "dna_spanning_reads", "dna_vaf")}
                             for d in done if d["mutant"] != d["found"]]}
    res["secondary_hotspots"] = hotspot_rows(patients, rna_dir, dna_dir)
    both = [(d["mutant"], published[d["patient"]] == "1.0") for d in done if published.get(d["patient"]) in ("0.0", "1.0")]
    res["dna_against_published_status"] = {"compared": len(both), "agree": sum(a == b for a, b in both),
                                          "dna_mutant_published_wild_type": sum(a and not b for a, b in both), "dna_wild_type_published_mutant": sum(b and not a for a, b in both)}
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(res, indent=1) + "\n")
    print("scored %d of %d (%d mutant by DNA); published mutants seen in DNA %d of %d" % (len(done), len(patients), sum(truth), sum(seen), len(seen)))
    print("primary: recall %s precision %s -> agrees as second cohort: %s" % (r, p, res["agrees_as_second_cohort"]))


if __name__ == "__main__":
    main()
