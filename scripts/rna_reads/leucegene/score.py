"""The one analysis of the Leucegene NPM1 test, written before any read was processed (README.md in this folder).

usage: python score.py <patients.tsv> <dir with the RNA <patient>.json files> <dir with the DNA <patient>.json files> <out.json> [<leucegene_clin.csv>]"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "alliance"))
from score import CATEGORY, STRONG_MIN_ALT, STRONG_MIN_VAF, table      # the Alliance test's definitions, unchanged


def load(folder, patient):
    path = os.path.join(folder, patient + ".json")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def hotspot_rows(patients, rna_dir, dna_dir):
    """The secondary analysis: every patient x hotspot category with DNA truth, against the app's own result for the RNA."""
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
                         "covered": e.get("status") in ("positive", "negative")})

    def block(part):
        t = table([r["mutant"] for r in part], [r["found"] for r in part])
        r, p = t["recall"], t["precision"]
        t["agrees_as_second_cohort"] = bool(r and p and r["value"] >= 0.90 and p["value"] >= 0.90)
        return t

    per = {c: {k: block([r for r in rows if r["category"] == c])[k] for k in ("found", "missed", "false_alarms", "true_negatives")} for c in sorted({r["category"] for r in rows})}
    return {"all_rows": block(rows), "rows_with_enough_rna_reads": block([r for r in rows if r["covered"]]), "rows": len(rows),
             "rows_without_enough_rna_reads": sum(not r["covered"] for r in rows), "per_category": per,
             "disagreements": [{k: r[k] for k in ("patient", "category", "mutant", "found", "covered")} for r in rows if r["mutant"] != r["found"]]}


def main():
    sheet, rna_dir, dna_dir, out = sys.argv[1:5]
    published = {}
    if len(sys.argv) > 5:
        with open(sys.argv[5], encoding="utf-8") as fh:
            published = {r["id"]: r["mut_npm1"] for r in csv.DictReader(fh)}
    patients = [l.rstrip("\n").split("\t")[0] for l in open(sheet, encoding="utf-8")][1:]
    done, left_out = [], {"rna_not_processed": [], "exome_not_processed": [], "dna_not_determined": []}
    for p in patients:
        rna, dna = load(rna_dir, p), load(dna_dir, p)
        if rna is None:
            left_out["rna_not_processed"].append(p)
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
                     "dna_vaf": dna["vaf"], "shipped_ran_npm1": CATEGORY in rna["shipped"]["categories"]})
    spots = hotspot_rows(patients, rna_dir, dna_dir)
    truth = [d["mutant"] for d in done]
    primary = table(truth, [d["found"] for d in done])
    r, p = primary["recall"], primary["precision"]
    res = {"patients_in_sheet": len(patients), "patients_scored": len(done), "left_out": left_out, "share_mutant": round(sum(truth) / max(1, len(truth)), 4),
           "primary_any_grade": primary, "secondary_strong_grade": table(truth, [d["strong"] for d in done]),
           "agrees_as_second_cohort": bool(r and p and r["value"] >= 0.90 and p["value"] >= 0.90),
           "low_coverage_samples": sum(d["low_coverage"] for d in done), "app_as_shipped_ran_npm1_scan": sum(d["shipped_ran_npm1"] for d in done),
           "baselines": {"always_mutant": table(truth, [True] * len(truth)), "always_wild_type": table(truth, [False] * len(truth))},
           "disagreements": [{k: d[k] for k in ("patient", "mutant", "found", "rna_alt_reads", "rna_depth", "rna_vaf", "dna_vaf")} for d in done if d["mutant"] != d["found"]]}
    res["secondary_hotspots"] = spots
    if published:
        both = [(d["mutant"], published[d["patient"]] == "1.0") for d in done if published.get(d["patient"]) in ("0.0", "1.0")]
        res["dna_against_published_status"] = {"compared": len(both), "agree": sum(a == b for a, b in both),
                                              "dna_mutant_published_wild_type": sum(a and not b for a, b in both), "dna_wild_type_published_mutant": sum(b and not a for a, b in both)}
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(res, indent=1) + "\n")
    print("scored %d of %d (%d mutant by DNA)" % (len(done), len(patients), sum(truth)))
    print("primary: recall %s precision %s -> agrees as second cohort: %s" % (r, p, res["agrees_as_second_cohort"]))


if __name__ == "__main__":
    main()
