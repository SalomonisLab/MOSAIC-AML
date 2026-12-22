"""The FLT3 tandem-duplication analysis of the Leucegene cohort (README.md, "FLT3 tandem duplications"), written before any exome or read of these patients
was processed by us, and amended after a design review, still before any.

usage: python score_flt3.py <patients.tsv> <dir with the RNA <patient>.json files> <dir with the <patient>.flt3.json files> <out.json> <leucegene_clin.csv>
                            [<reviewed_failures.tsv>] [--examined]"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "alliance"))
from score import check_counted, missing_is_explained, table      # the Alliance test's definitions

CATEGORY = "FLT3_ITD"
MIN_PUBLISHED_CARRIERS_SEEN_IN_DNA = 0.70     # of all published carriers whose exome was processed; an undetermined one counts as not seen
MIN_DNA_CARRIERS = 20                         # scored carriers needed before there is any verdict
DEEP = 60                                     # median depth of the secondary, deeper subset


def load(folder, name):
    path = os.path.join(folder, name + ".json")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def rna_side(rna):
    e = rna["itd"].get(CATEGORY) or {}
    return {"found": e.get("status") == "positive", "low_coverage": e.get("status") == "low_coverage", "rna_alt_reads": e.get("alt_reads"),
            "rna_depth": e.get("depth"), "rna_length": e.get("itd_length"), "shipped_ran_itd": CATEGORY in rna["shipped"]["categories"]}


def main():
    args = [a for a in sys.argv[1:] if a != "--examined"]
    sheet, rna_dir, dna_dir, out, published_path = args[:5]
    with open(published_path, encoding="utf-8") as fh:
        published = {r["id"]: r["mut_flt3itd"] for r in csv.DictReader(fh)}
    patients = [l.rstrip("\n").split("\t")[0] for l in open(sheet, encoding="utf-8")][1:]
    done, undetermined, left_out = [], [], {"rna_not_processed": [], "exome_not_processed": [], "dna_not_determined": []}
    for p in patients:
        rna, dna = load(rna_dir, p), load(dna_dir, p + ".flt3")
        if rna is None:
            left_out["rna_not_processed"].append(p)
        else:
            check_counted(p, rna)
        if dna is None:
            left_out["exome_not_processed"].append(p)
        elif dna["status"] == "not determined":
            left_out["dna_not_determined"].append(p)
        if rna is None or dna is None:
            continue
        row = dict(patient=p, published=published.get(p), dna_events=[[x["length"], x["reads"]] for x in dna["events"]],
                   dna_median_depth=dna["median_depth_exon14"], **rna_side(rna))
        if dna["status"] == "not determined":
            undetermined.append(row)
        else:
            done.append(dict(row, mutant=dna["status"] == "positive"))
    missing_is_explained(sorted(set(left_out["rna_not_processed"]) | set(left_out["exome_not_processed"])), len(patients),
                         args[5] if len(args) > 5 else None, "--examined" in sys.argv)
    truth = [d["mutant"] for d in done]
    primary = table(truth, [d["found"] for d in done])
    r, p = primary["recall"], primary["precision"]
    seen = [load(dna_dir, pid + ".flt3") for pid in patients if published.get(pid) == "1.0"]
    seen = [d["status"] == "positive" for d in seen if d is not None]
    truth_works = bool(seen) and sum(seen) / len(seen) >= MIN_PUBLISHED_CARRIERS_SEEN_IN_DNA and sum(truth) >= MIN_DNA_CARRIERS
    both = [d for d in done if d["mutant"] and d["found"]]
    deep = [d for d in done if d["dna_median_depth"] >= DEEP]
    known = [d for d in done if d["published"] in ("0.0", "1.0")]
    res = {"patients_in_sheet": len(patients), "patients_scored": len(done), "left_out": left_out, "carriers_by_dna": sum(truth),
           "published_carriers_seen_in_dna": [sum(seen), len(seen)],
           "primary": primary, "recall_and_precision_90_or_more": bool(r and p and r["value"] >= 0.90 and p["value"] >= 0.90) if truth_works else None,
           "secondary_exomes_of_depth_%d_or_more" % DEEP: table([d["mutant"] for d in deep], [d["found"] for d in deep]),
           "found_carriers_with_the_dna_length": [sum(any(d["rna_length"] == n for n, _ in d["dna_events"]) for d in both), len(both)],
           "low_coverage_samples": sum(d["low_coverage"] for d in done), "app_as_shipped_ran_itd_scan": sum(d["shipped_ran_itd"] for d in done),
           "baselines": {"always_carrier": table(truth, [True] * len(truth)), "never_carrier": table(truth, [False] * len(truth))},
           "disagreements": [d for d in done if d["mutant"] != d["found"]],
           "not_determined_by_dna": undetermined,
           "rna_against_published_status": table([d["published"] == "1.0" for d in known], [d["found"] for d in known]),
           "dna_against_published_status": table([d["published"] == "1.0" for d in known], [d["mutant"] for d in known])}
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(res, indent=1) + "\n")
    print("scored %d of %d (%d carriers by DNA); published carriers seen in DNA %d of %d" % (len(done), len(patients), sum(truth), sum(seen), len(seen)))
    print("primary: recall %s precision %s -> both 90%% or more: %s" % (r, p, res["recall_and_precision_90_or_more"]))


if __name__ == "__main__":
    main()
