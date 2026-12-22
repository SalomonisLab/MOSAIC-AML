"""The one analysis of the Alliance NPM1 test, written before any sample was processed (README.md in this folder); amended 2026-12-22 after a design
review, before any result was opened (README.md, "Amended").

usage: python score.py <samples.tsv> <dir with the per-sample <GSM>.json files> <out.json> [<reviewed_failures.tsv>] [--examined]
`reviewed_failures.tsv` lists every sample without a result that has been examined, one per line: sample id, a tab, the reason. Above 5% missing, `--examined`
says they have been examined as README.md asks."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "accuracy_audit"))
from lib_acc import wilson_lower, wilson_upper

CATEGORY = "NPM1_exon12_frameshift"
STRONG_MIN_ALT, STRONG_MIN_VAF = 10, 0.15      # the app's strong grade for this category (pipeline/rna_reads_rates.json)
TYPICAL_PREVALENCE = 0.30                      # roughly the share of NPM1-mutant patients among unselected adult AML
MAX_MISSING = 0.05


def table(truth, called):
    tp = sum(t and c for t, c in zip(truth, called))
    fp = sum((not t) and c for t, c in zip(truth, called))
    fn = sum(t and not c for t, c in zip(truth, called))
    tn = sum((not t) and not c for t, c in zip(truth, called))

    def rate(k, n):
        return None if n == 0 else {"value": round(k / n, 4), "of": [k, n], "ci95": [round(float(wilson_lower(k, n)), 4), round(float(wilson_upper(k, n)), 4)]}

    return {"found": tp, "missed": fn, "false_alarms": fp, "true_negatives": tn, "recall": rate(tp, tp + fn), "precision": rate(tp, tp + fp),
            "specificity": rate(tn, tn + fp), "accuracy": rate(tp + tn, tp + tn + fp + fn)}


def precision_at(t, prevalence=TYPICAL_PREVALENCE):
    """The share of findings that would be right where `prevalence` of patients carry the mutation, at the same recall and false-alarm rate: at the
    measured values, and at the unfavourable ends of their intervals."""
    r, s = t["recall"], t["specificity"]
    if not r or not s:
        return None

    def at(recall, false_rate):
        hits, false = prevalence * recall, (1 - prevalence) * false_rate
        return None if hits + false == 0 else round(float(hits / (hits + false)), 4)

    return {"prevalence": prevalence, "value": at(r["value"], 1 - s["value"]), "at_interval_ends": at(r["ci95"][0], 1 - s["ci95"][0])}


def missing_is_explained(missing, total, reviewed_path, examined):
    """Stops unless every sample without a result is listed as examined, and, above 5% missing, `--examined` was given."""
    reviewed = set()
    if reviewed_path:
        with open(reviewed_path, encoding="utf-8") as fh:
            reviewed = {line.split("\t")[0].strip() for line in fh if line.strip()}
    unexplained = sorted(set(missing) - reviewed)
    if unexplained:
        sys.exit("no result and not listed as examined: %s" % ", ".join(unexplained))
    if len(missing) > MAX_MISSING * total and not examined:
        sys.exit("%d of %d samples have no result (more than 5%%): examine them, then rerun with --examined" % (len(missing), total))


def check_counted(sample, record):
    """A counting step that failed would read as "not found": stop instead."""
    failed = [n for n in record["shipped"].get("notes", []) if "could not be counted" in n]
    if failed:
        sys.exit("%s: %s" % (sample, failed[0]))


def passes(t):
    """The first condition of ACCURACY_PLAN.md section 6: 100 or more carriers and 100 or more without, and both lower bounds 0.90 or more."""
    r, p = t["recall"], t["precision"]
    return bool(r and p and t["found"] + t["missed"] >= 100 and t["false_alarms"] + t["true_negatives"] >= 100 and r["ci95"][0] >= 0.90 and p["ci95"][0] >= 0.90)


def main():
    args = [a for a in sys.argv[1:] if a != "--examined"]
    sheet, folder, out = args[0], args[1], args[2]
    rows = [l.rstrip("\n").split("\t") for l in open(sheet, encoding="utf-8")][1:]
    done, missing = [], []
    for gsm, runs, status, pairs, length in rows:
        path = os.path.join(folder, gsm + ".json")
        if not os.path.exists(path):
            missing.append(gsm)
            continue
        ev = json.load(open(path, encoding="utf-8"))
        check_counted(gsm, ev)
        e = ev["npm1"].get(CATEGORY) or {}
        done.append({"gsm": gsm, "mutant": status == "mutant", "found": e.get("status") == "positive",
                     "strong": bool(e.get("status") == "positive" and (e.get("alt_reads") or 0) >= STRONG_MIN_ALT and (e.get("vaf") or 0) >= STRONG_MIN_VAF),
                     "low_coverage": e.get("status") == "low_coverage", "alt_reads": e.get("alt_reads"), "depth": e.get("depth"), "vaf": e.get("vaf"),
                     "shipped_profile_validated": bool(ev["shipped"]["profile"]["validated"]),
                     "shipped_ran_npm1": CATEGORY in ev["shipped"]["categories"]})
    missing_is_explained(missing, len(rows), args[3] if len(args) > 3 else None, "--examined" in sys.argv)
    truth = [d["mutant"] for d in done]
    res = {"samples_in_sheet": len(rows), "samples_scored": len(done), "not_processed": missing,
           "share_mutant": round(sum(truth) / max(1, len(truth)), 4),
           "primary_any_grade": table(truth, [d["found"] for d in done]),
           "secondary_strong_grade": table(truth, [d["strong"] for d in done]),
           "low_coverage_samples": sum(d["low_coverage"] for d in done),
           "app_as_shipped": {"validated_profile": sum(d["shipped_profile_validated"] for d in done), "ran_npm1_scan": sum(d["shipped_ran_npm1"] for d in done)},
           "baselines": {"always_mutant": table(truth, [True] * len(truth)), "always_wild_type": table(truth, [False] * len(truth))}}
    res["precision_at_typical_prevalence"] = precision_at(res["primary_any_grade"])
    res["meets_first_cohort_condition"] = passes(res["primary_any_grade"])
    res["disagreements"] = [{k: d[k] for k in ("gsm", "mutant", "found", "alt_reads", "depth", "vaf")} for d in done if d["mutant"] != d["found"]]
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(res, indent=1) + "\n")
    p, r = res["primary_any_grade"]["precision"], res["primary_any_grade"]["recall"]
    print("scored %d of %d (%d mutant)" % (len(done), len(rows), sum(truth)))
    print("primary: recall %s precision %s -> meets the first-cohort condition: %s" % (r, p, res["meets_first_cohort_condition"]))
    print("at %d%% prevalence: %s" % (round(100 * TYPICAL_PREVALENCE), res["precision_at_typical_prevalence"]))
    print("strong : %s" % {k: res["secondary_strong_grade"][k] for k in ("found", "missed", "false_alarms", "true_negatives")})


if __name__ == "__main__":
    main()
