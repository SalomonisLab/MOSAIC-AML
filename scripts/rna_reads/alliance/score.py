"""The one analysis of the Alliance NPM1 test, written before any sample was processed (README.md in this folder).

usage: python score.py <samples.tsv> <dir with the per-sample <GSM>.json files> [<out.json>]"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "accuracy_audit"))
from lib_acc import wilson_lower, wilson_upper

CATEGORY = "NPM1_exon12_frameshift"
STRONG_MIN_ALT, STRONG_MIN_VAF = 10, 0.15      # the app's strong grade for this category (pipeline/rna_reads_rates.json)


def table(truth, called):
    tp = sum(t and c for t, c in zip(truth, called))
    fp = sum((not t) and c for t, c in zip(truth, called))
    fn = sum(t and not c for t, c in zip(truth, called))
    tn = sum((not t) and not c for t, c in zip(truth, called))

    def rate(k, n):
        return None if n == 0 else {"value": round(k / n, 4), "of": [k, n], "ci95": [round(wilson_lower(k, n), 4), round(wilson_upper(k, n), 4)]}

    return {"found": tp, "missed": fn, "false_alarms": fp, "true_negatives": tn, "recall": rate(tp, tp + fn), "precision": rate(tp, tp + fp),
            "specificity": rate(tn, tn + fp), "accuracy": rate(tp + tn, tp + tn + fp + fn)}


def passes(t):
    r, p = t["recall"], t["precision"]
    return bool(r and p and r["ci95"][0] >= 0.90 and p["ci95"][0] >= 0.90)


def main():
    sheet, folder = sys.argv[1], sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else None
    rows = [l.rstrip("\n").split("\t") for l in open(sheet, encoding="utf-8")][1:]
    done, missing = [], []
    for gsm, runs, status, pairs, length in rows:
        path = os.path.join(folder, gsm + ".json")
        if not os.path.exists(path):
            missing.append(gsm)
            continue
        ev = json.load(open(path, encoding="utf-8"))
        e = ev["npm1"].get(CATEGORY) or {}
        done.append({"gsm": gsm, "mutant": status == "mutant", "found": e.get("status") == "positive",
                     "strong": bool(e.get("status") == "positive" and (e.get("alt_reads") or 0) >= STRONG_MIN_ALT and (e.get("vaf") or 0) >= STRONG_MIN_VAF),
                     "low_coverage": e.get("status") == "low_coverage", "alt_reads": e.get("alt_reads"), "depth": e.get("depth"), "vaf": e.get("vaf"),
                     "shipped_profile_validated": bool(ev["shipped"]["profile"]["validated"]),
                     "shipped_ran_npm1": CATEGORY in ev["shipped"]["categories"]})
    truth = [d["mutant"] for d in done]
    res = {"samples_in_sheet": len(rows), "samples_scored": len(done), "not_processed": missing,
           "share_mutant": round(sum(truth) / max(1, len(truth)), 4),
           "primary_any_grade": table(truth, [d["found"] for d in done]),
           "secondary_strong_grade": table(truth, [d["strong"] for d in done]),
           "low_coverage_samples": sum(d["low_coverage"] for d in done),
           "app_as_shipped": {"validated_profile": sum(d["shipped_profile_validated"] for d in done), "ran_npm1_scan": sum(d["shipped_ran_npm1"] for d in done)},
           "baselines": {"always_mutant": table(truth, [True] * len(truth)), "always_wild_type": table(truth, [False] * len(truth))}}
    res["passes_the_plan_rule"] = passes(res["primary_any_grade"])
    res["disagreements"] = [{k: d[k] for k in ("gsm", "mutant", "found", "alt_reads", "depth", "vaf")} for d in done if d["mutant"] != d["found"]]
    text = json.dumps(res, indent=1)
    if out:
        with open(out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text + "\n")
    p, r = res["primary_any_grade"]["precision"], res["primary_any_grade"]["recall"]
    print("scored %d of %d (%d mutant)" % (len(done), len(rows), sum(truth)))
    print("primary: recall %s precision %s -> passes the plan rule: %s" % (r, p, res["passes_the_plan_rule"]))
    print("strong : %s" % {k: res["secondary_strong_grade"][k] for k in ("found", "missed", "false_alarms", "true_negatives")})


if __name__ == "__main__":
    main()
