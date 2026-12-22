"""CONFIRMATORY.  Written and committed before any expression count of the Alliance cohort was looked at or scored (its STAR alignment was still running).

The hypothesis comes from exp48, AFTER its results: exp48 failed its rule over all genes (converting read counts to the model's unit rated more real mutations
likely but also more real mutations unlikely, mostly DNMT3A in Leucegene and FLT3-TKD in AMLCG), while for NPM1 alone it helped in both of its cohorts
(likely: 192 to 223 of 244 in Leucegene, 6 to 19 of 82 in AMLCG; no false alarm).  This test asks whether NPM1 alone should be given converted counts.

Cohort: GSE137851 (CALGB/Alliance, adults with cytogenetically normal AML, total RNA, 50-base reads), NPM1 status from DNA sequencing (222 mutant, 139 wild
type), the STAR GeneCounts of the alignment run for scripts/rna_reads/alliance (GDC's index and settings); the unstranded column, as GDC counts.  A sample
whose alignment fails twice is left out and listed.

Scored, on the probability the report shows (as exp48): the NPM1 exon 12 category with counts as they are, and with counts times the factor of
pipeline/bulk_count_unit.npz.  Nothing else changes.

THE RULE: give NPM1 the converted counts only if, on this cohort, more real mutations are rated likely AND no more real mutations are rated unlikely.
Precision of likely, false alarms, log-loss and AUROC are reported whatever they show; if any is worse, the owner decides.
The plan's 95% rule, reported for both forms: the lower bounds of recall and precision of "likely" at least 0.90 here (first cohort), with Leucegene as the
second (converted: 223 of 244, no false alarm; already seen, which is disclosed).

usage: python exp49_alliance_npm1_expression.py <samples.tsv> <folder with <GSM>.counts.tab.gz>"""
import os, sys, json, gzip
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import exp48_unit_conversion as U

CATEGORY = "NPM1_exon12_frameshift"


def counts(path, genes):
    """The unstranded STAR counts of one sample on the model's genes (a gene the file does not list stays 0)."""
    at = {g: i for i, g in enumerate(genes)}
    x = np.zeros(len(genes)); seen = np.zeros(len(genes), bool)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or f[0].startswith("N_"):
                continue
            j = at.get(f[0].split(".")[0])
            if j is not None:
                x[j] = max(x[j], float(f[1])); seen[j] = True
    return x, int(seen.sum())


def main():
    sheet, folder = sys.argv[1], sys.argv[2]
    rows = [l.rstrip("\n").split("\t") for l in open(sheet, encoding="utf-8")][1:]
    X, truth, missing, found_genes = [], [], [], []
    for gsm, _runs, status, _pairs, _length in rows:
        path = os.path.join(folder, gsm + ".counts.tab.gz")
        if not os.path.exists(path):
            missing.append(gsm)
            continue
        x, n = counts(path, list(U.P.genes))
        X.append(x); truth.append(1.0 if status == "mutant" else 0.0); found_genes.append(n)
    X, truth = np.array(X), np.array(truth)
    print("samples %d of %d (missing %d) | model genes in the counts: %d of %d | reads counted, median %.1fM" % (
        len(X), len(rows), len(missing), int(np.median(found_genes)), len(U.P.genes), np.median(X.sum(1)) / 1e6))
    res = U.evaluate("Alliance (NPM1, DNA truth)", X, {"NPM1": truth}, {"NPM1": [CATEGORY]})
    a, b = res["genes"]["NPM1"]["as_uploaded"], res["genes"]["NPM1"]["converted"]
    res["not_processed"] = missing
    res["rule"] = {"more_real_rated_likely": b["likely_real"] > a["likely_real"], "not_more_real_rated_unlikely": b["unlikely_real"] <= a["unlikely_real"],
                   "worse": [k for k, bad in (("precision of likely", (b["precision_likely"] or 0) < (a["precision_likely"] or 0)), ("log-loss", b["log_loss"] > a["log_loss"]),
                                              ("false alarms", b["likely_false"] > a["likely_false"]), ("auroc", b.get("auroc", 0) < a.get("auroc", 0))) if bad]}
    res["rule"]["passes"] = res["rule"]["more_real_rated_likely"] and res["rule"]["not_more_real_rated_unlikely"]
    res["plan_95_rule_first_cohort"] = {k: bool(v["real"] >= 100 and v["rows_not_mutated"] >= 100 and (v["recall_low"] or 0) >= 0.9 and (v["precision_low"] or 0) >= 0.9)
                                        for k, v in (("as_uploaded", a), ("converted", b))}
    res["baseline_always_mutant_precision"] = round(float(truth.mean()), 4)
    print("RULE: %s | %s | 95%% rule in this cohort: %s" % ("PASSES" if res["rule"]["passes"] else "FAILS", json.dumps(res["rule"]), json.dumps(res["plan_95_rule_first_cohort"])))
    json.dump(res, open(os.path.join(HERE, "results", "exp49_alliance_npm1_expression.json"), "w", encoding="utf-8"), indent=1)
    print("wrote results/exp49_alliance_npm1_expression.json")


if __name__ == "__main__":
    main()
