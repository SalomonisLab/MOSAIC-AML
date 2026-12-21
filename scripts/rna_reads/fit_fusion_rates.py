"""Fit and measure the fusion-junction evidence: how much do reads that cross a fusion junction add to the fusion signatures?

For each of the four fusion categories of the report's fusion screen (inv(16), t(8;21), t(15;17) PML::RARA, KMT2A rearrangement) a specimen is *found* when at
least `found_min_fragments` fragments of one junction of the category (a junction that is not background in the cohort) cross it. The likelihood ratio of a
finding is (share of specimens with the fusion that are found) / (share of specimens without it that are found), shrunk toward the pooled share of the four
categories like the mutation ratios (fit_rates.py) and with the same floor on the false share and cap on the found share. Only a finding is used: reads that
show no junction multiply the odds by 1, because the reads of a real fusion often do not cross the junction, and the urgent PML::RARA call must never be
lowered by their absence.

The measurement is a donor-grouped cross-fit (5 folds, 5 fold seeds) of the finding on top of the signature's own out-of-fold score for every BeatAML specimen
(scripts/accuracy_audit/exp31_fusion_oof_beataml.py): the signature alone beside the signature with reads, each at the screen's own call cut-off (45% for the
urgent PML::RARA screen, 50% for the others). It also measures the mutation table's "KMT2A fusion" row, which has the same label.

usage: python fit_fusion_rates.py --evidence <folder of json counted with the shipped catalogue> --idmap <BAM id -> specimen tsv> --data ../accuracy_audit/data
           [--rates ../../pipeline/rna_reads_rates.json] [--out-evidence ../../deliverables/rna_reads_evidence.json]
Run it after fit_rates.py (which writes the same two files without a fusions section). It writes the `fusions` section of the rates file and of the evidence
record, keeps every other key as it is and writes the hash of the changed rates file into the record."""
import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "pipeline", "amlmm", "modalities"))
import fit_rates as F
import rna_reads as RR

CATEGORIES = ("t15_17", "inv16", "t8_21", "kmt2a")
CUT = {"t15_17": 0.45, "inv16": 0.50, "t8_21": 0.50, "kmt2a": 0.50}          # the fusion screen's own call cut-offs (bulk_fusion_gate_layer._FUSION_META)
NAMES = ("t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7")             # the column order of the signature scores
PRETTY = {"t15_17": "PML::RARA (t(15;17))", "inv16": "CBFB::MYH11 (inv(16))", "t8_21": "RUNX1::RUNX1T1 (t(8;21))", "kmt2a": "KMT2A rearrangement"}
UNLIKELY_BELOW = 0.2                                                           # the report rates a likelihood below this "unlikely"


def load_evidence(folder, idmap, specimens, catalogue_version):
    names = {}
    for line in open(idmap):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] != "uuid":
            names[f[0]] = f[-1] if len(f) == 2 else f[2]
    out, failed, stale = {}, [], 0
    for path in sorted(glob.glob(os.path.join(folder, "*.json"))):
        with open(path) as fh:
            ev = json.load(fh)
        if "error" in ev:
            failed.append((ev["id"], ev["error"]))
            continue
        if ev.get("catalogue_version") != catalogue_version:
            stale += 1
            continue
        spec = names.get(ev["id"])
        if spec in specimens and ev.get("fusions", {}).get("scanned"):
            out[spec] = ev["fusions"]
    if stale:
        raise SystemExit("%d evidence files were counted with another catalogue version than %s: count them again" % (stale, catalogue_version))
    return out, failed


def rates_from(rows, found_min, prior=F.PRIOR):
    """rows: (category, label, found). Returns {category: (sensitivity, false share, carriers, non_carriers)} shrunk toward the pooled shares."""
    pos = {c: [0, 0] for c in CATEGORIES}
    neg = {c: [0, 0] for c in CATEGORIES}
    for c, y, found in rows:
        t = pos[c] if y else neg[c]
        t[0] += 1 if found else 0
        t[1] += 1
    pooled_s = sum(v[0] for v in pos.values()) / float(max(sum(v[1] for v in pos.values()), 1))
    pooled_f = sum(v[0] for v in neg.values()) / float(max(sum(v[1] for v in neg.values()), 1))
    out = {}
    for c in CATEGORIES:
        sens = (pos[c][0] + prior * pooled_s) / (pos[c][1] + prior)
        fpr = (neg[c][0] + prior * pooled_f) / (neg[c][1] + prior)
        out[c] = (min(sens, F.SENS_CAP), max(fpr, F.FPR_FLOOR), pos[c][1], neg[c][1], pos[c][0], neg[c][0])
    return out


def lr_of(rate):
    return max(rate[0] / rate[1], 1.0)


def metrics(y, p, cut):
    y = np.asarray(y).astype(int)
    p = np.asarray(p, dtype=float)
    call = p >= cut
    tp, fp = int((call & (y == 1)).sum()), int((call & (y == 0)).sum())
    pos = int(y.sum())
    return {"n": int(len(y)), "cases": pos, "found": tp, "missed": pos - tp, "false_alarms": fp, "unlikely_real": int(((p < UNLIKELY_BELOW) & (y == 1)).sum()),
            "recall": tp / float(pos) if pos else None, "precision": tp / float(tp + fp) if tp + fp else None, "log_loss": F.log_loss(p, y), "auroc": F.auroc(p, y)}


def mean_of(ms, key):
    v = [m[key] for m in ms if m[key] is not None]
    return float(np.mean(v)) if v else None


def combine_all(spec_rows, fusion_found, folds):
    """Cross-fit: every specimen's finding is scored with ratios fitted on the other folds. Returns {(category, specimen): probability with reads}."""
    out = {}
    for f in range(F.FOLDS):
        train = [(c, y, fusion_found[(c, s)]) for (c, s), (y, _p, _d) in spec_rows.items() if folds[s] != f]
        r = rates_from(train, None)
        for (c, s), (y, p, _d) in spec_rows.items():
            if folds[s] == f:
                out[(c, s)] = RR.combine_fusion(p, {"status": "positive" if fusion_found[(c, s)] else "none"}, {"lr_found": lr_of(r[c])})[0]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", required=True)
    ap.add_argument("--idmap", required=True)
    ap.add_argument("--data", required=True, help="the accuracy audit's data folder (fusion_v3_beataml_oof.npz, ba.npz, oof_shipped.npz, shipped_model.json)")
    ap.add_argument("--rates", default=os.path.join(ROOT, "pipeline", "rna_reads_rates.json"))
    ap.add_argument("--out-evidence", default=os.path.join(ROOT, "deliverables", "rna_reads_evidence.json"))
    ap.add_argument("--catalogue", default=RR.CATALOGUE_PATH)
    args = ap.parse_args()
    t0 = time.time()
    cat = RR.load_catalogue(args.catalogue)
    found_min = cat["rule"]["fusion"]["found_min_fragments"]
    z = np.load(os.path.join(args.data, "fusion_v3_beataml_oof.npz"), allow_pickle=True)
    ids = [str(i) for i in z["ids"]]
    row_of = {s: i for i, s in enumerate(ids)}
    ev, failed = load_evidence(args.evidence, args.idmap, set(ids), cat.get("version"))
    specimens = sorted(ev)
    donor = {s: str(z["donors"][row_of[s]]) for s in specimens}
    eligible = {s: bool(z["eligible"][row_of[s]]) for s in specimens}
    print("%d specimens with fusion evidence and a signature score (%d BAMs failed); %d eligible (not remission, blasts not under 20%%)" % (len(specimens), len(failed), sum(eligible.values())))

    spec_rows, found = {}, {}                  # (category, specimen) -> (label, signature probability, donor); -> found
    for c in CATEGORIES:
        j = NAMES.index(c)
        for s in specimens:
            y, p = z["labels"][row_of[s], j], z["probs"][row_of[s], j]
            if np.isfinite(y) and np.isfinite(p):
                spec_rows[(c, s)] = (int(y), float(p), donor[s])
                found[(c, s)] = ev[s]["categories"][c]["fragments"] >= found_min

    # ---- the shipped ratios: every specimen
    full = rates_from([(c, y, found[(c, s)]) for (c, s), (y, _p, _d) in spec_rows.items()], found_min)
    cats = {}
    for c in CATEGORIES:
        sens, fpr, npos, nneg, fpos, fneg = full[c]
        cats[c] = {"label": PRETTY[c], "lr_found": round(lr_of(full[c]), 3), "sensitivity": round(sens, 4), "false_positive_rate": round(fpr, 5), "carriers": npos,
                   "non_carriers": nneg, "found_carriers": fpos, "found_non_carriers": fneg}
        print("%-7s carriers %2d found %2d (%.0f%%) | non-carriers %3d found %2d | ratio %.1f" % (c, npos, fpos, 100.0 * fpos / max(npos, 1), nneg, fneg, cats[c]["lr_found"]))

    # ---- cross-fit measurement
    donors = sorted({donor[s] for s in specimens})
    seeds = {}
    for seed in F.SEEDS:
        perm = np.random.RandomState(seed).permutation(len(donors))
        fold_of = {d: i % F.FOLDS for i, d in zip(range(len(donors)), np.array(donors)[perm])}
        folds = {s: fold_of[donor[s]] for s in specimens}
        seeds[seed] = (folds, combine_all(spec_rows, found, folds))
    folds0, with0 = seeds[0]
    report = {}
    for scope, keep in (("all", lambda s: True), ("eligible", lambda s: eligible[s])):
        per = {}
        for c in CATEGORIES:
            keys = [(c, s) for (cc, s) in spec_rows if cc == c and keep(s)]
            y = [spec_rows[k][0] for k in keys]
            base = metrics(y, [spec_rows[k][1] for k in keys], CUT[c])
            after = metrics(y, [with0[k] for k in keys], CUT[c])
            by_seed = [metrics(y, [seeds[sd][1][k] for k in keys], CUT[c]) for sd in F.SEEDS]
            reads_only = {"found_carriers": sum(1 for k in keys if spec_rows[k][0] and found[k]), "found_non_carriers": sum(1 for k in keys if not spec_rows[k][0] and found[k])}
            per[c] = {"signature": base, "with_reads": after, "reads_only": reads_only,
                      "seed_ranges": {"found": [min(m["found"] for m in by_seed), max(m["found"] for m in by_seed)],
                                      "false_alarms": [min(m["false_alarms"] for m in by_seed), max(m["false_alarms"] for m in by_seed)],
                                      "unlikely_real": [min(m["unlikely_real"] for m in by_seed), max(m["unlikely_real"] for m in by_seed)]},
                      "mean_log_loss_with_reads": mean_of(by_seed, "log_loss"), "mean_auroc_with_reads": mean_of(by_seed, "auroc")}
        report[scope] = per
    for scope in report:
        print("\n== %s specimens" % scope)
        for c in CATEGORIES:
            r = report[scope][c]
            b, a = r["signature"], r["with_reads"]
            print("  %-7s cases %2d | signature: found %2d, false alarms %d, real but unlikely %d, log-loss %.4f, AUROC %.3f | with reads: found %2d, false alarms %d, real but unlikely %d, log-loss %.4f, AUROC %.3f | seeds found %s false %s" % (
                c, b["cases"], b["found"], b["false_alarms"], b["unlikely_real"], b["log_loss"], b["auroc"], a["found"], a["false_alarms"], a["unlikely_real"], a["log_loss"],
                a["auroc"], r["seed_ranges"]["found"], r["seed_ranges"]["false_alarms"]))
    for c in CATEGORIES:                       # the cross-fit AUROC beside the signature's, per category, in the rates
        cats[c]["auroc_signature"] = round(report["all"][c]["signature"]["auroc"], 3)
        cats[c]["auroc_with_reads"] = round(report["all"][c]["mean_auroc_with_reads"], 3)

    # ---- the mutation table's KMT2A fusion row (same label, the mutation caller's own expression score)
    mrow = None
    try:
        probe = {(s, "KMT2A_fusion"): ("fusion", "none", None, 0, 0.0, None) for s in specimens}
        rows, _missing, _skipped, _models = F.expression_table(args.data, probe)
        mrows = [r for r in rows if r[0] == "KMT2A_fusion"]
        mfound = {r[1]: ev[r[1]]["categories"]["kmt2a"]["fragments"] >= found_min for r in mrows}
        m_spec = {("kmt2a", r[1]): (r[4], r[3], r[2]) for r in mrows}
        m_found = {("kmt2a", s): f for s, f in mfound.items()}
        two = {}
        for seed in F.SEEDS:
            folds = seeds[seed][0]
            two[seed] = combine_all_one(m_spec, m_found, folds, spec_rows, found)
        y = [r[4] for r in mrows]
        before = metrics(y, [r[3] for r in mrows], 0.5)
        after = metrics(y, [two[0][("kmt2a", r[1])] for r in mrows], 0.5)
        by_seed = [metrics(y, [two[sd][("kmt2a", r[1])] for r in mrows], 0.5) for sd in F.SEEDS]
        mrow = {"expression_only": before, "with_reads": after,
                "seed_ranges": {"found": [min(m["found"] for m in by_seed), max(m["found"] for m in by_seed)], "false_alarms": [min(m["false_alarms"] for m in by_seed), max(m["false_alarms"] for m in by_seed)],
                                "unlikely_real": [min(m["unlikely_real"] for m in by_seed), max(m["unlikely_real"] for m in by_seed)]}}
        print("\n== the mutation table's KMT2A fusion row (expression model of the mutation caller): found %d -> %d of %d, false alarms %d -> %d, real but unlikely %d -> %d, log-loss %.4f -> %.4f" % (
            before["found"], after["found"], before["cases"], before["false_alarms"], after["false_alarms"], before["unlikely_real"], after["unlikely_real"], before["log_loss"], after["log_loss"]))
    except Exception as exc:                  # the audit cache may not hold the mutation caller's scores
        print("the KMT2A fusion row of the mutation table was not measured: %s: %s" % (type(exc).__name__, exc))

    # ---- write
    settings = {"found_min_fragments": found_min, "prior_strength": F.PRIOR, "false_positive_rate_floor": F.FPR_FLOOR, "sensitivity_cap": F.SENS_CAP, "folds": F.FOLDS,
                "seeds": list(F.SEEDS), "signature_cut_offs": CUT}
    how = ("Each ratio is (share of specimens with the fusion that have at least %d fragments across one junction of it) / (share of specimens without it that do), "
           "shrunk toward the pooled share of the four categories (scripts/rna_reads/fit_fusion_rates.py). Only a finding multiplies the odds (by lr_found, never below 1); reads "
           "that show no junction change nothing. The mutation table's KMT2A fusion row uses the kmt2a ratio (same label)." % found_min)
    rates = json.load(open(args.rates, encoding="utf-8"))
    rates["catalogue_version"] = cat.get("version")
    rates["fusions"] = {"how": how, "settings": settings, "categories": cats}
    with open(args.rates, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rates, fh, indent=1, sort_keys=True)
        fh.write("\n")
    rec = json.load(open(args.out_evidence, encoding="utf-8")) if os.path.exists(args.out_evidence) else {}
    rec["fusions"] = {"generated": time.strftime("%Y-%m-%d"), "specimens": len(specimens), "eligible_specimens": sum(eligible.values()), "settings": settings,
                      "failed_bams": len(failed), "categories": cats, "cross_fit": report, "mutation_table_kmt2a_row": mrow,
                      "note": "BeatAML only; the signature scores are the shipped recipe's own out-of-fold scores, so reads are measured on top of an honest baseline."}
    rec.setdefault("files", {})
    rec["files"]["pipeline/rna_reads_rates.json"] = F.sha256_text(args.rates)
    rec["files"]["pipeline/rna_reads_catalogue.json"] = F.sha256_text(args.catalogue)
    with open(args.out_evidence, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print("\nwrote %s and %s | %.0fs" % (args.rates, args.out_evidence, time.time() - t0))


def combine_all_one(m_spec, m_found, folds, spec_rows, found):
    """The ratios of the fusion screen's kmt2a category (fitted on the other folds) applied to the mutation table's KMT2A fusion row."""
    out = {}
    for f in range(F.FOLDS):
        train = [(c, y, found[(c, s)]) for (c, s), (y, _p, _d) in spec_rows.items() if folds[s] != f]
        r = rates_from(train, None)
        for (c, s), (y, p, _d) in m_spec.items():
            if folds[s] == f:
                out[(c, s)] = RR.combine_fusion(p, {"status": "positive" if m_found[(c, s)] else "none"}, {"lr_found": lr_of(r[c])})[0]
    return out


if __name__ == "__main__":
    main()
