"""Fit the likelihood ratios that fold RNA-read evidence into the mutation likelihoods, and measure what the reads add.

Inputs (built elsewhere in this folder or in scripts/accuracy_audit):
  * the evidence table of the BeatAML specimens that have a BAM (collect_evidence.py: one row per specimen and category, the status the
    app's own extractor gave: positive / negative / low_coverage);
  * the expression model's out-of-fold scores for the same specimens (scripts/accuracy_audit/data: ba.npz, oof_shipped.npz,
    shipped_model.json), the labels they are scored against (the exome calls behind the BeatAML training labels), and the donors.

What it does:
  1. Expression-only likelihood for every specimen and category, out of fold (Platt refitted inside donor-grouped folds); a category the
     model abstains on starts from its training prevalence, exactly as the app does.
  2. Cross-fitted read likelihood ratios (donor-grouped 5 folds, shrunk toward the pooled rate of the same kind of evidence), applied as
     in the app (`rna_reads.combine_probability`), and scored: carriers and non-carriers per word (likely / possible / unlikely), AUROC,
     log-loss, how many real mutations each word holds and the answer-always-no baseline.
  3. For every category, three ways to use the reads are scored against expression alone: not at all, positive findings only, and
     positive and negative findings. A way is allowed only when no stat of the category gets worse (see `passes`); the best allowed way is
     used. The final ratios are fitted on every row and written to `pipeline/rna_reads_rates.json`.
  4. An outside test: the BeatAML ratios applied, positive findings only, to the TCGA-LAML hotspot read evidence.

usage: python fit_rates.py --evidence out/beataml_evidence.tsv.gz --data <accuracy_audit data folder> --out-rates ../../pipeline/rna_reads_rates.json
           --out-evidence ../../deliverables/rna_reads_evidence.json [--tcga-evidence out/tcga_evidence.tsv.gz --tcga-truth data/tcga_truth.tsv]
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import sys
import time

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "amlmm", "modalities"))
import rna_reads as RR  # noqa: E402

PRIOR = 6.0            # pseudo-carriers / pseudo-non-carriers pulling a category's rates toward the pooled rate of its kind of evidence
FPR_FLOOR = 0.003      # a category is never trusted to have fewer false findings than 3 in 1,000 non-carriers (caps the positive ratio)
SENS_CAP = 0.97        # ... nor to find more than 97 in 100 carriers (floors the negative ratio)
FOLDS = 5
ABSTAIN_BELOW = 0.65   # the model's own rule: a category with a cross-validated AUROC below this is not rated
LIKELY, POSSIBLE = 0.5, 0.2
AUROC_TOL = 0.002      # a category's AUROC may not fall by more than this
LOGLOSS_TOL = 0.001    # ... nor its log-loss rise by more than this
REAL_PER_FALSE = 2.0   # every false 'likely' the reads add must come with at least this many real ones
SEED = 0


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def logit(p):
    p = np.clip(p, 1e-4, 1 - 1e-4)
    return np.log(p / (1 - p))


# ---- the evidence table ---------------------------------------------------------------------------------------------------------
def read_evidence(path):
    """{(specimen, category): (source, status, site)} from a collect_evidence.py table (a category appears once per specimen)."""
    out = {}
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            key = (p[ix["specimen"]], p[ix["category"]])
            new = (p[ix["source"]], p[ix["status"]], p[ix["site"]] if "site" in ix and ix["site"] < len(p) else "")
            if key not in out or (new[1] == "positive" and out[key][1] != "positive"):
                out[key] = new
    return out


def singleton_sites(path=os.path.join(HERE, "data", "hotspot_sites.tsv")):
    """The hotspot sites ('chr:pos ref>alt', hg38) that exactly one BeatAML donor carries. The catalogue was read off the BeatAML exome table, so
    a carrier of such a site is found only because the catalogue was built from them: leave that donor out and the site is not there. For a
    fair measure of how many carriers the reads find, such a finding counts as no finding."""
    out = set()
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if int(p[ix["donors"]]) == 1:
                out.add("%s:%s %s>%s" % (p[ix["chrom_hg38"]], p[ix["pos_hg38"]], p[ix["ref_hg38"]], p[ix["alt_hg38"]]))
    return out


# ---- the expression-only likelihood, out of fold ----------------------------------------------------------------------------------
def nested_platt(score, y, groups, fallback, seed=SEED):
    """Platt scaling of the out-of-fold score, refitted inside donor-grouped folds so the likelihood of a specimen never saw its own label."""
    z = (score - score.mean()) / score.std()
    p = fallback.copy()
    if y.sum() < 10 or len(set(groups[y == 1])) < 5:
        return p
    for tr, te in StratifiedGroupKFold(n_splits=FOLDS, shuffle=True, random_state=seed).split(z, y, groups):
        if len(set(y[tr])) < 2:
            continue
        lr = LogisticRegression(C=1e6, max_iter=1000).fit(z[tr].reshape(-1, 1), y[tr])
        if lr.coef_[0, 0] > 0:
            p[te] = lr.predict_proba(z[te].reshape(-1, 1))[:, 1]
    return p


def expression_table(data_dir, evidence):
    """One row per (category, specimen) that has both read evidence and an out-of-fold expression score:
    category, specimen, donor, p_expression, label, source, status, abstained."""
    ba = np.load(os.path.join(data_dir, "ba.npz"), allow_pickle=True)
    samples = [str(s) for s in ba["samples"]]
    subjects = [str(s) for s in ba["subjects"]]
    subj_of = dict(zip(samples, subjects))
    oof = np.load(os.path.join(data_dir, "oof_shipped.npz"), allow_pickle=True)
    models = json.load(open(os.path.join(data_dir, "shipped_model.json")))["models"]
    cats = sorted({c for (_s, c) in evidence})
    rows, skipped = [], []
    unique_sites = singleton_sites()
    for c in cats:
        if c not in models or c + "__oof" not in oof.files:
            skipped.append(c)
            continue
        m = models[c]
        o, y, idx = oof[c + "__oof"], oof[c + "__y"], oof[c + "__idx"]
        ok = ~np.isnan(o)
        o, y, idx = o[ok], y[ok].astype(int), idx[ok]
        prevalence = m["n_pos"] / float(m["n_total"])
        abstained = m.get("cv_auroc") is None or m["cv_auroc"] < ABSTAIN_BELOW
        platt = m.get("platt")
        if abstained or not (platt and platt.get("a", 0) > 0):
            p = np.full(len(o), prevalence)
            abstained = True
        else:
            p0 = sigmoid(platt["a"] * (o - o.mean()) / o.std() + platt["b"])
            p = nested_platt(o, y, np.array(subjects)[idx], p0)
        for pi, yi, ii in zip(p, y, idx):
            sid = samples[ii]
            ev = evidence.get((sid, c))
            if ev is not None:
                status = ev[1]
                if ev[0] == "hotspot" and status == "positive" and yi and ev[2] in unique_sites:
                    status = "negative"                       # the catalogue holds this site only because this donor carries it
                rows.append((c, sid, subj_of[sid], float(pi), int(yi), ev[0], status, abstained))
    return rows, skipped


# ---- likelihood ratios ------------------------------------------------------------------------------------------------------------
def rates_from(rows, prior=PRIOR):
    """{category: (sensitivity, false_positive_rate, carriers, non_carriers)} with shrinkage toward the pooled rate of the same source.
    `rows` are (category, source, label, status); a low-coverage row says nothing and is left out."""
    per, pool = collections.defaultdict(lambda: [0, 0, 0, 0]), collections.defaultdict(lambda: [0, 0, 0, 0])
    src_of = {}
    for c, src, y, status in rows:
        if status == "low_coverage":
            continue
        src_of[c] = src
        pos = 1 if status == "positive" else 0
        for acc in (per[c], pool[src]):
            if y:
                acc[0] += pos
                acc[1] += 1
            else:
                acc[2] += pos
                acc[3] += 1
    out = {}
    for c, (tp, n1, fp, n0) in per.items():
        pt, pn1, pf, pn0 = pool[src_of[c]]
        pool_s = (pt + 0.5) / (pn1 + 1.0)
        pool_f = (pf + 0.5) / (pn0 + 1.0)
        sens = min((tp + prior * pool_s) / (n1 + prior), SENS_CAP)
        fpr = max((fp + prior * pool_f) / (n0 + prior), FPR_FLOOR)
        out[c] = (sens, fpr, n1, n0)
    return out


def lr_pair(sens, fpr):
    return sens / fpr, (1.0 - sens) / (1.0 - fpr)


def cross_fit(T, seed=SEED):
    """Donor-grouped folds: each row's ratios come from rows of other donors only. Adds lr_pos / lr_neg to every row."""
    donors = np.array(sorted({r["donor"] for r in T}))
    perm = np.random.RandomState(seed).permutation(len(donors))
    fold_of = {d: i % FOLDS for i, d in zip(range(len(donors)), donors[perm])}
    for r in T:
        r["fold"] = fold_of[r["donor"]]
    for f in range(FOLDS):
        rates = rates_from([(r["cat"], r["source"], r["y"], r["status"]) for r in T if r["fold"] != f])
        for r in T:
            if r["fold"] == f and r["cat"] in rates:
                r["lr_pos"], r["lr_neg"] = lr_pair(*rates[r["cat"]][:2])


def after(rows, way, rate_of=None):
    """Probability after the reads, row by row, with the app's own combination. `way` is 'none', 'positive' or 'both', or a dict
    category -> way; `rate_of(row)` gives the ratios to use (default: the row's cross-fitted ones)."""
    out = []
    for r in rows:
        w = way.get(r["cat"], "none") if isinstance(way, dict) else way
        rate = rate_of(r) if rate_of else ({"lr_positive": r["lr_pos"], "lr_negative": r["lr_neg"]} if "lr_pos" in r else None)
        if w == "none" or rate is None:
            out.append(r["p"])
            continue
        p, _llr = RR.combine_probability(r["p"], {"status": r["status"]}, rate, w == "both")
        out.append(p)
    return np.array(out)


# ---- scoring ------------------------------------------------------------------------------------------------------------------------
def log_loss(p, y):
    p = np.clip(np.asarray(p), 1e-4, 1 - 1e-4)
    y = np.asarray(y)
    return float(-(y * np.log(p) + (1 - y) * np.log(1 - p)).mean())


def words(p, y):
    p, y = np.asarray(p), np.asarray(y)
    out = {}
    for name, lo, hi in (("likely", LIKELY, 1.01), ("possible", POSSIBLE, LIKELY), ("unlikely", -1.0, POSSIBLE)):
        m = (p >= lo) & (p < hi)
        out[name] = {"rows": int(m.sum()), "mutated": int(y[m].sum())}
    car = int(y.sum())
    out["rows"] = int(len(y))
    out["carriers"] = car
    out["non_carriers"] = int(len(y) - car)
    out["always_no_accuracy"] = round(1.0 - car / float(len(y)), 4) if len(y) else None
    out["catch_likely"] = round(out["likely"]["mutated"] / float(car), 4) if car else None
    out["catch_possible_or_likely"] = round((out["likely"]["mutated"] + out["possible"]["mutated"]) / float(car), 4) if car else None
    out["miss_unlikely"] = round(out["unlikely"]["mutated"] / float(car), 4) if car else None
    out["precision_likely"] = round(out["likely"]["mutated"] / float(out["likely"]["rows"]), 4) if out["likely"]["rows"] else None
    fa = out["likely"]["rows"] - out["likely"]["mutated"]
    out["false_likely"] = int(fa)
    out["false_likely_rate"] = round(fa / float(out["non_carriers"]), 5) if out["non_carriers"] else None
    out["accuracy_at_50"] = round(float(((p >= LIKELY) == (y == 1)).mean()), 4) if len(y) else None
    out["log_loss"] = round(log_loss(p, y), 5) if len(y) else None
    return out


def auroc(p, y):
    y = np.asarray(y)
    if y.sum() < 5 or (len(y) - y.sum()) < 5:
        return None
    return float(roc_auc_score(y, p))


def passes(b, a, auroc_b, auroc_a):
    """The rule for using the reads in a category: no stat of the category may get worse in cross-validation.
    `b` and `a` are `words` before and after; returns (ok, reason)."""
    if a["likely"]["mutated"] < b["likely"]["mutated"]:
        return False, "fewer real mutations rated likely (%d to %d)" % (b["likely"]["mutated"], a["likely"]["mutated"])
    if a["unlikely"]["mutated"] > b["unlikely"]["mutated"]:
        return False, "more real mutations rated unlikely (%d to %d)" % (b["unlikely"]["mutated"], a["unlikely"]["mutated"])
    gained = a["likely"]["mutated"] - b["likely"]["mutated"]
    added_false = a["false_likely"] - b["false_likely"]
    if added_false > 0 and gained < REAL_PER_FALSE * added_false:
        return False, "%d more false 'likely' for %d more real ones" % (added_false, gained)
    if a["likely"]["rows"] and a["precision_likely"] < 0.5:
        return False, "fewer than half of the 'likely' ratings are real (%.0f%%)" % (100 * a["precision_likely"])
    if auroc_b is not None and auroc_a is not None and auroc_a < auroc_b - AUROC_TOL:
        return False, "AUROC fell (%.3f to %.3f)" % (auroc_b, auroc_a)
    if a["log_loss"] > b["log_loss"] + LOGLOSS_TOL:
        return False, "log-loss rose (%.4f to %.4f)" % (b["log_loss"], a["log_loss"])
    return True, "no stat of the category got worse"


def choose_ways(T):
    """For every category: the way to use the reads. Tries both findings, then positive findings only, then none.
    Returns ({category: way}, {category: record of the scores of each way})."""
    cats = sorted({r["cat"] for r in T})
    y_all = np.array([r["y"] for r in T])
    p0 = np.array([r["p"] for r in T])
    scored = {w: after(T, w) for w in ("positive", "both")}
    way, record = {}, {}
    for c in cats:
        m = np.array([r["cat"] == c for r in T])
        y = y_all[m]
        rec = {"source": next(r["source"] for r in T if r["cat"] == c), "abstained": bool(next(r["abstained"] for r in T if r["cat"] == c)),
               "carriers": int(y.sum()), "non_carriers": int(len(y) - y.sum()),
               "status_counts": dict(collections.Counter(r["status"] for r in T if r["cat"] == c)),
               "expression_only": dict(words(p0[m], y), auroc=auroc(p0[m], y))}
        chosen, why = "none", {}
        for w in ("both", "positive"):
            pw = scored[w][m]
            rec[w] = dict(words(pw, y), auroc=auroc(pw, y))
            ok, reason = passes(rec["expression_only"], rec[w], rec["expression_only"]["auroc"], rec[w]["auroc"])
            why[w] = reason
            if ok and chosen == "none":
                chosen = w
        way[c], rec["way"], rec["why"] = chosen, chosen, why
        record[c] = rec
    return way, record


def reliability(p, y, edges=(0.0, 0.05, 0.2, 0.5, 0.8, 0.95, 1.01)):
    out = []
    p, y = np.asarray(p), np.asarray(y)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p >= lo) & (p < hi)
        out.append({"from": lo, "to": min(hi, 1.0), "rows": int(m.sum()), "mean_predicted": round(float(p[m].mean()), 4) if m.any() else None,
                    "share_mutated": round(float(y[m].mean()), 4) if m.any() else None})
    return out


# ---- TCGA-LAML: BeatAML ratios, positive findings only ---------------------------------------------------------------------------------
def tcga_rows(args):
    """Hotspot categories of TCGA-LAML (TopHat, hg19, 50 bp): the expression likelihood the app shows (the shipped model's TCGA scores through
    the app's calibration step), the read status, and the truth = the exome calls (cBioPortal labels plus the GDC MAFs)."""
    import importlib.util
    D = args.data
    spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(ROOT, "pipeline", "amlmm", "calibration_utils.py"))
    CU = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(CU)
    CAL = CU.load_calibration_json(os.path.join(ROOT, "desktop", "engine", "calibration.json"))
    MOD = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
    ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
    tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
    cats, tcats, cases = [str(c) for c in ts["cats"]], [str(c) for c in tc["cats"]], [str(c) for c in ts["cases"]]
    ev = read_evidence(args.tcga_evidence)
    gdc = collections.defaultdict(set)
    for line in open(args.tcga_truth):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0] != "case":
            gdc[p[0]].add(p[1])
    rows = []
    for c in sorted({c for (_s, c) in ev}):
        if c not in cats or c not in tcats:
            continue
        k, j = tcats.index(c), cats.index(c)
        weak = MOD[c]["cv_auroc"] is None or MOD[c]["cv_auroc"] < ABSTAIN_BELOW
        for i, case in enumerate(cases):
            ty = tc["L"][i, k]
            e = ev.get((case, c))
            if np.isnan(ty) or e is None:
                continue
            r = {"mutation": c, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(ts["PC"][i, j]),
                 "calibrated_probability": None if (weak or np.isnan(ts["CAL"][i, j])) else float(ts["CAL"][i, j]),
                 "confidence": "abstain: weak" if weak else "ok"}
            CU.calibrate_predictions([r], CAL, units=({}, {}))
            p0 = r["calibrated_probability"]
            if p0 is None:
                p0 = MOD[c]["n_pos"] / float(MOD[c]["n_total"])
            rows.append({"cat": c, "case": case, "p": float(p0), "y": int(max(int(ty), 1 if c in gdc.get(case, ()) else 0)), "status": e[1], "abstained": weak})
    return rows


def tcga_external(args, rates, way):
    rows = tcga_rows(args)
    rows = [r for r in rows if r["cat"] in rates]
    if not rows:
        return None
    y = np.array([r["y"] for r in rows])
    p_before = np.array([r["p"] for r in rows])
    p_after = after(rows, {c: ("positive" if w != "none" else "none") for c, w in way.items()}, rate_of=lambda r: rates[r["cat"]])
    return {"cases": len({r["case"] for r in rows}), "rows": len(rows), "before": words(p_before, y), "after_positive_only": words(p_after, y),
            "reliability_before": reliability(p_before, y), "reliability_after": reliability(p_after, y),
            "read_found": int(sum(1 for r in rows if r["status"] == "positive" and r["y"] == 1)),
            "read_false_alarm": int(sum(1 for r in rows if r["status"] == "positive" and r["y"] == 0)),
            "by_category": {c: {"before": words(p_before[[r["cat"] == c for r in rows]], y[[r["cat"] == c for r in rows]]),
                                "after": words(p_after[[r["cat"] == c for r in rows]], y[[r["cat"] == c for r in rows]])} for c in sorted({r["cat"] for r in rows})}}


# ---- main ---------------------------------------------------------------------------------------------------------------------------------
def sha256_text(path):
    """SHA-256 of a text file with Windows line ends read as Unix ones, so a checkout on any system gives the same value."""
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def line(name, w):
    return "%-30s likely %4d rated, %4d real (catch %.0f%%, precision %.0f%%) | possible %4d, %3d real | unlikely %5d rated, %4d real (%.0f%% of carriers) | false likely %d | accuracy %.1f%% (always-no %.1f%%) | log-loss %.4f" % (
        name, w["likely"]["rows"], w["likely"]["mutated"], 100 * w["catch_likely"], 100 * (w["precision_likely"] or 0), w["possible"]["rows"], w["possible"]["mutated"],
        w["unlikely"]["rows"], w["unlikely"]["mutated"], 100 * w["miss_unlikely"], w["false_likely"], 100 * w["accuracy_at_50"], 100 * w["always_no_accuracy"], w["log_loss"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evidence", required=True)
    ap.add_argument("--data", default=os.path.join(ROOT, "scripts", "accuracy_audit", "data"))
    ap.add_argument("--catalogue", default=None)
    ap.add_argument("--out-rates", default=None)
    ap.add_argument("--out-evidence", default=None)
    ap.add_argument("--tcga-evidence", default=None)
    ap.add_argument("--tcga-truth", default=None)
    args = ap.parse_args()

    evidence = read_evidence(args.evidence)
    rows, skipped = expression_table(args.data, evidence)
    T = [dict(cat=c, sid=s, donor=d, p=p, y=y, source=src, status=st, abstained=ab) for (c, s, d, p, y, src, st, ab) in rows]
    print("evaluable rows %d, carriers %d, categories %d (no expression model for: %s)" % (len(T), sum(r["y"] for r in T), len({r["cat"] for r in T}), ", ".join(skipped) or "none"))
    cross_fit(T)
    way, record = choose_ways(T)
    y = np.array([r["y"] for r in T])
    p_before = np.array([r["p"] for r in T])
    p_every = after(T, "both")
    p_ship = after(T, way)
    used = {c: w for c, w in way.items() if w != "none"}
    print("\nreads used in %d of %d categories (%d with both findings, %d with positive findings only)" % (
        len(used), len(way), sum(1 for w in used.values() if w == "both"), sum(1 for w in used.values() if w == "positive")))
    for c in sorted(way):
        if way[c] == "none":
            print("  not used: %-28s both: %s | positive only: %s" % (c, record[c]["why"]["both"], record[c]["why"]["positive"]))
    for name, p in (("expression only", p_before), ("reads, every category", p_every), ("reads, where they help", p_ship)):
        print(line(name, words(p, y)))
    au_b = [record[c]["expression_only"]["auroc"] for c in record if record[c]["expression_only"]["auroc"] is not None]
    au_a = [(record[c][record[c]["way"]]["auroc"] if record[c]["way"] != "none" else record[c]["expression_only"]["auroc"]) for c in record if record[c]["expression_only"]["auroc"] is not None]
    print("per-category AUROC: mean %.3f -> %.3f, median %.3f -> %.3f" % (np.mean(au_b), np.mean(au_a), np.median(au_b), np.median(au_a)))
    out = {"schema": 1, "catalogue_version": RR.load_catalogue(args.catalogue).get("version"),
           "settings": {"prior_strength": PRIOR, "false_positive_rate_floor": FPR_FLOOR, "sensitivity_cap": SENS_CAP, "folds": FOLDS, "auroc_tolerance": AUROC_TOL,
                        "log_loss_tolerance": LOGLOSS_TOL, "real_per_false_likely": REAL_PER_FALSE, "max_probability": RR.MAX_PROBABILITY},
           "beataml": {"specimens": len({r["sid"] for r in T}), "donors": len({r["donor"] for r in T}), "categories_evaluated": len(way), "categories_with_reads": len(used),
                       "expression_only": words(p_before, y), "reads_every_category": words(p_every, y), "reads_where_they_help": words(p_ship, y),
                       "auroc_mean": {"before": round(float(np.mean(au_b)), 4), "after": round(float(np.mean(au_a)), 4)},
                       "auroc_median": {"before": round(float(np.median(au_b)), 4), "after": round(float(np.median(au_a)), 4)},
                       "reliability_before": reliability(p_before, y), "reliability_after": reliability(p_ship, y)},
           "by_source": {}, "categories": record}
    out["findings_by_source"] = {}
    for src in sorted({r["source"] for r in T}):
        m = np.array([r["source"] == src for r in T])
        out["by_source"][src] = {"before": words(p_before[m], y[m]), "after": words(p_ship[m], y[m])}
        rs = [r for r in T if r["source"] == src]
        cov = [r for r in rs if r["status"] != "low_coverage"]
        out["findings_by_source"][src] = {"carriers": sum(r["y"] for r in cov), "found": sum(1 for r in cov if r["y"] and r["status"] == "positive"),
                                          "non_carriers": sum(1 for r in cov if not r["y"]), "false_findings": sum(1 for r in cov if not r["y"] and r["status"] == "positive"),
                                          "low_coverage_rows": len(rs) - len(cov)}
    # the final ratios: every row, the categories the reads help
    final = rates_from([(r["cat"], r["source"], r["y"], r["status"]) for r in T])
    rates = {}
    for c in sorted(used):
        sens, fpr, n1, n0 = final[c]
        lp, ln = lr_pair(sens, fpr)
        rates[c] = {"source": record[c]["source"], "lr_positive": round(lp, 3), "lr_negative": round(ln if used[c] == "both" else 1.0, 4),
                    "negative_findings": "used" if used[c] == "both" else "not used", "sensitivity": round(sens, 4), "false_positive_rate": round(fpr, 5),
                    "carriers": int(n1), "non_carriers": int(n0)}
        for key, src in (("auroc_expression_only", record[c]["expression_only"]["auroc"]), ("auroc_with_reads", record[c][used[c]]["auroc"])):
            if src is not None:
                rates[c][key] = round(src, 3)
    withheld = {c: "; ".join("%s: %s" % (w, record[c]["why"][w]) for w in ("both", "positive")) for c in way if way[c] == "none"}
    if args.tcga_evidence and args.tcga_truth:
        ext = tcga_external(args, rates, way)
        out["tcga"] = ext
        if ext:
            print()
            print(line("TCGA-LAML expression only", ext["before"]))
            print(line("TCGA-LAML reads (positive)", ext["after_positive_only"]))
            print("TCGA-LAML: %d cases, reads found %d of the %d carriers, %d false findings among %d non-carriers" % (
                ext["cases"], ext["read_found"], ext["before"]["carriers"], ext["read_false_alarm"], ext["before"]["non_carriers"]))
    out["files"] = {}
    if args.out_rates:
        doc = {"schema": 1, "catalogue_version": out["catalogue_version"], "settings": out["settings"],
               "how": "Each ratio is (share of carriers with the finding) / (share of non-carriers with it), from the BeatAML specimens with an RNA BAM, shrunk toward the pooled "
                      "rate of the same kind of evidence (scripts/rna_reads/fit_rates.py). A positive finding multiplies the odds by lr_positive; a covered position with no "
                      "finding multiplies them by lr_negative on the validated profile only (1.0 where negative findings were not helpful in cross-validation).",
               "categories": rates, "withheld": withheld}
        with open(args.out_rates, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(doc, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("wrote", args.out_rates)
        out["files"]["pipeline/rna_reads_rates.json"] = sha256_text(args.out_rates)
    cat_path = args.catalogue or RR.CATALOGUE_PATH
    out["files"]["pipeline/rna_reads_catalogue.json"] = sha256_text(cat_path)
    out["generated"] = time.strftime("%Y-%m-%d")
    out["withheld"] = withheld
    if args.out_evidence:
        with open(args.out_evidence, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(out, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("wrote", args.out_evidence)


if __name__ == "__main__":
    main()
