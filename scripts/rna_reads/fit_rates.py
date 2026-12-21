"""Fit the likelihood ratios that fold RNA-read evidence into the mutation likelihoods, and measure what the reads add.

Inputs (built elsewhere in this folder or in scripts/accuracy_audit):
  * the evidence table of the BeatAML specimens that have a BAM (collect_evidence.py: one row per specimen and category, the status and the
    read counts the app's own extractor gave: positive / negative / low_coverage);
  * the expression model's out-of-fold scores for the same specimens (scripts/accuracy_audit/data: ba.npz, oof_shipped.npz,
    shipped_model.json), the labels they are scored against (the exome calls behind the BeatAML training labels), and the donors.

What it does:
  1. Expression-only likelihood for every specimen and category, out of fold (Platt refitted inside donor-grouped folds); a category the
     model abstains on starts from its training prevalence. The reads refine the rating of the others; a category the model abstains on (CBL, SMC1A) is rated by
     the reads alone, from that prevalence, when at least MIN_CARRIERS carriers were measured (v0.2.10): its likelihood is shown as at most READS_ONLY_CEILING
     (a choice, not a fit: its ratios rest on a handful of carriers), and its rows do not make the pooled shares the other categories are shrunk toward, so no
     other category's ratios move because of it.
  2. Every finding is put in one of three states: a strong positive (at least GRADE_ALT reads show the change and they are at least GRADE_VAF
     of the reads at the site), a weak positive (any other), or negative (the site was covered and shows nothing). Cross-fitted likelihood
     ratios per category and state (donor-grouped 5 folds, shrunk toward the pooled rate of the same kind of evidence), applied as in the app
     (`rna_reads.combine_probability`), and scored: carriers and non-carriers per word (likely / possible / unlikely), AUROC, log-loss, how
     many real mutations each word holds and the answer-always-no baseline. Reads are used in every category that has a measured ratio (the model's rating
     refined, or the reads alone); no category is chosen or dropped by looking at its cross-validated score, so the figures carry no selection optimism.
     A category that has the missense scan (a missense or in-frame change in the coding sequence of the gene, `ms_*` columns of the evidence table) has six
     joint states instead of three: no finding (N), a weak or strong truncating / hotspot finding (Tw, Ts), a missense finding only (M), or both (TwM, TsM),
     each with its own cross-fitted ratio, shrunk toward the pooled ratio of the same state over all categories that have the scan. A missense finding at the place
     of the category's own finding (`rna_reads.same_event`: the same chromosome, within one codon) is that finding seen twice, and leaves the state at Tw / Ts. A
     likelihood the scan alone raises (state M) is shown as at most MISSENSE_CEILING, which is below the line the word "likely" starts at and below the 40% at which
     the therapy suggestions start.
  3. How much the choice of grade thresholds, of the donor folds, of grading and of the missense scan moves those figures.
  4. An outside test: the BeatAML ratios applied, positive findings only, to the TCGA-LAML hotspot read evidence.
  5. The final ratios, fitted on every row, written to `pipeline/rna_reads_rates.json`.

usage: python fit_rates.py --evidence out/beataml_evidence.tsv.gz --data <accuracy_audit data folder> --out-rates ../../pipeline/rna_reads_rates.json
           --out-evidence ../../deliverables/rna_reads_evidence.json [--tcga-evidence out/tcga_evidence.tsv.gz --tcga-truth data/tcga_truth.tsv]
"""
import argparse
import collections
import csv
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
sys.path.insert(0, HERE)
import build_catalogue as BC  # noqa: E402     (PUBLIC_MIN_PATIENTS: one definition for the catalogue and the fit)

PRIOR = 6.0            # pseudo-carriers / pseudo-non-carriers pulling a category's rates toward the pooled rate of its kind of evidence
FPR_FLOOR = 0.003      # a category is never trusted to have fewer false findings than 3 in 1,000 non-carriers (caps the positive ratio)
SENS_CAP = 0.97        # ... nor to find more than 97 in 100 carriers (floors the negative ratio)
FOLDS = 5
SEEDS = (0, 1, 2, 3, 4)  # donor-fold seeds: seed 0 gives the reported figures, the others show how much the folds move them
ABSTAIN_BELOW = 0.65   # the model's own rule: a category with a cross-validated AUROC below this is not rated
MIN_CARRIERS = 3       # a category with fewer carriers among the specimens measured gets no ratios
LIKELY, POSSIBLE = 0.5, 0.2
STATES = ("strong", "weak", "negative")
STATES6 = RR.MISSENSE_STATES
MISSENSE_CEILING = 0.39  # a missense or in-frame change alone: at most 39%, under the 40% where the therapy suggestions start (amlmm/therapy.py MIN_THERAPY_CAL_PROB) and the 50% of "likely"; not fitted

# The grade of a positive finding. Compared on BeatAML (`grade_sensitivity` in the record): 5 reads and 10%, 10 and 15%, 10 and 25%, 15 and 20%,
# 20 and 20% move the count of real mutations rated likely by about 2% at most and the log-loss by under 0.001; 10 reads and 15% has the lowest log-loss.
GRADE_ALT = 10         # a finding is strong when at least this many reads show the change ...
GRADE_VAF = 0.15       # ... and they are at least this share of the reads at the site
ITD_GRADE_VAF = 0.02   # FLT3 tandem duplication: the share is of all reads over the juxtamembrane region, and about 6% in a carrier
GRADE_PAIRS = ((GRADE_ALT, GRADE_VAF), (5, 0.10), (10, 0.25), (15, 0.20), (20, 0.20))
CEILINGS = (0.30, MISSENSE_CEILING, 0.45, 0.49, 0.65, RR.MAX_PROBABILITY)    # what the ceiling for a missense change alone does to the counts (a choice, not a fit)


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def logit(p):
    p = np.clip(p, 1e-4, 1 - 1e-4)
    return np.log(p / (1 - p))


# ---- the evidence table ---------------------------------------------------------------------------------------------------------
def scan_entry(p, ix):
    """The missense-scan entry of a row of the evidence table ({"status", "alt_reads", "depth", "vaf", "kind", "site"}), None for a category that has no scan."""
    if "ms_status" not in ix or ix["ms_status"] >= len(p) or not p[ix["ms_status"]]:
        return None
    cell = lambda k: p[ix[k]] if k in ix and ix[k] < len(p) else ""
    return {"status": p[ix["ms_status"]], "alt_reads": int(float(cell("ms_alt_reads") or 0)), "depth": int(float(cell("ms_depth"))) if cell("ms_depth") else None,
            "vaf": float(cell("ms_vaf") or 0.0), "kind": cell("ms_kind") or None, "site": cell("ms_site") or None}


def read_evidence(path):
    """{(specimen, category): (source, status, site, alt_reads, vaf, missense scan entry or None)} from a collect_evidence.py table (a category appears once per
    specimen)."""
    out = {}
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            key = (p[ix["specimen"]], p[ix["category"]])
            new = (p[ix["source"]], p[ix["status"]], p[ix["site"]] if "site" in ix and ix["site"] < len(p) else "",
                   int(float(p[ix["alt_reads"]] or 0)), float(p[ix["vaf"]] or 0.0), scan_entry(p, ix))
            if key not in out or (new[1] == "positive" and out[key][1] != "positive"):
                out[key] = new
    return out


def public_support(path=os.path.join(HERE, "data", "public_alleles.tsv")):
    """{'chr:pos ref>alt' (hg38): patients} of the substitutions that patients of the public AML cohorts (not BeatAML) carry (provenance/build_public_alleles.py)."""
    out = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["kind"] == "snv":
                    out["%s:%s %s>%s" % (r["chrom_hg38"], r["pos_hg38"], r["ref_hg38"], r["alt_hg38"])] = int(r["patients"])
    return out


def singleton_sites(path=os.path.join(HERE, "data", "hotspot_sites.tsv"), public_path=os.path.join(HERE, "data", "public_alleles.tsv")):
    """The hotspot sites ('chr:pos ref>alt', hg38) that exactly one BeatAML donor carries and that fewer than BC.PUBLIC_MIN_PATIENTS patients of the public AML cohorts
    share. The catalogue was read off the BeatAML exome table, so a carrier of such a site is found only because the catalogue was built from them: leave that donor out
    and the site is not there. For a fair measure of how many carriers the reads find, such a finding counts as no finding. A site that public patients also carry would
    be in the catalogue without that donor (build_catalogue.py adds such alleles whether or not BeatAML has them), so it is not hidden. The column `donors` must count
    donors, not RNA specimens (a donor with two specimens is still one donor): the table has a `specimens` column beside it when it was built that way
    (provenance/build_hotspot_sites.py)."""
    public = public_support(public_path)
    out = set()
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(head)}
        if "specimens" not in ix:
            raise SystemExit("%s counts specimens in its `donors` column; build it with provenance/build_hotspot_sites.py, which counts donors" % path)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if int(p[ix["donors"]]) == 1:
                label = "%s:%s %s>%s" % (p[ix["chrom_hg38"]], p[ix["pos_hg38"]], p[ix["ref_hg38"]], p[ix["alt_hg38"]])
                if public.get(label, 0) < BC.PUBLIC_MIN_PATIENTS:
                    out.add(label)
    return out


# ---- the expression-only likelihood, out of fold ----------------------------------------------------------------------------------
def nested_platt(score, y, groups, fallback, seed=0):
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


def hidden_by_singleton(source, status, carrier, site, singletons):
    """True when a finding counts as no finding in the cross-validation: a positive hotspot finding of a real carrier at a site that only one donor carries
    (`singleton_sites`). A false finding of a non-carrier at such a site, and a finding of any other source, stay."""
    return source == "hotspot" and status == "positive" and bool(carrier) and site in singletons


def caller_models(data_dir):
    """The caller's shipped models (`shipped_model.json`), each with the number of its training patients that carry the category and the number of patients, counted in
    donors (`donors_pos`, `donors_total`): the training cohort has 615 specimens of 566 donors, and a new patient is one donor."""
    ba = np.load(os.path.join(data_dir, "ba.npz"), allow_pickle=True)
    subjects = np.array([str(s) for s in ba["subjects"]])
    oof = np.load(os.path.join(data_dir, "oof_shipped.npz"), allow_pickle=True)
    with open(os.path.join(data_dir, "shipped_model.json")) as fh:
        models = json.load(fh)["models"]
    for c, m in models.items():
        if c + "__oof" in oof.files:
            donor, y = subjects[oof[c + "__idx"]], oof[c + "__y"]
            m["donors_total"], m["donors_pos"] = len(set(donor)), len(set(donor[y == 1]))
    return models


def carrier_rate(m):
    """The share of the caller's training patients that carry a category, counted in donors (CBL: 13 carrier specimens are 10 of 566 donors, 1.77%; as specimens it was 13 of
    615, 2.11%). `m` is a record of `caller_models`. This is what the likelihood of a category the reads rate alone starts from, and the likelihood of any category the model abstains on."""
    return m["donors_pos"] / float(m["donors_total"])


def expression_table(data_dir, evidence):
    """One row per (category, specimen) of the BeatAML specimens that have a BAM and an out-of-fold expression score. Returns (rows, missing, skipped, models):
    rows - the categories that have read evidence: category, specimen, donor, p_expression, label, source, status, abstained, alt_reads, vaf, missense scan entry, site;
    missing - the categories the model rates that have no read source (same layout, status 'none'), only to say what the whole panel looks like;
    skipped - categories with read evidence but no expression model."""
    ba = np.load(os.path.join(data_dir, "ba.npz"), allow_pickle=True)
    samples = [str(s) for s in ba["samples"]]
    subjects = [str(s) for s in ba["subjects"]]
    subj_of = dict(zip(samples, subjects))
    oof = np.load(os.path.join(data_dir, "oof_shipped.npz"), allow_pickle=True)
    models = caller_models(data_dir)
    with_reads = {c for (_s, c) in evidence}
    bam_specimens = {s for (s, _c) in evidence}
    rows, missing, skipped = [], [], []
    unique_sites = singleton_sites()
    for c in sorted(models):
        if c + "__oof" not in oof.files:
            if c in with_reads:
                skipped.append(c)
            continue
        m = models[c]
        o, y, idx = oof[c + "__oof"], oof[c + "__y"], oof[c + "__idx"]
        ok = ~np.isnan(o)
        o, y, idx = o[ok], y[ok].astype(int), idx[ok]
        prevalence = carrier_rate(m)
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
            if c not in with_reads:
                if sid in bam_specimens:
                    missing.append((c, sid, subj_of[sid], float(pi), int(yi), "none", "none", abstained, 0, 0.0, None, None))
                continue
            ev = evidence.get((sid, c))
            if ev is not None:
                status = ev[1]
                if hidden_by_singleton(ev[0], status, yi, ev[2], unique_sites):
                    status = "negative"                       # the catalogue holds this site only because this donor carries it
                rows.append((c, sid, subj_of[sid], float(pi), int(yi), ev[0], status, abstained, ev[3], ev[4], ev[5], ev[2]))
    return rows, missing, skipped, models


# ---- grades and likelihood ratios ------------------------------------------------------------------------------------------------------
def grade_rule(alt=GRADE_ALT, vaf=GRADE_VAF, itd_vaf=ITD_GRADE_VAF):
    return {"alt": alt, "vaf": vaf, "itd_vaf": itd_vaf if vaf > 0 else 0.0}


def thresholds(source, g):
    return g["alt"], (g["itd_vaf"] if source == "itd" else g["vaf"])


def state_of(source, status, alt, vaf, g):
    if status == "positive":
        a, v = thresholds(source, g)
        return "strong" if (alt >= a and vaf >= v) else "weak"
    return "negative" if status == "negative" else "low"


def state6_of(r, g):
    """The joint state of a category that has the missense scan (N, Tw, Ts, M, TwM, TsM), None for another category or a row the scan could not judge. A missense
    finding at the place of the category's own finding is that finding seen twice (`rna_reads.same_event`) and leaves the state at Tw / Ts, as in the app."""
    ms = r.get("ms")
    if ms is None or ms["status"] == "low_coverage" or r["status"] == "low_coverage":
        return None
    t = ""
    if r["status"] == "positive":
        t = "Ts" if state_of(r["source"], r["status"], r["alt"], r["vaf"], g) == "strong" else "Tw"
    if ms["status"] == "positive":
        if t and RR.same_event(r.get("site"), ms.get("site")):
            return t
        return t + "M" if t else "M"
    return t or "N"


def set_states(T, g):
    for r in T:
        r["state"] = state_of(r["source"], r["status"], r["alt"], r["vaf"], g)
        r["state6"] = state6_of(r, g)


def rates_from(rows, prior=PRIOR, pooled=None):
    """{category: ({state: share of carriers}, {state: share of non-carriers}, carriers, non_carriers)} with every share shrunk toward the pooled
    share of the same source of evidence. `rows` are (category, source, label, state); a low-coverage row says nothing and is left out.
    `pooled` is the set of categories whose rows also make the pool (None: all of them): a category outside it is shrunk toward the pool of the others
    and adds nothing to it, so the ratios of the others do not move because of it (the categories the reads rate alone, `READS_ONLY`)."""
    per = collections.defaultdict(lambda: [collections.Counter(), collections.Counter()])
    pool = collections.defaultdict(lambda: [collections.Counter(), collections.Counter()])
    src_of = {}
    for c, src, y, st in rows:
        if st == "low":
            continue
        src_of[c] = src
        per[c][0 if y else 1][st] += 1
        if pooled is None or c in pooled:
            pool[src][0 if y else 1][st] += 1
    out = {}
    for c, (car, non) in per.items():
        pl = pool[src_of[c]]
        pc, pn = {}, {}
        for dist, cnts, k in ((pc, car, 0), (pn, non, 1)):
            n, npool = sum(cnts.values()), sum(pl[k].values())
            for st in STATES:
                pp = (pl[k][st] + 0.5) / (npool + 0.5 * len(STATES))
                dist[st] = (cnts[st] + prior * pp) / (n + prior)
        pos = pc["strong"] + pc["weak"]
        if pos > SENS_CAP:                                   # never trust a category to find more than 97 in 100 carriers
            for st in ("strong", "weak"):
                pc[st] *= SENS_CAP / pos
            pc["negative"] = 1.0 - pc["strong"] - pc["weak"]
        for st in ("strong", "weak"):                        # ... nor to have fewer than 3 false findings in 1,000 non-carriers
            pn[st] = max(pn[st], FPR_FLOOR)
        pn["negative"] = max(1.0 - pn["strong"] - pn["weak"], 1e-6)
        out[c] = (pc, pn, sum(car.values()), sum(non.values()))
    return out


def ratios(pc, pn):
    """The three likelihood ratios of a category. A positive finding never lowers a likelihood (a weak finding that non-carriers show as often as carriers
    gets ratio 1), a negative one never raises it."""
    return {"strong": max(pc["strong"] / pn["strong"], 1.0), "weak": max(pc["weak"] / pn["weak"], 1.0), "negative": min(pc["negative"] / pn["negative"], 1.0)}


def rates6_from(rows, prior=PRIOR, pooled=None):
    """As rates_from, for the six states of the categories that have the missense scan: {category: ({state: share of carriers}, {state: share of non-carriers},
    carriers, non_carriers)}, every share shrunk toward the pooled share of the same state over all those categories (or over `pooled`, as in rates_from).
    `rows` are (category, label, state)."""
    per = collections.defaultdict(lambda: [collections.Counter(), collections.Counter()])
    pool = [collections.Counter(), collections.Counter()]
    for c, y, st in rows:
        if st is None:
            continue
        per[c][0 if y else 1][st] += 1
        if pooled is None or c in pooled:
            pool[0 if y else 1][st] += 1
    out = {}
    for c, (car, non) in per.items():
        pc, pn = {}, {}
        for dist, cnts, k in ((pc, car, 0), (pn, non, 1)):
            n, npool = sum(cnts.values()), sum(pool[k].values())
            for st in STATES6:
                pp = (pool[k][st] + 0.5) / (npool + 0.5 * len(STATES6))
                dist[st] = (cnts[st] + prior * pp) / (n + prior)
        found = 1.0 - pc["N"]
        if found > SENS_CAP:                                 # never trust a category to find more than 97 in 100 carriers
            for st in STATES6[1:]:
                pc[st] *= SENS_CAP / found
            pc["N"] = 1.0 - sum(pc[st] for st in STATES6[1:])
        for st in STATES6[1:]:                               # ... nor to have fewer than 3 false findings in 1,000 non-carriers in a state
            pn[st] = max(pn[st], FPR_FLOOR)
        pn["N"] = max(1.0 - sum(pn[st] for st in STATES6[1:]), 1e-6)
        out[c] = (pc, pn, sum(car.values()), sum(non.values()))
    return out


def ratios6(pc, pn):
    """The six likelihood ratios of a category: a finding never lowers a likelihood, no finding never raises it, and two findings are worth at least as much as
    either one alone (a truncating and a missense finding together at least the stronger of the two). The last rule is needed because the floor on the share of
    non-carriers in a state (FPR_FLOOR) is the same for the rare pair states as for the common single ones, which would put a pair below its parts."""
    lr = {st: (min(pc[st] / pn[st], 1.0) if st == "N" else max(pc[st] / pn[st], 1.0)) for st in STATES6}
    lr["TwM"] = max(lr["TwM"], lr["Tw"], lr["M"])
    lr["TsM"] = max(lr["TsM"], lr["Ts"], lr["M"])
    return lr


def missense_block(lr6, ceiling=None):
    return {"lr": lr6, "ceiling": MISSENSE_CEILING if ceiling is None else ceiling}


def rate_dict(lr, source, g):
    a, v = thresholds(source, g)
    return {"lr_positive_strong": lr["strong"], "lr_positive_weak": lr["weak"], "lr_negative": lr["negative"], "strong_min_alt_reads": a, "strong_min_vaf": v}


def fold_assignment(T, seed):
    donors = np.array(sorted({r["donor"] for r in T}))
    perm = np.random.RandomState(seed).permutation(len(donors))
    fold_of = {d: i % FOLDS for i, d in zip(range(len(donors)), donors[perm])}
    for r in T:
        r["fold"] = fold_of[r["donor"]]


def rated_categories(T):
    """The categories the reads are used for: at least MIN_CARRIERS carriers among the specimens measured, counted in donors (a new patient is one donor, so three specimens
    of one donor are one carrier) and among the carriers whose own evidence is covered (a carrier with low coverage says nothing). Every fold of the cross-validation and the
    final fit (main()) use this one rule."""
    donors = collections.defaultdict(set)
    for r in T:
        if r["y"] and r["status"] != "low_coverage":
            donors[r["cat"]].add(r["donor"])
    return {c for c in {r["cat"] for r in T} if len(donors[c]) >= MIN_CARRIERS}


def rated6_categories(T):
    """The categories that also get six-state ratios: at least MIN_CARRIERS carrier donors that have a result of the missense scan (`state6`, so the states must be set).
    Every fold of the cross-validation and the final fit (main()) use this one rule."""
    donors = collections.defaultdict(set)
    for r in T:
        if r["y"] and r.get("state6") is not None:
            donors[r["cat"]].add(r["donor"])
    return {c for c in donors if len(donors[c]) >= MIN_CARRIERS}


def split_categories(T):
    """Which categories the reads are used for, from a table that has the rows' `cat`, `abstained`, `y`, `donor` and `status`: (expr_used, alone, used, few, abstained).
    expr_used - the expression model rates them and enough carriers were measured: the reads refine its likelihood; alone - the model abstains and enough carriers were
    measured: the reads rate them alone (v0.2.10); few - the model rates them and too few carriers were measured: the reads are not used; used - expr_used and alone."""
    cats = sorted({r["cat"] for r in T})
    abstained = {c for c in cats if next(r["abstained"] for r in T if r["cat"] == c)}
    rated = rated_categories(T)
    few = {c for c in cats if c not in abstained and c not in rated}
    expr_used = [c for c in cats if c not in abstained and c not in few]
    alone = [c for c in cats if c in abstained and c in rated]
    return expr_used, alone, sorted(expr_used + alone), few, abstained


def cross_fit(T, g, seed=0, scan=True, ceiling=None, reads_only=True, alone_ceiling=RR.READS_ONLY_CEILING):
    """Donor-grouped folds: each row's ratios come from rows of other donors only. Sets `rate` (the dict the app reads) on every row of a category that
    the reads are used for, None on the others. With `scan` a category that has the missense scan also gets its six-state ratios (`rate["missense"]`).
    With `reads_only` a category the expression model does not rate (its rows have the category's carrier rate as their likelihood) is rated by the reads
    alone when the final fit has ratios for it (at least MIN_CARRIERS carriers), from its carrier rate (`rate["reads_only"]["prior"]`) up to `alone_ceiling` at most; its rows
    are never part of the pooled shares the other categories are shrunk toward."""
    fold_assignment(T, seed)
    for r in T:
        r["rate"] = None
    pooled = {r["cat"] for r in T if not r["abstained"]}
    rated, rated6 = rated_categories(T), rated6_categories(T)                   # the categories the final fit gives ratios to, and six-state ratios to (main() uses the same two rules)
    fit_rows = [r for r in T if not r["abstained"] or (reads_only and r["cat"] in rated)]
    for f in range(FOLDS):
        rates = rates_from([(r["cat"], r["source"], r["y"], r["state"]) for r in fit_rows if r["fold"] != f], pooled=pooled)
        rates6 = rates6_from([(r["cat"], r["y"], r["state6"]) for r in fit_rows if r["fold"] != f], pooled=pooled) if scan else {}
        for r in T:
            # A category that the final fit rates is rated in every fold, from the training folds' rows only: with fewer than two carriers there its ratios are the pooled
            # ones (the shrinkage), as they are mostly for a category with 3 carriers in the app. Until v0.2.9 a fold with fewer than two training carriers gave no read evidence.
            if r["fold"] == f and (not r["abstained"] or (reads_only and r["cat"] in rated)) and r["cat"] in rates and r["cat"] in rated:
                pc, pn, _n1, _n0 = rates[r["cat"]]
                r["rate"] = rate_dict(ratios(pc, pn), r["source"], g)
                if r["abstained"]:
                    r["rate"]["reads_only"] = {"prior": r["p"], "ceiling": alone_ceiling}
                if r["cat"] in rates6 and r["cat"] in rated6:
                    r["rate"]["missense"] = missense_block(ratios6(*rates6[r["cat"]][:2]), ceiling)


def after(rows, validated=True):
    """Probability after the reads, row by row, with the app's own combination (`rna_reads.combine_probability`) and each row's cross-fitted ratios."""
    out = []
    for r in rows:
        rate = r.get("rate")
        if rate is None:                                   # no ratios: the likelihood stays what it was (for a category the model does not rate, its carrier rate)
            out.append(r["p"])
            continue
        entry = {"status": r["status"], "alt_reads": r["alt"], "vaf": r["vaf"], "site": r.get("site")}      # with the site: one change that the category's own finding and the scan both report counts once, as in the app
        p, _llr = RR.combine_probability(r["p"], entry, rate, validated, r.get("ms"))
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


def reliability(p, y, edges=(0.0, 0.05, 0.2, 0.5, 0.8, 0.95, 1.01)):
    out = []
    p, y = np.asarray(p), np.asarray(y)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p >= lo) & (p < hi)
        out.append({"from": lo, "to": min(hi, 1.0), "rows": int(m.sum()), "mean_predicted": round(float(p[m].mean()), 4) if m.any() else None,
                    "share_mutated": round(float(y[m].mean()), 4) if m.any() else None})
    return out


def headline(w):
    return {"likely_real": w["likely"]["mutated"], "likely_rows": w["likely"]["rows"], "unlikely_real": w["unlikely"]["mutated"], "false_likely": w["false_likely"],
            "log_loss": w["log_loss"]}


# ---- what the scan adds, with its uncertainty ----------------------------------------------------------------------------------------
SEED_STUDY = 30        # donor-fold seeds for the comparison of the scan with no scan (the five reported seeds are the first five)
RESAMPLES = 2000       # donor-bootstrap resamples: whole donors are drawn with replacement, so the rows of a donor stay together
EFFECT_METRICS = ("likely_real", "unlikely_real", "false_likely", "log_loss", "catch_likely", "precision_likely", "miss_unlikely")


def donor_matrix(T, p, y):
    """One row per donor, the sums that the headline figures are made of: real mutations rated likely, rows rated likely, real mutations rated unlikely, rows rated
    unlikely, non-mutated rows rated likely, log-loss terms, rows, real mutations."""
    donors = sorted({r["donor"] for r in T})
    at = {d: i for i, d in enumerate(donors)}
    idx = np.array([at[r["donor"]] for r in T])
    p, y = np.asarray(p, float), np.asarray(y)
    pc = np.clip(p, 1e-4, 1 - 1e-4)
    likely, unlikely = p >= LIKELY, p < POSSIBLE
    cols = (likely & (y == 1), likely, unlikely & (y == 1), unlikely, likely & (y == 0), -(y * np.log(pc) + (1 - y) * np.log(1 - pc)), np.ones(len(y)), y == 1)
    A = np.zeros((len(donors), len(cols)))
    for k, c in enumerate(cols):
        np.add.at(A[:, k], idx, np.asarray(c, float))
    return A


def effect_metrics(S):
    """The headline figures from sums over donors (the last axis has the 8 columns of `donor_matrix`)."""
    lr, lrows, ur, _urows, fl, ll, rows, car = [S[..., k] for k in range(8)]
    return {"likely_real": lr, "unlikely_real": ur, "false_likely": fl, "log_loss": ll / rows, "catch_likely": lr / car, "precision_likely": lr / np.maximum(lrows, 1),
            "miss_unlikely": ur / car}


def scan_effect(T, y, p_scan, p_none, seeds=SEED_STUDY, resamples=RESAMPLES, without=None, names=("scan", "no_scan")):
    """What the missense scan changes, seed 0 of the donor folds: each figure with and without it, the difference, and the 95% range of each over donor-bootstrap
    resamples (the same resamples for both, so a difference has its own range); then the same differences over `seeds` donor-fold seeds. Leaves the rows with the
    ratios of the last seed run: the caller runs the reported fit again. The same study of any other change: `without` are the arguments of `run_cv` that leave it
    out (the scan: scan=False), `names` the keys of the two sides in the result."""
    without = {"scan": False} if without is None else without
    A = {names[0]: donor_matrix(T, p_scan, y), names[1]: donor_matrix(T, p_none, y)}
    n = A[names[0]].shape[0]
    idx = np.random.RandomState(0).randint(0, n, size=(resamples, n))
    point = {k: effect_metrics(a.sum(axis=0)) for k, a in A.items()}
    boot = {k: effect_metrics(a[idx].sum(axis=1)) for k, a in A.items()}
    ci = lambda v: [round(float(x), 5) for x in np.percentile(v, [2.5, 97.5])]
    out = {"donors": int(n), "resamples": int(resamples), "bootstrap_seed": 0}
    for k in A:
        out[k] = {m: {"value": round(float(point[k][m]), 5), "ci95": ci(boot[k][m])} for m in EFFECT_METRICS}
    out["difference"] = {m: {"value": round(float(point[names[0]][m] - point[names[1]][m]), 5), "ci95": ci(boot[names[0]][m] - boot[names[1]][m])} for m in EFFECT_METRICS}
    diffs = {m: [] for m in ("likely_real", "unlikely_real", "false_likely", "log_loss")}
    for s in range(seeds):
        a, b = headline(words(run_cv(T, GRADE, s), y)), headline(words(run_cv(T, GRADE, s, **without), y))
        for m in diffs:
            diffs[m].append(a[m] - b[m])
    out["seeds"] = {"count": int(seeds), "difference": {m: {"mean": round(float(np.mean(v)), 5), "min": round(float(np.min(v)), 5), "max": round(float(np.max(v)), 5),
                                                          "seeds_below_zero": int(sum(1 for x in v if x < 0)), "seeds_above_zero": int(sum(1 for x in v if x > 0))} for m, v in diffs.items()}}
    return out


def auroc_direction(record):
    """For the categories that have the scan and an AUROC with and without it: higher, lower or the same (to 4 decimals) with the scan."""
    out = {"higher": [], "lower": [], "equal": []}
    for c, rec in sorted(record.items()):
        if not rec.get("missense_scan") or not rec["reads_used"]:
            continue
        a, b = rec["reads_without_scan"]["auroc"], rec["reads"]["auroc"]
        if a is None or b is None:
            continue
        a, b = round(a, 4), round(b, 4)
        out["higher" if b > a else "lower" if b < a else "equal"].append([c, a, b])
    out["categories"] = sum(len(v) for v in out.values())
    return out


# ---- TCGA-LAML: BeatAML ratios, positive findings only ---------------------------------------------------------------------------------
def tcga_rows(args):
    """Hotspot categories of TCGA-LAML (TopHat, hg19, 50 bp): the expression likelihood the app shows (the shipped model's TCGA scores through
    the app's calibration step), the read status and counts, and the truth = the exome calls (cBioPortal labels plus the GDC MAFs)."""
    import importlib.util
    D = args.data
    spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(ROOT, "pipeline", "amlmm", "calibration_utils.py"))
    CU = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(CU)
    CAL = CU.load_calibration_json(os.path.join(ROOT, "desktop", "engine", "calibration.json"))
    MOD = caller_models(D)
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
                p0 = carrier_rate(MOD[c])
            rows.append({"cat": c, "case": case, "p": float(p0), "y": int(max(int(ty), 1 if c in gdc.get(case, ()) else 0)), "source": e[0], "status": e[1],
                         "alt": e[3], "vaf": e[4], "abstained": weak, "rate": None})
    return rows


def tcga_external(args, rates):
    rows = tcga_rows(args)
    rows = [r for r in rows if r["cat"] in rates]
    if not rows:
        return None
    for r in rows:
        r["rate"] = rates[r["cat"]]
    y = np.array([r["y"] for r in rows])
    p_before = np.array([r["p"] for r in rows])
    p_after = after(rows, validated=False)                 # a profile the ratios were not measured on: positive findings only
    by_cat = {}
    for c in sorted({r["cat"] for r in rows}):
        m = np.array([r["cat"] == c for r in rows])
        by_cat[c] = {"before": words(p_before[m], y[m]), "after": words(p_after[m], y[m])}
    grades = {}
    for gr in ("strong", "weak"):
        sel = [r for r in rows if r["status"] == "positive" and state_of(r["source"], r["status"], r["alt"], r["vaf"], GRADE) == gr]
        grades[gr] = {"real": sum(r["y"] for r in sel), "not_mutated": sum(1 - r["y"] for r in sel)}
    return {"cases": len({r["case"] for r in rows}), "rows": len(rows), "before": words(p_before, y), "after_positive_only": words(p_after, y),
            "reliability_before": reliability(p_before, y), "reliability_after": reliability(p_after, y),
            "read_found": int(sum(1 for r in rows if r["status"] == "positive" and r["y"] == 1)),
            "read_false_alarm": int(sum(1 for r in rows if r["status"] == "positive" and r["y"] == 0)),
            "findings_by_grade": grades, "by_category": by_cat}


# ---- main ---------------------------------------------------------------------------------------------------------------------------------
GRADE = grade_rule()


def sha256_text(path):
    """SHA-256 of a text file with Windows line ends read as Unix ones, so a checkout on any system gives the same value."""
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def line(name, w):
    return "%-34s likely %4d rated, %4d real (catch %.0f%%, precision %.0f%%) | possible %4d, %3d real | unlikely %5d rated, %4d real (%.0f%% of carriers) | false likely %d | accuracy %.1f%% (always-no %.1f%%) | log-loss %.4f" % (
        name, w["likely"]["rows"], w["likely"]["mutated"], 100 * w["catch_likely"], 100 * (w["precision_likely"] or 0), w["possible"]["rows"], w["possible"]["mutated"],
        w["unlikely"]["rows"], w["unlikely"]["mutated"], 100 * w["miss_unlikely"], w["false_likely"], 100 * w["accuracy_at_50"], 100 * w["always_no_accuracy"], w["log_loss"])


def run_cv(T, g, seed=0, scan=True, ceiling=None, reads_only=True, alone_ceiling=RR.READS_ONLY_CEILING):
    set_states(T, g)
    cross_fit(T, g, seed, scan, ceiling, reads_only, alone_ceiling)
    return after(T)


# ---- how far the reads-alone result depends on the carrier rate it starts from, and how wide the AUROC of its categories is -------------------------------
def start_for_fold(rows, fold, m):
    """The carrier rate of the caller's training cohort, counted in donors, with the held-out fold's own donors taken out of it: (carrier donors - carrier donors in the fold) /
    (donors - donors in the fold). `rows` are the rows of one category, `m` the caller's record of it (`caller_models`). The rate the app starts from is the whole cohort's,
    which is right for a new patient; for a held-out row it holds that row's own label."""
    held = [r for r in rows if r["fold"] == fold]
    return (m["donors_pos"] - len({r["donor"] for r in held if r["y"]})) / float(m["donors_total"] - len({r["donor"] for r in held}))


# Other starts than the caller's carrier rate, for the question how far the gain depends on it: half the rate, twice it, and one constant for every category.
START_VARIANTS = (("half", "half the carrier rate", lambda rate: 0.5 * rate), ("double", "twice the carrier rate", lambda rate: 2.0 * rate),
                  ("constant_1_percent", "1% for every category", lambda rate: 0.01), ("constant_3_percent", "3% for every category", lambda rate: 0.03))
DIFFERENCE_METRICS = ("likely_real", "unlikely_real", "false_likely", "log_loss")


def difference_of(per_seed, seeds):
    """Rated minus not rated for each measure over the seeds: the mean, the lowest and the highest, and in how many seeds it is below and above zero."""
    diffs = {m: [per_seed[str(s)]["rated"][m] - per_seed[str(s)]["not_rated"][m] for s in seeds] for m in DIFFERENCE_METRICS}
    return {m: {"mean": round(float(np.mean(v)), 5), "min": round(float(np.min(v)), 5), "max": round(float(np.max(v)), 5),
                "seeds_below_zero": int(sum(1 for x in v if x < 0)), "seeds_above_zero": int(sum(1 for x in v if x > 0))} for m, v in diffs.items()}


def start_sensitivity(T, y, models, alone, seeds):
    """The reads-alone effect (rated minus not rated) when the carrier rate the likelihood starts from is the caller's whole training cohort's, as shipped (it holds the
    held-out fold's own carriers), and when each held-out fold's specimens are first taken out of it (`start_for_fold`), over `seeds` donor-fold seeds. Both sides of a
    comparison start from the same rate. `other_starts` repeats the study from the other starts of `START_VARIANTS`. Puts every row's start back; leaves the rows with the folds
    and ratios of the last run, as `scan_effect` does."""
    saved = [r["p"] for r in T]
    rows_of = {c: [r for r in T if r["cat"] == c] for c in alone}

    def one(seed, rated, fold_left_out):
        set_states(T, GRADE)
        cross_fit(T, GRADE, seed, reads_only=rated)
        if fold_left_out:
            for c in alone:
                for f in range(FOLDS):
                    start = start_for_fold(rows_of[c], f, models[c])
                    for r in rows_of[c]:
                        if r["fold"] == f:
                            r["p"] = start
        return headline(words(after(T), y))

    out = {"seeds": [int(s) for s in seeds], "categories": list(alone),
           "carrier_rate": {c: {"rate": round(carrier_rate(models[c]), 5), "donors_positive": int(models[c]["donors_pos"]), "donors": int(models[c]["donors_total"]),
                                "specimens_positive": int(models[c]["n_pos"]), "specimens": int(models[c]["n_total"])} for c in alone}}
    for name, left_out in (("training_cohort", False), ("fold_left_out", True)):
        per_seed = {str(s): {"rated": one(s, True, left_out), "not_rated": one(s, False, left_out)} for s in seeds}
        out[name] = {"per_seed": per_seed, "difference": difference_of(per_seed, seeds)}
    out["other_starts"] = {}
    for name, what, start_of in START_VARIANTS:
        for c in alone:
            for r in rows_of[c]:
                r["p"] = start_of(carrier_rate(models[c]))
        per_seed = {str(s): {"rated": one(s, True, False), "not_rated": one(s, False, False)} for s in seeds}
        out["other_starts"][name] = {"start": what, "difference": difference_of(per_seed, seeds)}
    for r, p in zip(T, saved):
        r["p"] = p
    return out


def possible_by_seed(T, y, alone, seeds=SEED_STUDY):
    """For each category the reads rate alone, over `seeds` donor-fold seeds: how many of its rows are rated possible (from the 20% line up; the ceiling keeps them under likely) that are
    real mutations and how many that are not, with the mean, lowest and highest, and the same sums over the categories together. Without the reads every row of these categories is
    rated unlikely, so the real mutations counted here are the ones the reads move out of it. Leaves the rows with the ratios of the last seed run."""
    y = np.asarray(y)
    rows_of = {c: [i for i, r in enumerate(T) if r["cat"] == c] for c in alone}
    per = {c: {"real": [], "not_mutated": []} for c in alone}
    for s in range(seeds):
        p = np.asarray(run_cv(T, GRADE, s), float)
        for c, ix in rows_of.items():
            hit = p[ix] >= POSSIBLE
            per[c]["real"].append(int((hit & (y[ix] == 1)).sum()))
            per[c]["not_mutated"].append(int((hit & (y[ix] == 0)).sum()))
    summary = lambda v: {"mean": round(float(np.mean(v)), 2), "min": int(np.min(v)), "max": int(np.max(v))}
    both = {k: [sum(per[c][k][s] for c in per) for s in range(seeds)] for k in ("real", "not_mutated")}
    return {"seeds": int(seeds),
            "categories": {c: {k: dict(summary(v[k]), per_seed=v[k]) for k in v} for c, v in per.items()},
            "both": {k: dict(summary(v), per_seed=v) for k, v in both.items()}}


def alone_facts(T, p, alone):
    """What stands behind the likelihoods of the categories the reads rate alone, without any specimen or patient identifier (the documents quote it): the carriers in each state of the six
    (specimens and donors), the changes the scan finds in carriers (in how many specimens and donors), every finding of a non-carrier (what the reads show there, and so what counts as a false
    alarm) and the carriers' likelihoods in the headline run (`p`, seed 0). The states of the rows (`state6`) must be set."""
    p = np.asarray(p, float)
    change = lambda site: site.split(" ", 1)[1] if site and " " in site else site                 # the coordinate is left out: "T>C missense Y371H"
    found_by_scan = lambda r: r["ms"] if r["ms"] and r["ms"].get("status") == "positive" else None
    out = {}
    for c in alone:
        rows = [(i, r) for i, r in enumerate(T) if r["cat"] == c]
        carriers = [(i, r) for i, r in rows if r["y"]]
        states, found = {}, {}
        for _, r in carriers:
            s = states.setdefault(str(r["state6"]), {"specimens": 0, "donors": set()})
            s["specimens"] += 1
            s["donors"].add(r["donor"])
            ms = found_by_scan(r)
            if ms:
                f = found.setdefault(change(ms["site"]), {"specimens": 0, "donors": set()})
                f["specimens"] += 1
                f["donors"].add(r["donor"])
        own = [r for _, r in carriers if r["status"] == "positive"]
        non = []
        for _, r in rows:
            if r["y"]:
                continue
            if r["status"] == "positive":
                non.append({"found_by": "own", "change": change(r["site"]), "alt_reads": r["alt"], "depth": None, "vaf": round(float(r["vaf"]), 2)})
            ms = found_by_scan(r)
            if ms:
                non.append({"found_by": "scan", "change": change(ms["site"]), "alt_reads": ms.get("alt_reads"), "depth": ms.get("depth"), "vaf": round(float(ms.get("vaf") or 0.0), 2)})
        out[c] = {"carriers": {"specimens": len(carriers), "donors": len({r["donor"] for _, r in carriers})},
                  "carrier_states": {k: {"specimens": v["specimens"], "donors": len(v["donors"])} for k, v in sorted(states.items())},
                  "carrier_scan_findings": [dict(change=k, specimens=v["specimens"], donors=len(v["donors"])) for k, v in sorted(found.items(), key=lambda kv: (-kv[1]["specimens"], kv[0]))],
                  "carriers_with_own_finding": {"specimens": len(own), "donors": len({r["donor"] for r in own})},
                  "non_carrier_findings": sorted(non, key=lambda f: (f["found_by"], f["change"], f["vaf"])),
                  "carrier_likelihoods_seed_0": sorted(round(float(p[i]), 3) for i, _ in carriers)}
    return out


def alone_auroc_ranges(T, p, alone, resamples=RESAMPLES):
    """The AUROC of each category the reads rate alone, with its 95% range over donor-bootstrap resamples (whole donors drawn with replacement, the draws of the headline study).
    A draw with no carrier or no non-carrier has no AUROC and is left out; how many are left in is reported. The range is wide because the carriers are few."""
    donors = sorted({r["donor"] for r in T})
    at = {d: i for i, d in enumerate(donors)}
    n = len(donors)
    draws = np.random.RandomState(0).randint(0, n, size=(resamples, n))
    p = np.asarray(p, float)
    out = {}
    for c in alone:
        ix = [i for i, r in enumerate(T) if r["cat"] == c]
        yc = np.array([T[i]["y"] for i in ix])
        pc = p[ix]
        d_of = np.array([at[T[i]["donor"]] for i in ix])
        values = []
        for draw in draws:
            w = np.bincount(draw, minlength=n)[d_of].astype(float)
            if (w * yc).sum() > 0 and (w * (1 - yc)).sum() > 0:
                values.append(float(roc_auc_score(yc, pc, sample_weight=w)))
        out[c] = {"auroc": round(float(roc_auc_score(yc, pc)), 4), "ci95": [round(float(x), 4) for x in np.percentile(values, [2.5, 97.5])] if values else None,
                  "resamples": int(resamples), "resamples_with_both_classes": len(values), "carrier_specimens": int(yc.sum()),
                  "carrier_donors": len({T[i]["donor"] for i in ix if T[i]["y"]})}
    return out


def final_ratios(T, used, alone, record, models, alone_auroc=None):
    """The ratios the app ships, one entry per category in `used`, fitted on every row of the categories the reads are used for (`fit_rows`). The categories the reads rate alone are shrunk
    toward the pool of the others and add nothing to it, so no other category's ratios move because of them. `record` holds each category's source and AUROCs, `models` the caller's
    model records (the carrier rate a category rated alone starts from), `alone_auroc` the AUROC of each category rated alone with its range (`alone_auroc_ranges`). The states of the
    rows (`state`, `state6`) must be set."""
    pooled = {r["cat"] for r in T if not r["abstained"]}               # the categories the reads alone rate are shrunk toward the others' pool and add nothing to it
    fit_rows = [r for r in T if r["cat"] in pooled or r["cat"] in alone]
    final = rates_from([(r["cat"], r["source"], r["y"], r["state"]) for r in fit_rows], pooled=pooled)
    final6 = rates6_from([(r["cat"], r["y"], r["state6"]) for r in fit_rows], pooled=pooled)
    rated6 = rated6_categories(T)                                           # the states were set by the last run_cv
    rates = {}
    for c in used:
        pc, pn, n1, n0 = final[c]
        lr = ratios(pc, pn)
        a, v = thresholds(record[c]["source"], GRADE)
        rates[c] = {"source": record[c]["source"], "lr_positive_strong": round(lr["strong"], 3), "lr_positive_weak": round(lr["weak"], 3), "lr_negative": round(lr["negative"], 4),
                    "strong_min_alt_reads": a, "strong_min_vaf": v,
                    "sensitivity_strong": round(pc["strong"], 4), "sensitivity_weak": round(pc["weak"], 4),
                    "false_positive_rate_strong": round(pn["strong"], 5), "false_positive_rate_weak": round(pn["weak"], 5),
                    "carriers": int(n1), "non_carriers": int(n0)}
        if c in final6 and c in rated6:
            pc6, pn6, n16, n06 = final6[c]
            rates[c]["missense"] = dict(missense_block({s: round(v, 4) for s, v in ratios6(pc6, pn6).items()}), carriers=int(n16), non_carriers=int(n06),
                                        sensitivity={s: round(pc6[s], 4) for s in STATES6}, false_positive_rate={s: round(pn6[s], 5) for s in STATES6})
        if c not in alone:                                                                    # the AUROCs of the model and of model and reads together: a category the model does not rate has neither
            for key, src in (("auroc_expression_only", record[c]["expression_only"]["auroc"]), ("auroc_with_reads", record[c]["reads"]["auroc"])):
                if src is not None:
                    rates[c][key] = round(src, 3)
        else:                                                                                 # the likelihood starts from the share of BeatAML patients who carry it, and stops at the ceiling
            rates[c]["reads_only"] = {"prior": round(carrier_rate(models[c]), 5), "donors_positive": int(models[c]["donors_pos"]), "donors": int(models[c]["donors_total"]),
                                      "ceiling": RR.READS_ONLY_CEILING}
            if alone_auroc and c in alone_auroc:                                              # the reads alone, cross-validated, with the range its few carriers leave
                a = alone_auroc[c]
                rates[c]["reads_only"].update(auroc=a["auroc"], auroc_ci95=a["ci95"], carrier_specimens=a["carrier_specimens"], carrier_donors=a["carrier_donors"])
    return rates


def not_used_reasons(models, rates, cats, abstained, few, missing):
    """Why each category of the caller has no ratios, in words (the `not_used` of the shipped rates file). `models` are the caller's models, `rates` the categories that have ratios,
    `cats` the categories with rows in the cohort, `abstained` and `few` from `split_categories`, `missing` the categories whose read evidence is not counted at all."""
    not_used = {}
    for c in sorted(models):
        if c in rates:
            continue
        if c in abstained or (models[c].get("cv_auroc") is None or models[c]["cv_auroc"] < ABSTAIN_BELOW):
            if c in cats:
                not_used[c] = ("the expression model does not rate this category (cross-validated AUROC below %.2f), and fewer than %d carriers were measured with reads, too few "
                               "for the reads to rate it alone" % (ABSTAIN_BELOW, MIN_CARRIERS))
            else:
                not_used[c] = "the expression model does not rate this category (cross-validated AUROC below %.2f), and no read evidence is counted for it" % ABSTAIN_BELOW
        elif c in few:
            not_used[c] = "fewer than %d carriers among the specimens measured" % MIN_CARRIERS
        elif c == "KMT2A_fusion":
            not_used[c] = "the reads of this row are the fusion-junction reads, fitted and measured under `fusions` (scripts/rna_reads/fit_fusion_rates.py), not here"
        elif c in missing:
            not_used[c] = "no read evidence is counted for this category"
        else:
            not_used[c] = "no read evidence in the measured specimens"
    return not_used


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
    rows, missing, skipped, models = expression_table(args.data, evidence)
    keys = ("cat", "sid", "donor", "p", "y", "source", "status", "abstained", "alt", "vaf", "ms", "site")
    T = [dict(zip(keys, r)) for r in rows]
    M = [dict(zip(keys, r)) for r in missing]
    print("evaluable rows %d, carriers %d, categories %d (no expression model for: %s)" % (len(T), sum(r["y"] for r in T), len({r["cat"] for r in T}), ", ".join(skipped) or "none"))
    y = np.array([r["y"] for r in T])
    p_before = np.array([r["p"] for r in T])
    cats = sorted({r["cat"] for r in T})
    carriers = {c: sum(r["y"] for r in T if r["cat"] == c and r["status"] != "low_coverage") for c in cats}
    expr_used, alone, used, few, abstained = split_categories(T)             # expr_used: the reads refine the model's likelihood; alone: the model does not rate them, the reads do (v0.2.10)

    # the reported figures: seed 0 and the grade chosen; and how far the donor folds, the thresholds and grading itself move them
    per_seed = {s: headline(words(run_cv(T, GRADE, s), y)) for s in SEEDS}
    per_seed_no_scan = {s: headline(words(run_cv(T, GRADE, s, scan=False), y)) for s in SEEDS}
    per_seed_no_reads_only = {s: headline(words(run_cv(T, GRADE, s, reads_only=False), y)) for s in SEEDS}
    start_sens = start_sensitivity(T, y, models, alone, SEEDS)                       # the same study with the carrier rate of each held-out fold's training rows
    sensitivity = []
    for alt, vaf in GRADE_PAIRS:
        sensitivity.append(dict(alt_reads=alt, share=vaf, **headline(words(run_cv(T, grade_rule(alt, vaf), 0), y))))
    ceiling_sensitivity = [dict(ceiling=cap, **headline(words(run_cv(T, GRADE, 0, ceiling=cap), y))) for cap in CEILINGS]
    p_ungraded = run_cv(T, grade_rule(0, 0.0), 0)
    sensitivity.append(dict(alt_reads=0, share=0.0, note="not graded: every positive finding has one ratio", **headline(words(p_ungraded, y))))
    p_no_scan = run_cv(T, GRADE, 0, scan=False)
    p_reads = run_cv(T, GRADE, 0)            # leaves the graded states and the seed-0 ratios on the rows
    p_no_reads_only = run_cv(T, GRADE, 0, reads_only=False)                          # the reads refine the model's ratings and do not rate the categories it abstains on (v0.2.9)
    p_reads_only_free = run_cv(T, GRADE, 0, alone_ceiling=1.0)                       # ... and with no ceiling on what the reads alone make of those categories
    w_before, w_after, w_ungraded, w_no_scan = words(p_before, y), words(p_reads, y), words(p_ungraded, y), words(p_no_scan, y)
    w_no_reads_only, w_reads_only_free = words(p_no_reads_only, y), words(p_reads_only_free, y)
    effect = scan_effect(T, y, p_reads, p_no_scan)
    effect_reads_only = scan_effect(T, y, p_reads, p_no_reads_only, without={"reads_only": False}, names=("reads_only", "without"))
    possible_alone = possible_by_seed(T, y, alone)                                  # how many rows of the categories the reads rate alone are possible, real and not, in each seed
    run_cv(T, GRADE, 0)                      # the study left the rows with the ratios of its last seed: put the reported fit back
    alone_auroc = alone_auroc_ranges(T, p_reads, alone)
    alone_stand = alone_facts(T, p_reads, alone)                                     # what stands behind the two categories' likelihoods, for the documents
    print("\nreads used in %d of %d categories with read evidence (%d refine the model's rating, %d rate it alone: %s; not used: %d abstained by the model with fewer than %d carriers, %d with fewer than %d carriers)" % (
        len(used), len(cats), len(expr_used), len(alone), ", ".join(alone) or "none", len(abstained) - len(alone), MIN_CARRIERS, len(few), MIN_CARRIERS))
    for name, w in (("expression only", w_before), ("reads, not graded", w_ungraded), ("reads, graded, no missense scan", w_no_scan), ("reads, graded, with the scan", w_after),
                    ("reads, the model's categories only", w_no_reads_only), ("reads, alone: no ceiling", w_reads_only_free)):
        print(line(name, w))
    print("donor-fold seeds:", {s: v for s, v in per_seed.items()})
    print("donor-fold seeds, no missense scan:", {s: v for s, v in per_seed_no_scan.items()})
    print("donor-fold seeds, the reads not rating the categories the model abstains on:", {s: v for s, v in per_seed_no_reads_only.items()})
    for rec in sensitivity:
        print("  grade %2d reads / %.2f: likely %d real of %d, unlikely %d, false likely %d, log-loss %.4f  %s" % (rec["alt_reads"], rec["share"], rec["likely_real"], rec["likely_rows"],
              rec["unlikely_real"], rec["false_likely"], rec["log_loss"], rec.get("note", "")))
    for rec in ceiling_sensitivity:
        print("  ceiling for a missense change alone %.2f: likely %d real of %d, unlikely %d, false likely %d, log-loss %.4f" % (rec["ceiling"], rec["likely_real"], rec["likely_rows"],
              rec["unlikely_real"], rec["false_likely"], rec["log_loss"]))
    print("the scan against no scan, %d donors, 95%% ranges over %d donor-bootstrap resamples (and %d donor-fold seeds):" % (effect["donors"], effect["resamples"], effect["seeds"]["count"]))
    for m in EFFECT_METRICS:
        d = effect["difference"][m]
        print("  %-17s scan %9.5f %s, no scan %9.5f %s, difference %9.5f %s" % (m, effect["scan"][m]["value"], effect["scan"][m]["ci95"], effect["no_scan"][m]["value"],
              effect["no_scan"][m]["ci95"], d["value"], d["ci95"]))
    print("the reads rating %s alone against not rating them, %d donors, 95%% ranges over %d donor-bootstrap resamples:" % (", ".join(alone) or "no category", effect_reads_only["donors"], effect_reads_only["resamples"]))
    for m in EFFECT_METRICS:
        d = effect_reads_only["difference"][m]
        print("  %-17s rated %9.5f %s, not rated %9.5f %s, difference %9.5f %s" % (m, effect_reads_only["reads_only"][m]["value"], effect_reads_only["reads_only"][m]["ci95"],
              effect_reads_only["without"][m]["value"], effect_reads_only["without"][m]["ci95"], d["value"], d["ci95"]))
    for m, d in effect_reads_only["seeds"]["difference"].items():
        print("  over %d seeds, rated minus not rated, %-14s mean %9.5f, range %9.5f to %9.5f (below zero in %d seeds, above in %d)" % (effect_reads_only["seeds"]["count"], m, d["mean"], d["min"],
              d["max"], d["seeds_below_zero"], d["seeds_above_zero"]))
    print("the carrier rate the reads-alone likelihood starts from, rated minus not rated over %d donor-fold seeds (the caller's whole training cohort, which holds the held-out fold's own carriers, against that cohort with the fold's specimens taken out):" % len(SEEDS))
    for name in ("training_cohort", "fold_left_out"):
        for m in ("unlikely_real", "likely_real", "false_likely", "log_loss"):
            d = start_sens[name]["difference"][m]
            print("  %-16s %-14s mean %9.5f, range %9.5f to %9.5f (below zero in %d of %d seeds)" % (name, m, d["mean"], d["min"], d["max"], d["seeds_below_zero"], len(SEEDS)))
    for name, o in start_sens["other_starts"].items():
        for m in ("unlikely_real", "likely_real", "false_likely", "log_loss"):
            d = o["difference"][m]
            print("  start %-20s %-14s mean %9.5f, range %9.5f to %9.5f (below zero in %d of %d seeds)" % (name, m, d["mean"], d["min"], d["max"], d["seeds_below_zero"], len(SEEDS)))
    for c, v in list(possible_alone["categories"].items()) + [("both together", possible_alone["both"])]:
        print("  %s over %d seeds, rows rated possible: real mutations mean %.2f (%d to %d), not mutated mean %.2f (%d to %d)" % (
            c, possible_alone["seeds"], v["real"]["mean"], v["real"]["min"], v["real"]["max"], v["not_mutated"]["mean"], v["not_mutated"]["min"], v["not_mutated"]["max"]))
    for c, a in alone_auroc.items():
        print("  %s: AUROC %.3f, 95%% range %s over %d of %d donor-bootstrap resamples that hold a carrier and a non-carrier; %d carrier specimens of %d donors" % (
            c, a["auroc"], a["ci95"], a["resamples_with_both_classes"], a["resamples"], a["carrier_specimens"], a["carrier_donors"]))
    for m, d in effect["seeds"]["difference"].items():
        print("  over %d seeds, scan minus no scan, %-14s mean %9.5f, range %9.5f to %9.5f (below zero in %d seeds, above in %d)" % (effect["seeds"]["count"], m, d["mean"], d["min"], d["max"],
              d["seeds_below_zero"], d["seeds_above_zero"]))

    # per category, per source, per grade
    record = {}
    for c in cats:
        m = np.array([r["cat"] == c for r in T])
        yc = y[m]
        rows_c = [r for r in T if r["cat"] == c]
        states = {k: dict(collections.Counter(r["state"] for r in rows_c if r["y"] == k)) for k in (1, 0)}
        record[c] = {"source": rows_c[0]["source"], "abstained": c in abstained, "carriers": int(yc.sum()), "carrier_donors": len({r["donor"] for r in rows_c if r["y"]}), "carriers_covered": int(carriers[c]), "non_carriers": int(len(yc) - yc.sum()),
                     "states_carriers": states[1], "states_non_carriers": states[0],
                     "expression_only": dict(words(p_before[m], yc), auroc=auroc(p_before[m], yc)),
                     "reads_without_scan": dict(words(p_no_scan[m], yc), auroc=auroc(p_no_scan[m], yc)),
                     "reads": dict(words(p_reads[m], yc), auroc=auroc(p_reads[m], yc)), "reads_used": c in used, "reads_only": c in alone}
        if any(r["state6"] is not None for r in rows_c):
            record[c]["missense_scan"] = True
            for k, name in ((1, "states6_carriers"), (0, "states6_non_carriers")):
                record[c][name] = dict(collections.Counter(r["state6"] for r in rows_c if r["y"] == k and r["state6"] is not None))
    au_b = [record[c]["expression_only"]["auroc"] for c in expr_used if record[c]["expression_only"]["auroc"] is not None]      # the categories the model rates: one the reads alone rate has no
    au_a = [record[c]["reads"]["auroc"] for c in expr_used if record[c]["reads"]["auroc"] is not None]                         # expression AUROC to compare with (its likelihood is one constant)
    print("per-category AUROC (categories with reads): mean %.3f -> %.3f, median %.3f -> %.3f" % (np.mean(au_b), np.mean(au_a), np.median(au_b), np.median(au_a)))
    worse = [(c, record[c]["expression_only"]["auroc"], record[c]["reads"]["auroc"]) for c in expr_used if record[c]["expression_only"]["auroc"] and record[c]["reads"]["auroc"] and record[c]["reads"]["auroc"] < record[c]["expression_only"]["auroc"] - 0.002]
    print("categories whose AUROC is lower with reads:", ", ".join("%s %.3f -> %.3f" % w for w in worse) or "none")
    direction = auroc_direction(record)
    print("AUROC with the scan against without it, %d categories: higher in %d, lower in %d (%s), the same in %d" % (
        direction["categories"], len(direction["higher"]), len(direction["lower"]), ", ".join("%s %.4f -> %.4f" % tuple(x) for x in direction["lower"]), len(direction["equal"])))

    findings = {}
    for src in sorted({r["source"] for r in T}):
        rs = [r for r in T if r["source"] == src and r["cat"] in used]
        cov = [r for r in rs if r["status"] != "low_coverage"]
        findings[src] = {"carriers": sum(r["y"] for r in cov), "found_strong": sum(1 for r in cov if r["y"] and r["state"] == "strong"), "found_weak": sum(1 for r in cov if r["y"] and r["state"] == "weak"),
                         "non_carriers": sum(1 for r in cov if not r["y"]), "false_strong": sum(1 for r in cov if not r["y"] and r["state"] == "strong"),
                         "false_weak": sum(1 for r in cov if not r["y"] and r["state"] == "weak"), "low_coverage_rows": len(rs) - len(cov)}
        print("  %-8s carriers %4d found strong %4d weak %3d | non-carriers %5d false strong %3d weak %3d" % (src, findings[src]["carriers"], findings[src]["found_strong"], findings[src]["found_weak"],
              findings[src]["non_carriers"], findings[src]["false_strong"], findings[src]["false_weak"]))
    scan_rows = [r for r in T if r["state6"] is not None and r["cat"] in used]
    only_m = [r for r in scan_rows if r["state6"] == "M"]
    any_m = [r for r in scan_rows if r["state6"] in ("M", "TwM", "TsM")]
    scan_findings = {"categories": len({r["cat"] for r in scan_rows}), "carriers": sum(r["y"] for r in scan_rows), "non_carriers": sum(1 for r in scan_rows if not r["y"]),
                     "carriers_with_missense_finding": sum(r["y"] for r in any_m), "non_carriers_with_missense_finding": sum(1 for r in any_m if not r["y"]),
                     "carriers_found_only_by_the_scan": sum(r["y"] for r in only_m), "non_carriers_found_only_by_the_scan": sum(1 for r in only_m if not r["y"]),
                     "low_coverage_rows": sum(1 for r in T if r["ms"] is not None and r["cat"] in used and r["state6"] is None)}
    print("  missense scan (%d categories): carriers %d, with a missense or in-frame finding %d (only that finding: %d) | non-carriers %d, with one %d (only that: %d)" % (
        scan_findings["categories"], scan_findings["carriers"], scan_findings["carriers_with_missense_finding"], scan_findings["carriers_found_only_by_the_scan"],
        scan_findings["non_carriers"], scan_findings["non_carriers_with_missense_finding"], scan_findings["non_carriers_found_only_by_the_scan"]))
    by_source = {}
    for src in sorted({r["source"] for r in T}):
        m = np.array([r["source"] == src for r in T])
        by_source[src] = {"before": words(p_before[m], y[m]), "after": words(p_reads[m], y[m])}

    # the same specimens over the whole panel (the categories without a read source stay as expression alone), and the hotspot categories alone
    ya = np.array([r["y"] for r in T] + [r["y"] for r in M])
    pa_before = np.concatenate([p_before, [r["p"] for r in M]])
    pa_after = np.concatenate([p_reads, [r["p"] for r in M]])
    pa_no_scan = np.concatenate([p_no_scan, [r["p"] for r in M]])
    w_all = {"categories": len({r["cat"] for r in T} | {r["cat"] for r in M}), "expression_only": words(pa_before, ya), "reads": words(pa_after, ya),
             "reads_without_missense_scan": words(pa_no_scan, ya), "without_read_source": sorted({r["cat"] for r in M})}
    mh = np.array([r["source"] == "hotspot" and not r["abstained"] for r in T])
    w_hot = {"categories": sorted({r["cat"] for r in T if r["source"] == "hotspot"}), "expression_only": words(p_before[mh], y[mh]), "reads": words(p_reads[mh], y[mh]),
             "reads_without_missense_scan": words(p_no_scan[mh], y[mh])}
    print(line("whole panel, expression only", w_all["expression_only"]))
    print(line("whole panel, reads", w_all["reads"]))
    print(line("hotspot categories, expression", w_hot["expression_only"]))
    print(line("hotspot categories, reads", w_hot["reads"]))

    out = {"schema": 2, "catalogue_version": RR.load_catalogue(args.catalogue).get("version"),
           "settings": {"prior_strength": PRIOR, "false_positive_rate_floor": FPR_FLOOR, "sensitivity_cap": SENS_CAP, "folds": FOLDS, "min_carriers": MIN_CARRIERS,
                        "grade": {"strong_min_alt_reads": GRADE_ALT, "strong_min_share": GRADE_VAF, "flt3_itd_strong_min_share": ITD_GRADE_VAF}, "max_probability": RR.MAX_PROBABILITY,
                        "missense_only_ceiling": MISSENSE_CEILING, "reads_alone_ceiling": RR.READS_ONLY_CEILING},
           "beataml": {"specimens": len({r["sid"] for r in T}), "donors": len({r["donor"] for r in T}), "categories_evaluated": len(cats), "categories_with_reads": len(used),
                       "expression_only": w_before, "reads": w_after, "reads_not_graded": w_ungraded, "reads_without_missense_scan": w_no_scan, "whole_panel": w_all, "hotspot_categories": w_hot,
                       "auroc_categories": len(au_a), "reads_alone_categories": list(alone), "reads_without_reads_alone": w_no_reads_only, "reads_alone_without_ceiling": w_reads_only_free,
                       "auroc_mean": {"before": round(float(np.mean(au_b)), 4), "after": round(float(np.mean(au_a)), 4)},
                       "auroc_median": {"before": round(float(np.median(au_b)), 4), "after": round(float(np.median(au_a)), 4)},
                       "reliability_before": reliability(p_before, y), "reliability_after": reliability(p_reads, y),
                       "reliability_without_missense_scan": reliability(p_no_scan, y)},
           "donor_fold_seeds": {str(s): v for s, v in per_seed.items()}, "donor_fold_seeds_without_missense_scan": {str(s): v for s, v in per_seed_no_scan.items()},
           "donor_fold_seeds_without_reads_alone": {str(s): v for s, v in per_seed_no_reads_only.items()}, "reads_alone_effect": effect_reads_only,
           "reads_alone_start": start_sens, "reads_alone_auroc": alone_auroc, "reads_alone_possible": possible_alone, "reads_alone_facts": alone_stand,
           "grade_sensitivity": sensitivity, "ceiling_sensitivity": ceiling_sensitivity, "scan_effect": effect, "scan_auroc_direction": direction,
           "by_source": by_source, "findings_by_source": findings, "missense_scan": scan_findings, "categories": record}

    # the final ratios: every row of the categories the reads are used for
    rates = final_ratios(T, used, alone, record, models, alone_auroc)
    not_used = not_used_reasons(models, rates, set(cats), abstained, few, {r["cat"] for r in M})
    out["not_used"] = not_used
    if args.tcga_evidence and args.tcga_truth:
        ext = tcga_external(args, rates)
        out["tcga"] = ext
        if ext:
            print()
            print(line("TCGA-LAML expression only", ext["before"]))
            print(line("TCGA-LAML reads (positive)", ext["after_positive_only"]))
            print("TCGA-LAML: %d cases, reads found %d of the %d carriers, %d false findings among %d non-carriers; strong findings %s, weak findings %s" % (
                ext["cases"], ext["read_found"], ext["before"]["carriers"], ext["read_false_alarm"], ext["before"]["non_carriers"], ext["findings_by_grade"]["strong"], ext["findings_by_grade"]["weak"]))
    out["files"] = {}
    if args.out_rates:
        doc = {"schema": 2, "catalogue_version": out["catalogue_version"], "settings": out["settings"],
               "how": "Each ratio is (share of carriers with the finding) / (share of non-carriers with it), from the BeatAML specimens with an RNA BAM, shrunk toward the pooled "
                      "rate of the same kind of evidence (scripts/rna_reads/fit_rates.py). A positive finding multiplies the odds by lr_positive_strong when at least "
                      "strong_min_alt_reads reads show it and they are at least strong_min_vaf of the reads at the site, by lr_positive_weak otherwise; a covered position with "
                      "no finding multiplies them by lr_negative, on the validated profile only. A category with a `missense` block (a scan of the whole coding sequence for "
               "missense and in-frame changes) uses instead one ratio per joint state of its truncating or hotspot finding and its missense finding (lr: N, Tw, Ts, M, TwM, TsM; "
               "N is no finding and applies on the validated profile only); a likelihood raised by a missense or in-frame finding alone is shown as at most `ceiling`. "
               "A category with a `reads_only` block is one the expression model cannot rate (its cross-validated AUROC is below 0.65): the reads rate it alone, from "
               "`prior` (the share of BeatAML patients who carry it) with the same ratios, and the likelihood is shown as at most `ceiling` (a choice, not a fit: its "
               "ratios rest on a handful of carriers). "
               "No category was chosen or dropped by its cross-validated score.",
               "categories": rates, "not_used": not_used}
        with open(args.out_rates, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(doc, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("wrote", args.out_rates)
        out["files"]["pipeline/rna_reads_rates.json"] = sha256_text(args.out_rates)
    cat_path = args.catalogue or RR.CATALOGUE_PATH
    out["files"]["pipeline/rna_reads_catalogue.json"] = sha256_text(cat_path)
    out["generated"] = time.strftime("%Y-%m-%d")
    if args.out_evidence:
        with open(args.out_evidence, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(out, fh, indent=1, sort_keys=True)
            fh.write("\n")
        print("wrote", args.out_evidence)
        print("now run fit_fusion_rates.py: it adds the fusion-junction ratios and the measurement to the same two files (this script writes them without it)")


if __name__ == "__main__":
    main()
