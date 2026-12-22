"""CONFIRMATORY for Leucegene and AMLCG.  Written and committed before either cohort was scored with converted counts.

Why: the mutation model was fitted to BeatAML's normalized expression (norm_exp: log2, adjusted for gene length and GC content), but a read-count or
counts-per-million upload is not adjusted, so long genes rank higher than the model expects.  The rank transform within a sample does not remove a per-gene
factor.  (exp25 compared input units by AUROC, which barely moves; the stated likelihoods and words do.)

The change, fixed here: each gene's counts are multiplied by the factor of pipeline/bulk_count_unit.npz (build_unit_factor.py: BeatAML's own counts and
normalized values of its 671 AML specimens, no mutation label).  Nothing else changes: model, genes, desktop/engine/calibration.json, words, call cut-offs.
Both test cohorts are read counts (Leucegene: STAR; AMLCG: Salmon estimated counts), so every sample is converted.  How the app tells a count upload from a
normalized one is a separate step, decided on the unit alone and not by this test.

Chosen on development cohorts only (TCGA-LAML and TARGET-AML; `--dev` prints them), by a review of the model's inputs.  Disclosed: Leucegene and AMLCG have
both been scored with unconverted counts before (exp39, exp32) and their results read.

Endpoints, on the probability the report shows, per cohort, pooled over the labelled (specimen, gene) rows and per gene: real mutations rated likely, real
mutations rated unlikely, rows without the mutation rated likely, precision of likely, log-loss, AUROC, and the app's present calls.  Cohorts and genes:
Leucegene (NPM1, FLT3-ITD, DNMT3A), AMLCG (the 17 gene flags, mapped to model categories as exp32 does).

THE RULE: the conversion is worth adopting only if, in BOTH cohorts, pooled over the genes, more real mutations are rated likely AND no more real mutations
are rated unlikely.  Whatever gets worse beside that (precision of likely, log-loss, single genes) is reported in full, and the owner decides whether to ship.
The plan's 95% rule is reported for NPM1 (Leucegene the first cohort, AMLCG the second); it is not expected to be met and decides nothing here.

usage: python exp48_unit_conversion.py [--dev]"""
import os, sys, json, pickle, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from lib_acc import D, REPO, PIPELINE, auroc, wilson_lower, wilson_upper
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))

LIKELY, POSSIBLE = 0.5, 0.2
LEUCEGENE = {"NPM1": ("mut_npm1", ["NPM1_exon12_frameshift"]), "FLT3_ITD": ("mut_flt3itd", ["FLT3_ITD"]), "DNMT3A": ("mut_dnmt3a", ["DNMT3A_R882", "DNMT3A_nonR882"])}
AMLCG = {   # exp32's mapping: cohort flag -> model categories of that gene (the highest probability among them is the gene's score)
    "NPM1": ["NPM1_exon12_frameshift"], "FLT3_ITD": ["FLT3_ITD"], "FLT3_TKD": ["FLT3_TKD_D835/I836"], "IDH1": ["IDH1_R132"],
    "IDH2": ["IDH2_R140", "IDH2_R172"], "DNMT3A": ["DNMT3A_R882", "DNMT3A_nonR882"], "RUNX1": ["RUNX1_LOF"], "TET2": ["TET2"], "ASXL1": ["ASXL1"],
    "EZH2": ["EZH2"], "TP53": ["TP53_hotspot_DBD", "TP53_LOF/splice/frameshift"], "SRSF2": ["SRSF2"],
    "CEBPA": ["CEBPA_bZIP", "CEBPA_Nterminal_frameshift/nonsense", "CEBPA_biallelic_or_double"],
    "U2AF1": ["U2AF1_S34", "U2AF1_Q157/R156"], "U2AF1_S34F": ["U2AF1_S34"], "SF3B1": ["SF3B1_K700", "SF3B1_K666"], "SF3B1_K700E": ["SF3B1_K700"]}
TARGET_GENES = {"NPM1": ("NPM1", ["NPM1_exon12_frameshift"]), "FLT3_ITD": ("FLT3_ITD", ["FLT3_ITD"]), "WT1": ("WT1", ["WT1_LOF"]), "CEBPA": ("CEBPA", ["CEBPA_bZIP"])}

spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
CALJ = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))
MOD = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
UNIT = np.load(os.path.join(PIPELINE, "bulk_count_unit.npz"), allow_pickle=True)
FACTOR = UNIT["factor"].astype(float)
assert list(P.genes) == [str(g) for g in UNIT["genes"]], "the factors are not in the model's gene order"


def displayed(cat, q, p):
    """The probability the report shows: the predictor's calibrated one after the app's own calibration step (as in exp32 and exp39)."""
    ca = MOD[cat]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": cat, "source": "bulk_rna (BeatAML-trained, rank_z)", "probability": float(q),
         "calibrated_probability": None if (weak or np.isnan(p)) else float(p), "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], CALJ, units=({}, {}))
    return np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]


def score(X, cats, factor=None):
    """(specimens x categories): the shown probability and the app's present call, for counts X in the model's gene order."""
    prob = np.full((len(X), len(cats)), np.nan); call = np.zeros(prob.shape, bool)
    for i, x in enumerate(X):
        v = np.asarray(x, float) if factor is None else np.asarray(x, float) * factor
        out = P.predict(dict(zip(P.genes, v)), ref="beataml")
        for j, c in enumerate(cats):
            r = out[c]
            raw = np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]
            prob[i, j] = displayed(c, r["cohort_percentile"], raw)
            call[i, j] = r["call"] == "present"
    return prob, call


def counts_of(y, p, present):
    lk = p >= LIKELY; ul = p < POSSIBLE
    tp, fp = int((lk & (y == 1)).sum()), int((lk & (y == 0)).sum())
    q = np.clip(p, 1e-6, 1 - 1e-6)
    out = dict(rows=int(len(y)), real=int(y.sum()), likely_real=tp, likely_false=fp, possible_real=int(((p >= POSSIBLE) & ~lk & (y == 1)).sum()),
               unlikely_real=int((ul & (y == 1)).sum()), precision_likely=round(tp / (tp + fp), 4) if tp + fp else None,
               recall_likely=round(tp / y.sum(), 4) if y.sum() else None, recall_low=round(wilson_lower(tp, int(y.sum())), 4) if y.sum() else None,
               precision_low=round(wilson_lower(tp, tp + fp), 4) if tp + fp else None, log_loss=round(float(-np.mean(y * np.log(q) + (1 - y) * np.log(1 - q))), 5),
               present_found=int((present & (y == 1)).sum()), present_false=int((present & (y == 0)).sum()), rows_not_mutated=int((y == 0).sum()))
    if 0 < y.sum() < len(y):
        out["auroc"] = round(float(auroc(y, p)), 4)
    return out


def evaluate(name, X, labels, genes):
    """labels: gene -> array of 0/1/NaN; genes: gene -> model categories.  Both arms on the same rows."""
    cats = sorted({c for cs in genes.values() for c in cs if c in P.categories})
    arms = {"as_uploaded": score(X, cats), "converted": score(X, cats, FACTOR)}
    out = {"specimens": int(len(X)), "genes": {}, "pooled": {}}
    pool = {a: [[], [], []] for a in arms}
    for g, cs in genes.items():
        idx = [cats.index(c) for c in cs if c in cats]
        if not idx:
            continue
        probs = {a: np.nanmax(np.where(np.isnan(v[0][:, idx]), -1.0, v[0][:, idx]), axis=1) for a, v in arms.items()}
        y = np.asarray(labels[g], float)
        ok = np.isfinite(y) & (probs["as_uploaded"] >= 0) & (probs["converted"] >= 0)
        if not ok.any():
            continue
        out["genes"][g] = {}
        for a, (_p, call) in arms.items():
            yy, pp, pr = y[ok].astype(int), probs[a][ok], call[:, idx].any(axis=1)[ok]
            out["genes"][g][a] = counts_of(yy, pp, pr)
            for store, v in zip(pool[a], (yy, pp, pr)):
                store.append(v)
    for a in arms:
        yy, pp, pr = (np.concatenate(v) for v in pool[a])
        out["pooled"][a] = counts_of(yy, pp, pr)
    print("\n=== %s: %d specimens" % (name, len(X)))
    print("%-12s %5s %5s | %-30s | %-30s | %s" % ("gene", "rows", "real", "as uploaded: likely real+false, unlikely real", "converted", "log-loss, AUROC"))
    for g, r in list(out["genes"].items()) + [("POOLED", out["pooled"])]:
        a, b = r["as_uploaded"], r["converted"]
        print("%-12s %5d %5d | likely %4d + %3d, unlikely %4d | likely %4d + %3d, unlikely %4d | %.4f -> %.4f, %s -> %s" % (
            g, a["rows"], a["real"], a["likely_real"], a["likely_false"], a["unlikely_real"], b["likely_real"], b["likely_false"], b["unlikely_real"], a["log_loss"], b["log_loss"],
            a.get("auroc"), b.get("auroc")))
    return out


def dev():
    out = {}
    tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
    assert [str(g) for g in tc["genes"]] == list(P.genes)
    cats = [str(c) for c in tc["cats"]]; L = tc["L"].astype(float)
    out["TCGA-LAML"] = evaluate("TCGA-LAML (development)", tc["X"].astype(float), {c: L[:, i] for i, c in enumerate(cats)},
                                {c: [c] for c in cats if c in P.categories and (P.models[c]["cv_auroc"] or 0) >= 0.65})
    tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
    assert [str(g) for g in tg["genes"]] == list(P.genes)
    tum = tg["kind"] == "tumour"
    out["TARGET-AML"] = evaluate("TARGET-AML (development)", tg["X"][tum].astype(float), {g: tg["lab_" + k][tum] for g, (k, _c) in TARGET_GENES.items()},
                                 {g: c for g, (_k, c) in TARGET_GENES.items()})
    return out


def confirm():
    out = {}
    z = np.load(os.path.join(D, "leucegene.npz"), allow_pickle=True); clin = pd.read_csv(os.path.join(D, "leucegene_clin.csv"))
    assert [str(g) for g in z["genes"]] == list(P.genes) and list(z["cases"].astype(str)) == list(clin["id"].astype(str))
    out["Leucegene"] = evaluate("Leucegene", z["X"].astype(float), {g: clin[col].values for g, (col, _c) in LEUCEGENE.items()}, {g: c for g, (_col, c) in LEUCEGENE.items()})
    a = np.load(os.path.join(D, "amlcg.npz"), allow_pickle=True)
    assert [str(g) for g in a["genes"]] == list(P.genes)
    gcols = [str(c) for c in a["gene_cols"]]; G = a["G"].astype(float)
    out["AMLCG"] = evaluate("AMLCG", a["X"].astype(float), {g: G[:, gcols.index(g)] for g in AMLCG}, AMLCG)
    verdict = {}
    for n, r in out.items():
        u, c = r["pooled"]["as_uploaded"], r["pooled"]["converted"]
        verdict[n] = {"more_real_rated_likely": c["likely_real"] > u["likely_real"], "not_more_real_rated_unlikely": c["unlikely_real"] <= u["unlikely_real"],
                      "worse": [k for k, bad in (("precision of likely", (c["precision_likely"] or 0) < (u["precision_likely"] or 0)), ("log-loss", c["log_loss"] > u["log_loss"]),
                                                 ("rows without the mutation rated likely", c["likely_false"] > u["likely_false"])) if bad]}
    out["rule"] = {"cohorts": verdict, "passes": all(v["more_real_rated_likely"] and v["not_more_real_rated_unlikely"] for v in verdict.values())}
    n1, n2 = out["Leucegene"]["genes"]["NPM1"]["converted"], out["AMLCG"]["genes"]["NPM1"]["converted"]
    out["npm1_95_rule"] = bool(n1["real"] >= 100 and n1["rows_not_mutated"] >= 100 and (n1["recall_low"] or 0) >= 0.9 and (n1["precision_low"] or 0) >= 0.9
                               and (n2["recall_likely"] or 0) >= 0.9 and (n2["precision_likely"] or 0) >= 0.9)
    print("\nRULE: %s | %s" % ("PASSES" if out["rule"]["passes"] else "FAILS", json.dumps(verdict)))
    print("NPM1 by the plan's 95%% rule: %s" % ("met" if out["npm1_95_rule"] else "not met"))
    return out


if __name__ == "__main__":
    DEV = "--dev" in sys.argv
    res = dev() if DEV else confirm()
    path = os.path.join(HERE, "results", "exp48_unit_conversion%s.json" % ("_dev" if DEV else ""))
    json.dump(res, open(path, "w", encoding="utf-8"), indent=1)
    print("\nwrote results/%s" % os.path.basename(path))
