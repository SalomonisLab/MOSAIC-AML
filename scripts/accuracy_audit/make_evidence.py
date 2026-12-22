"""Turn the cached measurements into the two files the product reads.

    deliverables/accuracy_evidence.json   the full, machine-readable record (every number in deliverables/ACCURACY_PLAN.md)
    desktop/src/lib/validation.js         the few numbers the report quotes next to its words (generated; do not edit by hand)

Everything here is measured, none of it modelled: BeatAML 2.0 cross-validation (each patient scored by a model that never saw them)
and TCGA-LAML (151 patients; the shipped mutation models were never fitted to them, except the 2-parameter calibration of 8 mutations, which is
kept apart below). The shipped fusion caller (version 4) was trained on BeatAML, TCGA-LAML, TARGET-AML and, for t(8;21) and KMT2A, Leucegene, so
its numbers for TCGA-LAML, TARGET-AML and Leucegene come from copies of it built without that cohort (train_fusion_pooled.py). The probabilities counted are the ones the app DISPLAYS: this script runs the app's own calibration step
(pipeline/amlmm/calibration_utils.py with desktop/engine/calibration.json) over the scores, so "likely" means exactly what the report
means by it (likelihood 50% or more; "possible" 20% to 50%; "unlikely" under 20%).

Run order (see README.md): dump_model.py, build_ba.py, exp0_reproduce.py, build_tcga.py, score_tcga_shipped.py,
score_tcga_fusion_gate.py, (build_target.py, score_target.py, build_ext.py, build_leucegene.py, build_leucegene_ext.py, train_fusion_pooled.py, exp18_target.py),
then this file.
"""
import os, sys, json, hashlib, pickle, datetime, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from lib_acc import D, REPO, PIPELINE, auroc, fusion_heldout, signature_sha

LIKELY, POSSIBLE = 0.5, 0.2
OUT_JSON = os.path.join(REPO, "deliverables", "accuracy_evidence.json")
OUT_JS = os.path.join(REPO, "desktop", "src", "lib", "validation.js")
OUT_AMLCG = os.path.join(REPO, "deliverables", "validation_amlcg.json")

spec = importlib.util.spec_from_file_location("calibration_utils", os.path.join(PIPELINE, "amlmm", "calibration_utils.py"))
CU = importlib.util.module_from_spec(spec); spec.loader.exec_module(CU)
CAL = CU.load_calibration_json(os.path.join(REPO, "desktop", "engine", "calibration.json"))

shipped = json.load(open(os.path.join(D, "shipped_model.json"))); MOD = shipped["models"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ts = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
fg = np.load(os.path.join(D, "tcga_fusion_gate_scores.npz"), allow_pickle=True)
cats = [str(c) for c in ts["cats"]]; tcats = [str(c) for c in tc["cats"]]
TCGA_N = int(len(ts["cases"])); BA_N = int(len(np.load(os.path.join(D, "ba.npz"), allow_pickle=True)["samples"]))
sig = lambda x: 1 / (1 + np.exp(-np.clip(x, -20, 20)))
SRC = "bulk_rna (BeatAML-trained, rank_z)"
BA = np.load(os.path.join(D, "ba.npz"), allow_pickle=True); BA_SUBJECTS = np.array([str(x) for x in BA["subjects"]])
BA_DONORS = int(len(set(BA_SUBJECTS)))


def nested_probabilities(ob, yb, groups, fallback, seed=0):
    """The probability the app shows for a BeatAML cross-validation row, with the calibration curve fitted WITHOUT that row's donor.

    The shipped Platt curve is fitted on every out-of-fold score and then used to tier the same scores, so the share of "likely" rows that were right
    came out about 3 points too high (the audit's nested check: 70.6%, not 74%). Here the out-of-fold rows are split into 5 folds grouped by donor; the
    curve applied to a fold is fitted on the other four (same form as the shipped one: scores standardised, logistic fit, a slope above 0). Where a fold
    cannot fit one (too few carriers) the shipped probability is kept for those rows."""
    z = (ob - ob.mean()) / ob.std(); p = fallback.copy()
    if yb.sum() < 10 or len(set(groups[yb == 1])) < 5:
        return p
    for tr, te in StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(z, yb, groups):
        if len(set(yb[tr])) < 2:
            continue
        lr = LogisticRegression(C=1e6, max_iter=1000).fit(z[tr].reshape(-1, 1), yb[tr])
        if lr.coef_[0, 0] > 0:
            p[te] = lr.predict_proba(z[te].reshape(-1, 1))[:, 1]
    return p


def displayed(cat, q, p_oof):
    """The probability and calibration scope the report shows for one row (the app's own calibration step)."""
    ca = MOD[cat]["cv_auroc"]; weak = ca is None or ca < 0.65
    r = {"mutation": cat, "source": SRC, "probability": float(q), "calibrated_probability": None if (weak or np.isnan(p_oof)) else float(p_oof),
         "confidence": "abstain: weak" if weak else "ok"}
    CU.calibrate_predictions([r], CAL, units=({}, {}))
    return (np.nan if r["calibrated_probability"] is None else r["calibrated_probability"]), r.get("calibration_scope")


rows = {"cv": [], "external": []}
for c in cats:
    mm = MOD[c]; pl = mm.get("platt")
    o = oof[c + "__oof"]; y = oof[c + "__y"]; ok = ~np.isnan(o); ob = o[ok]; yb = y[ok].astype(int)
    srt = np.sort(ob); q = np.searchsorted(srt, ob, side="right") / len(srt)
    p_oof = sig(pl["a"] * (ob - ob.mean()) / ob.std() + pl["b"]) if pl and pl.get("a", 0) > 0 else np.full(len(ob), np.nan)
    if pl and pl.get("a", 0) > 0:
        p_oof = nested_probabilities(ob, yb, BA_SUBJECTS[oof[c + "__idx"][ok]], p_oof)       # the cross-validation column: calibrated without the row's own donor
    k = tcats.index(c); j = cats.index(c); ty = tc["L"][:, k]; tok = ~np.isnan(ty); tyv = ty[tok].astype(int)
    for tag, qq, pp, yy, dec in (("cv", q, p_oof, yb, ob), ("external", ts["PC"][tok, j].astype(float), ts["CAL"][tok, j].astype(float), tyv, ts["D"][tok, j].astype(float))):
        disp = np.full(len(yy), np.nan); scope = None
        for i in range(len(yy)):
            disp[i], scope = displayed(c, qq[i], pp[i])
        rows[tag].append(dict(cat=c, scope=scope, p=disp, y=yy, dec=dec))
scope_of = {r["cat"]: r["scope"] for r in rows["cv"]}
with_tcga = sorted(c for c, s in scope_of.items() if s == "external")


def tiers(sel, tag):
    R = [r for r in rows[tag] if sel(r) and not np.all(np.isnan(r["p"]))]
    P = np.concatenate([r["p"] for r in R]); Y = np.concatenate([r["y"] for r in R]); ok = ~np.isnan(P); P, Y = P[ok], Y[ok]
    out = {"categories": len(R), "rows": int(len(P)), "mutated": int(Y.sum())}
    for name, lo, hi in (("likely", LIKELY, 1.01), ("possible", POSSIBLE, LIKELY), ("unlikely", -1, POSSIBLE)):
        m = (P >= lo) & (P < hi)
        out[name] = {"rows": int(m.sum()), "mutated": int(Y[m].sum()), "mean_stated_likelihood": round(float(P[m].mean()), 4) if m.any() else None}
    out["true_mutations_rated_likely"] = int(((P >= LIKELY) & (Y == 1)).sum())
    out["true_mutations_rated_possible_or_better"] = int(((P >= POSSIBLE) & (Y == 1)).sum())
    # plain accuracy next to what "never a mutation" would score (rows are rare positives), and balanced accuracy, at the two cut-offs
    for tag, cut in (("likely", LIKELY), ("possible_or_better", POSSIBLE)):
        pred = P >= cut; tp = int((pred & (Y == 1)).sum()); fp = int((pred & (Y == 0)).sum()); fn = int((~pred & (Y == 1)).sum()); tn = int((~pred & (Y == 0)).sum())
        out["at_" + tag] = {"true_pos": tp, "false_pos": fp, "false_neg": fn, "true_neg": tn, "accuracy": round((tp + tn) / len(P), 4),
                            "sensitivity": round(tp / max(tp + fn, 1), 4), "specificity": round(tn / max(tn + fp, 1), 4),
                            "balanced_accuracy": round(0.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)), 4)}
    out["accuracy_if_never_a_mutation"] = round(1 - float(Y.mean()), 4)
    return out


SETS = {"all_rated": lambda r: True, "calibrated_without_tcga": lambda r: r["scope"] != "external", "calibrated_with_tcga": lambda r: r["scope"] == "external"}
mutation_words = {name: {tag: tiers(sel, tag) for tag in ("cv", "external")} for name, sel in SETS.items()}

per_cat = []
for rc, rt in zip(rows["cv"], rows["external"]):
    c = rc["cat"]; d = {"category": c, "calibration_scope": rc["scope"], "rated": not bool(np.all(np.isnan(rc["p"]))), "cv_auroc": MOD[c]["cv_auroc"]}
    for tag, r in (("cv", rc), ("external", rt)):
        P, Y = r["p"], r["y"]; ok = ~np.isnan(P); lk = ok & (P >= LIKELY)
        d[tag + "_carriers"] = int(Y.sum()); d[tag + "_likely_rows"] = int(lk.sum()); d[tag + "_likely_mutated"] = int(Y[lk].sum())
    d["external_auroc"] = round(float(auroc(rt["y"], rt["dec"])), 4) if rt["y"].sum() >= 5 else None
    per_cat.append(d)

# ---- fusion signatures: probabilities from copies of the caller built without the cohort, at each signature's own cut-off ----
names = [str(n) for n in fg["names"]]; P = fg["P"]; CALL = fg["CALL"].astype(bool); F = tc["fus"]
HELD = fusion_heldout()
if HELD:
    assert HELD["names"] == names and np.array_equal(HELD["tcga"]["rows"], np.arange(len(P))), "the held-out scores do not line up with tcga.npz"
    P = np.array(HELD["tcga"]["P"], float); CALL = P >= HELD["cut"][None, :]
LABEL = {"t15_17": "PML::RARA (t(15;17) APL)", "inv16": "CBFB::MYH11 (inv(16))", "t8_21": "RUNX1::RUNX1T1 (t(8;21))", "kmt2a": "KMT2A rearrangement (11q23)", "complex_or_del7": "Complex karyotype / -7 / del(7q)"}
def signature_record(truth, prob, call):
    """One cohort's counts for one signature: at its own cut-off and at the report's words."""
    ok = ~np.isnan(truth); y = truth[ok].astype(int); p = prob[ok]; c = call[ok]
    tpn = int((c & (y == 1)).sum()); fpn = int((c & (y == 0)).sum())
    t = lambda lo, hi: (lambda m: {"rows": int(m.sum()), "real": int(y[m].sum())})((p >= lo) & (p < hi))
    tnn = int((~c & (y == 0)).sum()); fnn = int(y.sum()) - tpn; sens = tpn / max(tpn + fnn, 1); spec = tnn / max(tnn + fpn, 1)
    return {"patients": int(len(y)), "positives": int(y.sum()), "found": tpn, "missed": int(y.sum()) - tpn, "false_alarms": fpn,
            "accuracy_at_own_cutoff": round((tpn + tnn) / len(y), 4), "accuracy_if_never_present": round(1 - float(y.mean()), 4),
            "balanced_accuracy_at_own_cutoff": round(0.5 * (sens + spec), 4), "precision_at_own_cutoff": round(tpn / max(tpn + fpn, 1), 4),
            "likely": t(LIKELY, 1.01), "possible": t(POSSIBLE, LIKELY), "unlikely": t(-1, POSSIBLE), "auroc": round(float(auroc(y, p)), 4)}


fusions = {n: {"label": LABEL[n], **signature_record(F[:, j], P[:, j], CALL[:, j])} for j, n in enumerate(names)}
if HELD and "leucegene" in HELD:                                              # a fifth cohort; its rows are specimens
    LP, LF = np.array(HELD["leucegene"]["P"], float), np.array(HELD["leucegene"]["fus"], float)
    for j, n in enumerate(names):
        fusions[n]["leucegene"] = signature_record(LF[:, j], LP[:, j], LP[:, j] >= HELD["cut"][j])
TARGET = json.load(open(os.path.join(D, "target_eval.json"))) if os.path.exists(os.path.join(D, "target_eval.json")) else None
if TARGET:
    for n, f in fusions.items():
        t = TARGET["fusions"].get(n)
        f["target"] = None if t is None else {k: t[k] for k in ("patients", "positives", "found", "missed", "false_alarms", "true_negatives", "recall", "recall_ci", "precision", "precision_ci",
                                                                "specificity", "accuracy", "accuracy_if_never_present", "balanced_accuracy", "auroc", "likely", "possible", "unlikely")}
gate = {"patients": TCGA_N, "not_excluded": int((fg["GCALL"] == "not_excluded").sum()), "p_diseased_min": round(float(np.nanmin(fg["GP"])), 4), "p_diseased_median": round(float(np.nanmedian(fg["GP"])), 4)}


# ---- AMLCG (246 adults, GEO GSE146173): a fourth cohort that trained, calibrated and chose a cut-off for nothing. The shipped models score it as they are (score_amlcg.py,
# score_healthy.py); exp32_amlcg.py, exp33_amlcg_survival.py and score_healthy.py write the records read here (scripts/accuracy_audit/results/) ----
def _results(name):
    p = os.path.join(HERE, "results", name)
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None


A32, A33, A34 = _results("exp32_amlcg.json"), _results("exp33_amlcg_survival.json"), _results("score_healthy.json")
AMLCG = None
if A32 and A33 and A34:
    for n, f in fusions.items():
        f["amlcg"] = A32["fusions"].get(n)                    # None for APL: the AMLCG trials excluded it
    AMLCG = {"name": "AMLCG", "patients": A32["cohort"]["patients"], "source": A32["cohort"]["source"] + ", GEO GSE146173", "median_age_years": A33["median_age"],
             "how": "Gene counts and the cohort's own labels (cytogenetics class, 20 mutation flags, overall survival, ELN 2017) from GEO; scored by the shipped models as they are. The probability counted is the one the report "
                    "displays (the predictor's calibrated probability after desktop/engine/calibration.json); a mutation row is a gene flag of the cohort, scored by the highest probability among that gene's model categories. "
                    "Fusion labels are the cohort's cytogenetics classes (no APL: the trials excluded it); patients without a karyotype, and del(5q) or monosomy 5 patients for the complex signature, are left out."}
amlcg_words = ({w: {"rows": A32["mutation_words"][w]["rows"], "mutated": A32["mutation_words"][w]["real"]} for w in ("likely", "possible", "unlikely")} if AMLCG else None)

with open(os.path.join(PIPELINE, "bulk_fusion_caller.pkl"), "rb") as fh:
    CALLER = pickle.load(fh)

# ---- Shanghai: AML patients of Ruijin Hospital (exp55_ruijin_fusions.py), whom no signature was trained, calibrated or given a cut-off on, scored by the shipped signatures ----
A55 = _results("exp55_ruijin_fusions.json")
if A55:
    changed = [n for n in names if A55["signature_sha256"][n] != signature_sha(CALLER, n)]
    if changed:
        raise SystemExit("results/exp55_ruijin_fusions.json was measured on other signatures (%s): run exp55_ruijin_fusions.py again" % ", ".join(changed))
    for n, f in fusions.items():
        v = A55["signatures"][n]
        patients, positives = v["cases"] + v["non_cases"], v["cases"]
        lk = {"rows": v["rated_likely"]["real"] + v["rated_likely"]["false"], "real": v["rated_likely"]["real"]}
        ps = {"rows": v["rated_possible_or_more"]["real"] + v["rated_possible_or_more"]["false"] - lk["rows"], "real": v["rated_possible_or_more"]["real"] - lk["real"]}
        f["shanghai"] = {"patients": patients, "positives": positives, "found": v["found"], "missed": positives - v["found"], "false_alarms": v["false_alarms"],
                         "accuracy_at_own_cutoff": round(v["accuracy"], 4), "accuracy_if_never_present": round(1 - positives / patients, 4),
                         "recall_95": [round(x, 4) for x in v["recall_95"]], "precision_95": [round(x, 4) for x in v["precision_95"]] if v["precision_95"] else None,
                         "auroc": round(v["auroc"], 4) if v["auroc"] is not None else None,
                         "likely": lk, "possible": ps, "unlikely": {"rows": patients - lk["rows"] - ps["rows"], "real": positives - lk["real"] - ps["real"]}}

# ---- APL patients only (GSE172057, exp50_apl_gse172057.py): how many the APL screen misses. Every patient in it has APL, so it says nothing about false alarms ----
A50 = _results("exp50_apl_gse172057.json")
if A50:
    if A50["apl_signature_sha256"] != signature_sha(CALLER, "t15_17"):
        raise SystemExit("results/exp50_apl_gse172057.json was measured on another APL signature: run exp50_apl_gse172057.py again")
    rec = A50["recall"]
    fusions["t15_17"]["apl_series"] = {
        "name": "GSE172057", "patients": rec["of"], "found": rec["found"], "recall_ci": [round(rec["low"], 4), round(rec["high"], 4)],
        "found_rated_likely": A50["for_information_only"]["at_0.50"], "found_rated_possible_or_more": A50["for_information_only"]["at_0.20"],
        "how": "Bone-marrow mononuclear cells of adults aged 18 to 65 with APL (Shanghai, mostly of the APL2012 trial), TPM, each scored as an upload by the app's own reader and "
               "caller at the APL cut-off (0.45); the series' protocol says blasts were over 80% after Ficoll enrichment. No signature was built on them. Every patient has APL, "
               "so this says nothing about false alarms."}
sha = lambda f: hashlib.sha256(open(os.path.join(PIPELINE, f), "rb").read()).hexdigest()
# the external calibration is text: hash it with normalised line endings so a Windows checkout and a Linux one agree
sha_text = lambda path: hashlib.sha256(open(path, "rb").read().replace(b"\r\n", b"\n")).hexdigest()
evidence = {
    "schema": 1,
    "generated": datetime.date.today().isoformat(),
    "reproduce": "scripts/accuracy_audit/README.md",
    "models": {**{"pipeline/" + f: sha(f) for f in ("bulk_mutation_predictor.pkl", "bulk_fusion_caller.pkl")},
               "desktop/engine/calibration.json": sha_text(os.path.join(REPO, "desktop", "engine", "calibration.json"))},
    "cohorts": {
        "cv": {"name": "BeatAML 2.0 cross-validation", "specimens": BA_N, "donors": BA_DONORS, "unit": "specimens (one per row; %d donors, some with several specimens)" % BA_DONORS,
               "how": "5-fold, grouped by donor, no shuffle: every specimen is scored by a model trained without its donor; the recipe reproduces the shipped per-category AUROCs of the mutation models to within 0.0005. "
                      "The probability a cross-validation row is given is calibrated by a curve fitted without that row's donor (5 donor-grouped folds of the out-of-fold scores), because the shipped curve is fitted on the same scores"},
        "external": {"name": "TCGA-LAML", "patients": TCGA_N,
                     "how": "GDC STAR unstranded counts scored by the shipped models; mutations from cBioPortal (laml_tcga_pub), FLT3-ITD from long juxtamembrane insertions, fusion signatures from cytogenetics text. No mutation model was fitted to these patients, except the 2-parameter calibration of the categories listed under calibrated_with_tcga; the fusion signatures are scored by copies built without this cohort (see fusion_caller)"},
    },
    "bands": {"likely": "50% or more", "possible": "20% to 50%", "unlikely": "under 20%"},
    **({"fusion_caller": {"version": HELD["version"], "trained_on": {n: list(CALLER["training"]["by_signature"][n]) for n in names},
                          "beataml_specimens": CALLER["training"]["beataml_specimens"],
                          "cut_offs": {n: float(c) for n, c in zip(HELD["names"], HELD["cut"])},
                          "how": "The shipped signatures were trained on several cohorts together (trained_on), so their own scores of those cohorts would be in-sample. TCGA-LAML, TARGET-AML "
                                 "and Leucegene are each scored here by copies built without that cohort (leave-one-cohort-out; train_fusion_pooled.py). FIMM was never used in training and is tested with no refit."}} if HELD else {}),
    **({"cohort_leucegene": {"name": "Leucegene", "specimens": int(len(HELD["leucegene"]["ids"])), "source": "GEO GSE232130 (Quebec Leukemia Cell Bank)",
                             "how": "Gene counts of each specimen's GEO record and the cytogenetic groups published by the Quebec Leukemia Cell Bank; unit: specimens. No signature is scored by a model that trained on them."}} if HELD and "leucegene" in HELD else {}),
    **({"cohort_shanghai": {"name": "Shanghai", "patients": A55["signatures"]["inv16"]["cases"] + A55["signatures"]["inv16"]["non_cases"], "source": "Cheng et al., Blood 2025 (expression: Zenodo 14160480)",
                          "how": "Newly diagnosed AML patients of Ruijin Hospital, Shanghai (ages 15 to 80): TPM values scored as uploads by the app's own reader and caller at the app's cut-offs; labels from the paper's "
                                 "gene-fusion and karyotype columns. The APL counts leave out the patients also in the GSE172057 APL series. The rules were committed before the expression file was downloaded (exp55). "
                                 "No signature was trained, calibrated or given a cut-off on these patients. The median marrow had %.0f%% blasts (%d of %d under 20%%)."
                                 % (A55["sample"]["bm_blasts_median_percent"], A55["sample"]["bm_blasts_under_20_percent"], A55["sample"]["patients"])}} if A55 else {}),
    **({"cohort_children": {"name": "TARGET-AML", "patients": TARGET["cohort"]["tumours"], "normal_marrow": TARGET["cohort"]["normal_marrow"], "median_age_years": TARGET["cohort"]["median_age_years"],
                            "how": "GDC open-access STAR counts of primary bone marrow (one per child) and of 'bone marrow normal' (remission marrow); labels from TARGET's clinical supplement (cytogenetics and molecular tests). Nothing here was used to build or calibrate a shipped mutation model or the healthy-vs-AML check; the shipped fusion caller was trained on these children, so the fusion signatures are scored by a copy built without them. APL was excluded from TARGET-AML, so the APL signature has no cases here."}} if TARGET else {}),
    "mutation_words": mutation_words,
    "calibrated_with_tcga": with_tcga,
    "mutation_categories": per_cat,
    "fusions": fusions,
    "healthy_vs_aml_check_on_tcga": gate,
    **({"cohort_amlcg": AMLCG, "mutation_words_amlcg": {**amlcg_words, "genes": len(A32["mutation_genes"]), "rows": A32["mutation_words"]["all_rows"], "mutated": A32["mutation_words"]["all_real"],
                                                       "pooled_auroc": A32["mutation_pooled_auroc"], "reliability": A32["reliability"], "per_gene": A32["mutations"]},
        "healthy_vs_aml_check_on_amlcg": A32["gate"], "survival_on_amlcg": A33, "healthy_vs_aml_check_on_rnaseq_marrow": A34} if AMLCG else {}),
    **({"healthy_vs_aml_check_on_target": TARGET["gate"], "mutations_on_target": TARGET["mutations"]} if TARGET else {}),
}
json.dump(evidence, open(OUT_JSON, "w", encoding="utf-8"), indent=1, ensure_ascii=False); open(OUT_JSON, "a", encoding="utf-8").write("\n")

# ---- the module the report reads: only what it quotes ----
def record(c):
    """One cohort's record of one signature: at its own cut-off, and at the two words the report uses (rated likely; rated possible or more), the real
    cases caught and the patients without it flagged, and what a model that always said "no" would score (plain accuracy, catching none)."""
    lk, ps = c["likely"], c["possible"]
    n, pos = c["patients"], c["positives"]
    return {"patients": n, "positives": pos, "found": c["found"], "false_alarms": c["false_alarms"],
            "rated_likely": {"real": lk["real"], "false": lk["rows"] - lk["real"]},
            "rated_possible_or_more": {"real": lk["real"] + ps["real"], "false": (lk["rows"] + ps["rows"]) - (lk["real"] + ps["real"])},
            "accuracy_if_never_present": round(1 - pos / n, 4)}


slim = {
    "generated": evidence["generated"], "models": evidence["models"],
    "cv": {"name": "BeatAML cross-validation", "specimens": BA_N, "donors": BA_DONORS}, "external": {"name": "TCGA-LAML", "patients": TCGA_N},
    "mutationWords": {tag: {k: {"rows": mutation_words["calibrated_without_tcga"][tag][k]["rows"], "mutated": mutation_words["calibrated_without_tcga"][tag][k]["mutated"]}
                            for k in ("likely", "possible", "unlikely")} for tag in ("cv", "external")},
    "fusions": {n: {"tcga": record(f), "target": record(f["target"]) if f.get("target") else None} for n, f in fusions.items()},
}
if A55:
    slim["shanghai"] = {"name": "Shanghai", "patients": evidence["cohort_shanghai"]["patients"],
                        "note": "They were newly diagnosed patients of one hospital, and the median marrow had %.0f%% blasts." % A55["sample"]["bm_blasts_median_percent"]}
    for n, f in fusions.items():
        slim["fusions"][n]["shanghai"] = record(f["shanghai"])
if "apl_series" in fusions["t15_17"]:
    slim["fusions"]["t15_17"]["aplSeries"] = {k: fusions["t15_17"]["apl_series"][k] for k in ("name", "patients", "found")}
if HELD and "leucegene" in HELD:
    slim["leucegene"] = {"name": "Leucegene", "specimens": evidence["cohort_leucegene"]["specimens"]}
    for n, f in fusions.items():
        slim["fusions"][n]["leucegene"] = record(f["leucegene"])
if TARGET:
    slim["children"] = {"name": "TARGET-AML", "patients": TARGET["cohort"]["tumours"]}
if AMLCG:
    slim["external2"] = {"name": AMLCG["name"], "patients": AMLCG["patients"], "genes": len(A32["mutation_genes"])}
    slim["mutationWords"]["external2"] = amlcg_words
    for n, f in fusions.items():
        slim["fusions"][n]["amlcg"] = record(f["amlcg"]) if f.get("amlcg") else None
    # the engine reads this file (survival and the healthy-vs-AML check quote it); it is also what the tests pin to the evidence record
    amlcg_file = {"schema": 1, "generated": evidence["generated"], "cohort": {k: AMLCG[k] for k in ("name", "patients", "source", "median_age_years")},
                  "survival": {"model": A33["model"], "n": A33["n"], "deaths": A33["deaths"], "arms": A33["arms"], "gain_over_age_eln": A33["gain_over_age_eln"], "auc": A33["auc"], "groups": A33["groups"]},
                  "healthy_vs_aml_check": {"aml_in_amlcg": A32["gate"], "rnaseq_marrow": {k: A34[k] for k in ("model", "zones", "sample_types", "cohorts", "healthy_marrow", "cd34_normal_progenitors", "aml_marrow", "non_aml_disease_marrow")}}}
    json.dump(amlcg_file, open(OUT_AMLCG, "w", encoding="utf-8"), indent=1, ensure_ascii=False); open(OUT_AMLCG, "a", encoding="utf-8").write("\n")
head = ("// GENERATED by scripts/accuracy_audit/make_evidence.py from deliverables/accuracy_evidence.json. Do not edit by hand:\n"
        "// test/validation.test.mjs fails when this file, that record or the shipped models disagree, so a retrained model cannot ship\n"
        "// with the old measurements.\n"
        "// What the report quotes next to its words. mutationWords covers the mutations whose displayed likelihood was not tuned on TCGA-LAML\n"
        "// (all but 8), so its TCGA-LAML column is an independent test; AMLCG (external2) is new to all of them. Fusion counts are each cohort's, at the signatures' own cut-offs,\n"
        "// by copies of each signature built without that cohort (Leucegene's rows are specimens).\n")
open(OUT_JS, "w", encoding="utf-8").write(head + "export const VALIDATION = " + json.dumps(slim, indent=2) + ";\n")
print("wrote", OUT_JSON, "and", OUT_JS)
for k, v in mutation_words.items():
    for tag in ("cv", "external"):
        t = v[tag]; print("%-26s %-8s %2d cats %6d rows | likely %d/%d | possible %d/%d | unlikely %d/%d" % (k, tag, t["categories"], t["rows"], t["likely"]["mutated"], t["likely"]["rows"], t["possible"]["mutated"], t["possible"]["rows"], t["unlikely"]["mutated"], t["unlikely"]["rows"]))
print("fusions:", {n: "found %d/%d, %d false" % (f["found"], f["positives"], f["false_alarms"]) for n, f in fusions.items()})
print("gate:", gate, "| calibrated with TCGA:", with_tcga)
