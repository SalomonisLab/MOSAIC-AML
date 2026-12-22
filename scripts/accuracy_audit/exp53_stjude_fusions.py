"""The shipped fusion signatures on a large children's cohort none of them ever saw. THE RULES BELOW WERE WRITTEN, AND COMMITTED, BEFORE THE COHORT'S EXPRESSION
DATA WAS DOWNLOADED. Only its labels had been looked at (counts by category and source, to see whether it was large enough to test anything).

ADDED AFTER AN AUDIT, so not part of the rules: the result is NOT COUNTED (ACCURACY_PLAN.md section 17). The study's expression file holds voom log2 CPM corrected
with ComBat for strand and for TARGET against the rest, so the test patients were adjusted together with the children the signatures trained on; and the duplicate
screen below misses most known TARGET children (ages are rounded to 0.1 year).

The cohort: St. Jude pediatric AML, Umeda et al., Nature Genetics 2024 (cBioPortal study aml_stjude_2024; CPM expression; molecular categories from RNA-seq,
WGS and WES; karyotype strings from the paper's Supplementary Table 1). Included: samples whose timepoint is Diagnosis and whose patient source is not TARGET
(TARGET-AML children trained the signatures). One sample a patient. Left out also, as possible TARGET-AML children listed under another source: a sample whose
sex, age at diagnosis (to 0.02 years) and white count (to 0.05) match a TARGET-AML child's clinical record, or whose ranks over the signatures' panel genes
correlate 0.98 or more (Spearman) with a TARGET-AML primary marrow. The numbers left out by each are printed.

What is scored: the released version 4 caller (pipeline/bulk_fusion_caller.pkl) through the app's own reader and caller, each sample's CPM column exactly as an
upload, at the app's cut-offs (APL 0.45, inv(16), t(8;21) and KMT2A 0.50, complex 0.20). Version 3 (tag v0.2.11, given as a file) is scored on the same samples
beside it, to say whether version 4's change holds on new children. No signature, cut-off or label rule is changed after the results are seen.

Labels (cases; every other sample is a non-case unless left out):
  APL: category APL.
  inv(16): CBFB::MYH11. Left out: CBFB-GDXY (a CBFB alteration that is not the inversion).
  t(8;21): RUNX1::RUNX1T1. Left out: RUNX1::RUNX1T1::like (no fusion found).
  KMT2A: KMT2Ar (rearrangements; a KMT2A partial tandem duplication is not one).
  Complex karyotype / -7 / del(7q): the repository's karyotype reader (pipeline/karyotype_labels.py), as for TARGET-AML; a karyotype with a class-defining
    abnormality (category RUNX1::RUNX1T1, CBFB::MYH11, KMT2Ar, DEK::NUP214 or APL, or one the reader finds in the string) is a non-case. Left out: samples
    whose karyotype string does not start with a chromosome count (not available, a note instead of ISCN, failed).
A case that cannot be scored counts as missed; a non-case that cannot be scored counts as not flagged; both are counted and printed.

The plan's 95% rule (ACCURACY_PLAN.md section 6) can be decided here only for a signature with at least 100 cases and 100 non-cases among the included
samples; by the label counts that is KMT2A alone. It is met if the lower bounds of the 95% interval of recall and of precision are both 90% or more here and
a second independent cohort agrees with point estimates of 90% or more. For the other signatures this cohort is a further independent check, not a decision.
The healthy-vs-AML check is also run on every included sample (all are AML, so this measures only how often it wrongly clears a leukaemia).

Usage:  python -I -B -X utf8 exp53_stjude_fusions.py <study folder of aml_stjude_2024> <Umeda MOESM4_ESM.xlsx> <version 3 caller .pkl>
(audit environment: MOSAIC_AUDIT_DATA with ext_genes.npz, ext_target.npz, target.npz; MOSAIC_TARGET_DIR with the TARGET clinical files)
"""
import io
import json
import os
import pickle
import re
import sys
import tempfile
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

from lib_acc import D, PIPELINE, TARGET_DIR, FUSION_CUT, wilson_lower, wilson_upper, signature_sha

sys.path.insert(0, PIPELINE)
import bulk_fusion_gate_layer as FG
import ingest_patient as IP
import karyotype_labels as KL

CUT = FUSION_CUT
NAMES = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
CASE = {"t15_17": {"APL"}, "inv16": {"CBFB::MYH11"}, "t8_21": {"RUNX1::RUNX1T1"}, "kmt2a": {"KMT2Ar"}}
LEFT = {"inv16": {"CBFB-GDXY"}, "t8_21": {"RUNX1::RUNX1T1::like"}}
CLASS_CATEGORIES = {"RUNX1::RUNX1T1", "CBFB::MYH11", "KMT2Ar", "DEK::NUP214", "APL"}
ISCN = "ISCN (The International System for Human Cytogenomic Nomenclature)"


def clinical_table(path):
    with io.open(path, encoding="utf-8") as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str)


def num(v):
    try:
        return float(str(v).strip())
    except Exception:
        return np.nan


def target_children():
    """(sex, age in years, white count) of every TARGET-AML child's clinical record."""
    cl = pd.concat([pd.read_excel(os.path.join(TARGET_DIR, "clinical", "TARGET_AML_ClinicalData_%s_20230720.xlsx" % f), sheet_name="Clinical Data")
                    for f in ("Discovery", "Validation", "AML1031")], ignore_index=True).drop_duplicates("TARGET USI")
    return [(str(s).strip().lower(), num(a) / 365.25, num(w)) for s, a, w in zip(cl["Gender"], cl["Age at Diagnosis in Days"], cl["WBC at Diagnosis"])]


def ranks(M):
    R = np.apply_along_axis(rankdata, 1, M)
    R = R - R.mean(axis=1, keepdims=True)
    return R / np.maximum(np.linalg.norm(R, axis=1, keepdims=True), 1e-12)


def main(study, table1, v3_path):
    # ------------------------------------------------------------------------------------------------ who is included
    s = clinical_table(os.path.join(study, "data_clinical_sample.txt"))
    p = clinical_table(os.path.join(study, "data_clinical_patient.txt"))
    m = s.merge(p, on="PATIENT_ID", how="left", suffixes=("", "_patient"))
    need = ["SAMPLE_ID", "PATIENT_ID", "TIMEPOINT", "PATIENT_SOURCE", "MOLECULAR_CATEGORY", "SEX", "DIAGNOSIS_AGE", "WBC"]
    missing = [c for c in need if c not in m.columns]
    assert not missing, "clinical columns missing: %s (have %s)" % (missing, list(m.columns))
    print("samples in the study: %d" % len(m))
    m = m[m["TIMEPOINT"].astype(str).str.strip() == "Diagnosis"]
    m = m[~m["PATIENT_SOURCE"].astype(str).str.contains("TARGET")]
    m = m.sort_values("SAMPLE_ID").drop_duplicates("PATIENT_ID")
    print("diagnosis samples not from TARGET, one a patient: %d" % len(m))
    kids = target_children()
    def like_target(row):
        sex, age, wbc = str(row["SEX"]).strip().lower(), num(row["DIAGNOSIS_AGE"]), num(row["WBC"])
        return any(sx == sex and abs(a - age) <= 0.02 and abs(w - wbc) <= 0.05 for sx, a, w in kids if np.isfinite(a) and np.isfinite(w))
    meta_dup = m.apply(like_target, axis=1)
    print("left out, matching a TARGET child's sex, age and white count: %d" % int(meta_dup.sum()))
    m = m[~meta_dup]

    # ------------------------------------------------------------------------------------------------ expression
    head = pd.read_csv(os.path.join(study, "data_mrna_seq_cpm.txt"), sep="\t", nrows=0)
    gene_col = "Hugo_Symbol"
    wanted = [i for i in m["SAMPLE_ID"] if i in head.columns]
    print("included samples with expression: %d of %d" % (len(wanted), len(m)))
    m = m[m["SAMPLE_ID"].isin(wanted)].reset_index(drop=True)
    X = pd.read_csv(os.path.join(study, "data_mrna_seq_cpm.txt"), sep="\t", usecols=[gene_col] + wanted)
    X = X.dropna(subset=[gene_col]).groupby(gene_col, sort=False).sum()
    with open(os.path.join(PIPELINE, "bulk_fusion_caller.pkl"), "rb") as fh:
        v4 = pickle.load(fh)
    assert str(v4.get("version", "")).startswith("4"), "the shipped caller is not version 4"

    # duplicates by expression
    z = np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)
    esym = [str(g) for g in z["sym"]]
    t = np.load(os.path.join(D, "ext_target.npz"), allow_pickle=True)
    tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
    tum = (tg["kind"].astype(str) == "tumour") & t["found"]
    T = t["X"][tum].astype(np.float64)
    panel = [str(g) for g in v4["genes_sym"]]
    col = {}
    for i, g in enumerate(esym):
        col.setdefault(g, i)
    common = [g for g in panel if g in col and g in X.index]
    print("panel genes in both (for the duplicate screen): %d of %d" % (len(common), len(panel)))
    A = ranks(X.loc[common, list(m["SAMPLE_ID"])].values.T.astype(np.float64))
    B = ranks(T[:, [col[g] for g in common]])
    best = (A @ B.T).max(axis=1)
    print("highest rank correlation with a TARGET child, percentiles 50/90/99/100: %s" % ", ".join("%.3f" % q for q in np.percentile(best, [50, 90, 99, 100])))
    print("left out, 0.98 or more: %d" % int((best >= 0.98).sum()))
    m = m[best < 0.98].reset_index(drop=True)
    print("scored: %d samples" % len(m))
    # added after the first run, to show the cohort is new to the other training cohorts too; reported only, nothing is left out for it
    A = A[best < 0.98]
    for other in ("ext_ba", "ext_tcga", "ext_leucegene"):
        o = np.load(os.path.join(D, other + ".npz"), allow_pickle=True)["X"].astype(np.float64)
        print("highest rank correlation with a specimen of %s: %.3f" % (other[4:], (A @ ranks(o[:, [col[g] for g in common]]).T).max()))

    # ------------------------------------------------------------------------------------------------ labels
    rows = list(openpyxl.load_workbook(table1, read_only=True)["Supplementary Table 1"].iter_rows(values_only=True))
    hdr = list(rows[1])
    iscn = {str(r[hdr.index("Patient")]): str(r[hdr.index(ISCN)] or "") for r in rows[2:]}
    cat = m["MOLECULAR_CATEGORY"].astype(str).str.strip().values
    Y = {}
    for n in NAMES[:4]:
        y = np.array([1.0 if c in CASE[n] else 0.0 for c in cat])
        y[[c in LEFT.get(n, set()) for c in cat]] = np.nan
        Y[n] = y
    cd7 = np.full(len(m), np.nan)
    for i, (sid, c) in enumerate(zip(m["SAMPLE_ID"], cat)):
        k = iscn.get(sid, "")
        if not re.match(r"^\s*\d{2}", k):
            continue
        has, d7, comp = KL.parse_iscn_complex_or_del7(k)
        v = KL.complex_or_del7(has, d7, comp, c in CLASS_CATEGORIES or KL.class_defining(k))
        cd7[i] = np.nan if v is None else v
    Y["complex_or_del7"] = cd7

    # ------------------------------------------------------------------------------------------------ scoring
    probs = {ver: {n: np.full(len(m), np.nan) for n in NAMES} for ver in ("v4", "v3")}
    gate = []
    with tempfile.TemporaryDirectory() as tmp:
        for i, sid in enumerate(m["SAMPLE_ID"]):
            one = os.path.join(tmp, "sample.tsv")
            X[[sid]].to_csv(one, sep="\t")
            ser = IP.parse_bulk_expression(one)[0]
            for ver, path in (("v4", os.path.join(PIPELINE, "bulk_fusion_caller.pkl")), ("v3", v3_path)):
                r = FG.predict_bulk_fusions(ser, model_path=path)
                if r.get("available"):
                    for q in r["predictions"]:
                        probs[ver][q["fusion"]][i] = q["calibrated_probability"]
            g = FG.score_bulk_control_gate(ser)
            gate.append(g.get("call") if g.get("available") else "not scored")
            if (i + 1) % 100 == 0:
                print("  scored %d" % (i + 1), flush=True)

    # ------------------------------------------------------------------------------------------------ results
    out = {"cohort": "St. Jude pediatric AML (cBioPortal aml_stjude_2024), diagnosis, not TARGET", "scored": int(len(m)), "cut_offs": CUT,
           "signature_sha256": {n: signature_sha(v4, n) for n in NAMES}, "signatures": {}}      # make_evidence.py checks the shipped signatures are these
    interval = lambda k, n: [float(wilson_lower(k, n)), float(wilson_upper(k, n))]
    for n in NAMES:
        y = Y[n]
        ok = np.isfinite(y)
        res = {"cases": int((y[ok] == 1).sum()), "non_cases": int((y[ok] == 0).sum()), "left_out": int((~ok).sum())}
        for ver in ("v4", "v3"):
            pr = probs[ver][n][ok]
            yy = y[ok].astype(int)
            call = np.where(np.isfinite(pr), pr, -1.0) >= CUT[n]
            tp, fp = int((call & (yy == 1)).sum()), int((call & (yy == 0)).sum())
            res[ver] = {"found": tp, "false_alarms": fp, "not_scored": int(np.isnan(pr).sum()),
                        "recall": tp / max(res["cases"], 1), "recall_95": interval(tp, res["cases"]),
                        "precision": tp / (tp + fp) if tp + fp else None, "precision_95": interval(tp, tp + fp) if tp + fp else None,
                        "accuracy": float(((call.astype(int)) == yy).mean()), "accuracy_if_never": float(1 - yy.mean()),
                        "auroc": float(roc_auc_score(yy, np.where(np.isfinite(pr), pr, -1.0))) if 0 < yy.sum() < len(yy) else None}
            for word, low in (("rated_likely", 0.50), ("rated_possible_or_more", 0.20)):      # added after the first run: the report quotes these
                said = np.where(np.isfinite(pr), pr, -1.0) >= low
                res[ver][word] = {"real": int((said & (yy == 1)).sum()), "false": int((said & (yy == 0)).sum())}
        out["signatures"][n] = res
        for ver in ("v4", "v3"):
            v = res[ver]
            print("%-16s %s: found %3d of %3d (%.1f%%, %.1f-%.1f), false alarms %3d of %3d, precision %s, accuracy %.1f%% (always no %.1f%%), AUROC %s" % (
                n, ver, v["found"], res["cases"], 100 * v["recall"], 100 * v["recall_95"][0], 100 * v["recall_95"][1], v["false_alarms"], res["non_cases"],
                "-" if v["precision"] is None else "%.1f%% (%.1f-%.1f)" % (100 * v["precision"], 100 * v["precision_95"][0], 100 * v["precision_95"][1]),
                100 * v["accuracy"], 100 * v["accuracy_if_never"], "-" if v["auroc"] is None else "%.3f" % v["auroc"]))
    k = out["signatures"]["kmt2a"]["v4"]
    enough = out["signatures"]["kmt2a"]["cases"] >= 100 and out["signatures"]["kmt2a"]["non_cases"] >= 100
    out["kmt2a_rule"] = {"enough_cases": bool(enough), "both_lower_bounds_90": bool(enough and k["recall_95"][0] >= 0.90 and k["precision_95"] and k["precision_95"][0] >= 0.90)}
    print("KMT2A against the 95%% rule here: %s" % out["kmt2a_rule"])
    out["healthy_vs_aml_check"] = {c: int(sum(g == c for g in gate)) for c in sorted(set(map(str, gate)))}
    print("healthy-vs-AML check on these AML samples: %s" % out["healthy_vs_aml_check"])
    with io.open(os.path.join(D, "exp53_per_sample.json"), "w", encoding="utf-8") as fh:     # per-child scores stay out of the repository
        json.dump([{"sample": sid, "category": c, **{n: (None if not np.isfinite(probs["v4"][n][i]) else round(float(probs["v4"][n][i]), 4)) for n in NAMES}}
                   for i, (sid, c) in enumerate(zip(m["SAMPLE_ID"], cat))], fh)
    with io.open(os.path.join(HERE, "results", "exp53_stjude_fusions.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
