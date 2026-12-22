"""The shipped fusion signatures on a cohort none of them saw: 361 newly diagnosed AML patients of Ruijin Hospital, Shanghai. THE RULES BELOW WERE WRITTEN AND
COMMITTED BEFORE THE EXPRESSION FILE WAS DOWNLOADED; only the label tables had been read (patients per class).

The cohort: Cheng et al., Blood 2025 (doi 10.1182/blood.2024027692). Expression in TPM from Zenodo record 14160480 (CC BY 4.0); labels from the paper's Dataset S1.
No signature was trained, tuned or given a cut-off on it.

First, a check of the file, fixed now (the St. Jude file, exp53, would have failed it): no negative value, exact zeros present, and every patient's column adding
to 1,000,000 within 2%. If it fails, nothing is scored.

Scored: the released version 4 caller (pipeline/bulk_fusion_caller.pkl) through the app's own reader and caller, each patient's TPM column exactly as an upload,
at the app's cut-offs (APL 0.45; inv(16), t(8;21) and KMT2A 0.50; complex karyotype 0.20). Every patient with RNA-seq is scored; one that cannot be scored counts
as missed if a case and as not flagged otherwise. The signatures learned from read counts, so this also measures what a TPM upload gets (exp52).

Labels: APL PML::RARA; inv(16) CBFB::MYH11; t(8;21) RUNX1::RUNX1T1; KMT2A any KMT2A:: fusion (Gene_fusions column). Complex karyotype or -7/del(7q):
Complex_karyotype or Minus7_7q is 1, unless the patient has a class-defining fusion (PML::RARA, RUNX1::RUNX1T1, CBFB::MYH11, KMT2A, DEK::NUP214, BCR::ABL1,
NUP98::NSD1, RBM15::MRTFA, KAT6A::CREBBP), as pipeline/karyotype_labels.py reads it; a patient with '.' in either column is left out of that label only.

Overlap with GSE172057 (323 APL patients, already used by exp50 and exp54): left out of the APL counts are patients whose clinical record (sex, age, white count,
haemoglobin, platelets, blasts) matches a row of the 655-patient table of Cheng et al., PNAS 2022 (doi 10.1073/pnas.2211429119) marked GSE172057, and any whose
TPM correlates 0.98 or more (Spearman, over the caller's genes) with a GSE172057 sample. Counts with them are printed too.

What this can show: no signature has 100 cases here, so the plan's 95% rule (section 6) cannot be decided by it. It is an independent second cohort: a signature
agrees if both the share of cases found and the share of its flags that are right are 90% or more.

Also scored, deciding nothing: the APL candidate of exp54 (Leucegene added to APL training; it failed its own rule by one false alarm), to see whether, on
patients neither signature was built on, it finds more APL and raises more false alarms than the released one.

Usage (audit environment):  python -I -B -X utf8 exp55_ruijin_fusions.py <TPM .xlsx> <Blood 2025 Dataset S1 .xlsx> <PNAS 2022 Dataset S1 .xlsx> <GSE172057 tpm .txt.gz>
"""
import copy
import hashlib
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
from scipy.special import expit
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

from lib_acc import D, PIPELINE, FUSION_CUT, wilson_lower, wilson_upper, signature_sha

sys.path.insert(0, PIPELINE)
import bulk_fusion_gate_layer as FG
import ingest_patient as IP
import round2_lib as R
from round2_lib import NAMES
import train_fusion_pooled as TP

J = NAMES.index("t15_17")
RELEASED = os.path.join(PIPELINE, "bulk_fusion_caller.pkl")
CLASS_DEFINING = ("PML::RARA", "RUNX1::RUNX1T1", "CBFB::MYH11", "KMT2A::", "DEK::NUP214", "BCR::ABL1", "NUP98::NSD1", "RBM15::MRTFA", "KAT6A::CREBBP")


def rows_of(path, id_col):
    """The data rows of the first sheet of a paper's table, as dicts, from the header row that holds `id_col`."""
    rows = list(openpyxl.load_workbook(path, read_only=True).worksheets[0].iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows[:6]) if id_col in [str(c) for c in r])
    hdr = [str(c) for c in rows[h]]
    return [dict(zip(hdr, r)) for r in rows[h + 1:] if r and r[hdr.index(id_col)] not in (None, "")]


def clinical_key(r):
    def f(x):
        try:
            return "%.2f" % float(x)
        except (TypeError, ValueError):
            return str(x).strip()
    return (str(r["Sex"]).strip(),) + tuple(f(r[k]) for k in ("Age", "WBC", "HGB", "PLT", "BM_blasts"))


def read_matrix(path):
    """Genes by patients, from the deposited spreadsheet: the header row is the one holding the patient ids (T001 ...)."""
    it = openpyxl.load_workbook(path, read_only=True).worksheets[0].iter_rows(values_only=True)
    head = None
    for r in it:
        if sum(bool(re.fullmatch(r"T\d+", str(c).strip())) for c in r) > 50:
            head = [str(c).strip() for c in r]
            break
    assert head, "no row of patient ids found"
    pos = [i for i, c in enumerate(head) if re.fullmatch(r"T\d+", c)]
    genes, values = [], []
    for r in it:
        if r is None or r[0] in (None, ""):
            continue
        genes.append(str(r[0]).strip())
        values.append([r[i] for i in pos])
    X = pd.DataFrame(np.array(values, float), index=pd.Index(genes, name=head[0]), columns=[head[i] for i in pos])
    return X


def one_at_a_time(table, column, tmp):
    one = os.path.join(tmp, "sample.tsv")
    table[[column]].to_csv(one, sep="\t")
    return IP.parse_bulk_expression(one)[0]


def predict(ser, path):
    r = FG.predict_bulk_fusions(ser, model_path=path)
    return {p["fusion"]: p["calibrated_probability"] for p in r["predictions"]} if r.get("available") else {}


def measure(p, y, cut):
    ok = np.isfinite(y)
    p, y = p[ok], y[ok].astype(int)
    said = np.where(np.isfinite(p), p, -1.0) >= cut
    tp, fp, pos, neg = int((said & (y == 1)).sum()), int((said & (y == 0)).sum()), int(y.sum()), int((y == 0).sum())
    ci = lambda k, n: [float(wilson_lower(k, n)), float(wilson_upper(k, n))] if n else None
    return {"found": tp, "cases": pos, "false_alarms": fp, "non_cases": neg, "not_scored": int(np.isnan(p).sum()), "recall": tp / pos if pos else None, "recall_95": ci(tp, pos),
            "precision": tp / (tp + fp) if tp + fp else None, "precision_95": ci(tp, tp + fp), "accuracy": float((said == (y == 1)).mean()), "accuracy_if_never": float(1 - y.mean()),
            "auroc": float(roc_auc_score(y, np.where(np.isfinite(p), p, -1.0))) if 0 < pos < len(y) else None}


def main(tpm_path, labels_path, pnas_path, series_path):
    X = read_matrix(tpm_path)
    sums = X.sum(axis=0)
    check = {"negative_values": int((X.values < 0).sum()), "share_exact_zeros": float((X.values == 0).mean()), "column_sum_min": float(sums.min()), "column_sum_max": float(sums.max())}
    print("file check:", check, "| %d genes, %d patients" % X.shape)
    passed = check["negative_values"] == 0 and check["share_exact_zeros"] > 0 and bool(((sums > 0.98e6) & (sums < 1.02e6)).all())
    out = {"cohort": "Ruijin AML, Cheng et al. Blood 2025 (Zenodo 14160480, TPM)", "file_check": check, "file_check_passed": passed,
           "inputs_sha256": {os.path.basename(p): hashlib.sha256(open(p, "rb").read()).hexdigest() for p in (tpm_path, labels_path, pnas_path, series_path)}}
    res_path = os.path.join(HERE, "results", "exp55_ruijin_fusions.json")
    if not passed:
        print("the file is not plain TPM: nothing is scored")
        with io.open(res_path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(out, fh, indent=1)
        return

    lab = {str(r["Sample_ID"]).strip(): r for r in rows_of(labels_path, "Sample_ID") if str(r["RNA_seq"]).strip() == "1"}
    ids = [c for c in X.columns if c in lab]
    assert len(ids) == len(lab) == X.shape[1], "%d expression columns, %d labelled patients, %d matched" % (X.shape[1], len(lab), len(ids))
    fus = [str(lab[i]["Gene_fusions"]).strip() for i in ids]
    Y = {"t15_17": np.array([float(f == "PML::RARA") for f in fus]), "inv16": np.array([float(f == "CBFB::MYH11") for f in fus]),
         "t8_21": np.array([float(f == "RUNX1::RUNX1T1") for f in fus]), "kmt2a": np.array([float(f.startswith("KMT2A::")) for f in fus])}
    cd = []
    for i, f in zip(ids, fus):
        ck, m7 = str(lab[i]["Complex_karyotype"]).strip(), str(lab[i]["Minus7_7q"]).strip()
        if ck == "." or m7 == ".":
            cd.append(np.nan)
        else:
            cd.append(float((ck == "1" or m7 == "1") and not f.startswith(CLASS_DEFINING)))
    Y["complex_or_del7"] = np.array(cd)

    # the APL patients already in GSE172057
    marked = {clinical_key(r) for r in rows_of(pnas_path, "SampleID") if str(r["Previously reported data"]).strip() == "GSE172057"}
    by_record = np.array([clinical_key(lab[i]) in marked for i in ids])
    with open(RELEASED, "rb") as fh:
        released = pickle.load(fh)
    z = np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)
    ens2sym = {str(e): str(s) for e, s in zip(z["genes"], z["sym"])}

    def by_symbol(table):
        t = table.copy()
        t.index = [ens2sym.get(str(g).split(".")[0], str(g)) for g in t.index]
        return t.groupby(level=0, sort=False).sum()

    mine, series = by_symbol(X), by_symbol(pd.read_csv(series_path, sep="\t", index_col=0))
    common = [g for g in released["genes_sym"] if g in mine.index and g in series.index]

    def unit_ranks(M):
        r = np.apply_along_axis(rankdata, 1, M)
        r = r - r.mean(axis=1, keepdims=True)
        return r / np.maximum(np.linalg.norm(r, axis=1, keepdims=True), 1e-12)

    best = (unit_ranks(mine.loc[common, ids].values.T) @ unit_ranks(series.loc[common].values.T).T).max(axis=1)
    by_expression = best >= 0.98
    overlap = by_record | by_expression
    out["overlap_with_GSE172057"] = {"by_clinical_record": int(by_record.sum()), "by_expression_0.98": int(by_expression.sum()), "left_out_of_APL": int(overlap.sum()),
                                     "panel_genes_compared": len(common), "highest_correlation_of_the_record_matches": sorted(round(float(v), 3) for v in best[by_record]),
                                     "highest_correlation_percentiles_of_the_others_50_99_100": [round(float(v), 3) for v in np.percentile(best[~by_record], [50, 99, 100])]}
    print("GSE172057 overlap:", out["overlap_with_GSE172057"])

    # the APL candidate of exp54, rebuilt the same way
    cs = R.load_all()
    cs["Leucegene"] = R.load_leucegene()
    elig = TP.eligible_beataml(cs)
    panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
    pre = R.precompute(cs, panel)
    old = released["models"]["t15_17"]
    check_rebuild = TP.train(cs, pre, panel, ["BeatAML", "TCGA-LAML"], J, elig)
    assert np.allclose(old["coef"], check_rebuild["coef"], atol=1e-4), "the rebuild does not reproduce the released APL signature"
    m = TP.train(cs, pre, panel, ["BeatAML", "TCGA-LAML", "Leucegene"], J, elig)
    pkg = copy.deepcopy(released)
    pkg["models"]["t15_17"] = dict(old, coef=m["coef"], intercept=m["intercept"], mu=m["mu"], sd=m["sd"], ref_med=m["ref_med"], platt_a=m["platt_a"], platt_b=m["platt_b"],
                                   oof_sorted=np.sort(m["oof"]).astype(np.float32), cv_auroc=round(float(roc_auc_score(m["y"], m["oof"])), 4),
                                   cv_auprc=round(float(average_precision_score(m["y"], m["oof"])), 4),
                                   cv_brier=round(float(brier_score_loss(m["y"], expit(m["platt_a"] * m["oof"] + m["platt_b"]))), 4), n_train=int(len(m["y"])), n_pos=int(m["y"].sum()))
    tmp = tempfile.mkdtemp()
    cand = os.path.join(tmp, "candidate.pkl")
    with open(cand, "wb") as fh:
        pickle.dump(pkg, fh)

    P = {n: np.full(len(ids), np.nan) for n in NAMES}
    Pc = np.full(len(ids), np.nan)
    gate = []
    for k, sid in enumerate(ids):
        ser = one_at_a_time(X, sid, tmp)
        for n, v in predict(ser, RELEASED).items():
            P[n][k] = v
        Pc[k] = predict(ser, cand).get("t15_17", np.nan)
        g = FG.score_bulk_control_gate(ser)
        gate.append(g.get("call") if g.get("available") else "not scored")
    out["signature_sha256"] = {n: signature_sha(released, n) for n in NAMES}
    out["gate"] = {c: gate.count(c) for c in sorted(set(gate))}
    # added after the audit, describing the patients (decides nothing): how blast-rich the marrows are, which the labels table gives
    blasts = np.array([float(lab[i]["BM_blasts"]) for i in ids])
    out["sample"] = {"patients": len(ids), "bm_blasts_median_percent": float(np.median(blasts)), "bm_blasts_under_20_percent": int((blasts < 20).sum())}

    keep_apl = ~overlap
    out["signatures"] = {}
    for n in NAMES:
        y = np.where(keep_apl, Y[n], np.nan) if n == "t15_17" else Y[n]
        v = measure(P[n], y, FUSION_CUT[n])
        v["agrees_second_cohort"] = bool(v["recall"] is not None and v["precision"] is not None and v["recall"] >= 0.9 and v["precision"] >= 0.9)
        for word, low in (("rated_likely", 0.50), ("rated_possible_or_more", 0.20)):      # added after the first run: the report quotes these; they decide nothing
            said = np.where(np.isfinite(P[n]), P[n], -1.0) >= low
            v[word] = {"real": int((said & (y == 1)).sum()), "false": int((said & (y == 0)).sum())}
        out["signatures"][n] = v
    out["t15_17_with_overlap_patients"] = measure(P["t15_17"], Y["t15_17"], FUSION_CUT["t15_17"])
    out["apl_candidate_exp54"] = measure(Pc, np.where(keep_apl, Y["t15_17"], np.nan), FUSION_CUT["t15_17"])
    for n, v in list(out["signatures"].items()) + [("APL candidate (exp54)", out["apl_candidate_exp54"])]:
        print("%-22s found %3d of %3d, false alarms %3d of %3d | recall %s precision %s | accuracy %.1f%% (always no %.1f%%) AUROC %s" % (
            n, v["found"], v["cases"], v["false_alarms"], v["non_cases"], "-" if v["recall"] is None else "%.1f%%" % (100 * v["recall"]),
            "-" if v["precision"] is None else "%.1f%%" % (100 * v["precision"]), 100 * v["accuracy"], 100 * v["accuracy_if_never"], "-" if v["auroc"] is None else "%.3f" % v["auroc"]))
    print("healthy-vs-AML check:", out["gate"])
    with io.open(res_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    # per-patient likelihoods, kept outside the repository
    with io.open(os.path.join(D, "exp55_per_sample.json"), "w", encoding="utf-8") as fh:
        json.dump([{"id": s, "fusion": f, "apl_candidate": None if np.isnan(c) else float(c), **{n: None if np.isnan(P[n][k]) else float(P[n][k]) for n in NAMES}}
                   for k, (s, f, c) in enumerate(zip(ids, fus, Pc))], fh)


if __name__ == "__main__":
    main(*sys.argv[1:5])
