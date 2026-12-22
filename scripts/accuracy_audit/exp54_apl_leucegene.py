"""The APL signature with Leucegene added to its training. THE RULES BELOW WERE WRITTEN AND COMMITTED BEFORE ANY OF THE CANDIDATE'S NUMBERS WERE COMPUTED.

Why: the released APL signature finds 290 of the 323 APL patients of GSE172057 (exp50). It learned from 34 APL specimens of BeatAML and TCGA-LAML; Leucegene has 30
more. Adding them was measured once (exp45, committed before GSE172057 had been scored) and left out because it found no more of the TCGA-LAML cases, the only
held-out APL cases there were then. GSE172057 has not been scored with it. It is the second idea tried on GSE172057 (exp51 tried training on diluted samples), so a
pass here is a test of one of two ideas, not a first look.

Candidate: the recipe of train_fusion_pooled.py unchanged, the APL signature trained on BeatAML, TCGA-LAML and Leucegene; cut-off 0.45 unchanged; nothing tuned.
The released signature is rebuilt by the same code first and must reproduce the released one.

Adopted only if all of these hold:
  1. GSE172057 (all 323, one file a patient through the app's reader, as exp50 scores it): the candidate finds more than the released signature.
  2. Samples without APL from cohorts the candidate did not train on: no more false alarms than the released signature in each of TARGET-AML (one a child; the
     study excluded APL), FIMM, AMLCG, St. Jude (exp53's patients without APL), and the healthy, CMML, MDS and normal CD34+ marrows of each series of build_healthy.py.
  3. TCGA-LAML, by copies trained without it: found not lower, false alarms not higher.
  4. BeatAML, out of fold: found not lower, false alarms not higher.
Reported, deciding nothing: St. Jude's APL patients; the AML marrows of build_healthy.py (their APL status is not labelled); the counts at 0.20 and 0.50;
Leucegene (by a copy built without it the candidate is the released signature).
A sample that cannot be scored counts as missed if it has APL and as not flagged if it does not; how many is printed.

Usage (audit environment):  python -I -B -X utf8 exp54_apl_leucegene.py <GSE172057_RNAseq_Expression.tpm.txt.gz> <aml_stjude_2024 study folder>
"""
import copy
import io
import json
import os
import pickle
import sys
import tempfile
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

from lib_acc import D, PIPELINE, FUSION_CUT, wilson_lower, wilson_upper, one_row_per_child

sys.path.insert(0, PIPELINE)
import bulk_fusion_gate_layer as FG
import ingest_patient as IP
import round2_lib as R
from round2_lib import NAMES
import train_fusion_pooled as TP

J = NAMES.index("t15_17")
CUT = FUSION_CUT["t15_17"]
RELEASED = os.path.join(PIPELINE, "bulk_fusion_caller.pkl")


def score(series_list, path):
    """The APL probability of each expression series by the caller package at `path` (nan where it cannot be scored)."""
    out = []
    for ser in series_list:
        try:
            r = FG.predict_bulk_fusions(ser, model_path=path)
        except Exception:
            r = {"available": False}
        out.append({p["fusion"]: p["calibrated_probability"] for p in r["predictions"]}["t15_17"] if r.get("available") else np.nan)
    return np.array(out, float)


def read_as_upload(table, columns, tmp):
    """Each column written as a one-patient file and read by the app's own reader, as exp50 and exp53 do."""
    out = []
    for c in columns:
        one = os.path.join(tmp, "sample.tsv")
        table[[c]].to_csv(one, sep="\t")
        try:
            out.append(IP.parse_bulk_expression(one)[0])
        except Exception:
            out.append(pd.Series(dtype=float))
    return out


def counts(p, y):
    """found / cases and false alarms / non-cases at the cut-off; unscored counts as not flagged."""
    said = np.where(np.isfinite(p), p, -1.0) >= CUT
    pos, neg = y == 1, y == 0
    r = {"found": int((said & pos).sum()), "cases": int(pos.sum()), "false_alarms": int((said & neg).sum()), "non_cases": int(neg.sum()),
         "not_scored": int(np.isnan(p[pos | neg]).sum())}
    for t in (0.20, 0.50):
        s = np.where(np.isfinite(p), p, -1.0) >= t
        r["at_%.2f" % t] = [int((s & pos).sum()), int((s & neg).sum())]
    return r


def main(series_path, study):
    cs = R.load_all()
    cs["Leucegene"] = R.load_leucegene()
    elig = TP.eligible_beataml(cs)
    panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
    pre = R.precompute(cs, panel)
    with open(RELEASED, "rb") as fh:
        released = pickle.load(fh)

    members = {"released": ["BeatAML", "TCGA-LAML"], "candidate": ["BeatAML", "TCGA-LAML", "Leucegene"]}
    final = {k: TP.train(cs, pre, panel, v, J, elig) for k, v in members.items()}
    held_tcga = {k: TP.train(cs, pre, panel, [n for n in v if n != "TCGA-LAML"], J, elig) for k, v in members.items()}
    old = released["models"]["t15_17"]
    assert np.allclose(old["coef"], final["released"]["coef"], atol=1e-4) and abs(old["intercept"] - final["released"]["intercept"]) < 1e-4, \
        "the rebuild does not reproduce the released APL signature"

    out = {"cut_off": CUT, "trained_on": members, "rows": {k: [int(len(m["y"])), int(m["y"].sum())] for k, m in final.items()}, "tests": {}}
    tmp = tempfile.mkdtemp()
    paths = {"released": RELEASED}
    pkg = copy.deepcopy(released)
    m = final["candidate"]
    pc = expit(m["platt_a"] * m["oof"] + m["platt_b"])
    pkg["models"]["t15_17"] = dict(old, coef=m["coef"], intercept=m["intercept"], mu=m["mu"], sd=m["sd"], ref_med=m["ref_med"], platt_a=m["platt_a"], platt_b=m["platt_b"],
                                   oof_sorted=np.sort(m["oof"]).astype(np.float32), cv_auroc=round(float(roc_auc_score(m["y"], m["oof"])), 4),
                                   cv_auprc=round(float(average_precision_score(m["y"], m["oof"])), 4), cv_brier=round(float(brier_score_loss(m["y"], pc)), 4),
                                   n_train=int(len(m["y"])), n_pos=int(m["y"].sum()))
    paths["candidate"] = os.path.join(tmp, "candidate.pkl")
    with open(paths["candidate"], "wb") as fh:
        pickle.dump(pkg, fh)

    def add(name, series, y):
        out["tests"][name] = {k: counts(score(series, paths[k]), y) for k in ("released", "candidate")}
        a, b = out["tests"][name]["released"], out["tests"][name]["candidate"]
        print("%-34s found %3d -> %3d of %3d | false alarms %3d -> %3d of %4d" % (name, a["found"], b["found"], a["cases"], a["false_alarms"], b["false_alarms"], a["non_cases"]), flush=True)

    # 1. GSE172057
    table = pd.read_csv(series_path, sep="\t", index_col=0)
    cols = [c for c in table.columns]
    assert len(cols) == 323
    add("GSE172057", read_as_upload(table, cols, tmp), np.ones(len(cols)))

    # 2. cohorts the candidate did not train on
    ens = [str(g) for g in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
    tg = cs["TARGET-AML"]
    one = one_row_per_child(tg["ids"], np.ones(len(tg["ids"]), bool))
    Xt = tg["X"][one]
    add("TARGET-AML (one a child)", [pd.Series(x, index=ens) for x in Xt], np.zeros(len(Xt)))
    fimm = cs["FIMM"]
    add("FIMM", [pd.Series(x, index=ens) for x in fimm["X"]], np.where(np.isfinite(fimm["fus"][:, J]), fimm["fus"][:, J], np.nan))
    am = np.load(os.path.join(D, "amlcg.npz"), allow_pickle=True)
    add("AMLCG", [pd.Series(x, index=[str(g) for g in am["genes"]]) for x in am["X"]], np.zeros(len(am["X"])))
    with open(os.path.join(D, "exp53_per_sample.json"), encoding="utf-8") as fh:
        sj = json.load(fh)
    with open(os.path.join(study, "data_mrna_seq_cpm.txt"), encoding="utf-8") as fh:
        cpm = pd.read_csv(io.StringIO("".join(line for line in fh if not line.startswith("#"))), sep="\t")
    cpm = cpm.set_index(cpm.columns[0])
    ids = [r["sample"] for r in sj]
    add("St. Jude", read_as_upload(cpm, ids, tmp), np.array([1.0 if r["category"] == "APL" else 0.0 for r in sj]))
    hm = np.load(os.path.join(D, "healthy_marrow.npz"), allow_pickle=True)
    for c in sorted({k.split("__")[0] for k in hm.files}):
        X, genes, labels = hm[c + "__X"], [str(g) for g in hm[c + "__genes"]], hm[c + "__labels"].astype(str)
        for lb in sorted(set(labels)):
            rows = np.where(labels == lb)[0]
            series = [pd.Series(X[i].astype(float), index=genes) for i in rows]
            if lb.startswith("AML"):
                out.setdefault("aml_marrows_apl_status_unknown", {})["%s %s" % (c, lb)] = {k: int((np.nan_to_num(score(series, paths[k]), nan=-1) >= CUT).sum()) for k in paths} | {"n": int(len(rows))}
            else:
                add("%s %s" % (c, lb), series, np.zeros(len(rows)))

    # 3. TCGA-LAML by copies trained without it, 4. BeatAML out of fold, and Leucegene (information)
    y_tcga = cs["TCGA-LAML"]["fus"][:, J]
    out["tests"]["TCGA-LAML (copy without it)"] = {k: counts(TP.predict(held_tcga[k], panel, pre["TCGA-LAML"]), y_tcga) for k in members}
    out["tests"]["BeatAML (out of fold)"] = {}
    for k, mm in final.items():
        rows = mm["cohort"] == "BeatAML"
        out["tests"]["BeatAML (out of fold)"][k] = counts(expit(mm["platt_a"] * mm["oof"][rows] + mm["platt_b"]), mm["y"][rows].astype(float))
    out["leucegene_by_a_copy_without_it"] = counts(TP.predict(final["released"], panel, pre["Leucegene"]), cs["Leucegene"]["fus"][:, J])
    for name in ("TCGA-LAML (copy without it)", "BeatAML (out of fold)"):
        a, b = out["tests"][name]["released"], out["tests"][name]["candidate"]
        print("%-34s found %3d -> %3d of %3d | false alarms %3d -> %3d of %4d" % (name, a["found"], b["found"], a["cases"], a["false_alarms"], b["false_alarms"], a["non_cases"]))

    # the rules fixed beforehand
    t = out["tests"]
    more = t["GSE172057"]["candidate"]["found"] > t["GSE172057"]["released"]["found"]
    held = {n: v for n, v in t.items() if n not in ("GSE172057", "TCGA-LAML (copy without it)", "BeatAML (out of fold)")}
    no_more_alarms = {n: v["candidate"]["false_alarms"] <= v["released"]["false_alarms"] for n, v in held.items()}
    own = {n: t[n]["candidate"]["found"] >= t[n]["released"]["found"] and t[n]["candidate"]["false_alarms"] <= t[n]["released"]["false_alarms"]
           for n in ("TCGA-LAML (copy without it)", "BeatAML (out of fold)")}
    g = t["GSE172057"]["candidate"]
    out["series_recall"] = {"found": g["found"], "of": g["cases"], "low": float(wilson_lower(g["found"], g["cases"])), "high": float(wilson_upper(g["found"], g["cases"]))}
    out["rules"] = {"1_more_in_GSE172057": bool(more), "2_no_more_false_alarms": {n: bool(v) for n, v in no_more_alarms.items()},
                    "3_and_4_not_worse": {n: bool(v) for n, v in own.items()}}
    out["adopted"] = bool(more and all(no_more_alarms.values()) and all(own.values()))
    print("St. Jude APL, released and candidate:", t["St. Jude"]["released"]["found"], t["St. Jude"]["candidate"]["found"], "of", t["St. Jude"]["released"]["cases"])
    print("AML marrows flagged:", out.get("aml_marrows_apl_status_unknown"))
    print("rules:", out["rules"])
    print("adopted:", out["adopted"])
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with io.open(os.path.join(HERE, "results", "exp54_apl_leucegene.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
