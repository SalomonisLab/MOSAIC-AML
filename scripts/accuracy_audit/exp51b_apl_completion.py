"""What exp51's plan listed for the APL signature and its test stage did not print, run before deciding whether to adopt the APL change. Written after the
test stage, and said so; nothing is fitted or chosen here.

1. TARGET-AML (each child once) is among the test sets in exp51's plan, but the test code skipped it for APL (the APL signature has no TARGET-AML in its
   training, so the final model is the copy to use).
2. "The diluted non-carriers are reported there too": patients without APL mixed with the test normals at 0.3 and 0.5, current and new APL model.
3. Extra, not in the plan: the CMML, MDS, healthy, AML and CD34+ marrows of GSE249547, GSE264117 and GSE327386 (of these only two thirds of the healthy ones
   were used in the new model's mixtures).
The adoption rule is exp51's: adopt only if on every test set the found count is not lower and false alarms are not higher.

Usage (audit environment):  python -I -B -X utf8 exp51b_apl_completion.py
"""
import io
import json
import os
import sys
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np

import exp51_dilution as E
import train_fusion_pooled as TF
from lib_acc import D, one_row_per_child
from round2_lib import NAMES

CAT = "t15_17"
SETTING = (3, 0.10, 0.60)


def marrows(w):
    """(rank-probit rows, cohort, label) of every marrow of the three public series, on the panel, missing genes filled as in exp51."""
    g = np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)
    ens = [str(x).split(".")[0] for x in g["genes"]]
    sym = [str(x) for x in g["sym"]]
    zb = np.load(os.path.join(D, "ext_ba.npz"), allow_pickle=True)
    fill = np.median(E.cpm(zb["Xc"][zb["ctl"].astype(str) == "Healthy Individual BM MNC"]), axis=0)
    z = np.load(os.path.join(D, "healthy_marrow.npz"), allow_pickle=True)
    rows, cohort, label = [], [], []
    for c in ("GSE249547", "GSE264117", "GSE327386"):
        genes = [str(x) for x in z[c + "__genes"]]
        col = {}
        for i, name in enumerate(genes):
            col.setdefault(name.split(".")[0] if name.startswith("ENSG") else name, i)
        idx = np.array([col.get(e, col.get(s, -1)) for e, s in zip(ens, sym)])
        X = z[c + "__X"].astype(np.float64)
        M = E.cpm(np.where(idx >= 0, X[:, np.maximum(idx, 0)], 0.0))
        M[:, idx < 0] = fill[idx < 0]
        rows.append(M[:, w.panel.idx])
        cohort += [c] * len(M)
        label += [str(x) for x in z[c + "__labels"]]
        print("%s: %d marrows, %d of %d shared genes matched" % (c, len(M), int((idx >= 0).sum()), len(idx)), flush=True)
    return w.rp(np.vstack(rows), np.ones(w.panel.n, bool)), np.array(cohort), np.array(label)


def main():
    w = E.World()
    j = NAMES.index(CAT)
    cut = TF.CUT[CAT]
    names = TF.training(CAT)
    print("training cohorts of %s: %s; cut-off %.2f" % (CAT, ", ".join(names), cut), flush=True)
    models = {}

    def model(rec, without=None):
        key_ = (rec, without)
        if key_ not in models:
            models[key_] = E.train(w, [n for n in names if n != without], j, None if rec == "current" else SETTING)
        return models[key_]

    out = {"target": {}, "diluted_noncarriers": {}, "marrows": {}}

    # 1. TARGET-AML, each child once
    c = w.cs["TARGET-AML"]
    assert not np.isfinite(c["fus"][:, j]).any()            # TARGET-AML carries no APL column: the study excluded APL, so every child is a patient
    y = np.zeros(len(c["ids"]))                            # without it (as exp50 counted them)
    ok = one_row_per_child(c["ids"], np.ones(len(y), bool))
    for rec in ("current", "new"):
        call = E.score(w, model(rec), w.pre["TARGET-AML"]["rp"], w.pre["TARGET-AML"]["pm"])[ok] >= cut
        yy = y[ok]
        out["target"][rec] = [int((call & (yy == 1)).sum()), int((yy == 1).sum()), int((call & (yy == 0)).sum()), int((yy == 0).sum())]
        print("TARGET-AML %-7s found %d of %d, false alarms %d of %d" % ((rec,) + tuple(out["target"][rec])), flush=True)

    # 2. diluted non-carriers
    a = np.load(os.path.join(D, "amlcg.npz"), allow_pickle=True)
    genes = [str(x) for x in a["genes"]]
    U = [str(x) for x in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
    ui = {u.split(".")[0]: i for i, u in enumerate(U)}
    X_amlcg = a["X"]
    Xa = np.zeros((len(X_amlcg), len(U)), np.float32)
    for i, gname in enumerate(genes):
        k = ui.get(gname.split(".")[0])
        if k is not None:
            Xa[:, k] = X_amlcg[:, i]
    amlcg_P = E.cpm(Xa)[:, w.panel.idx].astype(np.float32)
    amlcg_pm = Xa[:, w.panel.idx].max(axis=0) > 0
    pid = np.array(["_".join(str(i).split("_")[:2]) for i in w.cs["FIMM"]["ids"]])
    sets = [("TCGA-LAML", w.P["TCGA-LAML"], w.pre["TCGA-LAML"]["pm"], w.cs["TCGA-LAML"]["fus"][:, j], "TCGA-LAML", None),
            ("Leucegene", w.P["Leucegene"], w.pre["Leucegene"]["pm"], w.cs["Leucegene"]["fus"][:, j], None, None),
            ("FIMM", w.P["FIMM"], w.pre["FIMM"]["pm"], w.cs["FIMM"]["fus"][:, j], None, pid),
            ("AMLCG", amlcg_P, amlcg_pm, np.zeros(len(amlcg_P)), None, None),
            ("TARGET-AML", w.P["TARGET-AML"], w.pre["TARGET-AML"]["pm"], np.where(ok, y, np.nan), None, None)]
    for name, P, pm, yy, without, patient in sets:
        non = np.where(yy == 0)[0]
        for f in E.DILUTIONS:
            rng = np.random.default_rng(E.SEED)
            pick = rng.choice(np.where(w.test)[0], size=len(non))
            rp = w.rp(f * P[non] + (1 - f) * w.H[pick], pm)
            for rec in ("current", "new"):
                p = E.score(w, model(rec, without), rp, pm)
                if patient is not None:
                    who = patient[non]
                    p = np.array([p[who == u].mean() for u in sorted(set(who))])
                out["diluted_noncarriers"].setdefault(name, {}).setdefault("f%.1f" % f, {})[rec] = [int((p >= cut).sum()), int(len(p))]
            d = out["diluted_noncarriers"][name]["f%.1f" % f]
            print("%-11s non-carriers at %.1f: current %d of %d flagged, new %d of %d" % (name, f, d["current"][0], d["current"][1], d["new"][0], d["new"][1]), flush=True)

    # 3. extra marrows
    rp, cohort, label = marrows(w)
    for rec in ("current", "new"):
        p = E.score(w, model(rec), rp, np.ones(w.panel.n, bool))
        for co in sorted(set(cohort)):
            for lab in sorted(set(label[cohort == co])):
                m = (cohort == co) & (label == lab)
                out["marrows"].setdefault(co + " " + lab, {})[rec] = [int((p[m] >= cut).sum()), int(m.sum())]
    for k_, v in out["marrows"].items():
        print("%-24s current %d of %d flagged, new %d of %d" % (k_, v["current"][0], v["current"][1], v["new"][0], v["new"][1]), flush=True)

    with io.open(os.path.join(E.RES, "exp51b_apl_completion.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
