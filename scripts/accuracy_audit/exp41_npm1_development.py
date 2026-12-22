"""NPM1: can a yes/no cut-off be made to carry over to another cohort?  DEVELOPMENT data only: BeatAML, TCGA-LAML and TARGET-AML.  Leucegene and AMLCG are not read.

Why: exp40 found that the shipped NPM1 model ranks near perfectly everywhere (AUROC 0.98 to 1.00) while its score sits lower in every other cohort than in BeatAML
cross-validation (TCGA-LAML carriers' median decision -0.2 against 3.6), so a cut-off set on BeatAML misses most carriers elsewhere.

Three designs, the model recipe unchanged throughout (rank-probit within the sample, z against the training pool with the sd floored at 0.15 and clipped at 5, the 6,000
most variable genes, L2 logistic regression C 0.02 with balanced classes):
  shipped   the shipped BeatAML model; TCGA-LAML and TARGET-AML scored as they are, BeatAML by its donor-grouped cross-validation;
  pooled    trained on the other two cohorts and tried on the one left out (leave-one-cohort-out);
  balanced  the same with each training cohort given equal total weight.
The cut-off of a design is the decision value that maximizes, over the ADULT cohorts it was not trained on (BeatAML, TCGA-LAML), the smaller of recall and precision in the
worse of the two.  TARGET-AML (children) is reported at the same cut-off.  Writes results/exp41_npm1_development.json."""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from lib_acc import D, PIPELINE, auroc
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
from amlmm.bulk_predictor import BulkMutationPredictor as BMP

P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
CAT = "NPM1_exon12_frameshift"
genes = [str(g) for g in P.genes]


def cohort(name):
    if name == "BeatAML":
        z = np.load(os.path.join(D, "ba.npz"), allow_pickle=True)
        y = z["L"][:, [str(c) for c in z["cats"]].index(CAT)]; X = z["X"]; grp = z["subjects"].astype(str)
    elif name == "TCGA-LAML":
        z = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
        y = z["L"][:, [str(c) for c in z["cats"]].index(CAT)]; X = z["X"]; grp = z["cases"].astype(str)
    else:
        z = np.load(os.path.join(D, "target.npz"), allow_pickle=True); m = z["kind"] == "tumour"
        y = z["lab_NPM1"][m]; X = z["X"][m]; grp = z["cases"][m].astype(str)
    assert [str(g) for g in z["genes"]] == genes, name
    ok = np.isfinite(y)
    return dict(name=name, S=BMP._rank_probit(np.asarray(X[ok], float)), y=y[ok].astype(int), grp=np.asarray(grp)[ok])


C = {n: cohort(n) for n in ("BeatAML", "TCGA-LAML", "TARGET-AML")}
for n, c in C.items():
    print("%-10s %4d patients, %3d NPM1-mutated" % (n, len(c["y"]), c["y"].sum()))


def fit(train, balanced):
    S = np.vstack([C[n]["S"] for n in train]); y = np.concatenate([C[n]["y"] for n in train])
    mu = S.mean(0); sd = np.maximum(S.std(0), 0.15)
    sel = np.argsort(S.var(0))[::-1][:6000]
    Z = np.clip((S[:, sel] - mu[sel]) / sd[sel], -5, 5)
    w = np.concatenate([np.full(len(C[n]["y"]), (len(y) / len(train)) / len(C[n]["y"]) if balanced else 1.0) for n in train])
    est = LogisticRegression(C=0.02, class_weight="balanced", max_iter=2000).fit(Z, y, sample_weight=w)
    return lambda Sx: est.decision_function(np.clip((Sx[:, sel] - mu[sel]) / sd[sel], -5, 5))


# the shipped model: cross-validation for BeatAML (the published OOF scores), the deployed estimator for the others
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
M = P.models[CAT]; mu_s, sd_s = P.refs["beataml"]
ok = ~np.isnan(oof[CAT + "__oof"])
designs = {"shipped": {"BeatAML": (oof[CAT + "__oof"][ok], oof[CAT + "__y"][ok].astype(int))}}
for n in ("TCGA-LAML", "TARGET-AML"):
    Z = np.clip((C[n]["S"] - mu_s) / sd_s, -5, 5)
    designs["shipped"][n] = (M["est"].decision_function(Z[:, M["sel"]]), C[n]["y"])
for tag, balanced in (("pooled", False), ("balanced", True)):
    designs[tag] = {n: (fit([m for m in C if m != n], balanced)(C[n]["S"]), C[n]["y"]) for n in C}


def rp(d, y, t):
    c = d >= t; tp = int((c & (y == 1)).sum())
    return tp / max(int(y.sum()), 1), (tp / int(c.sum()) if c.sum() else 0.0)


out = {}
for tag, sets in designs.items():
    adults = [sets["BeatAML"], sets["TCGA-LAML"]]
    s = np.unique(np.concatenate([d for d, _ in adults])); cuts = (s[:-1] + s[1:]) / 2
    score = np.array([min(min(rp(d, y, t)) for d, y in adults) for t in cuts])
    t = float(np.median(cuts[score >= score.max() - 1e-12]))
    out[tag] = {"cut_off": round(t, 4), "cohorts": {}}
    print("\n%s: cut-off %.3f (worse adult cohort's min of recall and precision %.3f)" % (tag, t, score.max()))
    for n, (d, y) in sets.items():
        r, p = rp(d, y, t)
        out[tag]["cohorts"][n] = {"recall": round(r, 4), "precision": round(p, 4), "auroc": round(float(auroc(y, d)), 4), "carriers": int(y.sum()), "patients": int(len(y))}
        print("  %-10s recall %5.1f%%  precision %5.1f%%  AUROC %.4f  (%d carriers in %d)" % (n, 100 * r, 100 * p, auroc(y, d), y.sum(), len(y)))
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp41_npm1_development.json"), "w"), indent=1)
