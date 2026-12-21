"""Can the healthy-vs-AML check learn to clear healthy marrow when it is shown more of it? Tested the only way that means anything: on healthy marrow from a cohort it was not shown.

Why: the shipped check (BeatAML AML against 19 BeatAML healthy marrows) cleared 0 of the 83 healthy marrows of `build_healthy.py` (GSE249547, GSE264117; `score_healthy.py`). GSE327386's 8 "normal bone marrow controls" are CD34+ cells (its series summary
says so), not whole marrow: they are never counted as healthy marrow, never trained on, and are only read, with CMML, MDS and remission marrows.
Here the same recipe (18 signature features, logistic regression C = 0.10, balanced classes; the 18 features are computed exactly as `bulk_fusion_gate_layer.py` computes them
and reproduce its probabilities to 1e-4) is trained on more healthy marrow, one healthy cohort left out each time:

  held-out healthy cohort H in {GSE249547, GSE264117}:
     train = BeatAML AML (671) against BeatAML healthy marrow (19) + the healthy cohort that is not H
     test  = H's healthy marrows, and AML marrows of cohorts that took no part in training: AMLCG (246), TCGA-LAML (151), FIMM (163), TARGET-AML (1,545),
             GSE327386 AML (83)
  non-AML disease marrows (CMML, MDS) are never trained on and are reported separately.

Zones as in exp22: control p < 0.35, AML not excluded otherwise, called AML p >= 0.65.  Needs MOSAIC_AUDIT_DATA to point at the cache built by build_ext.py / build_target.py (ext_*.npz)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from sklearn.metrics import roc_auc_score
from lib_gate import load_sets, G
S = {k: (F, y) for k, (F, y, g) in load_sets().items()}
print("sets:", {k: len(v[0]) for k, v in S.items()}, flush=True)

# ---------------------------------------------------------------- experiments
HEALTHY = ["GSE249547_healthy", "GSE264117_healthy"]
AMLTEST = ["AMLCG_aml", "TCGA_aml", "FIMM_aml", "TARGET_aml", "GSE327386_AML_diagnosis", "GSE327386_AML_relapse"]
NONAML = ["GSE249547_CMML", "GSE264117_MDS", "TARGET_normal", "GSE327386_CD34_normal"]   # read only: disease marrows, remission marrows and sorted CD34+ normal cells
L = []


def zone(p): return ((p < 0.35).mean(), ((p >= 0.35) & (p < 0.65)).mean(), (p >= 0.65).mean())


def run(tag, train_healthy, held_healthy, extra_neg=(), C=0.10):
    Xa = S["BA_aml"][0]; Xn = np.vstack([S[k][0] for k in ["BA_healthy_MNC"] + list(train_healthy) + list(extra_neg)])
    Xtr = np.vstack([Xa, Xn]); ytr = np.r_[np.ones(len(Xa)), np.zeros(len(Xn))].astype(int)
    f = G.fit(Xtr, ytr, C=C)
    L.append("%s   (trained on %d AML, %d not-AML: %s)" % (tag, len(Xa), len(Xn), ", ".join(["BA_healthy_MNC"] + list(train_healthy) + list(extra_neg))))
    res = {}
    for k in held_healthy + NONAML:
        if k in train_healthy or k in extra_neg: continue
        p = f(S[k][0]); c_, i_, a_ = zone(p)
        res[k] = dict(n=len(p), control=c_, indeterminate=i_, called_aml=a_)
        L.append("   %-26s n=%4d: control %5.1f%%  indeterminate %5.1f%%  called AML %5.1f%%   median p %.2f" % (k, len(p), 100 * c_, 100 * i_, 100 * a_, np.median(p)))
    for k in AMLTEST:
        if k not in S: continue
        p = f(S[k][0]); res[k] = dict(n=len(p), not_excluded=float((p >= 0.35).mean()))
        L.append("   %-26s n=%4d: AML not excluded %5.1f%%   (control %d)" % (k, len(p), 100 * (p >= 0.35).mean(), int((p < 0.35).sum())))
    # AUROC of each held-out healthy cohort against each independent AML cohort
    for k in held_healthy:
        if k in train_healthy: continue
        ph = f(S[k][0]); out = []
        for ak in AMLTEST:
            pa = f(S[ak][0]); out.append("%s %.3f" % (ak.replace("_aml", ""), roc_auc_score(np.r_[np.ones(len(pa)), np.zeros(len(ph))], np.r_[pa, ph])))
        L.append("   AUROC, %s against: %s" % (k, "; ".join(out)))
    L.append("")
    return res


L.append("A. the shipped recipe: BeatAML AML against 19 BeatAML healthy marrows, read on every healthy cohort")
run("A", [], HEALTHY)
L.append("B. leave one healthy cohort out: train on BeatAML + the other healthy cohort")
for H in HEALTHY:
    run("B, held out %s" % H, [x for x in HEALTHY if x != H], [H])
open(os.path.join(HERE, "results", "exp34_gate_healthy.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
