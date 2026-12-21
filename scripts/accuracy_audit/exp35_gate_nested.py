"""The healthy-vs-AML check with the control cut-off chosen from training cohorts only, and everything read on cohorts that trained nothing.

exp34 trained the shipped recipe on more healthy marrow and read it at the fixed cut-offs 0.35 / 0.65: healthy marrow of a cohort it had not seen was cleared far more often
(64% and 100% of the two held-out cohorts, against 30% and 84% for the plain refit on BeatAML alone), but AML marrow of the other cohorts was cleared too (2% and 20% of AMLCG). Here the cut-off is not fixed by hand:

  1. the training sets are several AML cohorts (BeatAML, TCGA-LAML, TARGET-AML, FIMM; every one a group of its own) and several healthy cohorts (BeatAML's 19 and the healthy cohorts that
     are not held out), the 18 signature features and a logistic regression (C = 0.10, balanced classes) as in the shipped recipe;
  2. leave one cohort out at a time over those groups gives each training AML marrow a score from a model that never saw its cohort; the control cut-off is the highest p that clears
     at most 3% of those AML marrows (so it already allows for the shift between AML cohorts);
  3. the model is then read, with that cut-off, on what took no part: the held-out healthy cohort, AMLCG (246 adults) and the AML marrows of GSE327386 (83), plus the CMML and MDS marrows.

H = GSE249547 (64 healthy) and H = GSE264117 (19 healthy) are each held out in turn. GSE327386's 8 "normal bone marrow controls" are CD34+ cells (its series summary says so), not whole marrow: they are never trained on or used to choose the
cut-off, and are read last and reported as they come (by the shipped features they look like blasts).
Results: results/exp35_gate_nested.txt. Needs the same MOSAIC_* environment as exp34."""
import os, sys, zlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from sklearn.metrics import roc_auc_score
from lib_gate import load_sets, G

SS = load_sets()
S = {k: v[0] for k, v in SS.items()}; GR = {k: v[2] for k, v in SS.items()}
AML_TRAIN = ["BA_aml", "TCGA_aml", "TARGET_aml", "FIMM_aml"]
HEALTHY_ALL = ["GSE249547_healthy", "GSE264117_healthy"]
AML_TEST = ["AMLCG_aml", "GSE327386_AML_diagnosis", "GSE327386_AML_relapse"]
READ = ["GSE249547_CMML", "GSE264117_MDS", "TARGET_normal", "GSE327386_CD34_normal"]
L = []


def stack(names):
    X = np.vstack([S[n] for n in names]); y = np.concatenate([np.full(len(S[n]), SS[n][1]) for n in names]).astype(int)
    g = np.concatenate([np.full(len(S[n]), n) for n in names])        # every cohort is one group
    if sum(SS[n][1] for n in names) == 1:                             # a single AML cohort: its donors are split into 5 groups (the cut-off is then less cautious)
        for n in names:
            if SS[n][1] == 1:
                m = g == n; g = g.astype(object)
                g[m] = ["%s_fold%d" % (n, zlib.crc32(str(d).encode()) % 5) for d in GR[n]]       # crc32, not hash(): hash() of a string changes from run to run
    return X, y, g


def fit_p(Xtr, ytr, C):
    f = G.fit(Xtr, ytr, C=C)
    return f


def one(tag, train_aml, train_healthy, extra_neg, held, target=0.03, C=0.10):
    names = list(train_aml) + ["BA_healthy_MNC"] + list(train_healthy) + list(extra_neg)
    Xtr, ytr, gtr = stack(names)
    # leave one cohort out over the training groups -> the cut-off
    oof = np.full(len(ytr), np.nan)
    for c in sorted(set(gtr)):
        te = gtr == c; tr = ~te
        if len(set(ytr[tr])) < 2: continue
        oof[te] = fit_p(Xtr[tr], ytr[tr], C)(Xtr[te])
    aml = ytr == 1
    t_c = float(np.quantile(oof[aml & np.isfinite(oof)], target))
    f = fit_p(Xtr, ytr, C)
    L.append("%s   train: %s   (%d AML, %d not AML)" % (tag, ", ".join(names), aml.sum(), (~aml).sum()))
    L.append("   control cut-off from the leave-one-cohort-out scores of the training AML marrows (%.0f%% cleared): p < %.3f   (those scores: AML cleared %.1f%%, not-AML marrows cleared %.1f%%)" %
             (100 * target, t_c, 100 * (oof[aml] < t_c).mean(), 100 * (oof[~aml & np.isfinite(oof)] < t_c).mean()))
    res = {"t_c": t_c}
    for k in held:
        p = f(S[k]); res[k] = float((p < t_c).mean())
        L.append("   %-26s n=%4d: control %5.1f%%   (median p %.2f)" % (k, len(p), 100 * (p < t_c).mean(), np.median(p)))
    for k in AML_TEST:
        p = f(S[k]); res[k] = float((p < t_c).mean())
        L.append("   %-26s n=%4d: AML wrongly cleared %5.1f%%   (not excluded %5.1f%%)" % (k, len(p), 100 * (p < t_c).mean(), 100 * (p >= t_c).mean()))
    for k in READ:
        if k in held or k in train_healthy or k in extra_neg: continue
        p = f(S[k]); L.append("   %-26s n=%4d: control %5.1f%%   (median p %.2f)" % (k, len(p), 100 * (p < t_c).mean(), np.median(p)))
    for k in held:
        ph = f(S[k]); out = []
        for ak in AML_TEST:
            pa = f(S[ak]); out.append("%s %.3f" % (ak.replace("_aml", ""), roc_auc_score(np.r_[np.ones(len(pa)), np.zeros(len(ph))], np.r_[pa, ph])))
        L.append("   AUROC of %s against: %s" % (k, "; ".join(out)))
    L.append("")
    return res


for target in (0.03, 0.05):
    L.append("=== the control cut-off clears at most %.0f%% of training AML marrows (leave one cohort out) ===" % (100 * target))
    L.append("")
    L.append("V1  BeatAML as the only AML, 19 BeatAML healthy marrows + the other healthy cohort")
    for H in HEALTHY_ALL:
        one("V1, held out %s" % H, ["BA_aml"], [x for x in HEALTHY_ALL if x != H], [], [H], target)
    L.append("V2  four AML cohorts (BeatAML, TCGA-LAML, TARGET-AML, FIMM), 19 BeatAML healthy marrows + the other healthy cohort")
    for H in HEALTHY_ALL:
        one("V2, held out %s" % H, AML_TRAIN, [x for x in HEALTHY_ALL if x != H], [], [H], target)
    L.append("V3  as V2 and the remission marrows of TARGET-AML (355) counted as not AML")
    for H in HEALTHY_ALL:
        one("V3, held out %s" % H, AML_TRAIN, [x for x in HEALTHY_ALL if x != H], ["TARGET_normal"], [H], target)
open(os.path.join(HERE, "results", "exp35_gate_nested.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
