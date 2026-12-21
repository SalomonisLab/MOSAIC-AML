"""The complex-karyotype / -7 / del(7q) head after the label was corrected: is the version 2 setting still the right one?

The head was fitted with C = 0.008 and no class weights, a setting chosen for the first label (which counted t(8;21) with loss of the Y as complex, and
called every karyotype with three or more abnormalities complex, class-defining abnormalities included). The corrected label (pipeline/karyotype_labels.py)
is cleaner and rarer (TARGET-AML 119 positives of 1,495, not 324), so the setting is looked at again, on the pooled out-of-fold scores of the training
cohorts only: AUROC and average precision, and the share of real cases rated possible or more (20% or more) and likely (50% or more) at equal precision.
The held-out copies' numbers are printed beside them for information and play no part in the choice. The choice is made among four settings fixed in advance.

Prints a table; writes nothing."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from sklearn.metrics import roc_auc_score, average_precision_score
import train_fusion_pooled as TP
import round2_lib as R
from round2_lib import NAMES

j = NAMES.index("complex_or_del7")
CANDIDATES = [("version 2: C 0.008, no weights", 0.008, None), ("C 0.008, balanced", 0.008, "balanced"), ("C 0.02, balanced", 0.02, "balanced"), ("C 0.02, no weights", 0.02, None)]
t0 = time.time()
cs = R.load_all(); elig = TP.eligible_beataml(cs)
panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
print("loaded | %.0fs" % (time.time() - t0), flush=True)


def at(p, y, thr):
    f = p >= thr
    return int((f & (y == 1)).sum()), int((f & (y == 0)).sum())


for tag, C, cw in CANDIDATES:
    TP.CONFIG["complex_or_del7"] = (C, cw)
    m = TP.train(cs, pre, panel, TP.TRAIN, j, elig)
    y = m["y"]; pc = expit(m["platt_a"] * m["oof"] + m["platt_b"])
    line = "%-30s pooled OOF AUROC %.4f AP %.4f |" % (tag, roc_auc_score(y, m["oof"]), average_precision_score(y, pc))
    for coh in TP.TRAIN:
        s = m["cohort"] == coh
        if y[s].sum() == 0: continue
        a, b = at(pc[s], y[s], 0.20); c2, d = at(pc[s], y[s], 0.50)
        line += " %s: possible+ %d/%d (fa %d) likely %d (fa %d) |" % (coh[:6], a, y[s].sum(), b, c2, d)
    print(line, flush=True)
    for te, key in (("TCGA-LAML", "tcga"), ("TARGET-AML", "target")):
        mm = TP.train(cs, pre, panel, [n for n in TP.TRAIN if n != te], j, elig)
        p = TP.predict(mm, panel, pre[te]); F = cs[te]["fus"][:, j]; ok = np.isfinite(F) & np.isfinite(p)
        a, b = at(p[ok], F[ok].astype(int), 0.20); c2, d = at(p[ok], F[ok].astype(int), 0.50)
        print("      held-out copy, %-10s AUROC %.3f | possible+ %d/%d (fa %d) | likely %d/%d (fa %d)" % (te, roc_auc_score(F[ok], p[ok]), a, int(F[ok].sum()), b, c2, int(F[ok].sum()), d), flush=True)
