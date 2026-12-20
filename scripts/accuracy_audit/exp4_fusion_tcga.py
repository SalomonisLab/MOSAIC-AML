import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib_acc import *
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); fg = np.load(os.path.join(D, "tcga_fusion_gate_scores.npz"), allow_pickle=True)
names = [str(n) for n in fg["names"]]; fn = [str(n) for n in tc["fus_names"]]
Y = tc["fus"]
print("TCGA-LAML external check of the shipped bulk fusion-signature caller (n=151; truth = karyotype / cytogenetics / RT-PCR in the public record)")
print("%-16s %4s %6s | deployed rule: %-34s | p>=0.9: %-18s | p>=0.95: %-18s | p<0.05 clears" % ("signature", "pos", "AUROC", "TP FP FN TN  prec  rec  acc", "calls (TP/FP)", "calls (TP/FP)"))
for j, n in enumerate(names):
    k = fn.index(n); y = Y[:, k]; ok = ~np.isnan(y); yv = y[ok].astype(int); p = fg["P"][ok, j]; call = fg["CALL"][ok, j]
    a = auroc(yv, p)
    tp = int(((call == 1) & (yv == 1)).sum()); fp = int(((call == 1) & (yv == 0)).sum()); fnn = int(((call == 0) & (yv == 1)).sum()); tn = int(((call == 0) & (yv == 0)).sum())
    prec = tp / max(tp + fp, 1); rec = tp / max(tp + fnn, 1); acc = (tp + tn) / len(yv)
    def band(t):
        m = p >= t; return "%d (%d/%d)" % (m.sum(), int((m & (yv == 1)).sum()), int((m & (yv == 0)).sum()))
    lo = p < 0.05; clear = "%d (%d carriers missed)" % (lo.sum(), int((lo & (yv == 1)).sum()))
    print("%-16s %4d %6.3f | %2d %2d %2d %3d   %.2f %.2f %.3f%s | %-18s | %-18s | %s" % (n, int(yv.sum()), a, tp, fp, fnn, tn, prec, rec, acc, " " * 8, band(0.9), band(0.95), clear))
# gate
gp = fg["GP"]; gc = fg["GCALL"]
print("\nGate on the 151 TCGA AML tables: called AML-consistent (not_excluded) %d/151; p_diseased min %.3f, median %.3f" % ((gc == "not_excluded").sum(), np.nanmin(gp), np.nanmedian(gp)))
