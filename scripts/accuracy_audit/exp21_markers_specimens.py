"""Round 2, test 2: what limits the fusion signatures?  (a) How well does one marker gene do on its own, in each cohort?  (b) How many of the
BeatAML 'misses' are specimens that cannot show the event, because they were taken in remission or hold few blasts, although the patient's
diagnosis carries the label?  Pre-specified rule (clinical metadata only, no model output): a specimen is ELIGIBLE when it is not a remission specimen
and its bone-marrow blasts are not known to be under 20% (the clinical definition of AML).  Scores: the leave-one-cohort-out model of exp20 (panel
'runx1t1'), trained on TCGA-LAML, TARGET-AML and FIMM and scored on BeatAML; recall and precision at the shipped cut-offs."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import ndtri
from sklearn.metrics import roc_auc_score
import round2_lib as R
from round2_lib import NAMES

cs = R.load_all()


def rank_z(X):
    """Rank-probit of every gene within each sample, over all shared genes."""
    return ndtri(np.clip((np.argsort(np.argsort(X.astype(np.float64), axis=1), axis=1) + 0.5) / X.shape[1], 1e-4, 1 - 1e-4))


print("(a) ONE MARKER GENE ALONE: AUROC for the labelled cases (the marker's within-sample rank-probit; 1.0 = perfect, below 0.5 = lower in cases)")
RZ = {n: rank_z(c["X"]) for n, c in cs.items()}
for cat, genes in (("t8_21", ["RUNX1T1"]), ("inv16", ["MYH11", "CBFB"]), ("t15_17", ["RARA", "PML", "CTSG", "ANXA8"]), ("kmt2a", ["HOXA9", "MEIS1", "HOXA10", "PROM1"])):
    j = NAMES.index(cat)
    for g in genes:
        row = []
        for n, c in cs.items():
            y = c["fus"][:, j]; ok = np.isfinite(y)
            if y[ok].sum() == 0: row.append("%-10s    -" % n); continue
            v = RZ[n][:, R.SI[g]]
            row.append("%-10s %.3f" % (n, roc_auc_score(y[ok], v[ok])))
        print("  %-6s %-8s | %s" % (cat, g, " | ".join(row)))

print("\n(b) BEATAML 'MISSES': specimen stage and blasts of the labelled cases the leave-one-cohort-out model scores below its cut-off")
ba = cs["BeatAML"]; stage, blast = R.specimen_table(ba["ids"])
elig = (stage != "Remission") & ~(blast < 20)
print("  eligible specimens: %d of %d (remission %d, blasts under 20%% %d, blasts unknown %d kept)" % (elig.sum(), len(elig), (stage == "Remission").sum(), int((blast < 20).sum()), int(np.isnan(blast).sum())))
panel = R.Panel(R.shipped_idx(["RUNX1T1"])); pre = R.precompute(cs, panel)
for j, cat in enumerate(NAMES[:4]):
    p, _ = R.fit_predict(pre, panel, ["TCGA-LAML", "TARGET-AML", "FIMM"], "BeatAML", j)
    y = ba["fus"][:, j]; cut = 0.45 if cat == "t15_17" else 0.5; c = p >= cut
    miss = np.where((y == 1) & ~c)[0]; hit = np.where((y == 1) & c)[0]
    print("\n  %s: %d labelled cases, found %d, missed %d" % (cat, int(y.sum()), len(hit), len(miss)))
    print("     found : bone-marrow blasts median %.0f%% (lowest %.0f%%)" % (np.nanmedian(blast[hit]), np.nanmin(blast[hit])))
    print("     missed: blasts %s | stage %s" % (np.round(blast[miss]).tolist(), stage[miss].tolist()))
    for rule, m in (("all specimens", np.ones(len(y), bool)), ("eligible specimens", elig)):
        m = m & np.isfinite(y)
        tp = int(((y == 1) & c & m).sum()); fn = int(((y == 1) & ~c & m).sum()); fp = int(((y == 0) & c & m).sum())
        print("     %-20s cases %3d | recall %3d of %-3d = %5.1f%% | precision %3d of %-3d = %5.1f%% | false alarms %d" % (rule, tp + fn, tp, tp + fn, 100 * tp / max(tp + fn, 1), tp, tp + fp, 100 * tp / max(tp + fp, 1) if tp + fp else float("nan"), fp))
