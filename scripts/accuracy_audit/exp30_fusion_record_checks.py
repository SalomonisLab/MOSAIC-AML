"""Three checks on the fusion record that the plan quotes, all on the labels as corrected in exp28 (ELN definition of complex karyotype) and the held-out scores.

1. Balanced accuracy with a 95% interval, by resampling patients (the four cells of the 2x2 table are resampled as one multinomial: this is the patient bootstrap
   in closed form). Balanced accuracy is mostly specificity when most patients do not have the abnormality, so the recall that goes with it is printed beside it
   together with the lower bounds the plan's rule for claiming 95% looks at.
2. Version 2 (BeatAML only, the caller of v0.2.4) against version 3 (pooled, copies built without the cohort) at each signature's own cut-off, on the same patients
   and the same corrected labels. Version 2's scores are the cached ones from score_target.py / score_tcga_fusion_gate.py, written when the shipped caller was
   version 2; to make them again, run those two scripts against `pipeline/` as it is at tag v0.2.4.
3. How often the stated likelihood was right, by band, not on average. A Platt curve reproduces the training prevalence by construction, so the mean stated
   likelihood next to the real share says little; the band does.

This is version 3's record: it reads data/fusion_v3_scores.npz, written by train_fusion_pooled.py as it is at tag v0.2.11."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from lib_acc import D, wilson_lower, wilson_upper

PATH = os.path.join(D, "fusion_v3_scores.npz")
if not os.path.exists(PATH):
    raise SystemExit("needs %s, written by train_fusion_pooled.py as it is at tag v0.2.11" % PATH)
_z = np.load(PATH, allow_pickle=True)
H = {"names": [str(n) for n in _z["names"]], "cut": np.array(_z["cut"], float), **{k: {f: _z[k + "_" + f] for f in ("P", "ids", "fus", "rows")} for k in ("tcga", "target")}}
NAMES = H["names"]; CUT = H["cut"]
LABEL = {"t15_17": "APL", "inv16": "inv(16)", "t8_21": "t(8;21)", "kmt2a": "KMT2A", "complex_or_del7": "Complex / -7"}
rng = np.random.default_rng(20261221)


def cells(y, call):
    c = call.astype(bool); y = y.astype(int)
    return int((c & (y == 1)).sum()), int((~c & (y == 1)).sum()), int((c & (y == 0)).sum()), int((~c & (y == 0)).sum())     # tp, fn, fp, tn


def bootstrap(tp, fn, fp, tn, n=20000):
    N = tp + fn + fp + tn
    d = rng.multinomial(N, np.array([tp, fn, fp, tn], float) / N, size=n).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        rec = d[:, 0] / (d[:, 0] + d[:, 1]); spec = d[:, 3] / (d[:, 3] + d[:, 2]); prec = d[:, 0] / (d[:, 0] + d[:, 2])
    ba = 0.5 * (rec + spec)
    q = lambda v, lo, hi: tuple(float(x) for x in np.nanpercentile(v, [lo, hi]))
    return q(ba, 2.5, 97.5), q(rec, 2.5, 97.5), q(prec, 2.5, 97.5)


tcga = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); target = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
v2_tcga = np.load(os.path.join(D, "tcga_fusion_gate_scores.npz"), allow_pickle=True)
v2_target = np.load(os.path.join(D, "target_scores.npz"), allow_pickle=True)
assert [str(n) for n in v2_tcga["names"]] == NAMES

print("1. BALANCED ACCURACY WITH 95% INTERVALS (patient bootstrap), version 3 held-out copies, at each signature's own cut-off")
print("   %-14s %-22s %5s %5s | %-6s %-19s | %-19s | %-19s" % ("signature", "cohort", "cases", "n", "found", "balanced accuracy", "recall", "precision"))
HELD = {}
for k, name in (("tcga", "TCGA-LAML (adults)"), ("target", "TARGET-AML (children)")):
    P = H[k]["P"]; Y = H[k]["fus"]
    HELD[name] = (P, Y, H[k]["rows"])
    for j, n in enumerate(NAMES):
        ok = np.isfinite(Y[:, j]); y = Y[ok, j].astype(int)
        if y.sum() == 0:
            continue
        call = P[ok, j] >= CUT[j]
        tp, fn, fp, tn = cells(y, call)
        ba, rec, prec = bootstrap(tp, fn, fp, tn)
        r, s = tp / (tp + fn), tn / (tn + fp)
        print("   %-14s %-22s %5d %5d | %3d/%-3d | %5.1f%% (%4.1f-%4.1f)   | %5.1f%% (%4.1f-%4.1f)  | %5.1f%% (%4.1f-%4.1f)" % (
            LABEL[n], name, int(y.sum()), len(y), tp, tp + fn, 100 * 0.5 * (r + s), 100 * ba[0], 100 * ba[1], 100 * r, 100 * rec[0], 100 * rec[1],
            100 * tp / max(tp + fp, 1), 100 * prec[0], 100 * prec[1]))
print("   The plan rule for claiming 95%: lower bounds of recall and precision both 90% or more, in a cohort that did not train it with 100 or more cases and 100 or more patients without.\n")

print("2. VERSION 2 (BeatAML only) AGAINST VERSION 3 (pooled, held-out copies), the same patients, the same corrected labels, each at its own cut-off")
print("   %-14s %-22s | %-30s | %-30s" % ("signature", "cohort", "version 2 found / false alarms", "version 3 found / false alarms"))
for name, (P3, Y, rows) in HELD.items():
    P2 = (v2_tcga["P"] if name.startswith("TCGA") else v2_target["FP"])[rows]
    C2 = (v2_tcga["CALL"] if name.startswith("TCGA") else v2_target["FCALL"])[rows]
    for j, n in enumerate(NAMES):
        ok = np.isfinite(Y[:, j]) & np.isfinite(P2[:, j]); y = Y[ok, j].astype(int)
        if y.sum() == 0:
            continue
        tp2, fn2, fp2, tn2 = cells(y, C2[ok, j]); tp3, fn3, fp3, tn3 = cells(y, P3[ok, j] >= CUT[j])
        print("   %-14s %-22s | %4d of %-4d / %-4d of %-5d  | %4d of %-4d / %-4d of %-5d | v2 mean stated %.1f%%, v3 %.1f%%, real share %.1f%%" % (
            LABEL[n], name, tp2, tp2 + fn2, fp2, fp2 + tn2, tp3, tp3 + fn3, fp3, fp3 + tn3, 100 * P2[ok, j].mean(), 100 * P3[ok, j].mean(), 100 * y.mean()))
print("   (version 2's complex cut-off was 0.55; version 3's is 0.20)\n")

print("3. THE STATED LIKELIHOOD BY BAND (version 3, held-out copies): mean stated / share really present / rows")
BANDS = [(0.0, 0.2), (0.2, 0.5), (0.5, 0.8), (0.8, 1.01)]
print("   %-14s %-22s | %s" % ("signature", "cohort", " | ".join("%d-%d%%" % (round(100 * lo), min(100, round(100 * hi))) for lo, hi in BANDS)))
for name, (P3, Y, rows) in HELD.items():
    for j, n in enumerate(NAMES):
        ok = np.isfinite(Y[:, j]); y = Y[ok, j].astype(int); p = P3[ok, j]
        if y.sum() == 0:
            continue
        cells_txt = []
        for lo, hi in BANDS:
            m = (p >= lo) & (p < hi)
            cells_txt.append("%4.0f%% / %4.0f%% / %4d" % (100 * p[m].mean(), 100 * y[m].mean(), int(m.sum())) if m.sum() else "      -        ")
        print("   %-14s %-22s | %s" % (LABEL[n], name, " | ".join(cells_txt)))
# the three signatures whose labels are clinical cytogenetics, pooled, in the two bands the report calls possible and likely
print()
for name, (P3, Y, rows) in HELD.items():
    ps, ys = [], []
    for j, n in enumerate(NAMES):
        if n in ("inv16", "t8_21", "kmt2a"):
            ok = np.isfinite(Y[:, j]); ps.append(P3[ok, j]); ys.append(Y[ok, j].astype(int))
    p, y = np.concatenate(ps), np.concatenate(ys)
    for lo, hi, word in ((0.2, 0.5, "possible"), (0.5, 0.8, "50-80%"), (0.8, 1.01, "80%+")):
        m = (p >= lo) & (p < hi)
        print("   inv(16)+t(8;21)+KMT2A pooled, %-22s %-9s stated %.0f%%, really present %.0f%% (%d of %d)" % (name, word, 100 * p[m].mean(), 100 * y[m].mean(), int(y[m].sum()), int(m.sum())))
