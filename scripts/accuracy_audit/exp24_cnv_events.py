"""Round 2, test 5: can chromosome-arm copy-number events be read from expression well enough to replace the weak 'complex karyotype or -7' signature?
The shipped caller's eCNV features (each arm's mean expression relative to the sample's own median arm) against TARGET-AML's own cytogenetic columns:
monosomy 7, del(7q), trisomy 8, monosomy 5, del(5q), trisomy 21.  AUROC of one arm score per event, and the best balanced-accuracy cut-off (descriptive, in-sample)."""
import os, sys, glob
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import round2_lib as R
from lib_acc import TARGET_DIR

cs = R.load_all(); tg = cs["TARGET-AML"]
panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
rp, pm = panel.rp(tg["X"]); ref = np.median(rp, axis=0).astype(np.float32)
A = panel.feats(rp, pm, ref)[:, panel.n: panel.n + len(panel.arm_names)] / 3.0          # arm dosage relative to the sample's own median arm
frames = [pd.read_excel(glob.glob(os.path.join(TARGET_DIR, "clinical", "TARGET_AML_ClinicalData_%s_20230720.xlsx" % f))[0], sheet_name="Clinical Data") for f in ("Discovery", "Validation", "AML1031")]
cl = pd.concat(frames, ignore_index=True).drop_duplicates("TARGET USI").set_index("TARGET USI")
yes = lambda v: 1.0 if str(v).strip().lower() in ("yes", "y", "positive") else 0.0 if str(v).strip().lower() in ("no", "n", "negative") else np.nan
cases = tg["ids"]
blast = np.array([pd.to_numeric(cl.loc[c, "Bone marrow leukemic blast percentage (%)"], errors="coerce") if c in cl.index else np.nan for c in cases])
print("TARGET-AML %d primary marrows | bone-marrow blasts: median %.0f%%, under 20%%: %d, unknown: %d" % (len(cases), np.nanmedian(blast), int((blast < 20).sum()), int(np.isnan(blast).sum())))
EV = {"monosomy 7": ["chr7q", "chr7p"], "del7q": ["chr7q"], "trisomy 8": ["chr8q", "chr8p"], "monosomy 5": ["chr5q", "chr5p"], "del5q": ["chr5q"], "trisomy 21": ["chr21q"]}
for name, arms in EV.items():
    y = np.array([yes(cl.loc[c, name]) if c in cl.index else np.nan for c in cases]); ok = np.isfinite(y)
    idx = [panel.arm_names.index(a) for a in arms if a in panel.arm_names]
    if not idx or y[ok].sum() < 2: print("%-11s too few cases (%d)" % (name, int(y[ok].sum()))); continue
    s = (1 if name.startswith("trisomy") else -1) * A[:, idx].mean(1)
    yy = y[ok]; ss = s[ok]; order = np.argsort(-ss); P = yy.sum(); N = len(yy) - P
    tp = np.cumsum(yy[order]); fp = np.cumsum(1 - yy[order]); bal = 0.5 * (tp / P + (N - fp) / N); i = int(np.argmax(bal))
    print("%-11s n=%4d cases=%3d | AUROC %.3f | best balanced cut: recall %3.0f%%, precision %3.0f%% (%d false alarms), balanced accuracy %.1f%%" % (name, len(yy), int(P), roc_auc_score(yy, ss), 100 * tp[i] / P, 100 * tp[i] / (tp[i] + fp[i]), int(fp[i]), 100 * bal[i]))
