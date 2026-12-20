import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import RidgeClassifier
from lib_acc import *
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]; samples = B["samples"]
sc_ba = np.load(os.path.join(D, "ba_rankprobit.npy")).astype(np.float64)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc_tc = rank_probit(tc["X"]); tL = tc["L"]; tcats = [str(c) for c in tc["cats"]]
clin = pd.read_excel(os.path.join(BEATAML_DIR, "beataml_wv1to4_clinical.xlsx"), sheet_name="summary")
cl = clin.dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample")
wave = pd.Series(cl.set_index("dbgap_rnaseq_sample")["cohort"]).reindex(samples).fillna("NA").values
print("wave counts:", pd.Series(wave).value_counts().to_dict())
w12 = wave == "Waves1+2"; w34 = wave == "Waves3+4"
m12 = sc_ba[w12].mean(0); m34 = sc_ba[w34].mean(0); s12 = sc_ba[w12].std(0); s34 = sc_ba[w34].std(0)
dwave = np.abs(m12 - m34) / np.sqrt(0.5 * (s12 ** 2 + s34 ** 2) + 1e-6)
mb = sc_ba.mean(0); mt = sc_tc.mean(0); sb = sc_ba.std(0); st = sc_tc.std(0)
dtc = np.abs(mb - mt) / np.sqrt(0.5 * (sb ** 2 + st ** 2) + 1e-6)
print("per-gene |d| between BeatAML waves: median %.2f 90th %.2f ; vs TCGA: median %.2f 90th %.2f ; corr(d_wave, d_tcga) = %.3f (Spearman %.3f)" % (
    np.median(dwave), np.percentile(dwave, 90), np.median(dtc), np.percentile(dtc, 90), np.corrcoef(dwave, dtc)[0, 1], pd.Series(dwave).corr(pd.Series(dtc), method="spearman")))
q = lambda d, f: d <= np.quantile(d, f)
SETS = {"all (deployed)": np.ones(len(mb), bool),
        "wave-stable: lowest 50% of d_wave": q(dwave, 0.50),
        "wave-stable: lowest 30% of d_wave": q(dwave, 0.30),
        "wave-stable: lowest 20% of d_wave": q(dwave, 0.20),
        "wave-stable: lowest 10% of d_wave": q(dwave, 0.10),
        "[ref, uses TCGA expr] lowest 30% of d_tcga": q(dtc, 0.30)}
for k, v in SETS.items(): print("  %-46s %5d genes; overlap with TCGA-stable30: %5d" % (k, int(v.sum()), int((v & q(dtc, 0.30)).sum())))
def fit_ridge(a, y, b, keep, alpha=1000.0, k=6000):
    ids = np.where(keep)[0]; a2 = a[:, ids]; b2 = b[:, ids]
    sel = np.argsort(a2.var(0))[::-1][:min(k, a2.shape[1])]
    A = a2[:, sel]; mu = A.mean(0); sd = np.maximum(A.std(0), 0.15); A = np.clip((A - mu) / sd, -5, 5); Bm = np.clip((b2[:, sel] - mu) / sd, -5, 5)
    return RidgeClassifier(alpha=alpha, class_weight="balanced").fit(A, y).decision_function(Bm)
def job(j, key):
    c = cats[j]; y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6: return None
    keep = SETS[key]
    oof = cv_oof(sc_ba[ok], yv, subj[ok], fit_fn=lambda a, yy, b: fit_ridge(a, yy, b, keep))
    s_t = fit_ridge(sc_ba[ok], yv, sc_tc, keep)
    return c, yv, oof, s_t
print("\n%-46s %8s %8s | %-14s | %s" % ("feature set", "BA OOF", "TCGA", "rule-in on TCGA", "TCGA bal-acc @Youden(BA OOF) / BA bal-acc"))
for key in SETS:
    res = [r for r in Parallel(n_jobs=12)(delayed(job)(j, key) for j in range(len(cats))) if r]
    ao, at = [], []; tp = fp = 0; bal = []; balba = []
    for c, yv, o, s in res:
        ao.append(auroc(yv, o)); k = tcats.index(c); ty = tL[:, k]; ok = ~np.isnan(ty); tyv = ty[ok].astype(int); ts = s[ok]
        order = np.argsort(-o, kind="mergesort"); ys = yv[order]; ss = o[order]; tpc = np.cumsum(ys); kk = np.arange(1, len(ys) + 1); last = np.r_[ss[1:] != ss[:-1], True]; cut = None
        for i in np.where(last)[0]:
            if kk[i] >= 3 and tpc[i] / kk[i] >= 0.95 and (cut is None or tpc[i] > cut[1]): cut = (float(ss[i]), int(tpc[i]))
        P_ = yv.sum(); N_ = len(yv) - P_; srt = np.argsort(-o); tpa = np.cumsum(yv[srt]); fpa = np.cumsum(1 - yv[srt]); jj = np.argmax(tpa / P_ - fpa / N_); t = o[srt][jj]
        pr_ba = o >= t; balba.append(0.5 * ((pr_ba & (yv == 1)).sum() / P_ + (~pr_ba & (yv == 0)).sum() / N_))
        if cut:                                                    # every category counts, including those with few or no TCGA carriers
            m = ts >= cut[0]; tp += int((m & (tyv == 1)).sum()); fp += int((m & (tyv == 0)).sum())
        if tyv.sum() >= 5:
            at.append(auroc(tyv, ts))
            pr = ts >= t; sens = (pr & (tyv == 1)).sum() / tyv.sum(); spec = (~pr & (tyv == 0)).sum() / (tyv == 0).sum(); bal.append(0.5 * (sens + spec))
    print("%-46s %8.4f %8.4f | %2d TP %2d FP     | %.3f / %.3f" % (key, np.mean(ao), np.mean(at), tp, fp, np.mean(bal), np.mean(balba)))
