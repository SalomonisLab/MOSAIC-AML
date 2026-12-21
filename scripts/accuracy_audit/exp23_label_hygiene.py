"""Round 2, test 4: label hygiene for the mutation models.  BeatAML specimens taken in remission, or with few blasts, carry a patient's mutation labels but
not its leukaemia (see exp21).  Shipped recipe (rank-probit, top 6,000 variable genes, L2 logistic regression C=0.02, donor-grouped 5-fold CV):
  A  train on all specimens, score all                         (the shipped numbers)
  B  the same out-of-fold scores, looked at on ELIGIBLE specimens only
  C  train AND score on eligible specimens only
Eligible = not a remission specimen and bone-marrow blasts not known to be under 20% (clinical metadata only)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from joblib import Parallel, delayed
from lib_acc import D, load_ba, cv_oof, auroc
import round2_lib as R

t0 = time.time()
B = load_ba(); cats = B["cats"]; L = B["L"]; subj = B["subjects"]
sc = np.load(os.path.join(D, "ba_rankprobit.npy"))
stage, bm = R.specimen_table(B["samples"])
elig = (stage != "Remission") & ~(bm < 20)
print("eligible specimens: %d of %d (remission %d, blasts under 20%% %d)" % (elig.sum(), len(elig), (stage == "Remission").sum(), int((bm < 20).sum())), flush=True)


def one(j):
    y = L[:, j]; ok = ~np.isnan(y); yv = y[ok].astype(int)
    if yv.sum() < 6 or (yv == 0).sum() < 6: return cats[j], None
    oof_all = cv_oof(sc[ok], yv, subj[ok]); e = elig[ok]; ye = yv[e]
    if ye.sum() < 6 or (ye == 0).sum() < 6: return cats[j], None
    oof_e = cv_oof(sc[ok][e], ye, subj[ok][e])
    return cats[j], (int(yv.sum()), int(ye.sum()), auroc(yv, oof_all), auroc(ye, oof_all[e]), auroc(ye, oof_e))


rows = [(c, r) for c, r in Parallel(n_jobs=12)(delayed(one)(j) for j in range(len(cats))) if r is not None]
print("%-38s %5s %5s | %7s %9s %9s" % ("category", "pos", "posE", "A all", "B elig(A)", "C elig(C)"))
for c, r in rows:
    print("%-38s %5d %5d | %7.3f %9.3f %9.3f" % ((c,) + r))
A = np.array([r[2] for _, r in rows]); Bv = np.array([r[3] for _, r in rows]); Cv = np.array([r[4] for _, r in rows])
print("\ncategories %d | mean AUROC: A (all specimens) %.4f | B (scored on eligible, trained on all) %.4f | C (trained and scored on eligible) %.4f" % (len(rows), A.mean(), Bv.mean(), Cv.mean()))
print("C - B per category: mean %+.4f, better in %d, worse in %d | median AUROC B %.3f, C %.3f | categories >= 0.90: B %d, C %d | >= 0.95: B %d, C %d" % ((Cv - Bv).mean(), int((Cv > Bv).sum()), int((Cv < Bv).sum()), np.median(Bv), np.median(Cv), int((Bv >= .9).sum()), int((Cv >= .9).sum()), int((Bv >= .95).sum()), int((Cv >= .95).sum())))
print("done %.0fs" % (time.time() - t0))
