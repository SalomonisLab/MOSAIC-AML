"""Candidate model families for the mutation categories. Every fit function takes the rank-probit scaled train/test matrices
(samples x 14,237 genes) and returns decision scores for the test rows (higher = more likely mutated)."""
import numpy as np
from sklearn.linear_model import LogisticRegression, RidgeClassifier
from sklearn.svm import LinearSVC


def _std(a, b, sel, floor=0.15):
    A = a[:, sel]; B = b[:, sel]
    mu = A.mean(0); sd = np.maximum(A.std(0), floor)
    return np.clip((A - mu) / sd, -5, 5), np.clip((B - mu) / sd, -5, 5)


def topvar(a, k):
    return np.argsort(a.var(0))[::-1][:k]


def supervised_t(a, y, k):
    """top-k genes by |Welch-like t| between carriers and non-carriers on the TRAIN rows (cheap, fold-local)."""
    p = a[y == 1]; n = a[y == 0]
    t = (p.mean(0) - n.mean(0)) / np.sqrt(p.var(0) / max(len(p), 1) + n.var(0) / max(len(n), 1) + 1e-6)
    return np.argsort(-np.abs(t))[:k]


def lr_var(C=0.02, k=6000):
    def f(a, y, b):
        sel = topvar(a, k); A, B = _std(a, b, sel)
        return LogisticRegression(C=C, class_weight="balanced", max_iter=3000).fit(A, y).decision_function(B)
    return f


def lr_sup(C=0.02, k=1000, pre=6000):
    def f(a, y, b):
        v = topvar(a, pre); a2 = a[:, v]; b2 = b[:, v]
        sel = supervised_t(a2, y, k); A, B = _std(a2, b2, sel)
        return LogisticRegression(C=C, class_weight="balanced", max_iter=3000).fit(A, y).decision_function(B)
    return f


def lr_all(C=0.01):
    def f(a, y, b):
        sel = np.arange(a.shape[1]); A, B = _std(a, b, sel)
        return LogisticRegression(C=C, class_weight="balanced", max_iter=3000).fit(A, y).decision_function(B)
    return f


def svm_var(C=0.0005, k=6000):
    def f(a, y, b):
        sel = topvar(a, k); A, B = _std(a, b, sel)
        return LinearSVC(C=C, class_weight="balanced", max_iter=20000).fit(A, y).decision_function(B)
    return f


def ridge_var(alpha=3000.0, k=6000):
    def f(a, y, b):
        sel = topvar(a, k); A, B = _std(a, b, sel)
        return RidgeClassifier(alpha=alpha, class_weight="balanced").fit(A, y).decision_function(B)
    return f


def l1_sup(C=0.05, k=1000, pre=6000):
    def f(a, y, b):
        v = topvar(a, pre); a2 = a[:, v]; b2 = b[:, v]
        sel = supervised_t(a2, y, k); A, B = _std(a2, b2, sel)
        return LogisticRegression(penalty="l1", solver="liblinear", C=C, class_weight="balanced", max_iter=500).fit(A, y).decision_function(B)
    return f


def pca_lr(nc=40, C=0.1, k=6000):
    def f(a, y, b):
        from sklearn.decomposition import PCA
        sel = topvar(a, k); A, B = _std(a, b, sel)
        p = PCA(n_components=nc, random_state=0).fit(A)
        Za = p.transform(A); Zb = p.transform(B)
        s = Za.std(0); Za /= s; Zb /= s
        return LogisticRegression(C=C, class_weight="balanced", max_iter=3000).fit(Za, y).decision_function(Zb)
    return f


def hgb_sup(k=300, pre=6000, lr=0.05, iters=150, depth=3):
    def f(a, y, b):
        from sklearn.ensemble import HistGradientBoostingClassifier
        v = topvar(a, pre); a2 = a[:, v]; b2 = b[:, v]
        sel = supervised_t(a2, y, k)
        m = HistGradientBoostingClassifier(learning_rate=lr, max_iter=iters, max_depth=depth, l2_regularization=1.0, min_samples_leaf=5,
                                           class_weight="balanced", random_state=0, early_stopping=False)
        m.fit(a2[:, sel], y)
        p = np.clip(m.predict_proba(b2[:, sel])[:, 1], 1e-6, 1 - 1e-6)
        return np.log(p / (1 - p))
    return f


def et_sup(k=1500, pre=6000, n=400):
    def f(a, y, b):
        from sklearn.ensemble import ExtraTreesClassifier
        v = topvar(a, pre); a2 = a[:, v]; b2 = b[:, v]
        sel = supervised_t(a2, y, k)
        m = ExtraTreesClassifier(n_estimators=n, min_samples_leaf=2, max_features="sqrt", class_weight="balanced_subsample", n_jobs=1, random_state=0)
        m.fit(a2[:, sel], y)
        p = np.clip(m.predict_proba(b2[:, sel])[:, 1], 1e-4, 1 - 1e-4)
        return np.log(p / (1 - p))
    return f


REGISTRY = {
    "lr_var6000_C0.02 (shipped)": lr_var(0.02, 6000),
    "lr_var6000_C0.005": lr_var(0.005, 6000),
    "lr_var6000_C0.1": lr_var(0.1, 6000),
    "lr_var2000_C0.02": lr_var(0.02, 2000),
    "lr_all14k_C0.01": lr_all(0.01),
    "lr_sup1000_C0.02": lr_sup(0.02, 1000),
    "lr_sup300_C0.05": lr_sup(0.05, 300),
    "lr_sup3000_C0.01": lr_sup(0.01, 3000),
    "l1_sup1000_C0.05": l1_sup(0.05, 1000),
    "ridge_var6000": ridge_var(3000.0, 6000),
    "svm_var6000": svm_var(0.0005, 6000),
    "pca40_lr": pca_lr(40, 0.1),
    "hgb_sup300": hgb_sup(300),
    "et_sup1500": et_sup(1500),
}


def lda_shrink(shrink=0.5, k=6000):
    def f(a, y, b):
        from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
        sel = topvar(a, k); A, B = _std(a, b, sel)
        return LinearDiscriminantAnalysis(solver="lsqr", shrinkage=shrink).fit(A, y).decision_function(B)
    return f


def centroid(k=6000):
    """Nearest-centroid / mean-difference direction (the limit of ridge as alpha -> infinity), balanced by construction."""
    def f(a, y, b):
        sel = topvar(a, k); A, B = _std(a, b, sel)
        d = A[y == 1].mean(0) - A[y == 0].mean(0)
        mid = 0.5 * (A[y == 1].mean(0) + A[y == 0].mean(0))
        return (B - mid) @ d
    return f


def ridge_all(alpha=3000.0):
    def f(a, y, b):
        sel = np.arange(a.shape[1]); A, B = _std(a, b, sel)
        return RidgeClassifier(alpha=alpha, class_weight="balanced").fit(A, y).decision_function(B)
    return f


def ens(*fns):
    """Average of per-model z-scored decision scores on the TEST rows (scale-free; uses only test-row scores, no labels)."""
    def f(a, y, b):
        outs = []
        for fn in fns:
            s = fn(a, y, b)
            outs.append((s - s.mean()) / (s.std() + 1e-9))
        return np.mean(outs, axis=0)
    return f


for _al in (300.0, 1000.0, 10000.0, 30000.0, 100000.0):
    REGISTRY["ridge_var6000_a%g" % _al] = ridge_var(_al, 6000)
for _C in (0.0001, 0.002):
    REGISTRY["svm_var6000_C%g" % _C] = svm_var(_C, 6000)
REGISTRY["lda_shr0.5"] = lda_shrink(0.5)
REGISTRY["lda_shr0.9"] = lda_shrink(0.9)
REGISTRY["centroid_var6000"] = centroid(6000)
REGISTRY["ridge_all14k_a10000"] = ridge_all(10000.0)
REGISTRY["ridge_var3000_a3000"] = ridge_var(3000.0, 3000)
REGISTRY["ridge_var10000_a5000"] = ridge_var(5000.0, 10000)
