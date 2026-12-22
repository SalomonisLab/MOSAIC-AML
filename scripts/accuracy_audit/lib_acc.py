"""Shared helpers for the accuracy experiments (BeatAML training matrix, shipped-recipe CV, metrics)."""
import os, json, warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.environ.get("MOSAIC_AUDIT_DATA", os.path.join(HERE, "data"))   # cache of intermediate arrays (gitignored); every script writes and reads here
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PIPELINE = os.path.join(REPO, "pipeline")           # the shipped models (*.pkl) and label rules (bulk_external.py)
BEATAML_DIR = os.environ.get("MOSAIC_BEATAML_DIR", os.path.join(REPO, "data", "external", "beataml"))
TCGA_DIR = os.environ.get("MOSAIC_TCGA_DIR", os.path.join(os.path.dirname(REPO), "tcga_laml"))
TARGET_DIR = os.environ.get("MOSAIC_TARGET_DIR", os.path.join(os.path.dirname(REPO), "target_aml"))   # TARGET-AML (children); build_target.py downloads it from the GDC
AMLCG_DIR = os.environ.get("MOSAIC_AMLCG_DIR", os.path.join(os.path.dirname(REPO), "amlcg_gse146173"))   # AMLCG (246 adults, GEO GSE146173); build_amlcg.py downloads it from GEO
LEUCEGENE_DIR = os.environ.get("MOSAIC_LEUCEGENE_DIR", os.path.join(os.path.dirname(REPO), "leucegene_gse232130"))   # Leucegene (691 AML, GEO GSE232130); build_leucegene.py downloads it


def one_row_per_child(cases, mask):
    """TARGET-AML lists a few children twice, as a TARGET-20 case and again as a TARGET-21 (induction-failure sub-study) case: one patient code, the same age and
    karyotype, a different sample. Counting both counts the child twice. This keeps one row per patient code among the rows of `mask`, the TARGET-20 one
    where the child has both (cases are TARGET-<study>-<patient>)."""
    cases = np.asarray(cases).astype(str)
    keep, seen = np.zeros(len(cases), bool), set()
    for i in sorted(np.where(np.asarray(mask, bool))[0], key=lambda i: (cases[i].split("-")[2], cases[i].split("-")[1])):
        code = cases[i].split("-")[2]
        if code not in seen:
            seen.add(code)
            keep[i] = True
    return keep


def signature_sha(pkg, name):
    """One fusion signature of the caller file and what it reads, as a hash. A figure measured on that signature stays true of the shipped one as long as
    this does not change (the other signatures can be retrained)."""
    import hashlib
    m = pkg["models"][name]
    h = hashlib.sha256()
    h.update(repr([list(map(str, pkg["genes_ens"])), list(pkg.get("arm_names") or []),
                   sorted((str(k), [int(i) for i in v]) for k, v in (pkg.get("arm_to_idx") or {}).items()),
                   sorted((str(k), [str(g) for g in v]) for k, v in (pkg.get("fusion_modules") or {}).items())]).encode())
    for k in ("coef", "mu", "sd", "ref_med"):
        h.update(np.asarray(m[k], np.float32).tobytes())
    h.update(np.array([m["intercept"], m["platt_a"], m["platt_b"]], np.float64).tobytes())
    return h.hexdigest()


def load_ba():
    z = np.load(os.path.join(D, "ba.npz"), allow_pickle=True)
    return dict(X=z["X"], L=z["L"], samples=z["samples"].astype(str), subjects=z["subjects"].astype(str),
                genes=z["genes"].astype(str), cats=[str(c) for c in z["cats"]])


def rank_probit(x_lin):
    """Row-wise rank-probit (identical to BulkMutationPredictor._rank_probit)."""
    from scipy.stats import rankdata, norm
    a = np.nan_to_num(np.asarray(x_lin, float), nan=0.0, posinf=0.0, neginf=0.0)
    out = np.empty_like(a, dtype=float)
    G = a.shape[1]
    for i in range(a.shape[0]):
        r = rankdata(a[i], method="average") / (G + 1.0)
        out[i] = np.clip(norm.ppf(np.clip(r, 1e-4, 1.0 - 1e-4)), -3.0, 3.0)
    return out


def shipped_fit(Xtr_sc, ytr, Xte_sc, C=0.02, varcap=6000):
    """The shipped recipe for one fold: top-variance genes on the TRAIN rows, train-fold standardisation (sd floor 0.15,
    clip +-5), L2 logistic regression with balanced class weights. Returns decision scores for the test rows."""
    from sklearn.linear_model import LogisticRegression
    sel = np.argsort(Xtr_sc.var(0))[::-1][:varcap]
    a = Xtr_sc[:, sel]; b = Xte_sc[:, sel]
    mu = a.mean(0); sd = np.maximum(a.std(0), 0.15)
    a = np.clip((a - mu) / sd, -5, 5); b = np.clip((b - mu) / sd, -5, 5)
    est = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(a, ytr)
    return est.decision_function(b)


def folds_for(y, groups, seed_free=True):
    """Donor-grouped stratified 5-fold exactly like train_from_bundle (no shuffle)."""
    from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
    n_pos_grp = len(set(groups[y == 1])); n_neg_grp = len(set(groups[y == 0]))
    ns = min(5, n_pos_grp, n_neg_grp)
    if ns >= 2:
        return list(StratifiedGroupKFold(ns).split(np.zeros(len(y)), y, groups))
    return list(StratifiedKFold(min(5, int(y.sum()), int((y == 0).sum())), shuffle=True, random_state=0).split(np.zeros(len(y)), y))


def cv_oof(sc, y, groups, fit_fn=shipped_fit, folds=None):
    oof = np.full(len(y), np.nan)
    for tri, tei in (folds or folds_for(y, groups)):
        if len(set(y[tri])) < 2:
            continue
        oof[tei] = fit_fn(sc[tri], y[tri], sc[tei])
    return oof


def auroc(y, s):
    from sklearn.metrics import roc_auc_score
    m = ~np.isnan(s)
    try:
        return float(roc_auc_score(y[m], s[m]))
    except Exception:
        return float("nan")


def wilson_lower(k, n, z=1.96):
    if n == 0:
        return 0.0
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    r = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - r) / d


def wilson_upper(k, n, z=1.96):
    return 1.0 - wilson_lower(n - k, n, z)


def committed_profile(y, s, target=0.95, z=1.96):
    """Selective-prediction profile of ONE score (higher = more likely mutated), on labelled data.
    rule_in : the lowest score cut-off t such that the Wilson LOWER bound of precision among {s >= t} is >= target
              (so precision >= target is supported, not just observed); returns carriers recovered, calls made, observed precision.
    rule_out: the highest cut-off u such that the miss rate (carriers with s <= u / all carriers) is <= 1 - target... reported as the
              share of non-carriers cleared (specificity) at that point; and the NPV there.
    All counts are in patients."""
    y = np.asarray(y).astype(int); s = np.asarray(s, float)
    m = ~np.isnan(s); y = y[m]; s = s[m]
    P = int(y.sum()); N = int(len(y) - P)
    order = np.argsort(-s, kind="mergesort")
    ys = y[order]; ss = s[order]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys); k = tp + fp
    # evaluate only at cut points between distinct scores
    last = np.r_[ss[1:] != ss[:-1], True]
    out = dict(P=P, N=N, prevalence=P / max(len(y), 1))
    best = None
    for i in np.where(last)[0]:
        lb = wilson_lower(int(tp[i]), int(k[i]), z)
        if lb >= target and (best is None or tp[i] > best[0]):
            best = (int(tp[i]), int(k[i]), float(tp[i] / k[i]), float(ss[i]), float(lb))
    out["in_tp"], out["in_calls"], out["in_prec"], out["in_cut"], out["in_lb"] = best if best else (0, 0, float("nan"), float("nan"), float("nan"))
    out["in_recall"] = out["in_tp"] / P if P else 0.0
    # rule-out: cut u from the bottom; carriers below/at u are the misses
    order2 = np.argsort(s, kind="mergesort")
    y2 = y[order2]; s2 = s[order2]
    miss = np.cumsum(y2); cleared_neg = np.cumsum(1 - y2); k2 = miss + cleared_neg
    last2 = np.r_[s2[1:] != s2[:-1], True]
    bo = None
    for i in np.where(last2)[0]:
        if P and miss[i] / P <= 1 - target:                 # at most 5% of carriers fall in the cleared zone
            if bo is None or cleared_neg[i] > bo[0]:
                bo = (int(cleared_neg[i]), int(k2[i]), int(miss[i]), float(s2[i]))
    out["out_neg"], out["out_calls"], out["out_miss"], out["out_cut"] = bo if bo else (0, 0, 0, float("nan"))
    out["out_spec"] = out["out_neg"] / N if N else 0.0
    out["out_npv"] = out["out_neg"] / out["out_calls"] if out["out_calls"] else float("nan")
    return out


# The cut-off each fusion signature is counted at, in every cohort. The complex signature is never called by the report (it has a word ceiling), so its old call
# cut-off of 0.55 meant nothing to a user; it is counted where the report first rates it, 20% ("possible"), a band fixed before TARGET-AML was looked at. Its
# numbers at 50% ("likely") are printed beside it in the plan.
FUSION_CUT = {"t15_17": 0.45, "inv16": 0.50, "t8_21": 0.50, "kmt2a": 0.50, "complex_or_del7": 0.20}


def fusion_heldout():
    """The fusion signatures' probabilities for TCGA-LAML, TARGET-AML and Leucegene, from copies of the shipped caller built WITHOUT the cohort being scored
    (train_fusion_pooled.py writes them). The shipped caller itself was trained on these cohorts, so its own scores of them would be in-sample.
    Returns None when the shipped caller is version 2 (BeatAML only: scoring both cohorts with it is already out-of-sample).
    Rows are positions in tcga.npz / target.npz (a child's normal marrow shares the case id, so ids alone do not identify a row)."""
    import pickle
    with open(os.path.join(PIPELINE, "bulk_fusion_caller.pkl"), "rb") as f:
        version = str(pickle.load(f).get("version", ""))
    if not version.startswith(("3", "4")):
        return None
    path = os.path.join(D, "fusion_v%s_scores.npz" % version.split(".")[0])
    if not os.path.exists(path):
        raise SystemExit("bulk_fusion_caller.pkl is version %s: run train_fusion_pooled.py first (it writes %s)" % (version, path))
    z = np.load(path, allow_pickle=True)
    out = {"version": version, "names": [str(n) for n in z["names"]], "cut": np.array(z["cut"], float)}
    for key in ("tcga", "target", "leucegene"):
        if key + "_P" not in z.files:
            continue
        out[key] = {k: z[key + "_" + k] for k in ("P", "ids", "fus", "rows")}
    return out
