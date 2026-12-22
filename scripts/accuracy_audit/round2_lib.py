"""Round 2 helpers: the four bulk RNA-seq cohorts on one representation and one gene set, and the shipped fusion caller's features for any gene panel.

Cohorts (label columns: t15_17, inv16, t8_21, kmt2a, complex_or_del7; NaN = not labelled):
  BeatAML 2.0 (adults, 671 AML specimens)  TCGA-LAML (adults, 151)  TARGET-AML (children, 1,545 primary marrows)  FIMM (adults, 163)
build_ext.py writes the matrices (raw counts, or CPM for FIMM) on the 17,912 genes all four files share; this module reads them back."""
import os, sys, json, pickle, warnings
import numpy as np, pandas as pd
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score
warnings.filterwarnings("ignore")
from lib_acc import D, REPO, PIPELINE, BEATAML_DIR, TCGA_DIR, TARGET_DIR
sys.path.insert(0, PIPELINE)
import train_bulk_fusion_and_gate as T

NAMES = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
EXT = os.environ.get("MOSAIC_EXTERNAL_DIR", os.path.join(os.path.dirname(REPO), "mosaic-external-data"))
FIMM_DIR = os.path.join(EXT, "fimm_aml", "Functional_Precision_Medicine_Tumor_Board_AML")
T.FIMM_DIR = FIMM_DIR
T.GSE114_MAT = os.path.join(EXT, "healthy_bulk", "GSE114868_series_matrix.txt.gz")
T.GPL17586_TBL = os.path.join(EXT, "healthy_bulk", "GPL17586_table.txt")
ORDER = ["BeatAML", "TCGA-LAML", "TARGET-AML", "FIMM"]


# ----------------------------------------------------------------------------------------------------------------- cohorts
def universe():
    return json.load(open(os.path.join(D, "shipped_model.json")))["genes"]


def ext_genes():
    z = np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)
    return [str(x) for x in z["genes"]], [str(x) for x in z["sym"]]


def _label_frames():
    """Labels and ids of each cohort in the order of the matrices build_ext.py wrote."""
    ba = np.load(os.path.join(D, "ba.npz"), allow_pickle=True); samples = [str(s) for s in ba["samples"]]
    cl = pd.read_excel(os.path.join(BEATAML_DIR, "beataml_wv1to4_clinical.xlsx")).dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")
    fus = T._parse_beataml_fusion_labels(samples, ["No"] * len(samples), cl)[NAMES].values.astype(float)
    tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tn = [str(n) for n in tc["fus_names"]]
    tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True); gn = [str(n) for n in tg["fus_names"]]
    return ba, samples, cl, fus, tc, tn, tg, gn


def specimen_table(ids):
    """BeatAML clinical metadata for the specimens: disease stage and bone-marrow blast percentage."""
    cl = pd.read_excel(os.path.join(BEATAML_DIR, "beataml_wv1to4_clinical.xlsx")).dropna(subset=["dbgap_rnaseq_sample"]).drop_duplicates("dbgap_rnaseq_sample").set_index("dbgap_rnaseq_sample")

    def num(v):
        if pd.isna(v): return np.nan
        try: return float(str(v).strip().replace(">", "").replace("<", "").replace("%", ""))
        except Exception: return np.nan
    stage = np.array([str(cl.loc[i].get("diseaseStageAtSpecimenCollection")) for i in ids])
    blast = np.array([num(cl.loc[i].get("%.Blasts.in.BM")) for i in ids])
    return stage, blast


def load_all():
    """name -> dict(X raw counts (CPM for FIMM) on the shared genes, fus labels, groups (donor ids), ids)."""
    ba, samples, cl, fus_ba, tc, tn, tg, gn = _label_frames()
    zb = np.load(os.path.join(D, "ext_ba.npz"), allow_pickle=True)
    zt = np.load(os.path.join(D, "ext_tcga.npz"), allow_pickle=True)
    zg = np.load(os.path.join(D, "ext_target.npz"), allow_pickle=True)
    zf = np.load(os.path.join(D, "ext_fimm.npz"), allow_pickle=True)
    assert list(zb["samples"].astype(str)) == samples and list(zt["cases"].astype(str)) == [str(c) for c in tc["cases"]]
    out = {"BeatAML": dict(name="BeatAML", X=zb["X"].astype(np.float32), fus=fus_ba, groups=np.array([str(s) for s in ba["subjects"]]), ids=np.array(samples),
                           cats=[str(c) for c in ba["cats"]], L=ba["L"].astype(float))}
    out["TCGA-LAML"] = dict(name="TCGA-LAML", X=zt["X"].astype(np.float32), fus=tc["fus"][:, [tn.index(n) for n in NAMES]].astype(float),
                            groups=np.array([str(c) for c in tc["cases"]]), ids=np.array([str(c) for c in tc["cases"]]), cats=[str(c) for c in tc["cats"]], L=tc["L"].astype(float))
    tum = (tg["kind"] == "tumour") & zg["found"]
    out["TARGET-AML"] = dict(name="TARGET-AML", X=zg["X"][tum].astype(np.float32), fus=tg["fus"][:, [gn.index(n) for n in NAMES]][tum].astype(float),
                             groups=np.array([str(c) for c in tg["cases"][tum]]), ids=np.array([str(c) for c in tg["cases"][tum]]), age=tg["age"][tum], rows=np.where(tum)[0],   # rows: positions in target.npz (a child's normal marrow shares the case id)
                             **{"lab_" + k: tg["lab_" + k][tum] for k in ("FLT3_ITD", "NPM1", "WT1", "CEBPA", "KIT_exon17", "FLT3_point")})
    T_fimm = T._load_fimm_external(universe(), universe())      # labels only: (X, columns, is_healthy, labels, overlap)
    cols = list(T_fimm[1]); healthy = T_fimm[2]; fl = T_fimm[3][NAMES].values.astype(float)
    ids = [str(x) for x in zf["ids"]]; order = [ids.index(c) for c in cols]
    keep = ~healthy
    out["FIMM"] = dict(name="FIMM", X=zf["X"][order][keep].astype(np.float32), fus=fl[keep], groups=np.array(cols)[keep], ids=np.array(cols)[keep])
    return out


LEUCEGENE_CYTO = {"t15_17": ["PML::RARA fusion"], "inv16": ["CBFB::MYH11 fusion"], "t8_21": ["RUNX1::RUNX1T1 fusion"], "kmt2a": ["KMT2A rearranged"],
                  "complex_or_del7": ["Complex karyotype", "-7/del(7q) (not complex)"]}
LEUCEGENE_LEFT_OUT = {"complex_or_del7": ["-5/del(5q) (not complex)"]}
LEUCEGENE_NEVER = ["Other/Undetermined"]


def load_leucegene():
    """Leucegene (691 AML specimens, GEO GSE232130): counts on the shared genes (build_leucegene_ext.py) and fusion labels from its cytogenetic groups.
    Not part of load_all: the experiments made before it was added must keep their cohorts."""
    base = D if os.path.exists(os.path.join(D, "ext_leucegene.npz")) else os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    z = np.load(os.path.join(base, "ext_leucegene.npz"), allow_pickle=True)
    clin = pd.read_csv(os.path.join(base, "leucegene_clin.csv"))
    ids = clin["id"].values.astype(str)
    assert list(z["ids"].astype(str)) == list(ids)
    groups = clin["cyto_group"].values.astype(str)
    fus = np.full((len(ids), len(NAMES)), np.nan)
    for j, n in enumerate(NAMES):
        ok = ~np.isin(groups, LEUCEGENE_LEFT_OUT.get(n, []) + LEUCEGENE_NEVER)
        fus[ok, j] = np.isin(groups[ok], LEUCEGENE_CYTO[n]).astype(float)
    return dict(name="Leucegene", X=z["X"].astype(np.float32), fus=fus, groups=ids, ids=ids)


def summary(c):
    pos = {n: "%d/%d" % (int(np.nansum(c["fus"][:, j])), int(np.isfinite(c["fus"][:, j]).sum())) for j, n in enumerate(NAMES)}
    return "%-11s n=%5d  %s" % (c["name"], len(c["X"]), pos)


# ----------------------------------------------------------------------------------------------------------------- features
# The gene panel of the version 2 fusion caller (the one the round 2 experiments were run against), read from a file so that it stays the same after
# pipeline/bulk_fusion_caller.pkl is replaced by version 3, whose panel is this one as far as the shared genes allow, plus RUNX1T1.
PANEL_ENS = [g.strip() for g in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "panel_v2_genes.txt"), encoding="utf-8") if g.strip() and not g.startswith("#")]
_G, _S = ext_genes() if os.path.exists(os.path.join(D, "ext_genes.npz")) else ([], [])
GI = {g: i for i, g in enumerate(_G)}
SI = {}
for _i, _s in enumerate(_S):
    SI.setdefault(_s, _i)
CURATED = sorted({g for gs in T.FUSION_MODULES.values() for g in gs} | {"PML", "RARA", "CBFB", "MYH11", "RUNX1", "RUNX1T1", "KMT2A", "MECOM", "CD34", "KIT", "FLT3"})
CUR_IDX = [SI[s] for s in CURATED if s in SI]


class Panel:
    """A gene panel on the shared gene set, with the chromosome-arm eCNV map and module scores the shipped caller uses."""
    def __init__(self, idx):
        self.idx = np.array(sorted(set(int(i) for i in idx)))
        self.sym = [_S[i] for i in self.idx]
        self.arm_to_idx = T._load_gene_cytoarms(self.sym); self.arm_names = sorted(self.arm_to_idx.keys()); self.n = len(self.idx)

    def rp(self, X):
        Xp = X[:, self.idx].astype(np.float64); pm = Xp.max(axis=0) > 0
        out = np.zeros(Xp.shape, dtype=np.float32); out[:, pm] = T.rank_probit_rows(Xp[:, pm])
        return out, pm

    def feats(self, rp, pm, ref_med):
        rp = rp.copy(); rp[:, ~pm] = ref_med[~pm]
        return np.hstack([rp, T.compute_ecNV_and_fusion_extras(rp, self.sym, self.arm_to_idx, self.arm_names, ref_med, present_mask=pm)])


def shipped_idx(extra=()):
    return [GI[e] for e in PANEL_ENS if e in GI] + [SI[s] for s in extra if s in SI]


def topvar_idx(cs, names, k):
    """The k genes whose within-sample rank varies most across the training cohorts (no labels used), plus the curated fusion genes."""
    from scipy.special import ndtri
    rows = []
    for n in names:
        X = cs[n]["X"]; sel = np.linspace(0, len(X) - 1, min(len(X), 300)).astype(int); Xs = X[sel].astype(np.float64)
        rows.append(ndtri(np.clip((np.argsort(np.argsort(Xs, axis=1), axis=1) + 0.5) / Xs.shape[1], 1e-4, 1 - 1e-4)))
    return list(np.argsort(np.vstack(rows).var(axis=0))[::-1][:k]) + CUR_IDX


def standardise(X):
    return X.mean(0).astype(np.float32), np.maximum(X.std(0), 0.15).astype(np.float32)


def fit_lr(Z, y, C, cw):
    return LogisticRegression(C=C, class_weight=cw, max_iter=3000).fit(Z, y)


def oof_dec(Xf, y, groups, C, cw, n_splits=5):
    """Group-wise out-of-fold decision values on a pooled training set (per-fold standardisation)."""
    out = np.zeros(len(y))
    ns = max(2, min(n_splits, len(set(groups[y == 1]))))
    try: folds = list(StratifiedGroupKFold(ns, shuffle=True, random_state=0).split(Xf, y, groups))
    except Exception: folds = list(GroupKFold(ns).split(Xf, y, groups))
    for tri, tei in folds:
        mu, sd = standardise(Xf[tri])
        out[tei] = fit_lr(np.clip((Xf[tri] - mu) / sd, -5, 5), y[tri], C, cw).decision_function(np.clip((Xf[tei] - mu) / sd, -5, 5))
    return out


def youden_threshold(dec, y):
    """The decision value that maximises balanced accuracy on (out-of-fold) training scores."""
    order = np.argsort(-dec); ys = np.asarray(y)[order]; ds = dec[order]; P = ys.sum(); N = len(ys) - P
    bal = 0.5 * (np.cumsum(ys) / max(P, 1) + (N - np.cumsum(1 - ys)) / max(N, 1)); bal = np.where(np.r_[ds[1:] != ds[:-1], True], bal, -1)
    i = int(np.argmax(bal)); nxt = ds[i + 1] if i + 1 < len(ds) else ds[i] - 1.0
    return float(0.5 * (ds[i] + nxt))


def platt(dec, y):
    return T._fit_monotone_platt(dec, y, c_reg=1.0, max_slope=2.5)


def metrics(y, p, thr):
    y = np.asarray(y).astype(int); c = p >= thr
    tp = int((c & (y == 1)).sum()); fp = int((c & (y == 0)).sum()); fn = int((~c & (y == 1)).sum()); tn = int((~c & (y == 0)).sum())
    rec = tp / max(tp + fn, 1); prec = tp / max(tp + fp, 1) if tp + fp else float("nan"); spec = tn / max(tn + fp, 1)
    out = dict(n=len(y), pos=int(y.sum()), tp=tp, fp=fp, fn=fn, tn=tn, recall=rec, precision=prec, specificity=spec, bal=0.5 * (rec + spec))
    try: out["auroc"] = float(roc_auc_score(y, p)); out["ap"] = float(average_precision_score(y, p))
    except Exception: out["auroc"] = out["ap"] = float("nan")
    return out


def fit_predict(pre, panel, train, test, j, C=0.02, cw="balanced"):
    """Train on the cohorts in `train` (features, reference median, standardisation, Platt and cut-off all from them), score cohort `test`.
    Returns (calibrated probabilities for the test cohort, the calibrated cut-off that maximises balanced accuracy on the training cohorts)."""
    tr = [pre[n] for n in train]
    y = np.concatenate([t["fus"][:, j] for t in tr]); ok = np.isfinite(y)
    rp = np.vstack([t["rp"] for t in tr]); g = np.concatenate([t["groups"] for t in tr])
    ref = np.median(rp[ok], axis=0).astype(np.float32)
    Xf = np.vstack([panel.feats(t["rp"], t["pm"], ref) for t in tr])[ok]; yy = y[ok].astype(int); gg = g[ok]
    mu, sd = standardise(Xf); clf = fit_lr(np.clip((Xf - mu) / sd, -5, 5), yy, C, cw)
    oof = oof_dec(Xf, yy, gg, C, cw); a, b = platt(oof, yy)
    te = pre[test]; Xt = panel.feats(te["rp"], te["pm"], ref)
    Zt = np.clip((Xt - mu) / sd, -5, 5); Zt[:, :panel.n][:, ~te["pm"]] = 0.0
    return expit(a * clf.decision_function(Zt) + b), float(expit(a * youden_threshold(oof, yy) + b))


def ba_cv(pre, panel, j, C=0.02, cw="balanced"):
    """BeatAML only, 5-fold donor-grouped cross-validation (the shipped recipe's own protocol)."""
    t = pre["BeatAML"]; y = t["fus"][:, j]; ok = np.isfinite(y)
    ref = np.median(t["rp"][ok], axis=0).astype(np.float32)
    Xf = panel.feats(t["rp"], t["pm"], ref)[ok]; yy = y[ok].astype(int)
    oof = oof_dec(Xf, yy, t["groups"][ok], C, cw); a, b = platt(oof, yy)
    full = np.full(len(y), np.nan); full[ok] = expit(a * oof + b)
    return full, float(expit(a * youden_threshold(oof, yy) + b))


def precompute(cs, panel):
    pre = {}
    for n, c in cs.items():
        rp, pm = panel.rp(c["X"]); pre[n] = dict(rp=rp, pm=pm, fus=c["fus"], groups=c["groups"])
    return pre
