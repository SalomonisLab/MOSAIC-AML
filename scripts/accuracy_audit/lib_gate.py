"""Shared by the healthy-vs-AML experiments (exp34, exp35): the shipped gate's 18 features computed for every cohort, and the sets.

`feats` computes the 18 features exactly as `bulk_fusion_gate_layer.score_bulk_control_gate` does (rank-probit over the gate's own gene universe, 12 signature means
and 6 contrasts); `load_sets()` returns name -> (features, 1 for AML and 0 for not AML, group ids). Features are cached in data/gate_features.npz after the first call.
Needs MOSAIC_AUDIT_DATA to point at the cache built by build_ext.py / build_target.py (ext_*.npz), as exp22 does."""

import os, sys, json, pickle, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from sklearn.metrics import roc_auc_score
import round2_lib as R
import exp22_gate_retrain as G
import train_bulk_fusion_and_gate as T
from lib_acc import PIPELINE
sys.path.insert(0, PIPELINE)
import bulk_fusion_gate_layer as FG

NEW = os.path.join(HERE, "data")
pkg = pickle.load(open(os.path.join(PIPELINE, "bulk_control_gate.pkl"), "rb"))
U_ENS = [str(g).split(".")[0] for g in pkg["universe_ens"]]; U_SYM = [str(g) for g in pkg["universe_sym"]]
SIGS = pkg["sig_names"]; BSIG = pkg["bio_sigs"]


def feats(X, keys, kind):
    """The shipped gate's 18 features for every row of X (samples x genes), whose columns are named by `keys` (Ensembl ids or gene symbols)."""
    keys = [str(k) for k in keys]
    if kind == "ens": idx = {}; [idx.setdefault(k.split(".")[0], i) for i, k in enumerate(keys)]
    else: idx = {}; [idx.setdefault(k, i) for i, k in enumerate(keys)]
    up = {}; [up.setdefault(k.upper(), i) for i, k in enumerate(keys)]
    cols, syms = [], []
    for ge, gs in zip(U_ENS, U_SYM):
        j = idx.get(ge) if kind == "ens" else None
        if j is None: j = idx.get(gs)
        if j is None: j = up.get(gs.upper())
        if j is not None: cols.append(j); syms.append(gs)
    assert len(cols) >= 1000, "only %d of the gate's genes are in this matrix" % len(cols)
    sym_pos = {}
    for p, s in enumerate(syms): sym_pos.setdefault(s, p); sym_pos.setdefault(s.upper(), p)
    out = np.zeros((X.shape[0], 18), dtype=np.float32)
    for r in range(X.shape[0]):
        rp = FG._rank_probit_1d(np.asarray(X[r, cols], dtype=np.float64))
        means = {}
        for k in SIGS:
            v = [rp[sym_pos[g]] for g in BSIG[k] if g in sym_pos] or [rp[sym_pos[g.upper()]] for g in BSIG[k] if g.upper() in sym_pos]
            means[k] = float(np.mean(v)) if v else 0.0
        f = [means[k] for k in SIGS] + [means["blast_prim"] - means["mature_neut"], means["lsc17_core"] - means["mature_neut"], means["myeloblast"] - means["sec_granule"],
                                        means["hox_leuk"] - means["mature_neut"], means["prolif"] - means["mature_t_nk"],
                                        max(means["blast_prim"], means["myeloblast"]) - max(means["mature_neut"], means["mature_eryth"])]
        out[r] = f
    return out


def shipped_p(F):
    z = np.clip((F - pkg["mu"]) / pkg["sd"], -5.0, 5.0)
    return expit(pkg["platt_a"] * (z @ pkg["coef"] + pkg["intercept"]) + pkg["platt_b"])


# ---------------------------------------------------------------- the sets
CACHE = os.path.join(NEW, "gate_features.npz")
CACHE_RP = os.path.join(NEW, "gate_rankprobit.npz")


def rp_matrix(X, keys, kind):
    """Rank-probit of every row of X over the gate's own gene universe (the genes of the matrix that are in it), as the shipped gate ranks them; unmatched genes are 0."""
    keys = [str(k) for k in keys]
    idx = {}
    for i, k in enumerate(keys): idx.setdefault(k.split(".")[0] if kind == "ens" else k, i)
    up = {}
    for i, k in enumerate(keys): up.setdefault(k.upper(), i)
    cols, ucols = [], []
    for u, (ge, gs) in enumerate(zip(U_ENS, U_SYM)):
        j = idx.get(ge) if kind == "ens" else None
        if j is None: j = idx.get(gs)
        if j is None: j = up.get(gs.upper())
        if j is not None: cols.append(j); ucols.append(u)
    out = np.zeros((X.shape[0], len(U_ENS)), dtype=np.float32)
    for r in range(X.shape[0]):
        out[r, ucols] = FG._rank_probit_1d(np.asarray(X[r, cols], dtype=np.float64))
    return out


def iter_sets():
    """Yield (name, raw matrix, column keys, key kind, 1 AML / 0 not AML, group ids) for every set."""
    zb = np.load(os.path.join(R.D, "ext_ba.npz"), allow_pickle=True); ctl = np.array([str(c) for c in zb["ctl"]]); unsorted = ctl == "Healthy Individual BM MNC"
    cs = R.load_all(); tg = np.load(os.path.join(R.D, "target.npz"), allow_pickle=True); zt = np.load(os.path.join(R.D, "ext_target.npz"), allow_pickle=True)
    found = zt["found"]; kind = tg["kind"]; cases = tg["cases"].astype(str)
    GK = list(R._G)
    yield "BA_aml", zb["X"], GK, "ens", 1, cs["BeatAML"]["groups"].astype(str)
    yield "BA_healthy_MNC", zb["Xc"][unsorted], GK, "ens", 0, ctl[unsorted].astype(str)
    yield "TCGA_aml", cs["TCGA-LAML"]["X"], GK, "ens", 1, cs["TCGA-LAML"]["groups"].astype(str)
    m = (kind == "tumour") & found
    yield "TARGET_aml", zt["X"][m], GK, "ens", 1, cases[m]
    m = (kind == "normal") & found
    yield "TARGET_normal", zt["X"][m], GK, "ens", 0, cases[m]
    yield "FIMM_aml", cs["FIMM"]["X"], GK, "ens", 1, cs["FIMM"]["groups"].astype(str)
    a = np.load(os.path.join(NEW, "amlcg.npz"), allow_pickle=True)
    yield "AMLCG_aml", a["X"], [str(g) for g in a["genes"]], "ens", 1, a["cases"].astype(str)
    h = np.load(os.path.join(NEW, "healthy_marrow.npz"), allow_pickle=True)
    for c in ("GSE249547", "GSE264117", "GSE327386"):
        X = h[c + "__X"]; keys = h[c + "__genes"]; lab = h[c + "__labels"].astype(str); smp = h[c + "__samples"].astype(str)
        for lb in sorted(set(lab)):
            yield "%s_%s" % (c, lb), X[lab == lb], keys, ("ens" if c == "GSE264117" else "sym"), (0 if lb in ("healthy", "CD34_normal", "CMML", "MDS") else 1), smp[lab == lb]


def load_sets(refresh=False):
    """name -> (features (n x 18), 1 AML / 0 not AML, group ids). Sets: BA_aml, BA_healthy_MNC, TCGA_aml, TARGET_aml, TARGET_normal (remission marrows), FIMM_aml, AMLCG_aml,
    GSE249547_healthy / _CMML, GSE264117_healthy / _MDS, GSE327386_CD34_normal (8 sorted CD34+ normal marrow cell samples, not whole marrow) / _AML_diagnosis / _AML_relapse."""
    if os.path.exists(CACHE) and not refresh:
        z = np.load(CACHE, allow_pickle=True)
        return {k: (z[k + "__F"], int(z[k + "__y"]), z[k + "__g"].astype(str)) for k in sorted({n.split("__")[0] for n in z.files})}
    S = {n: (feats(X, keys, kd), y, g) for n, X, keys, kd, y, g in iter_sets()}
    # the 18 features reproduce the shipped gate's own probabilities (recorded by score_healthy.py)
    gs = np.load(os.path.join(NEW, "healthy_gate_scores.npz"), allow_pickle=True); chk = []
    for k, (F, y, g) in S.items():
        c, _, lb = k.partition("_")
        if c in ("GSE249547", "GSE264117", "GSE327386"):
            mm = (gs["cohort"].astype(str) == c) & (gs["label"].astype(str) == lb)
            chk.append(np.max(np.abs(shipped_p(F) - gs["p"][mm].astype(float))))
    mm = gs["cohort"].astype(str) == "AMLCG"; chk.append(np.max(np.abs(shipped_p(S["AMLCG_aml"][0]) - gs["p"][mm].astype(float))))
    print("largest difference between these features' probability and the shipped gate's own: %.2e" % max(chk), flush=True)
    assert max(chk) < 1e-3
    flat = {}
    for k, (F, y, g) in S.items(): flat[k + "__F"] = F; flat[k + "__y"] = np.array(y); flat[k + "__g"] = g
    np.savez_compressed(CACHE, **flat)
    return S


def load_rp(refresh=False):
    """name -> (rank-probit matrix over the gate's gene universe (n x 14,237, float32), 1 AML / 0 not AML, group ids); cached in data/gate_rankprobit.npz."""
    if os.path.exists(CACHE_RP) and not refresh:
        z = np.load(CACHE_RP, allow_pickle=True)
        return {k: (z[k + "__R"], int(z[k + "__y"]), z[k + "__g"].astype(str)) for k in sorted({n.split("__")[0] for n in z.files})}
    S = {n: (rp_matrix(X, keys, kd), y, g) for n, X, keys, kd, y, g in iter_sets()}
    flat = {}
    for k, (Rm, y, g) in S.items(): flat[k + "__R"] = Rm; flat[k + "__y"] = np.array(y); flat[k + "__g"] = g
    np.savez_compressed(CACHE_RP, **flat)
    return S
