"""Can the fusion signatures learn to see leukaemia that is diluted with normal marrow cells? THE RECIPE, THE SETTINGS AND THE RULES BELOW WERE WRITTEN BEFORE
ANY OF THEM WAS RUN (committed before the first results file).

Why: the children the signatures miss are often low-blast (t(8;21): missed children's median 25% blasts against 61% for found ones; KMT2A 51% against 82%), and
the APL patients of GSE172057 that were missed carried more signal of normal blood cells. A signature that has only seen leukaemia as it was sampled has no reason
to keep recognising it at a lower share of the cells.

The change tried: for every training specimen (with and without the abnormality alike), k extra copies are added in which its expression (counts per million over
the shared genes) is mixed with that of a randomly drawn healthy whole bone marrow: f * specimen + (1 - f) * healthy, f uniform between a and b. The specimen
keeps a total weight of 1 (0.5 for itself, 0.5 split over its copies). Everything else is as in train_fusion_pooled.py: the same panel, features, C, class
weights, training cohorts, cut-offs; the reference median and standardisation come from the specimens themselves, and Platt is fitted on the out-of-fold scores
of the specimens themselves (never of the copies).

Healthy marrow: the 19 BeatAML healthy bone-marrow mononuclear samples and the 83 whole healthy marrows of GSE249547 and GSE264117. A third of each source,
drawn with a fixed seed, is kept out of every mixture used for training and used only to test (the "test normals").

Stage 1, "dev" (choosing, on training data only). For each setting (none, and k in {1, 3} x (a, b) in {(0.25, 0.75), (0.10, 0.60)}) and each signature,
donor-grouped 5-fold cross-validation on that signature's training cohorts: the held-out specimens are scored as they are and diluted to f = 0.3 and 0.5 with
test normals. The setting chosen is the one that finds the most (originals + f 0.3 + f 0.5, summed over the five signatures) among those whose false alarms
(originals + both dilutions + test normals alone, summed) are no more than without the change. If none qualifies, nothing is changed.

Stage 2, "test" (once, with the chosen setting only, beside the current recipe):
  - TCGA-LAML, TARGET-AML (each child once) and Leucegene, each scored by copies built without it;
  - AMLCG and FIMM (patients), scored by the final models; the test normals (false alarms);
  - the BeatAML specimens no signature trained on (remission, or under 20% blasts), by the final models;
  - APL: GSE172057 (a SECOND look: the idea came partly from its missed patients, so this is not an independent test of the idea).
The new recipe replaces the current one for a signature only if on every one of these its found count is at least as high and its false alarms no higher, with
at least one more found somewhere. Anything else is reported as a trade-off and not adopted here.

REVISED AFTER STAGE 1 AND BEFORE ANY TEST SET WAS SCORED (results/exp51_dev.json). The rule above chose "none": summed over signatures, false alarms rose,
mostly because the complex-karyotype signature flags twice as many healthy test normals with the change (12 of 33 now, 25 or 26 with it), and because
signatures that now see diluted leukaemia also flag some diluted non-carriers (the current model flags none there only because it sees nothing at that
dilution). The choice is made per signature instead: among the settings whose false alarms on REAL specimens (the held-out specimens as they are, and the test
normals) are no more than the current recipe's, the one that finds the most (originals + both dilutions). A signature with no such setting is not changed.
Stage 2 and its adoption rule are exactly as written above; the diluted non-carriers are reported there too.

Usage (audit environment):  python -I -B -X utf8 exp51_dilution.py dev
                            python -I -B -X utf8 exp51_dilution.py test <GSE172057_RNAseq_Expression.tpm.txt.gz>
"""
import io
import json
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold

import round2_lib as R
import train_fusion_pooled as TF
from lib_acc import D, PIPELINE, one_row_per_child
from round2_lib import NAMES, T

SETTINGS = [None, (1, 0.25, 0.75), (3, 0.25, 0.75), (1, 0.10, 0.60), (3, 0.10, 0.60)]
DILUTIONS = (0.3, 0.5)
SEED = 51
RES = os.path.join(HERE, "results")


def key(s):
    return "none" if s is None else "k%d_f%02d-%02d" % (s[0], round(100 * s[1]), round(100 * s[2]))


# ------------------------------------------------------------------------------------------------------------------------ data
def cpm(X):
    X = np.asarray(X, np.float64)
    return X / np.maximum(X.sum(axis=1, keepdims=True), 1e-9) * 1e6


def healthy_marrows():
    """(cpm matrix on the shared genes, source of each row). Genes a source does not have are filled with the BeatAML healthy median, so that a mixture is not
    pulled down by a missing gene."""
    g = np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)
    ens = [str(x).split(".")[0] for x in g["genes"]]
    sym = [str(x) for x in g["sym"]]
    zb = np.load(os.path.join(D, "ext_ba.npz"), allow_pickle=True)
    mnc = zb["ctl"].astype(str) == "Healthy Individual BM MNC"
    ba = cpm(zb["Xc"][mnc])
    fill = np.median(ba, axis=0)
    rows, src = [ba], ["BeatAML"] * len(ba)
    z = np.load(os.path.join(D, "healthy_marrow.npz"), allow_pickle=True)
    for c in ("GSE249547", "GSE264117"):
        genes = [str(x) for x in z[c + "__genes"]]
        col = {}
        for i, name in enumerate(genes):
            col.setdefault(name.split(".")[0] if name.startswith("ENSG") else name, i)
        idx = np.array([col.get(e, col.get(s, -1)) for e, s in zip(ens, sym)])
        X = z[c + "__X"][z[c + "__labels"].astype(str) == "healthy"].astype(np.float64)
        M = np.where(idx >= 0, X[:, np.maximum(idx, 0)], 0.0)
        M = cpm(M)
        M[:, idx < 0] = fill[idx < 0]
        print("healthy %s: %d marrows, %d of %d shared genes matched" % (c, len(M), int((idx >= 0).sum()), len(idx)), flush=True)
        rows.append(M)
        src += [c] * len(M)
    H = np.vstack(rows)
    return H, np.array(src)


def split_normals(src):
    rng = np.random.default_rng(SEED)
    test = np.zeros(len(src), bool)
    for s in sorted(set(src)):
        i = np.where(src == s)[0]
        test[rng.choice(i, size=max(1, len(i) // 3), replace=False)] = True
    return ~test, test


class World:
    def __init__(self):
        self.cs = R.load_all()
        self.cs["Leucegene"] = R.load_leucegene()
        self.elig = TF.eligible_beataml(self.cs)
        self.panel = R.Panel(R.shipped_idx(["RUNX1T1"]))
        self.pre = R.precompute(self.cs, self.panel)
        H, src = healthy_marrows()
        self.H = H[:, self.panel.idx]
        self.mix, self.test = split_normals(src)
        # each specimen's panel genes in counts per million over ALL shared genes, and the genes its cohort has
        self.P = {n: cpm(c["X"])[:, self.panel.idx].astype(np.float32) for n, c in self.cs.items()}

    def rp(self, M, pm):
        out = np.zeros(M.shape, dtype=np.float32)
        out[:, pm] = T.rank_probit_rows(M[:, pm].astype(np.float64))
        return out

    def diluted(self, name, rows, f, pool, rng):
        """The named cohort's specimens mixed with healthy marrows of `pool`; f a number or an array (one per row). Returns rank-probit rows."""
        pm = self.pre[name]["pm"]
        pick = rng.choice(np.where(pool)[0], size=len(rows))
        f = np.broadcast_to(np.asarray(f, float), (len(rows),))[:, None]
        M = f * self.P[name][rows] + (1 - f) * self.H[pick]
        return self.rp(M, pm)


# ------------------------------------------------------------------------------------------------------------------------ training
def rows_for(w, names, j):
    """The training rows of signature j on the cohorts in `names`: (cohort, row numbers, labels, donor groups)."""
    out = []
    for n in names:
        y = TF.labels(w.cs, n, j)
        ok = np.isfinite(y)
        if n == "BeatAML":
            ok &= w.elig
        rows = np.where(ok)[0]
        out.append((n, rows, y[rows].astype(int), np.array([n + ":" + str(g) for g in w.cs[n]["groups"][rows]])))
    return out


def fit(Z, y, C, cw, weight):
    return LogisticRegression(C=C, class_weight=cw, max_iter=3000).fit(Z, y, sample_weight=weight)


def train(w, names, j, setting, want_cv=False, seed=SEED):
    """One signature under `setting`. Returns the model (and, with want_cv, the out-of-fold decisions of the specimens and of their diluted versions)."""
    cat = NAMES[j]
    C, cw = TF.CONFIG[cat]
    names = [n for n in names if n not in TF.NOT_FROM.get(cat, ())]
    parts = rows_for(w, names, j)
    ref = np.median(np.vstack([w.pre[n]["rp"][rows] for n, rows, _, _ in parts]), axis=0).astype(np.float32)
    X0 = np.vstack([w.panel.feats(w.pre[n]["rp"][rows], w.pre[n]["pm"], ref) for n, rows, _, _ in parts])
    y = np.concatenate([p[2] for p in parts])
    g = np.concatenate([p[3] for p in parts])
    if setting is None:
        Xa = np.zeros((0, X0.shape[1]), np.float32)
        owner = np.zeros(0, int)
        w0 = wa = None
    else:
        k, a, b = setting
        rng = np.random.default_rng(seed + 1000 * j)
        blocks, owners, base = [], [], 0
        for n, rows, _, _ in parts:
            for _ in range(k):
                f = rng.uniform(a, b, size=len(rows))
                blocks.append(w.panel.feats(w.diluted(n, rows, f, w.mix, rng), w.pre[n]["pm"], ref))
                owners.append(base + np.arange(len(rows)))
            base += len(rows)
        Xa = np.vstack(blocks)
        owner = np.concatenate(owners)
        w0 = np.full(len(y), 0.5)
        wa = np.full(len(owner), 0.5 / k)
    mu, sd = R.standardise(X0)
    Z = lambda X, mu, sd: np.clip((X - mu) / sd, -5, 5)

    def one(train_rows):
        keep = np.isin(owner, train_rows)
        Xt = np.vstack([X0[train_rows], Xa[keep]])
        yt = np.concatenate([y[train_rows], y[owner[keep]]])
        wt = None if w0 is None else np.concatenate([w0[train_rows], wa[keep]])
        m_, s_ = R.standardise(X0[train_rows])
        return fit(Z(Xt, m_, s_), yt, C, cw, wt), m_, s_

    every = np.arange(len(y))
    clf, mu, sd = one(every)
    ns = max(2, min(5, len(set(g[y == 1]))))
    try:
        folds = list(StratifiedGroupKFold(ns, shuffle=True, random_state=0).split(X0, y, g))
    except Exception:
        folds = list(GroupKFold(ns).split(X0, y, g))
    oof = np.zeros(len(y))
    dil = {f: np.zeros(len(y)) for f in DILUTIONS} if want_cv else {}
    start = np.cumsum([0] + [len(p[1]) for p in parts])
    held = {}
    if want_cv:
        rng = np.random.default_rng(seed + 7 + j)
        for f in DILUTIONS:
            held[f] = np.vstack([w.panel.feats(w.diluted(n, rows, f, w.test, rng), w.pre[n]["pm"], ref) for n, rows, _, _ in parts])
    for tri, tei in folds:
        est, m_, s_ = one(tri)
        oof[tei] = est.decision_function(Z(X0[tei], m_, s_))
        for f in dil:
            dil[f][tei] = est.decision_function(Z(held[f][tei], m_, s_))
    a_, b_ = R.platt(oof, y)
    model = dict(coef=clf.coef_[0].astype(np.float32), intercept=float(clf.intercept_[0]), mu=mu, sd=sd, ref_med=ref, platt_a=float(a_), platt_b=float(b_))
    if not want_cv:
        return model
    return model, dict(y=y, p=expit(a_ * oof + b_), pd={f: expit(a_ * v + b_) for f, v in dil.items()})


def score(w, m, rp, pm):
    X = w.panel.feats(rp, pm, m["ref_med"])
    Z = np.clip((X - m["mu"]) / m["sd"], -5.0, 5.0)
    Z[:, :w.panel.n][:, ~pm] = 0.0
    return expit(m["platt_a"] * (Z @ m["coef"] + m["intercept"]) + m["platt_b"])


# ------------------------------------------------------------------------------------------------------------------------ stages
def dev(w):
    # "no change" must be the current recipe exactly
    for j, cat in enumerate(NAMES):
        mine = train(w, TF.training(cat), j, None)
        ref = TF.train(w.cs, w.pre, w.panel, TF.training(cat), j, w.elig)
        assert all(np.array_equal(np.asarray(mine[k]), np.asarray(ref[k])) for k in ("coef", "intercept", "mu", "sd", "ref_med", "platt_a", "platt_b")), cat
    print("no change reproduces train_fusion_pooled.py exactly", flush=True)
    out = {}
    healthy_rp = w.rp(w.H[w.test], np.ones(w.panel.n, bool))
    for s in SETTINGS:
        tot = dict(found=0, fa=0, detail={})
        for j, cat in enumerate(NAMES):
            t0 = time.time()
            names = TF.training(cat)
            m, cv = train(w, names, j, s, want_cv=True)
            cut = TF.CUT[cat]
            y = cv["y"]
            d = {}
            for label, p in [("as_is", cv["p"])] + [("diluted_%.1f" % f, cv["pd"][f]) for f in DILUTIONS]:
                c = p >= cut
                d[label] = [int((c & (y == 1)).sum()), int((y == 1).sum()), int((c & (y == 0)).sum()), int((y == 0).sum())]
            hp = score(w, m, healthy_rp, np.ones(w.panel.n, bool))
            d["healthy_test_fa"] = [int((hp >= cut).sum()), int(len(hp))]
            tot["found"] += sum(d[k][0] for k in d if k != "healthy_test_fa")
            tot["fa"] += sum(d[k][2] for k in d if k != "healthy_test_fa") + d["healthy_test_fa"][0]
            tot["detail"][cat] = d
            print("%-12s %-16s %s (%.0fs)" % (key(s), cat, " ".join("%s %d/%d fa %d" % (k, v[0], v[1], v[2]) for k, v in d.items() if len(v) == 4)
                                               + " healthy fa %d/%d" % tuple(d["healthy_test_fa"]), time.time() - t0), flush=True)
        out[key(s)] = tot
        print("%-12s TOTAL found %d, false alarms %d" % (key(s), tot["found"], tot["fa"]), flush=True)
    base = out["none"]
    ok = [k for k in out if k != "none" and out[k]["fa"] <= base["fa"] and out[k]["found"] > base["found"]]
    chosen = max(ok, key=lambda k: out[k]["found"]) if ok else "none"
    print("chosen:", chosen)
    with io.open(os.path.join(RES, "exp51_dev.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"settings": out, "chosen": chosen}, fh, indent=1)


def choose(dev_out):
    """The revised rule: per signature (see the docstring)."""
    out = {}
    for cat in NAMES:
        base = dev_out["none"]["detail"][cat]
        real_fa = lambda d: d["as_is"][2] + d["healthy_test_fa"][0]
        found = lambda d: d["as_is"][0] + sum(d["diluted_%.1f" % f][0] for f in DILUTIONS)
        ok = [k for k in dev_out if k != "none" and real_fa(dev_out[k]["detail"][cat]) <= real_fa(base) and found(dev_out[k]["detail"][cat]) > found(base)]
        out[cat] = max(ok, key=lambda k: found(dev_out[k]["detail"][cat])) if ok else "none"
    return out


def evaluate(w, settings, tpm_path):
    """found / false alarms of the current recipe and of each signature's chosen setting on every test set."""
    res = {}

    def put(setname, cat, rec, p, y, cut):
        c = p >= cut
        res.setdefault(cat, {}).setdefault(setname, {})[rec] = [int((c & (y == 1)).sum()), int((y == 1).sum()), int((c & (y == 0)).sum()), int((y == 0).sum())]

    amlcg_rp = amlcg_pm = None
    a = np.load(os.path.join(D, "amlcg.npz"), allow_pickle=True)
    genes = [str(x) for x in a["genes"]]
    U = [str(x) for x in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
    ui = {u.split(".")[0]: i for i, u in enumerate(U)}
    X_amlcg = a["X"]                             # read once: each access to an .npz member reads it from disk again
    Xa = np.zeros((len(X_amlcg), len(U)), np.float32)
    for i, gname in enumerate(genes):
        j_ = ui.get(gname.split(".")[0])
        if j_ is not None:
            Xa[:, j_] = X_amlcg[:, i]
    amlcg_M = Xa[:, w.panel.idx]
    amlcg_pm = amlcg_M.max(axis=0) > 0
    amlcg_rp = w.rp(amlcg_M, amlcg_pm)
    cyto = np.array([str(x) for x in a["cyto"]])
    CYTO = {"inv16": ["inv16/t(16;16)"], "t8_21": ["t(8;21)"], "kmt2a": ["t(9;11)", "t(v;11)(v;q23)"], "complex_or_del7": ["Complex Cytogenetics", "del(7q)/monosomy 7"]}
    LEFT = {"complex_or_del7": ["del(5q)/monosomie 5"]}
    healthy_rp = w.rp(w.H[w.test], np.ones(w.panel.n, bool))
    tpm = pd.read_csv(tpm_path, sep="\t", index_col=0)
    sym_to_panel = {s: i for i, s in enumerate(w.panel.sym)}
    Tm = np.zeros((tpm.shape[1], w.panel.n))
    have = np.zeros(w.panel.n, bool)
    for gname, row in tpm.iterrows():
        i = sym_to_panel.get(str(gname))
        if i is not None:
            Tm[:, i] += row.values.astype(float)
            have[i] = True
    print("GSE172057: %d of %d panel genes matched by symbol" % (int(have.sum()), w.panel.n), flush=True)
    tpm_rp = w.rp(Tm, have)

    fimm = w.cs["FIMM"]
    pid = np.array(["_".join(str(i).split("_")[:2]) for i in fimm["ids"]])
    excluded = np.where(~w.elig)[0]
    for rec in ("current", "new"):
        for j, cat in enumerate(NAMES):
            s = None if rec == "current" else settings[cat]
            if rec == "new" and s is None:
                for r in res.get(cat, {}).values():
                    r["new"] = list(r["current"])
                continue
            cut = TF.CUT[cat]
            names = TF.training(cat)
            for te in ("TCGA-LAML", "TARGET-AML", "Leucegene"):
                if te == "TARGET-AML" and cat == "t15_17":
                    continue
                m = train(w, [n for n in names if n != te], j, s)
                p = score(w, m, w.pre[te]["rp"], w.pre[te]["pm"])
                y = w.cs[te]["fus"][:, j]
                ok = np.isfinite(y)
                if te == "TARGET-AML":
                    ok = one_row_per_child(w.cs[te]["ids"], ok)
                put(te, cat, rec, p[ok], y[ok], cut)
            m = train(w, names, j, s)
            # FIMM, a patient's specimens averaged
            p = score(w, m, w.pre["FIMM"]["rp"], w.pre["FIMM"]["pm"])
            y = fimm["fus"][:, j]
            ok = np.isfinite(y)
            pts = sorted(set(pid[ok]))
            pp = np.array([p[ok & (pid == u)].mean() for u in pts])
            yy = np.array([y[ok & (pid == u)].max() for u in pts])
            put("FIMM", cat, rec, pp, yy, cut)
            # AMLCG
            p = score(w, m, amlcg_rp, amlcg_pm)
            if cat == "t15_17":
                put("AMLCG", cat, rec, p, np.zeros(len(p)), cut)
            else:
                ok = (cyto != "NA") & ~np.isin(cyto, LEFT.get(cat, []))
                put("AMLCG", cat, rec, p[ok], np.isin(cyto[ok], CYTO[cat]).astype(float), cut)
            put("test_normals", cat, rec, score(w, m, healthy_rp, np.ones(w.panel.n, bool)), np.zeros(int(w.test.sum())), cut)
            y = w.cs["BeatAML"]["fus"][:, j]
            ex = excluded[np.isfinite(y[excluded])]
            put("BeatAML_not_trained", cat, rec, score(w, m, w.pre["BeatAML"]["rp"][ex], w.pre["BeatAML"]["pm"]), y[ex], cut)
            if cat == "t15_17":
                p = score(w, m, tpm_rp, have)
                put("GSE172057", cat, rec, p, np.ones(len(p)), cut)
            print("%-8s %-16s done" % (rec, cat), flush=True)
    verdict = {}
    for cat, sets in res.items():
        worse = [n for n, r in sets.items() if r["new"][0] < r["current"][0] or r["new"][2] > r["current"][2]]
        better = [n for n, r in sets.items() if r["new"][0] > r["current"][0]]
        verdict[cat] = {"adopt": bool(not worse and better), "found_more_on": better, "worse_on": worse}
        print("\n== %s: %s" % (cat, "ADOPT" if verdict[cat]["adopt"] else "not adopted"))
        for n, r in sets.items():
            c, nw = r["current"], r["new"]
            print("   %-20s found %3d -> %3d of %3d | false alarms %3d -> %3d of %4d" % (n, c[0], nw[0], c[1], c[2], nw[2], c[3]))
    with io.open(os.path.join(RES, "exp51_test.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"settings": {c: key(v) for c, v in settings.items()}, "results": res, "verdict": verdict}, fh, indent=1)


if __name__ == "__main__":
    stage = sys.argv[1]
    w = World()
    if stage == "dev":
        dev(w)
    else:
        with open(os.path.join(RES, "exp51_dev.json"), encoding="utf-8") as fh:
            picked = choose(json.load(fh)["settings"])
        print("chosen per signature:", picked, flush=True)
        evaluate(w, {c: next((s for s in SETTINGS if key(s) == k), None) for c, k in picked.items()}, sys.argv[2])
