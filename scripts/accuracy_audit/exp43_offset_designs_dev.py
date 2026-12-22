"""Four ways to set a new batch's decision scale, compared on DEVELOPMENT data only (TCGA-LAML, TARGET-AML).  Leucegene and AMLCG are not read.

  shipped     nothing (the app today);
  batch_mean  z of each gene against the batch's own mean (BeatAML sd);
  batch_both  against the batch's own mean and sd;
  mixture     the shipped score, with ONE offset per category estimated from the batch without labels: the batch's scores are taken to be a mixture of carriers and
              non-carriers whose score distributions are those of BeatAML cross-validation (kernel densities), with the carrier share free; the offset maximizes
              the likelihood (a weak N(0, 5) prior on it, so a batch with one class only is not moved arbitrarily).  It does not assume the BeatAML carrier share.
The call is score >= one BeatAML cross-validation cut-off per category (max of min(recall, precision)), the same for all four.
The stress table draws batches of 40 with a chosen number of carriers, to show what each does with an unusual batch.
Writes results/exp43_offset_designs_dev.json."""
import os, sys, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.stats import gaussian_kde
from lib_acc import D, PIPELINE, auroc
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
from amlmm.bulk_predictor import BulkMutationPredictor as BMP

P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
genes = [str(g) for g in P.genes]; mu0, sd0 = P.refs["beataml"]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); tg = np.load(os.path.join(D, "target.npz"), allow_pickle=True)
S = {"TCGA-LAML": BMP._rank_probit(np.asarray(tc["X"], float)), "TARGET-AML": BMP._rank_probit(np.asarray(tg["X"], float)[tg["kind"] == "tumour"])}
tcats = [str(c) for c in tc["cats"]]
TARGET_LAB = {"NPM1_exon12_frameshift": "lab_NPM1", "FLT3_ITD": "lab_FLT3_ITD", "WT1_LOF": "lab_WT1", "CEBPA_bZIP": "lab_CEBPA"}


def labels(cohort, cat):
    if cohort == "TCGA-LAML":
        return tc["L"][:, tcats.index(cat)] if cat in tcats else None
    return tg[TARGET_LAB[cat]][tg["kind"] == "tumour"] if cat in TARGET_LAB else None


def oof_of(cat):
    o = oof[cat + "__oof"]; y = oof[cat + "__y"]; ok = ~np.isnan(o)
    return o[ok], y[ok].astype(int)


def cut_off(cat):
    o, y = oof_of(cat)
    s = np.unique(o); cuts = (s[:-1] + s[1:]) / 2
    score = []
    for t in cuts:
        c = o >= t; tp = (c & (y == 1)).sum()
        score.append(min(tp / y.sum(), tp / c.sum() if c.sum() else 0.0))
    score = np.array(score)
    return float(np.median(cuts[score >= score.max() - 1e-12]))


GRID = np.arange(-15, 15.001, 0.05); SHARES = np.linspace(0.0, 1.0, 101)


class Mixture:
    """Densities of the two classes' BeatAML cross-validation scores, evaluated on a fine grid once."""
    def __init__(self, cat):
        o, y = oof_of(cat)
        self.x = np.arange(-60, 60.001, 0.02)
        self.f0 = gaussian_kde(o[y == 0])(self.x); self.f1 = gaussian_kde(o[y == 1])(self.x)
        floor = 1e-6
        self.f0 = np.maximum(self.f0, floor); self.f1 = np.maximum(self.f1, floor)

    def offset(self, d):
        """The offset c (score = BeatAML-scale score + c) that maximizes the batch's likelihood, over offsets and carrier shares."""
        u = d[None, :] - GRID[:, None]                                   # offsets x samples
        a = np.interp(u, self.x, self.f0); b = np.interp(u, self.x, self.f1)
        best = np.full(len(GRID), -np.inf)
        for p in SHARES:
            best = np.maximum(best, np.log((1 - p) * a + p * b).sum(1))
        best = best - 0.5 * (GRID / 5.0) ** 2
        return float(GRID[int(np.argmax(best))])


def scores(cat, Sm, design, mix):
    m = P.models[cat]; sel = m["sel"]; sign = m.get("sign", 1.0)
    X = Sm[:, sel]
    if design in ("shipped", "mixture"):
        Z = np.clip((X - mu0[sel]) / sd0[sel], -5, 5)
    elif design == "batch_mean":
        Z = np.clip((X - X.mean(0)) / sd0[sel], -5, 5)
    else:
        Z = np.clip((X - X.mean(0)) / np.maximum(X.std(0), 0.15), -5, 5)
    d = m["est"].decision_function(Z) * sign
    if design == "mixture":
        d = d - mix.offset(d)
    return d


DESIGNS = ["shipped", "batch_mean", "batch_both", "mixture"]
CATS = [c for c in P.categories if (P.models[c]["cv_auroc"] or 0) >= 0.65 and c in tcats and np.nansum(tc["L"][:, tcats.index(c)] == 1) >= 8]
MIX = {c: Mixture(c) for c in CATS}; CUT = {c: cut_off(c) for c in CATS}
out = {"cohorts": {}, "stress_npm1": {}}


def rp(call, y):
    tp = int((call & (y == 1)).sum())
    return tp / max(int(y.sum()), 1), (tp / int(call.sum()) if call.sum() else None)


for cat in CATS:
    for n in S:
        y = labels(n, cat)
        if y is None:
            continue
        ok = np.isfinite(y); y = y[ok].astype(int)
        for d in DESIGNS:
            dec = scores(cat, S[n][ok], d, MIX[cat])
            r, p = rp(dec >= CUT[cat], y)
            out["cohorts"].setdefault(n, {}).setdefault(cat, {})[d] = {"carriers": int(y.sum()), "patients": int(len(y)), "recall": round(r, 3), "precision": None if p is None else round(p, 3),
                                                                       "auroc": round(float(auroc(y, dec)), 4)}
for n, byc in out["cohorts"].items():
    print("=== %s: recall / precision at the BeatAML cut-off" % n)
    print("%-28s " % "category (carriers)" + "".join("%-14s" % d for d in DESIGNS))
    for cat, r in byc.items():
        print("%-28s " % ("%s (%d)" % (cat, r["shipped"]["carriers"])) +
              "".join("%-14s" % ("%3.0f%% / %s" % (100 * r[d]["recall"], "-" if r[d]["precision"] is None else "%3.0f%%" % (100 * r[d]["precision"]))) for d in DESIGNS))

print("\nNPM1, batches of 40 with a chosen number of carriers (100 draws each): pooled recall / precision")
cat = "NPM1_exon12_frameshift"; rng = np.random.default_rng(0)
for n in S:
    y = labels(n, cat); ok = np.isfinite(y); Sm = S[n][ok]; y = y[ok].astype(int)
    pos = np.flatnonzero(y == 1); neg = np.flatnonzero(y == 0)
    for k in (0, 4, 10, 20, 32, 40):
        if k > len(pos):
            continue
        tot = {d: [0, 0, 0] for d in DESIGNS}                              # tp fp fn
        for _ in range(100):
            i = np.concatenate([rng.choice(pos, k, replace=False), rng.choice(neg, 40 - k, replace=False)]) if k else rng.choice(neg, 40, replace=False)
            yy = y[i]
            for d in DESIGNS:
                call = scores(cat, Sm[i], d, MIX[cat]) >= CUT[cat]
                tot[d][0] += int((call & (yy == 1)).sum()); tot[d][1] += int((call & (yy == 0)).sum()); tot[d][2] += int((~call & (yy == 1)).sum())
        row = {d: {"recall": round(t[0] / (t[0] + t[2]), 3) if t[0] + t[2] else None, "precision": round(t[0] / (t[0] + t[1]), 3) if t[0] + t[1] else None,
                   "false_alarms_per_40": round(t[1] / 100, 2)} for d, t in tot.items()}
        out["stress_npm1"]["%s|%d" % (n, k)] = row
        print("  %-10s %2d carriers  " % (n, k) + "  ".join("%s %s/%s fa %.1f" % (d, "-" if row[d]["recall"] is None else "%3.0f%%" % (100 * row[d]["recall"]),
                                                                              "-" if row[d]["precision"] is None else "%3.0f%%" % (100 * row[d]["precision"]), row[d]["false_alarms_per_40"]) for d in DESIGNS))
os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "exp43_offset_designs_dev.json"), "w"), indent=1)
