"""Why does the shipped healthy-vs-AML check not clear whole healthy marrow? Is it a scoring slip (genes not found in a matrix), do the healthy marrows look healthy on the check's own signatures,
which of its 18 features does it lean on, and is that feature a property of the 19 healthy samples it learned from?

This is a diagnostic of the shipped check, not a retraining: nothing is fitted here. The check is a logistic regression on 18 biological-signature features (12 signature means and
6 contrasts of within-sample rank-probit scores); its logit is the sum of coefficient x (clipped, standardised feature), then Platt-scaled. For each set this prints
  0. how many of the check's 14,237 genes (and of each signature's genes) each healthy-marrow count matrix has, under the matching rule the scoring uses (Ensembl id, then symbol, then upper-case symbol),
     and the median of the 18 features of every set on the rank-probit scale, next to the 19 BeatAML healthy samples it was trained on,
  1. the coefficients,
  2. the median contribution of every feature to the logit (positive = towards AML),
  3. a counterfactual: replace one feature, or two, of every sample of a set by the median value of the 19 BeatAML healthy samples the check was trained on, and say how many samples of the
     set are then in the control zone (p < 0.35). Healthy marrow that gets cleared by changing only the features that differ from the training healthy samples shows what the check keys on;
     AML that does not get cleared by the same change shows the other features still carry the leukaemia signal.
Reads data/gate_features.npz (built by lib_gate.py), so it needs the same MOSAIC_* environment as exp34 the first time. Output: results/exp37_gate_features.txt."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from lib_gate import load_sets, pkg, SIGS, U_ENS, U_SYM, BSIG, NEW

SS = load_sets(); S = {k: v[0] for k, v in SS.items()}
COLS = list(SIGS) + ["blast-neut", "lsc17-neut", "myelo-secgran", "hox-neut", "prolif-tNK", "maxblast-maxmat"]
mu, sd = np.asarray(pkg["mu"]), np.asarray(pkg["sd"])
coef = np.asarray(pkg["coef"]).ravel(); b0 = float(np.ravel(pkg["intercept"])[0]); pa, pb = float(pkg["platt_a"]), float(pkg["platt_b"])
L = []


def matched_symbols(keys, kind):
    """The gate genes a matrix has: the rule of lib_gate.feats."""
    keys = [str(k) for k in keys]; idx = {}; up = {}
    for i, k in enumerate(keys): idx.setdefault(k.split(".")[0] if kind == "ens" else k, i); up.setdefault(k.upper(), i)
    out = []
    for ge, gs in zip(U_ENS, U_SYM):
        j = idx.get(ge) if kind == "ens" else None
        if j is None: j = idx.get(gs)
        if j is None: j = up.get(gs.upper())
        if j is not None: out.append(gs)
    return out


def contrib(F): return np.clip((F - mu) / sd, -5, 5) * coef
def prob(F): return expit(pa * (np.clip((F - mu) / sd, -5, 5) @ coef + b0) + pb)


H = np.load(os.path.join(NEW, "healthy_marrow.npz"), allow_pickle=True); AC = np.load(os.path.join(NEW, "amlcg.npz"), allow_pickle=True)
L.append("genes of the check found in each count matrix (and signature genes found; the genes missing from a signature are missing from the check's own gene list, the same in every cohort):")
for c in sorted({k.split("__")[0] for k in H.files}):
    genes = [str(g) for g in H[c + "__genes"]]; kind = "ens" if genes[0].startswith("ENSG") else "sym"
    sy = matched_symbols(genes, kind); S_ = set(sy) | {s.upper() for s in sy}
    L.append("   %-10s %5d of %d genes (%.1f%%); signatures: %s" % (c, len(sy), len(U_ENS), 100 * len(sy) / len(U_ENS), ", ".join("%s %d/%d" % (k, sum(1 for g in BSIG[k] if g in S_ or g.upper() in S_), len(BSIG[k])) for k in SIGS if sum(1 for g in BSIG[k] if g in S_ or g.upper() in S_) < len(BSIG[k])) or "all genes of all 12"))
sy = matched_symbols([str(g) for g in AC["genes"]], "ens")
L.append("   %-10s %5d of %d genes (%.1f%%)" % ("AMLCG", len(sy), len(U_ENS), 100 * len(sy) / len(U_ENS)))
L.append("")
L.append("coefficient of each standardised feature (the logit is their sum with an intercept of %.2f; Platt a %.2f, b %.2f):" % (b0, pa, pb))
L.append("   " + "  ".join("%s %+.2f" % (c, v) for c, v in zip(COLS, coef)))
SETS = ["BA_healthy_MNC", "GSE249547_healthy", "GSE264117_healthy", "TARGET_normal", "GSE327386_CD34_normal", "BA_aml", "AMLCG_aml", "TCGA_aml", "FIMM_aml", "TARGET_aml"]
L.append("")
L.append("median of each of the 18 features (rank-probit scale):")
L.append("%-24s " % "set" + " ".join("%8s" % c[:8] for c in COLS))
for s in SETS: L.append("%-24s " % s + " ".join("%8.2f" % v for v in np.median(S[s], 0)))
L.append("")
L.append("median contribution of each feature to the logit (positive = towards AML):")
L.append("%-24s " % "set" + " ".join("%8s" % c[:8] for c in COLS) + "  | total")
for s in SETS:
    F = S[s]; c = contrib(F)
    L.append("%-24s " % s + " ".join("%8.2f" % v for v in np.median(c, 0)) + "  | %6.2f" % np.median(c.sum(1)))

ref = np.median(S["BA_healthy_MNC"], 0)
IDX = {c: i for i, c in enumerate(COLS)}
L.append("")
L.append("counterfactual: every sample of the set gets the median of the 19 BeatAML healthy samples for the named feature(s); share in the control zone (p < 0.35), as is and after:")
L.append("%-24s %6s | %7s | %-12s %-12s %-26s" % ("set", "n", "as is", "mature_b", "mature_t_nk", "mature_b + mature_t_nk"))
for s in SETS:
    F = S[s]; row = [100 * (prob(F) < 0.35).mean()]
    for names in (["mature_b"], ["mature_t_nk"], ["mature_b", "mature_t_nk"]):
        G = F.copy()
        for nm in names: G[:, IDX[nm]] = ref[IDX[nm]]
        row.append(100 * (prob(G) < 0.35).mean())
    L.append("%-24s %6d | %6.1f%% | %10.1f%% %11.1f%% %24.1f%%" % (s, len(F), *row))
L.append("")
L.append("median feature value (rank-probit scale) of the two signatures, by set: " + "; ".join("%s B %.2f, T/NK %.2f" % (s, np.median(S[s][:, IDX["mature_b"]]), np.median(S[s][:, IDX["mature_t_nk"]])) for s in SETS))
open(os.path.join(HERE, "results", "exp37_gate_features.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
