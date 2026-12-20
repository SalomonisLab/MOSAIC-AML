"""Round 2, test 3: can the healthy-vs-AML check tell remission marrow (TARGET-AML 'normal' marrow, 355) and healthy marrow from AML when it is trained on them?
Features: the shipped 18 biological-signature features (12 signature means + 6 contrasts) from each sample's rank-probit over the shared genes; logistic regression C=0.10,
balanced classes, the shipped recipe.  Training sets: S1 BeatAML only (the shipped recipe); S2 BeatAML + half of the TARGET-AML patients, tested on the other half and on
cohorts never seen; S3 as S2 plus TCGA-LAML.  Three zones as in the app: control (< 0.35), indeterminate, AML not excluded (>= 0.65 called AML)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import round2_lib as R
T = R.T
SI = R.SI
BIO = {"mature_neut": ["CXCR2", "FCGR3B", "MMP9", "MME", "AQP9", "PROK2", "PADI4", "CMTM2", "SELL", "CSF3R", "S100A8", "S100A9", "S100A12", "MNDA"],
       "sec_granule": ["LTF", "CAMP", "LCN2", "CEACAM8", "DEFA3", "DEFA4", "BPI", "CRISP3", "ORM1", "SLPI"],
       "mature_t_nk": ["CD3D", "CD3E", "CD3G", "IL7R", "TRAC", "GZMA", "NKG7", "GNLY", "KLRD1", "CCL5"],
       "mature_b": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5", "VPREB3", "TCL1A"],
       "mature_eryth": ["HBB", "HBA1", "HBA2", "ALAS2", "AHSP", "GYPA", "SLC4A1", "CA1", "KLF1", "EPOR"],
       "megakaryo": ["PPBP", "PF4", "ITGA2B", "GP9", "TUBB1", "TREML1"],
       "mono_mature": ["CD14", "FCGR3A", "CSF1R", "CD68", "FCN1", "VCAN", "LYZ", "CTSS", "MAFB"],
       "blast_prim": ["CD34", "KIT", "FLT3", "MYB", "GATA2", "ERG", "BAALC", "MN1", "CD99", "SPINK2", "AVP", "CRHBP", "HLF"],
       "lsc17_core": ["DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1", "DPYSL3", "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1", "NGFRAP1", "CD34", "AKR1C3", "GPR56"],
       "hox_leuk": ["HOXA9", "HOXA10", "HOXA7", "HOXA5", "MEIS1", "PBX3", "HOXB4", "HOXB6", "NKX2-3"],
       "myeloblast": ["MPO", "AZU1", "ELANE", "PRTN3", "CTSG", "MS4A3", "SRGN", "WT1", "PRAME", "NPM1"],
       "prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "BUB1", "AURKB", "PCNA", "TYMS", "MCM2"]}
SIGN = list(BIO.keys()); SIG_IDX = {k: [SI[g] for g in gs if g in SI] for k, gs in BIO.items()}


def bio_feats(X):
    pm = X.max(axis=0) > 0
    rp = np.zeros(X.shape, dtype=np.float32); rp[:, pm] = T.rank_probit_rows(X[:, pm].astype(np.float64))
    means = {k: (rp[:, [j for j in SIG_IDX[k] if pm[j]]].mean(1) if any(pm[j] for j in SIG_IDX[k]) else np.zeros(len(rp))) for k in SIGN}
    cols = [means[k] for k in SIGN] + [means["blast_prim"] - means["mature_neut"], means["lsc17_core"] - means["mature_neut"], means["myeloblast"] - means["sec_granule"],
                                       means["hox_leuk"] - means["mature_neut"], means["prolif"] - means["mature_t_nk"],
                                       np.maximum(means["blast_prim"], means["myeloblast"]) - np.maximum(means["mature_neut"], means["mature_eryth"])]
    return np.column_stack(cols).astype(np.float32)


def load_sets():
    zb = np.load(os.path.join(R.D, "ext_ba.npz"), allow_pickle=True); ctl = np.array([str(c) for c in zb["ctl"]])
    cs = R.load_all(); tg = np.load(os.path.join(R.D, "target.npz"), allow_pickle=True); zt = np.load(os.path.join(R.D, "ext_target.npz"), allow_pickle=True)
    found = zt["found"]; kind = tg["kind"]; cases = tg["cases"].astype(str)
    unsorted = ctl == "Healthy Individual BM MNC"
    S = {"BA_aml": (zb["X"], np.array([str(s) for s in zb["samples"]]), 1), "BA_healthy_MNC": (zb["Xc"][unsorted], ctl[unsorted], 0), "BA_other_controls": (zb["Xc"][~unsorted], ctl[~unsorted], 0),
         "TCGA_aml": (cs["TCGA-LAML"]["X"], cs["TCGA-LAML"]["ids"], 1), "TARGET_aml": (zt["X"][(kind == "tumour") & found], cases[(kind == "tumour") & found], 1),
         "TARGET_normal": (zt["X"][(kind == "normal") & found], cases[(kind == "normal") & found], 0), "FIMM_aml": (cs["FIMM"]["X"], cs["FIMM"]["ids"], 1)}
    fm = T._load_fimm_external(R.universe(), R.universe()); cols = list(fm[1]); healthy = fm[2]
    zf = np.load(os.path.join(R.D, "ext_fimm.npz"), allow_pickle=True); ids = [str(x) for x in zf["ids"]]
    S["FIMM_cd34"] = (zf["X"][[ids.index(c) for c in cols]][healthy], np.array(cols)[healthy], 0)
    g114 = T._load_gse114868(R._S)
    if g114 is not None:
        X114, s114, aml114, _ = g114
        S["GSE114868_aml"] = (X114[aml114 == 1], np.array(s114)[aml114 == 1], 1); S["GSE114868_healthy"] = (X114[aml114 == 0], np.array(s114)[aml114 == 0], 0)
    print("sets:", {k: len(v[0]) for k, v in S.items()}, flush=True)
    return {k: (bio_feats(X.astype(np.float64) if X.dtype != np.float32 else X), ids, y) for k, (X, ids, y) in S.items()}


def fit(Xtr, ytr, C=0.10):
    mu = Xtr.mean(0); sd = np.maximum(Xtr.std(0), 0.10)
    clf = LogisticRegression(C=C, class_weight="balanced", max_iter=2000).fit(np.clip((Xtr - mu) / sd, -5, 5), ytr)
    return lambda X: expit(clf.decision_function(np.clip((X - mu) / sd, -5, 5)))


def pack(F, names):
    return np.vstack([F[n][0] for n in names]), np.concatenate([np.full(len(F[n][0]), F[n][2]) for n in names]).astype(int)


def report(tag, p, y, t_c=0.35, t_a=0.65):
    pa = p[y == 1]; pn = p[y == 0]
    s = "%-32s AML %4d: not excluded %5.1f%% | normals %4d: control %5.1f%%, indeterminate %5.1f%%, called AML %5.1f%%" % (tag, len(pa), 100 * (pa >= t_c).mean() if len(pa) else float("nan"), len(pn), 100 * (pn < t_c).mean() if len(pn) else float("nan"), 100 * ((pn >= t_c) & (pn < t_a)).mean() if len(pn) else float("nan"), 100 * (pn >= t_a).mean() if len(pn) else float("nan"))
    if len(pa) and len(pn): s += " | AUROC %.3f | balanced accuracy at 0.5: %.1f%%" % (roc_auc_score(y, p), 50 * ((pa >= 0.5).mean() + (pn < 0.5).mean()))
    return s


if __name__ == "__main__":
    t0 = time.time(); F = load_sets()
    TESTS = {"TARGET (children)": (["TARGET_aml"], ["TARGET_normal"]), "GSE114868 (adult microarray)": (["GSE114868_aml"], ["GSE114868_healthy"]), "TCGA AML": (["TCGA_aml"], []),
             "FIMM AML vs sorted CD34+": (["FIMM_aml"], ["FIMM_cd34"]), "BeatAML other controls (sorted)": ([], ["BA_other_controls"])}
    def evaluate(model, skip=()):
        for tname, (a, n) in TESTS.items():
            names = [x for x in a + n if x in F and x not in skip]
            if names and names == [x for x in a + n if x in F]:
                X, y = pack(F, names); print("   " + report(tname, model(X), y))
    X, y = pack(F, ["BA_aml", "BA_healthy_MNC"])
    print("\nS1  train: BeatAML AML + BeatAML healthy marrow (the shipped recipe)"); evaluate(fit(X, y))
    rng = np.random.RandomState(0); allc = np.array(sorted(set(F["TARGET_aml"][1]) | set(F["TARGET_normal"][1]))); rng.shuffle(allc); half = set(allc[: len(allc) // 2])
    def part(name, a_half):
        Xn, ids, yv = F[name]; m = np.array([(c in half) == a_half for c in ids]); return Xn[m], ids[m], yv
    Fh = dict(F)
    for nm in ("TARGET_aml", "TARGET_normal"): Fh[nm + "_A"] = part(nm, True); Fh[nm + "_B"] = part(nm, False)
    Xb, yb = pack(Fh, ["TARGET_aml_B", "TARGET_normal_B"])
    for tag, tr in (("S2  train: BeatAML + half of the TARGET patients (A)", ["BA_aml", "BA_healthy_MNC", "TARGET_aml_A", "TARGET_normal_A"]),
                    ("S3  train: S2 + TCGA-LAML AML", ["BA_aml", "BA_healthy_MNC", "TARGET_aml_A", "TARGET_normal_A", "TCGA_aml"])):
        X, y = pack(Fh, tr); m = fit(X, y)
        print("\n" + tag + "; tested on the other half (B) and on cohorts never seen")
        print("   " + report("TARGET half B (children)", m(Xb), yb))
        for tname in ("GSE114868 (adult microarray)", "FIMM AML vs sorted CD34+", "BeatAML other controls (sorted)") + (("TCGA AML",) if "TCGA_aml" not in tr else ()):
            a, n = TESTS[tname]; names = [x for x in a + n if x in F]
            if names: Xq, yq = pack(F, names); print("   " + report(tname, m(Xq), yq))
    print("done %.0fs" % (time.time() - t0))
