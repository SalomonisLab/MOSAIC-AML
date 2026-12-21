"""Round 2, test 6: does the unit of an upload matter?  The 151 TCGA-LAML tables as raw counts, TPM, FPKM, and counts divided by gene length (the GDC STAR files carry all
three columns), scored by the shipped mutation predictor and the shipped fusion signatures.  Both normalise each sample by rank, so a change of unit should not matter; this checks it.
Gene lengths are the effective lengths implied by the files themselves (counts / TPM, median over samples)."""
import os, sys, glob, json, pickle, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lib_acc import D, PIPELINE, TCGA_DIR
sys.path.insert(0, PIPELINE); sys.path.insert(0, os.path.join(PIPELINE, "amlmm"))
import bulk_fusion_gate_layer as FG

z = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True)
genes = [str(g) for g in z["genes"]]; gidx = {g: i for i, g in enumerate(genes)}; cases = [str(c) for c in z["cases"]]
man = json.load(open(os.path.join(TCGA_DIR, "manifest_star.json")))["data"]["hits"]
fid2case = {h["file_id"]: h["cases"][0]["submitter_id"] for h in man}
rows = {}
for f in sorted(glob.glob(os.path.join(TCGA_DIR, "star", "*.tsv"))):
    df = pd.read_csv(f, sep="\t", comment="#", usecols=["gene_id", "unstranded", "tpm_unstranded", "fpkm_unstranded"]); df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
    v = np.zeros((3, len(genes)))
    for g, c, t, fk in zip(df["gene_id"].astype(str).str.split(".").str[0].values, df["unstranded"].values, df["tpm_unstranded"].values, df["fpkm_unstranded"].values):
        j = gidx.get(g)
        if j is not None and c >= v[0, j]: v[0, j], v[1, j], v[2, j] = c, t, fk
    rows[fid2case[os.path.basename(f).split("__")[0]]] = v
Xc, Xt, Xf = (np.stack([rows[c][k] for c in cases]) for k in range(3))
assert np.allclose(Xc, z["X"])
with np.errstate(divide="ignore", invalid="ignore"):
    glen = np.nanmedian(np.where((Xc >= 30) & (Xt > 0), Xc / Xt, np.nan), axis=0)
glen = np.where(np.isfinite(glen) & (glen > 0), glen, np.nanmedian(glen))
REPS = (("raw counts", Xc), ("TPM", Xt), ("FPKM", Xf), ("counts / gene length", Xc / glen[None, :]))

P = pickle.load(open(os.path.join(PIPELINE, "bulk_mutation_predictor.pkl"), "rb"))
cats = list(P.categories); L = z["L"]; zc = [str(c) for c in z["cats"]]
print("MUTATION MODELS: AUROC on TCGA-LAML for each category with 3 or more carriers")
for name, X in REPS:
    Dm = np.zeros((len(X), len(cats)))
    for i in range(len(X)):
        zz = P._z(P._scale(X[i].astype(float)), "beataml")
        for j, c in enumerate(cats):
            m = P.models[c]; Dm[i, j] = float(m["est"].decision_function(zz[m["sel"]].reshape(1, -1))[0])
    aucs = []
    for j, c in enumerate(cats):
        if c not in zc: continue
        y = L[:, zc.index(c)]; ok = np.isfinite(y)
        if y[ok].sum() >= 3 and (y[ok] == 0).sum() >= 3: aucs.append(roc_auc_score(y[ok], Dm[ok, j]))
    print("  %-22s %d categories | mean AUROC %.4f | median %.4f | at least 0.90: %d" % (name, len(aucs), np.mean(aucs), np.median(aucs), int(np.sum(np.array(aucs) >= .9))))

print("\nFUSION SIGNATURES AND HEALTHY-VS-AML CHECK: found of real cases, false alarms, AUROC (at the shipped cut-offs)")
print("  (the shipped fusion caller, version 3, was trained on TCGA-LAML: these counts are in-sample and show only that the unit changes nothing; the held-out counts are in the evidence record)")
names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]; fus = z["fus"]; fn = [str(n) for n in z["fus_names"]]
for name, X in REPS[:3]:
    Pr = np.full((len(X), 5), np.nan); Cl = np.zeros((len(X), 5), int); G = []
    for i in range(len(X)):
        s = pd.Series(X[i], index=genes)
        for p in FG.predict_bulk_fusions(s)["predictions"]:
            j = names.index(p["fusion"]); Pr[i, j] = p["calibrated_probability"]; Cl[i, j] = p["calibrated_probability"] >= FG._FUSION_META[p["fusion"]]["threshold"]
        G.append(FG.score_bulk_control_gate(s)["call"])
    out = []
    for j, n in enumerate(names):
        y = fus[:, fn.index(n)]; ok = np.isfinite(y)
        out.append("%s %d of %d, %d false, AUROC %.3f" % (n, int(((Cl[:, j] == 1) & (y == 1) & ok).sum()), int(((y == 1) & ok).sum()), int(((Cl[:, j] == 1) & (y == 0) & ok).sum()), roc_auc_score(y[ok], Pr[ok, j])))
    print("  %-10s | %s | check: %s" % (name, " | ".join(out), dict(collections.Counter(G))))
