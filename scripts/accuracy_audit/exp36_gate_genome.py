"""Does a gate that reads the whole transcriptome, not 18 signature means, separate healthy marrow from AML across cohorts?

exp34 and exp35 kept the shipped recipe (18 signature features). The best they reached on cohorts that trained nothing (AUROC against AMLCG of 0.94 to 0.99) still cleared 2 to 20% of AMLCG
when it cleared most healthy marrow. Here the same protocol as exp35 V2 (four AML cohorts against 19 BeatAML healthy marrows + the healthy cohort that is not held out; a leave-one-cohort-out
cut-off that clears at most 3% of the training AML marrows) is run with a logistic regression on the within-sample rank-probit of the K most variable genes of the training set
(K, C and the standardisation fixed in the grid below before the held-out cohorts were read; the grid is small and is printed whole, not the best cell).
Output: results/exp36_gate_genome.txt. Needs the same MOSAIC_* environment as exp34."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from lib_gate import load_rp

t0 = time.time()
SS = load_rp()
print("loaded", {k: v[0].shape[0] for k, v in SS.items()}, "%.0fs" % (time.time() - t0), flush=True)
AML_TRAIN = ["BA_aml", "TCGA_aml", "TARGET_aml", "FIMM_aml"]
HEALTHY_ALL = ["GSE249547_healthy", "GSE264117_healthy"]
AML_TEST = ["AMLCG_aml", "GSE327386_AML_diagnosis", "GSE327386_AML_relapse"]
READ = ["GSE249547_CMML", "GSE264117_MDS", "TARGET_normal", "GSE327386_CD34_normal"]
L = []


def fit_fn(Xtr, ytr, K, C):
    sd0 = Xtr.std(0); sel = np.argsort(-sd0)[:K]
    mu = Xtr[:, sel].mean(0); sd = np.maximum(Xtr[:, sel].std(0), 0.10)
    clf = LogisticRegression(C=C, class_weight="balanced", max_iter=300).fit(np.clip((Xtr[:, sel] - mu) / sd, -5, 5), ytr)
    return lambda X: expit(clf.decision_function(np.clip((X[:, sel] - mu) / sd, -5, 5)))


def one(K, C, H, target=0.03):
    names = AML_TRAIN + ["BA_healthy_MNC"] + [x for x in HEALTHY_ALL if x != H]
    Xtr = np.vstack([SS[n][0] for n in names]); ytr = np.concatenate([np.full(len(SS[n][0]), SS[n][1]) for n in names]).astype(int)
    gtr = np.concatenate([np.full(len(SS[n][0]), n) for n in names])
    oof = np.full(len(ytr), np.nan)
    for c in sorted(set(gtr)):
        te = gtr == c; tr = ~te
        oof[te] = fit_fn(Xtr[tr], ytr[tr], K, C)(Xtr[te])
    aml = ytr == 1
    t_c = float(np.quantile(oof[aml], target)); f = fit_fn(Xtr, ytr, K, C)
    ph = f(SS[H][0]); row = {"H": H, "t": t_c, "healthy": float((ph < t_c).mean())}
    for k in AML_TEST:
        pa = f(SS[k][0]); row[k] = float((pa < t_c).mean()); row["auc_" + k] = roc_auc_score(np.r_[np.ones(len(pa)), np.zeros(len(ph))], np.r_[pa, ph])
    for k in READ:
        if k == H: continue
        row[k] = float((f(SS[k][0]) < t_c).mean())
    row["oof_healthy"] = float((oof[~aml] < t_c).mean())
    return row


L.append("Full-transcriptome gate: K most variable genes, logistic C; cut-off clears at most 3% of training AML marrows (leave one cohort out). 'healthy' = held-out healthy marrows cleared;")
L.append("the AML columns are the share of AML marrows WRONGLY cleared (the cohort took no part). Read: higher healthy, lower AML columns.")
L.append("")
L.append("%6s %7s %-18s %6s | %8s | %7s %7s %7s | %6s %6s | %s" % ("K", "C", "held-out healthy", "cut", "healthy", "AMLCG", "GSE327 dx", "GSE327 rel", "AUC_CG", "AUC_dx", "CMML/MDS/remission/GSE327386 CD34+ normals cleared"))
for K in (300, 1000, 3000, 14237):
    for C in (0.003, 0.03):
        for H in HEALTHY_ALL:
            r = one(K, C, H)
            L.append("%6d %7.3f %-18s %6.3f | %7.1f%% | %6.1f%% %6.1f%% %6.1f%% | %6.3f %6.3f | %s" % (K, C, H.replace("_healthy", ""), r["t"], 100 * r["healthy"], 100 * r["AMLCG_aml"], 100 * r["GSE327386_AML_diagnosis"], 100 * r["GSE327386_AML_relapse"],
                                                                                          r["auc_AMLCG_aml"], r["auc_GSE327386_AML_diagnosis"], " ".join("%.0f%%" % (100 * r[k]) for k in READ if k in r)))
            print(L[-1], "%.0fs" % (time.time() - t0), flush=True)
open(os.path.join(HERE, "results", "exp36_gate_genome.txt"), "w").write("\n".join(L) + "\n")
