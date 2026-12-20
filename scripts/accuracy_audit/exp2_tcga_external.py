import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from lib_acc import *
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
cats = [str(c) for c in sc["cats"]]; L = tc["L"]; tcats = [str(c) for c in tc["cats"]]
oof = np.load(os.path.join(D, "oof_shipped.npz"), allow_pickle=True)
ship = json.load(open(os.path.join(D, "shipped_model.json")))["models"]
print("%-36s %4s %6s %6s | %-26s | %-26s | %s" % ("category", "Tpos", "AUROC", "BA-OOF", "deployed 'present' call", "OOF rule-in (>=95% prec)", "cal>=0.5"))
rows = []
tot = dict(tp=0, fp=0, fn=0, tn=0); tot_r = dict(tp=0, fp=0); tot_c = dict(tp=0, fp=0)
acc_list = []
for j, c in enumerate(cats):
    k = tcats.index(c); y = L[:, k]; ok = ~np.isnan(y)
    if ok.sum() == 0: continue
    yv = y[ok].astype(int); s = sc["D"][ok, j]; pc = sc["PC"][ok, j]; call = sc["CALL"][ok, j]; cal = sc["CAL"][ok, j]
    P_ = int(yv.sum())
    a = auroc(yv, s) if 0 < P_ < len(yv) else float("nan")
    tp = int(((call == 1) & (yv == 1)).sum()); fp = int(((call == 1) & (yv == 0)).sum()); fn = int(((call == 0) & (yv == 1)).sum()); tn = int(((call == 0) & (yv == 0)).sum())
    acc = (tp + tn) / len(yv); acc_list.append(acc)
    # OOF-derived rule-in cut in percentile space of the BeatAML OOF reference
    ba_y = oof[c + "__y"]; ba_s = oof[c + "__oof"]
    srt = np.sort(ba_s); ba_pct = np.searchsorted(srt, ba_s, side="right") / len(srt)
    o = np.argsort(-ba_pct, kind="mergesort"); ys = ba_y[o]; ps = ba_pct[o]; tpc = np.cumsum(ys); kk = np.arange(1, len(ys) + 1)
    last = np.r_[ps[1:] != ps[:-1], True]; cut = None
    for i in np.where(last)[0]:
        if kk[i] >= 3 and tpc[i] / kk[i] >= 0.95 and (cut is None or tpc[i] > cut[1]): cut = (float(ps[i]), int(tpc[i]))
    rin = ""
    if cut:
        sel = pc >= cut[0]; rtp = int((sel & (yv == 1)).sum()); rfp = int((sel & (yv == 0)).sum()); rin = "%d calls: %d TP %d FP (cut %.3f)" % (rtp + rfp, rtp, rfp, cut[0])
        tot_r["tp"] += rtp; tot_r["fp"] += rfp
    cs = (~np.isnan(cal)) & (cal >= 0.5); ctp = int((cs & (yv == 1)).sum()); cfp = int((cs & (yv == 0)).sum()); tot_c["tp"] += ctp; tot_c["fp"] += cfp
    for n, v in zip(("tp", "fp", "fn", "tn"), (tp, fp, fn, tn)): tot[n] += v
    rows.append((c, P_, a, acc, tp, fp, fn, tn))
    print("%-36s %4d %6.3f %6.3f | %2d TP %3d FP %2d FN (acc %.3f) | %-26s | %d TP %d FP" % (c, P_, a, ship[c]["cv_auroc"], tp, fp, fn, acc, rin, ctp, cfp))
print("\nTCGA external, shipped model, all categories pooled:")
print("  deployed 'present' calls: %d TP, %d FP, %d FN, %d TN | precision %.3f recall %.3f | plain accuracy %.4f (mean over categories %.4f)" % (
    tot["tp"], tot["fp"], tot["fn"], tot["tn"], tot["tp"] / (tot["tp"] + tot["fp"]), tot["tp"] / (tot["tp"] + tot["fn"]), (tot["tp"] + tot["tn"]) / sum(tot.values()), np.mean(acc_list)))
print("  calibrated >= 0.5: %d TP %d FP precision %.3f" % (tot_c["tp"], tot_c["fp"], tot_c["tp"] / max(tot_c["tp"] + tot_c["fp"], 1)))
print("  OOF-chosen rule-in cuts (95%% precision on BeatAML): %d TP %d FP precision %.3f" % (tot_r["tp"], tot_r["fp"], tot_r["tp"] / max(tot_r["tp"] + tot_r["fp"], 1)))
# calibration of the Platt probabilities on TCGA (pooled over category cells with a calibrated value)
bins = [0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9, 1.0001]
cell_p = []; cell_y = []
for j, c in enumerate(cats):
    k = tcats.index(c); y = L[:, k]; ok = ~np.isnan(y) & ~np.isnan(sc["CAL"][:, j])
    cell_p += list(sc["CAL"][ok, j]); cell_y += list(y[ok])
cell_p = np.array(cell_p); cell_y = np.array(cell_y)
print("\nCalibration on TCGA (Platt probability vs observed carrier frequency), %d cells:" % len(cell_p))
for lo, hi in zip(bins[:-1], bins[1:]):
    m = (cell_p >= lo) & (cell_p < hi)
    if m.sum(): print("  predicted %.2f-%.2f  n=%5d  mean predicted %.3f  observed %.3f" % (lo, min(hi, 1), m.sum(), cell_p[m].mean(), cell_y[m].mean()))
