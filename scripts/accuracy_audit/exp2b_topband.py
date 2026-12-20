import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, collections
from lib_acc import *
tc = np.load(os.path.join(D, "tcga.npz"), allow_pickle=True); sc = np.load(os.path.join(D, "tcga_shipped_scores.npz"), allow_pickle=True)
cats = [str(c) for c in sc["cats"]]; tcats = [str(c) for c in tc["cats"]]; L = tc["L"]
for lo, hi, name in [(0.9, 1.01, "very likely (>=90%)"), (0.5, 0.9, "likely (50-90%)"), (0.2, 0.5, "possible (20-50%)")]:
    byc = collections.defaultdict(lambda: [0, 0]); n = 0; tp = 0
    for j, c in enumerate(cats):
        k = tcats.index(c); y = L[:, k]
        for i in range(len(y)):
            p = sc["CAL"][i, j]
            if np.isnan(p) or np.isnan(y[i]) or not (lo <= p < hi): continue
            byc[c][0] += int(y[i] == 1); byc[c][1] += 1; n += 1; tp += int(y[i] == 1)
    print("\n%s: %d cells, %d truly mutated (%.1f%%)" % (name, n, tp, 100 * tp / max(n, 1)))
    for c, (a, b) in sorted(byc.items(), key=lambda kv: -kv[1][1])[:14]:
        print("   %-34s %2d of %2d truly mutated" % (c, a, b))
