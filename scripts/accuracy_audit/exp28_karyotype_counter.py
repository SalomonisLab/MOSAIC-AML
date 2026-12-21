"""The karyotype reader against TARGET-AML's own count of abnormalities.

The accuracy audit found that the first karyotype reader (pipeline/train_bulk_fusion_and_gate.py, the label behind the complex-karyotype / -7 /
del(7q) signature) counted the sex-chromosome complement and the explicit -Y / -X as two abnormalities, so t(8;21) with loss of the Y came out
"complex" with two abnormalities. TARGET-AML's clinical supplement carries a curated "Cytogenetic Complexity" (the number of clonal abnormalities,
0 to 6 and "more than 6"), written by the programme and not by this code. It is an independent measure of the same quantity, so the old and the
new reader can both be held against it, on the children who have an ISCN string and a curated count.

What it can show: which reader's count is closer to a person's count, for every child with both. What it cannot: the curated count includes
class-defining abnormalities (t(8;21) is one), as the reader's count does; the exclusion of those from the label is a definition (ELN 2022),
not something a count can test.
"""
import os, sys, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import PIPELINE, TARGET_DIR
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
import karyotype_labels as K

CLIN = os.path.join(TARGET_DIR, "clinical")
frames = []
for f in ("Discovery", "Validation", "AML1031"):
    frames.append(pd.read_excel(os.path.join(CLIN, "TARGET_AML_ClinicalData_%s_20230720.xlsx" % f), sheet_name="Clinical Data"))
cl = pd.concat(frames, ignore_index=True).drop_duplicates("TARGET USI").set_index("TARGET USI")


def legacy_count(kar_raw):
    """The first reader's count (most abnormalities in any single clone, sex complement always counted when it is not XX / XY)."""
    kar = str(kar_raw or "").upper().strip()
    if kar in K.MISSING: return None
    best = 0
    for clone in re.split(r"/+", kar):
        clone = re.sub(r"\[[^\]]*\]", "", clone.strip()).strip()
        toks = [t.strip() for t in clone.split(",") if t.strip()]
        abn = 0
        for idx, tok in enumerate(toks):
            if idx == 0 and re.match(r"^\d{2}(\s*[~-]\s*\d{2})?$", tok): continue
            if idx == 1 and re.match(r"^[XY]{1,3}[C?]?$", tok):
                if tok not in ("XX", "XY"): abn += 1
                continue
            if re.match(r"^(IDEM|SL\d*|SDL\d*|INC|CP\d*|NORMAL|N|C|MAR\?)$", tok) or re.match(r"^\d+$", tok): continue
            if tok.endswith("C") and re.search(r"INV\(9\)|QH\+|PSTK", tok): continue
            if re.match(r"^[+-](\d{1,2}|X|Y|MAR|R|DER|DM|MIN)\b", tok) or re.match(r"^(T|INV|DEL|DER|ADD|INS|DUP|DIC|IDIC|I|TRP|QUAD|R|PSU|ROBT|HS|FR|TAS)\(", tok): abn += 1
        best = max(best, abn)
    return best


rows = []
for usi, r in cl.iterrows():
    iscn = str(r["ISCN"]) if pd.notna(r["ISCN"]) else ""
    cx = str(r["Cytogenetic Complexity"]).strip()
    if not iscn.strip() or cx in ("nan", ""): continue
    curated = 7 if (cx.startswith(">") or cx.lower().startswith("more")) else (4 if cx.startswith("4 or") else float(cx) if re.match(r"^\d+(\.0)?$", cx) else None)
    if curated is None: continue
    new = sum(K.abnormalities(iscn).values()); old = legacy_count(iscn)
    if old is None: continue
    rows.append((usi, curated, old, new, cx))
D = pd.DataFrame(rows, columns=["usi", "curated", "old", "new", "raw"])
exact = D[(D.curated <= 6) & (D.raw != "4 or more")]
print("children with an ISCN string and a curated count: %d (%d with an exact curated count of 0 to 6)" % (len(D), len(exact)))
print("\ncount equal to the curated count (curated 0 to 6):  old reader %.1f%%   new reader %.1f%%" % (
    100 * (exact.old == exact.curated).mean(), 100 * (exact.new == exact.curated).mean()))
print("mean absolute difference from the curated count:    old reader %.3f    new reader %.3f" % (np.abs(exact.old - exact.curated).mean(), np.abs(exact.new - exact.curated).mean()))
print("count more than the curated count:                  old reader %d      new reader %d" % ((exact.old > exact.curated).sum(), (exact.new > exact.curated).sum()))
print("count fewer than the curated count:                 old reader %d      new reader %d" % ((exact.old < exact.curated).sum(), (exact.new < exact.curated).sum()))
c3 = D.curated >= 3
for tag in ("old", "new"):
    pred = D[tag] >= 3
    tp = int((pred & c3).sum()); fp = int((pred & ~c3).sum()); fn = int((~pred & c3).sum()); tn = int((~pred & ~c3).sum())
    print("three or more abnormalities, %s reader vs curated: agree %d of %d (%.1f%%) | reader yes, curated no %d | reader no, curated yes %d" % (
        tag, tp + tn, len(D), 100 * (tp + tn) / len(D), fp, fn))
print("\nthe children the old reader called three or more and the curated count says fewer than three (%d), by the new count:" % int(((D.old >= 3) & ~c3).sum()))
w = D[(D.old >= 3) & ~c3]
print("  new reader agrees with the curated side for %d of them" % int((w.new < 3).sum()))
print("\nthe old reader's excess over the curated count, by the child's karyotype:")
ex = D[(D.old > D.curated) & (D.curated <= 6)].merge(cl[["ISCN"]], left_on="usi", right_index=True)
sex = ex[ex.ISCN.str.upper().str.contains(r"45,X,-[XY]")]
print("  %d children counted too high; %d of them have a lost sex chromosome written 45,X,-Y / 45,X,-X (the new reader counts %d of those the same as the curated count)" % (
    len(ex), len(sex), int((sex.new == sex.curated).sum())))
