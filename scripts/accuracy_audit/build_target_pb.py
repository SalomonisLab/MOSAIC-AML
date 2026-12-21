"""Children of TARGET-AML whose only primary diagnostic RNA-seq is PERIPHERAL BLOOD (GDC open access).  build_target.py takes bone marrow only, so these children
were never used by any model or experiment.  Labels are mapped by the same code (build_target.clinical_labels).  Writes data/target_pb.npz: X on the shipped
mutation-model genes and X_ext on the genes the fusion cohorts share, the labels, and the blast percentages.  About 1 GB of public files, parsed on arrival."""
import os, sys, io, time, urllib.request
import concurrent.futures as cf
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import build_target as BT
from lib_acc import D, TARGET_DIR

CACHE = os.path.join(TARGET_DIR, "parsed_pb"); os.makedirs(CACHE, exist_ok=True)
shipped = BT.genes
ext = [str(x) for x in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
idx_s = {g: i for i, g in enumerate(shipped)}; idx_e = {g: i for i, g in enumerate(ext)}


def fetch(fid):
    f = os.path.join(CACHE, fid + ".npz")
    if os.path.exists(f):
        z = np.load(f); return fid, z["s"], z["e"]
    last = None
    for attempt in range(8):
        try:
            raw = urllib.request.urlopen(BT.API + "data/" + fid, timeout=180).read()
            df = pd.read_csv(io.BytesIO(raw), sep="\t", comment="#", usecols=["gene_id", "unstranded"])
            df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
            s = np.zeros(len(shipped), np.float32); e = np.zeros(len(ext), np.float32)
            for g, c in zip(df["gene_id"].astype(str).str.split(".").str[0].values, df["unstranded"].values):
                for arr, idx in ((s, idx_s), (e, idx_e)):
                    j = idx.get(g)
                    if j is not None:
                        arr[j] = max(arr[j], float(c))
            np.savez_compressed(f, s=s, e=e)
            return fid, s, e
        except Exception as ex:
            last = ex; time.sleep(min(60, 2 * 2 ** attempt))
    raise RuntimeError("could not fetch %s: %s" % (fid, last))


if __name__ == "__main__":
    t0 = time.time()
    frames = [pd.read_excel(os.path.join(BT.CLIN, "TARGET_AML_ClinicalData_%s_20230720.xlsx" % n), sheet_name="Clinical Data") for n in ("Discovery", "Validation", "AML1031")]
    cl = pd.concat(frames, ignore_index=True).drop_duplicates("TARGET USI").set_index("TARGET USI")
    ft = BT.file_table()
    bm = set(ft[ft.sample_type == "Primary Blood Derived Cancer - Bone Marrow"].case)
    sel = ft[(ft.sample_type == "Primary Blood Derived Cancer - Peripheral Blood") & ft.case.isin(cl.index) & ~ft.case.isin(bm)].sort_values("sample").drop_duplicates("case")
    print("children with blood-only primary RNA-seq and clinical rows: %d" % len(sel), flush=True)
    got = {}
    with cf.ThreadPoolExecutor(8) as ex:
        for i, (fid, s, e) in enumerate(ex.map(fetch, sel.file_id.tolist())):
            got[fid] = (s, e)
            if (i + 1) % 50 == 0:
                print("  fetched %d of %d (%.0fs)" % (i + 1, len(sel), time.time() - t0), flush=True)
    sel = sel.reset_index(drop=True)
    X = np.stack([got[f][0] for f in sel.file_id]); Xe = np.stack([got[f][1] for f in sel.file_id])
    age = np.full(len(sel), np.nan); fus = np.full((len(sel), 5), np.nan); blasts = np.full((len(sel), 2), np.nan)
    labs = {k: np.full(len(sel), np.nan) for k in ("FLT3_ITD", "NPM1", "WT1", "CEBPA", "KIT_exon17", "FLT3_point")}

    def num(v):
        try:
            return float(str(v).replace("%", "").strip())
        except ValueError:
            return np.nan

    for i, case in enumerate(sel.case):
        c = cl.loc[case]
        age[i], fus[i], g = BT.clinical_labels(c)
        for k, v in g.items():
            labs[k][i] = v
        blasts[i] = [num(c["Bone marrow leukemic blast percentage (%)"]), num(c["Peripheral blasts (%)"])]
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    np.savez_compressed(os.path.join(HERE, "data", "target_pb.npz"), X=X, X_ext=Xe, cases=sel.case.values.astype(str), fus=fus, age=age, blasts=blasts,
                        **{"lab_" + k: v for k, v in labs.items()})
    names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
    print("saved data/target_pb.npz: %d children | median age %.1f y | %.0fs" % (len(sel), np.nanmedian(age), time.time() - t0))
    print("fusion labels (positives / labelled):", {n: "%d/%d" % (int(np.nansum(fus[:, j])), int(np.isfinite(fus[:, j]).sum())) for j, n in enumerate(names)})
    print("gene labels (positives / labelled):", {k: "%d/%d" % (int(np.nansum(v)), int(np.isfinite(v).sum())) for k, v in labs.items()})
