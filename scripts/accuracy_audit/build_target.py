"""TARGET-AML (children), GDC open access: primary bone-marrow RNA-seq with clinical labels, and "normal" (remission) marrow for the
healthy-vs-AML check. Downloads what is missing (about 2,000 files of 4 MB, parsed on arrival to a 57 KB vector each, so the raw files are
never kept), then writes data/target.npz. Safe to stop and rerun: every parsed file is cached.

Labels come from TARGET's own clinical supplement (cytogenetics and molecular testing), not from the expression data:
  inv16, t8_21   the 'inv(16)' and 't(8;21)' columns          kmt2a   the 'MLL' column, the primary cytogenetic code, or 11q23 in the karyotype
  complex_or_del7  the karyotype reader (pipeline/karyotype_labels.py) on the ISCN string: 3+ abnormalities in the most advanced clone, or -7 / del(7q),
                   not for a karyotype with a class-defining recurrent abnormality (t(8;21), inv(16), 11q23 ...; ELN 2022)
  FLT3-ITD, NPM1, WT1, CEBPA, KIT exon 17, FLT3 point mutation   the clinical columns (gene level; TARGET does not give the variant)
  t15_17         none: TARGET-AML excluded APL, so there is nothing to test the APL signature on here."""
import os, sys, io, re, json, time, glob, collections
import concurrent.futures as cf
import urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import PIPELINE, D, TARGET_DIR
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
import karyotype_labels as KL

API = "https://api.gdc.cancer.gov/"
CACHE = os.path.join(TARGET_DIR, "parsed"); CLIN = os.path.join(TARGET_DIR, "clinical")
os.makedirs(CACHE, exist_ok=True); os.makedirs(CLIN, exist_ok=True)
genes = json.load(open(os.path.join(D, "shipped_model.json")))["genes"]; gidx = {g: i for i, g in enumerate(genes)}


def post(endpoint, body):
    req = urllib.request.Request(API + endpoint, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=120))


def ensure_clinical():
    if glob.glob(os.path.join(CLIN, "TARGET_AML_ClinicalData_*_20230720.xlsx")):
        return
    hits = post("files", {"filters": {"op": "and", "content": [{"op": "in", "content": {"field": "cases.project.project_id", "value": ["TARGET-AML"]}},
                                                                {"op": "in", "content": {"field": "data_category", "value": ["Clinical"]}}]},
                          "fields": "file_id,file_name", "size": 50})["data"]["hits"]
    for h in {h["file_id"]: h for h in hits}.values():
        out = os.path.join(CLIN, h["file_name"])
        if not os.path.exists(out):
            urllib.request.urlretrieve(API + "data/" + h["file_id"], out)


def file_table():
    f = os.path.join(TARGET_DIR, "rna_files.json")
    if not os.path.exists(f):
        d = post("files", {"filters": {"op": "and", "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TARGET-AML"]}},
            {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}}]},
            "fields": "file_id,file_name,cases.submitter_id,cases.samples.sample_type,cases.samples.submitter_id", "size": 5000})
        json.dump(d, open(f, "w"))
    hits = json.load(open(f))["data"]["hits"]
    return pd.DataFrame([{"file_id": h["file_id"], "case": h["cases"][0]["submitter_id"], "sample_type": h["cases"][0]["samples"][0]["sample_type"],
                          "sample": h["cases"][0]["samples"][0]["submitter_id"]} for h in hits])


def fetch(fid):
    f = os.path.join(CACHE, fid + ".npy")
    if os.path.exists(f):
        return fid, np.load(f)
    last = None
    for attempt in range(8):
        try:
            raw = urllib.request.urlopen(API + "data/" + fid, timeout=180).read()
            df = pd.read_csv(io.BytesIO(raw), sep="\t", comment="#", usecols=["gene_id", "unstranded"])
            df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
            ids = df["gene_id"].astype(str).str.split(".").str[0].values
            v = np.zeros(len(genes), dtype=np.float32)
            for g, c in zip(ids, df["unstranded"].values):
                j = gidx.get(g)
                if j is not None:
                    v[j] = max(v[j], float(c))
            np.save(f, v)
            return fid, v
        except Exception as e:                                     # a dropped connection: wait and try again
            last = e; time.sleep(min(60, 2 * 2 ** attempt))
    raise RuntimeError("could not fetch %s: %s" % (fid, last))


def yes(v):
    s = str(v).strip().lower()
    return 1.0 if s in ("yes", "y", "positive") else 0.0 if s in ("no", "n", "negative") else np.nan


def clinical_labels(c):
    """One child's clinical row -> (age in years, [t15_17, inv16, t8_21, kmt2a, complex_or_del7], {gene: mutated}); NaN = not known."""
    age = float(c["Age at Diagnosis in Days"]) / 365.25 if pd.notna(c["Age at Diagnosis in Days"]) else np.nan
    iscn = str(c["ISCN"]) if pd.notna(c["ISCN"]) else ""
    code = str(c["Primary Cytogenetic Code"])
    inv16, t821, mll = yes(c["inv(16)"]), yes(c["t(8;21)"]), yes(c["MLL"])
    if code == "inv(16)": inv16 = 1.0
    if code == "t(8;21)": t821 = 1.0
    # KMT2A rearranged (11q23): TARGET's MLL column, its four 11q23 translocation columns, the primary code, or "11q23" in the karyotype
    # (the shipped training label also reads "11q23"). A bare t(x;11) is not enough: NUP98 rearrangements sit at 11p15.
    kmt = mll
    q23 = [yes(c[k]) for k in ("t(6;11)(q27;q23)", "t(9;11)(p22;q23)", "t(10;11)(p11.2;q23)", "t(11:19)(q23:p13.1)")]
    if code == "MLL" or any(v == 1.0 for v in q23) or "11Q23" in iscn.upper(): kmt = 1.0
    has_kar, d7, comp = KL.parse_iscn_complex_or_del7(iscn)
    # a class-defining recurrent abnormality (the programme's own columns, its primary code, its free-text "other" code, or the karyotype string)
    cls = bool(inv16 == 1.0 or t821 == 1.0 or kmt == 1.0 or yes(c["t(6;9)"]) == 1.0 or code in ("inv(16)", "t(8;21)", "MLL", "t(15;17)")
               or KL.class_defining(iscn) or KL.class_defining(c["Cytogenetic Code Other"]))
    if has_kar:
        cd7 = KL.complex_or_del7(True, d7, comp, cls)
    else:                                                       # no karyotype string: use TARGET's own abnormality columns
        m7, d7q, cx = yes(c["monosomy 7"]), yes(c["del7q"]), str(c["Cytogenetic Complexity"])
        cxn = 7.0 if (cx.startswith(">") or cx.lower().startswith("more")) else (float(cx) if re.match(r"^\d+(\.0)?$", cx) else np.nan)
        known = not (np.isnan(m7) and np.isnan(d7q) and np.isnan(cxn))
        cd7 = KL.complex_or_del7(True, False, bool((m7 == 1) or (d7q == 1) or (cxn >= 3)), cls) if known else np.nan
    cd7 = np.nan if cd7 is None else cd7
    genes_ = dict(FLT3_ITD=yes(c["FLT3/ITD positive?"]), NPM1=yes(c["NPM mutation"]), WT1=yes(c["WT1 mutation"]),
                  CEBPA=yes(c["CEBPA mutation"]), KIT_exon17=yes(c["c-Kit Mutation Exon 17"]), FLT3_point=yes(c["FLT3 PM"]))
    return age, [np.nan, inv16, t821, kmt, cd7], genes_


if __name__ == "__main__":
    t0 = time.time()
    ensure_clinical()
    frames = []
    for f in ("Discovery", "Validation", "AML1031"):
        x = pd.read_excel(os.path.join(CLIN, "TARGET_AML_ClinicalData_%s_20230720.xlsx" % f), sheet_name="Clinical Data"); x["cohort_file"] = f; frames.append(x)
    cl = pd.concat(frames, ignore_index=True).drop_duplicates("TARGET USI").set_index("TARGET USI")
    ft = file_table()
    tum = ft[(ft.sample_type == "Primary Blood Derived Cancer - Bone Marrow") & ft.case.isin(cl.index)].sort_values("sample").drop_duplicates("case")
    nor = ft[ft.sample_type == "Bone Marrow Normal"].sort_values("sample").drop_duplicates("case")
    sel = pd.concat([tum.assign(kind="tumour"), nor.assign(kind="normal")], ignore_index=True)
    print("primary marrow with clinical labels: %d | normal marrow: %d | to fetch: %d files" % (len(tum), len(nor), len(sel)), flush=True)
    vecs, failed = {}, []
    def safe(fid):
        try:
            return fetch(fid)
        except Exception as e:                                     # one stubborn file must not stop the other 1,900
            return fid, None
    with cf.ThreadPoolExecutor(8) as ex:
        for i, (fid, v) in enumerate(ex.map(safe, sel.file_id.tolist())):
            if v is None: failed.append(fid)
            else: vecs[fid] = v
            if (i + 1) % 100 == 0: print("  fetched %d of %d  (%.0fs)" % (i + 1, len(sel), time.time() - t0), flush=True)
    for fid in failed:                                             # a second, slower pass over what failed
        time.sleep(5); fid, v = safe(fid)
        if v is not None: vecs[fid] = v
    dropped = [f for f in sel.file_id if f not in vecs]
    if dropped: print("could not fetch %d files; they are left out: %s" % (len(dropped), dropped), flush=True)
    sel = sel[sel.file_id.isin(vecs)].reset_index(drop=True)
    X = np.stack([vecs[f] for f in sel.file_id])
    # ---- labels (tumours only; normals carry no label) ----
    names = ["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"]
    fus = np.full((len(sel), 5), np.nan)
    gene_labels = {k: np.full(len(sel), np.nan) for k in ("FLT3_ITD", "NPM1", "WT1", "CEBPA", "KIT_exon17", "FLT3_point")}
    age = np.full(len(sel), np.nan)
    for i, r in sel.iterrows():
        if r.kind != "tumour":
            continue
        age[i], fus[i], g = clinical_labels(cl.loc[r.case])
        for k, v in g.items():
            gene_labels[k][i] = v
    np.savez_compressed(os.path.join(D, "target.npz"), X=X, cases=sel.case.values.astype(str), kind=sel.kind.values.astype(str), sample=sel["sample"].values.astype(str),
                        fus=fus, fus_names=np.array(names), age=age, genes=np.array(genes), **{"lab_" + k: v for k, v in gene_labels.items()})
    t = sel.kind.values == "tumour"
    print("saved data/target.npz: %d tumours, %d normal marrows | median age %.1f y" % (t.sum(), (~t).sum(), np.nanmedian(age)))
    print("fusion labels (positives / labelled):", {n: "%d/%d" % (int(np.nansum(fus[t, j])), int(np.isfinite(fus[t, j]).sum())) for j, n in enumerate(names)})
    print("gene labels (positives / labelled):", {k: "%d/%d" % (int(np.nansum(v[t])), int(np.isfinite(v[t]).sum())) for k, v in gene_labels.items()})
    print("done %.0fs" % (time.time() - t0))
