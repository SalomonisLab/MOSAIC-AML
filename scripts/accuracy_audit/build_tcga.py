import sys, os, re, json, time, glob, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import PIPELINE, BEATAML_DIR, TCGA_DIR
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
t0 = time.time()
import bulk_external as BE
from train_bulk_fusion_and_gate import _parse_iscn_complex_or_del7
print("imports ok %.1fs" % (time.time() - t0))
T = TCGA_DIR                                       # GDC STAR files + cBioPortal JSON (see README), or MOSAIC_TCGA_DIR
shipped = json.load(open(os.path.join(HERE, "data", "shipped_model.json"))); genes = shipped["genes"]; gidx = {g: i for i, g in enumerate(genes)}

# ---- expression: 151 GDC STAR files -> shipped gene space (unstranded counts, like the app's demo runs) ----
man = json.load(open(os.path.join(T, "manifest_star.json")))["data"]["hits"]
fid2case = {h["file_id"]: (h["cases"][0]["submitter_id"], h["cases"][0]["samples"][0]["submitter_id"], h["cases"][0]["samples"][0]["sample_type"]) for h in man}
files = sorted(glob.glob(os.path.join(T, "star", "*.tsv")))
rows, cases, samp = [], [], []
for f in files:
    fid = os.path.basename(f).split("__")[0]
    case, sample, st = fid2case[fid]
    df = pd.read_csv(f, sep="\t", comment="#", usecols=["gene_id", "unstranded"])
    df = df[df["gene_id"].astype(str).str.startswith("ENSG")]
    ids = df["gene_id"].astype(str).str.split(".").str[0].values
    v = np.zeros(len(genes))
    for g, c in zip(ids, df["unstranded"].values):
        j = gidx.get(g)
        if j is not None:
            v[j] = max(v[j], float(c))      # PAR genes appear twice in some builds: keep the larger
    rows.append(v); cases.append(case); samp.append(st)
X = np.array(rows)
print("expression", X.shape, "cases unique", len(set(cases)), collections.Counter(samp), "%.0fs" % (time.time() - t0))

# ---- clinical + mutations (cBioPortal laml_tcga_pub, 200 patients) ----
P = json.load(open(os.path.join(T, "clinical", "cbio_laml_tcga_pub_PATIENT.json")))
pat = collections.defaultdict(dict)
for r in P: pat[r["patientId"]][r["clinicalAttributeId"]] = r["value"]
S = json.load(open(os.path.join(T, "clinical", "cbio_laml_tcga_pub_SAMPLE.json")))
sam = collections.defaultdict(dict)
for r in S: sam[r["patientId"]][r["clinicalAttributeId"]] = r["value"]
nw = pd.read_csv(os.path.join(T, "clinical", "nationwidechildrens.org_clinical_patient_laml.txt"), sep="\t", skiprows=[1, 2], dtype=str).set_index("bcr_patient_barcode")
M = json.load(open(os.path.join(T, "clinical", "cbio_laml_tcga_pub_mutations.json")))
VC = {"Missense_Mutation": "missense_variant", "Nonsense_Mutation": "stop_gained", "Frame_Shift_Ins": "frameshift_variant", "Frame_Shift_Del": "frameshift_variant",
      "Splice_Site": "splice_donor_variant", "Splice_Region": "splice_region_variant", "In_Frame_Ins": "inframe_insertion", "In_Frame_Del": "inframe_deletion",
      "Translation_Start_Site": "start_lost"}
cats = BE.DRIVERS
L = pd.DataFrame(np.nan, index=cases, columns=cats)
mut_by = collections.defaultdict(list)
for m in M:
    mut_by[m["patientId"]].append((m["gene"]["hugoGeneSymbol"], m.get("proteinChange", ""), m["mutationType"], m.get("variantType"), m.get("proteinPosStart")))
cebpa = collections.Counter()
flt3_itd_calls = {}
for case in cases:
    if case not in pat: continue
    for c in BE._SNV_CATS: L.loc[case, c] = 0.0           # every TCGA patient has WXS -> 0 by default (same convention as BeatAML)
    L.loc[case, "FLT3_ITD"] = 0.0
    for g, pc, mt, vt, pos in mut_by.get(case, []):
        vc = VC.get(mt, mt)
        if g in BE.GENE_DRIVERS: L.loc[case, g] = 1.0
        for c in BE._fine(g, ("p." + pc) if pc else "", vc):
            if c in L.columns: L.loc[case, c] = 1.0
        if g == "CEBPA": cebpa[case] += 1
        if g == "FLT3":
            p0 = int(pos) if pos not in (None, "") else None
            hp = re.match(r"^[A-Za-z*X](\d+)", pc or "")
            p0 = p0 or (int(hp.group(1)) if hp else None)
            if vt == "INS" and p0 and 570 <= p0 <= 620:        # TCGA's internal-tandem-duplication calls (long insertions in the juxtamembrane domain)
                L.loc[case, "FLT3_ITD"] = 1.0; flt3_itd_calls[case] = pc
for case, n in cebpa.items():
    if n >= 2: L.loc[case, "CEBPA_biallelic_or_double"] = 1.0

# ---- cytogenetics -> fusion signatures + KMT2A_fusion ----
def _kmt2a_in_karyotype(kar):
    """An 11q23 abnormality in an ISCN karyotype (upper case). The first version of this rule accepted any t(x;11) and any "(q23)", so a 12q23 deletion
    and a t(10;11)(q26;q13) (11q13, not KMT2A) were labelled positive; the breakpoint has to be on chromosome 11 and in q22~q23."""
    if re.search(r"11Q23|MLL|KMT2A", kar): return True
    for m in re.finditer(r"T\((\d+);11\)\(([^;)]*);([^)]*)\)", kar):          # t(a;11)(x;y): y is the breakpoint on chromosome 11
        if re.search(r"Q2[23]", m.group(3)): return True
    for m in re.finditer(r"T\(11;(\d+)\)\(([^;)]*);([^)]*)\)", kar):          # t(11;a)(x;y): x is the breakpoint on chromosome 11
        if re.search(r"Q2[23]", m.group(2)): return True
    return bool(re.search(r"(?:DEL|INS|ADD|DER|DUP|INV)\(11\)\([^)]*Q2[23]", kar))      # the band on chromosome 11 itself


fus = pd.DataFrame(np.nan, index=cases, columns=["t15_17", "inv16", "t8_21", "kmt2a", "complex_or_del7"])
kar_txt = {}
for case in cases:
    p = pat.get(case, {})
    kar = (p.get("CYTOGENETICS") or "").upper()
    cat_type = str(nw["cytogenetic_abnormality_type"].get(case, "")).upper() if case in nw.index else ""
    fab = (p.get("FAB") or "").upper()
    mol = str(nw["molecular_abnormality_results"].get(case, "")).upper() if case in nw.index else ""
    other = str(nw["cyto_abnormality_type_other"].get(case, "")).upper() if case in nw.index else ""
    kar_txt[case] = kar
    apl = ("T(15;17)" in kar) or ("T(15;17)" in cat_type) or fab.endswith("M3") or ("PML-RAR POSITIVE" in mol) or ("T(15;17)" in other)
    inv16 = ("INV(16)" in kar) or ("T(16;16)" in kar) or ("INV(16)" in cat_type)
    t821 = ("T(8;21)" in kar) or ("T(8;21)" in cat_type)
    kmt = _kmt2a_in_karyotype(kar) or bool(re.search(r"T\(\d+;11\)|T\(11;\d+\)|11Q23", other)) or ("MLL" in str(sam.get(case, {}).get("INFERRED_GENOMIC_REARRANGEMENT", "")).upper()) or ("KMT2A" in str(sam.get(case, {}).get("INFERRED_GENOMIC_REARRANGEMENT", "")).upper())
    has_kar, d7, comp = _parse_iscn_complex_or_del7(kar)
    cplx_type = "COMPLEX" in cat_type or "DEL(7Q)" in cat_type or "-7" in cat_type
    known = bool(kar.strip()) or bool(cat_type.strip() and "NOT AVAILABLE" not in cat_type)
    fus.loc[case] = [float(apl), float(inv16), float(t821), float(kmt), (float(int(d7 or comp or cplx_type)) if known else np.nan)]
    L.loc[case, "KMT2A_fusion"] = float(kmt)
print("fusion label counts (of %d):" % len(cases), {c: int(fus[c].sum()) for c in fus.columns}, "complex known n=%d" % int(fus["complex_or_del7"].notna().sum()))

clin = pd.DataFrame({"os_months": [pat.get(c, {}).get("OS_MONTHS") for c in cases], "os_status": [pat.get(c, {}).get("OS_STATUS") for c in cases],
                     "age": [pat.get(c, {}).get("AGE") for c in cases], "wbc": [pat.get(c, {}).get("WBC") for c in cases],
                     "fab": [pat.get(c, {}).get("FAB") for c in cases], "risk_cyto": [pat.get(c, {}).get("RISK_CYTO") for c in cases],
                     "risk_mol": [pat.get(c, {}).get("RISK_MOLECULAR") for c in cases], "induction": [pat.get(c, {}).get("INDUCTION") for c in cases],
                     "cytogenetics": [kar_txt.get(c) for c in cases]}, index=cases)
np.savez_compressed(os.path.join(HERE, "data", "tcga.npz"), X=X, L=L.values.astype(float), cats=np.array(cats), cases=np.array(cases), sample_type=np.array(samp), genes=np.array(genes),
                    fus=fus.values.astype(float), fus_names=np.array(fus.columns))
clin.to_csv(os.path.join(HERE, "data", "tcga_clin.csv"))
Lv = L.values
print("%-38s %s" % ("category", "TCGA pos/labelled   (BeatAML prevalence)"))
ba = np.load(os.path.join(HERE, "data", "ba.npz"), allow_pickle=True); bL = ba["L"]
for j, c in enumerate(cats):
    n = int((Lv[:, j] == 1).sum()); k = int(np.isfinite(Lv[:, j]).sum())
    bp = (bL[:, j] == 1).sum() / max(np.isfinite(bL[:, j]).sum(), 1)
    print("%-38s %3d/%3d   (%.3f)" % (c, n, k, bp))
print("FLT3_ITD calls:", len(flt3_itd_calls), "| done %.0fs" % (time.time() - t0))
