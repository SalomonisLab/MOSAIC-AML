import sys, os, re, json, time, glob, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_acc import PIPELINE, BEATAML_DIR, TCGA_DIR
sys.path.insert(0, PIPELINE)
import numpy as np, pandas as pd
t0 = time.time()
import bulk_external as BE
import karyotype_labels as KL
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
def _kmt2a(kar, other, inf):
    """KMT2A (11q23) rearranged. TCGA-LAML's own sequencing-based list of inferred genomic rearrangements (INFERRED_GENOMIC_REARRANGEMENT) names the
    partner bands, so a translocation with chromosome 11 in it decides (t(10;11)(p12;q23) is KMT2A::MLLT10, t(10;11)(p12;q14) is PICALM::MLLT10);
    where it names none, an explicit translocation in the clinical karyotype or in the free-text field counts, or the words MLL / KMT2A / 11q23.
    A deletion, addition or derivative of 11q23 alone no longer counts: it is not a rearrangement of KMT2A by itself. The first version accepted any
    t(x;11) and any "(q23)" (a 12q23 deletion, a t(10;11)(q26;q13)); the second read only the karyotype, which missed the cryptic cases the sequencing
    found (AB-2842, AB-2857, AB-2985, AB-3005) and kept t(10;11)(q22~23) where the sequencing says q14 (AB-2849)."""
    t = KL.kmt2a_translocation(inf)
    if t is not None:
        return t
    if KL.kmt2a_translocation(kar) or KL.kmt2a_translocation(other):
        return True
    return bool(re.search(r"11Q23|MLL|KMT2A", kar + " " + other + " " + inf))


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
    inf = str(sam.get(case, {}).get("INFERRED_GENOMIC_REARRANGEMENT", "")).upper()
    kmt = _kmt2a(kar, other, inf)
    has_kar, d7, comp = KL.parse_iscn_complex_or_del7(kar)
    cplx_type = "COMPLEX" in cat_type or "DEL(7Q)" in cat_type or "-7" in cat_type
    known = bool(kar.strip()) or bool(cat_type.strip() and "NOT AVAILABLE" not in cat_type)
    # a class-defining recurrent abnormality (seen in the karyotype, the sequencing-inferred list or the cohort's own flags) is not "complex" in the ELN sense
    cls = bool(apl or inv16 or t821 or kmt or KL.class_defining(kar) or KL.class_defining(inf) or KL.class_defining(cat_type) or KL.class_defining(other))
    cd7 = KL.complex_or_del7(known, d7, bool(comp or cplx_type), cls)
    fus.loc[case] = [float(apl), float(inv16), float(t821), float(kmt), np.nan if cd7 is None else cd7]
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
