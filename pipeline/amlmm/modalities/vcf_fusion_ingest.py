"""Direct DNA variant (.vcf / .vcf.gz / .maf / .maf.gz) and RNA-seq fusion (Arriba / STAR-Fusion) ingest.

Replaces manual comma-separated `--mutations` strings with structured, VAF-aware somatic
variant and cytogenetic fusion parsing that produces:
  1. Exact MOSAIC mutation/cytogenetic tokens for `ingest_patient.py` and `therapy.py`
     (e.g., `FLT3_ITD`, `FLT3_TKD`, `IDH1_R132`, `KIT_D816`, `t15_17`, `inv16`, `t8_21`, `kmt2a`).
  2. VAF & clonality metadata (`dominant` >=0.20, `subclonal` 0.05-0.20, `low_vaf` <0.05).
  3. An ELN-2022 risk hint derived from observed DNA + cytogenetic fusions (never misclassifying
     non-MLLT3 KMT2A rearrangements or overriding unknown karyotype with fake Intermediate ELN).
  4. A compliant `amlmm.agent.AgentResult` (`domain="genetic"`, `grounding="deterministic_fact"`,
     `independence="independent"`) ready to append to `amlmm.ledger.Ledger`.
"""
from __future__ import annotations

import gzip
import re
from typing import Any

from ..agent import AgentResult

AML_DRIVER_GENES = {
    "NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2", "TET2", "TP53", "NRAS", "KRAS",
    "RUNX1", "ASXL1", "SRSF2", "SF3B1", "U2AF1", "CEBPA", "KIT", "WT1", "PTPN11",
    "BCOR", "STAG2", "EZH2", "PHF6", "RAD21", "SMC1A", "SMC3", "CBL", "CSF3R",
    "JAK2", "BRAF", "ETV6", "GATA2", "DDX41", "ZRSR2", "KMT2A",
}

_BENIGN_CONSEQUENCES = {
    "synonymous_variant", "intron_variant", "3_prime_utr_variant", "5_prime_utr_variant",
    "intergenic_region", "intergenic_variant", "downstream_gene_variant", "upstream_gene_variant",
    "non_coding_transcript_exon_variant", "non_coding_transcript_variant",
    "regulatory_region_variant", "tf_binding_site_variant", "stop_retained_variant",
    "start_retained_variant", "incomplete_terminal_codon_variant",
    "silent", "intron", "3'utr", "5'utr", "igr", "rna", "3'flank", "5'flank",
}

# Canonical AML cytogenetic fusions -> (mosaic_cyto_flag, display_fusion, eln_tier, emergency)
FUSION_RULES: list[tuple[set[str], str, str, str, bool]] = [
    ({"PML", "RARA"}, "t15_17", "PML::RARA", "Favorable_APL", True),
    ({"CBFB", "MYH11"}, "inv16", "CBFB::MYH11", "Favorable", False),
    ({"RUNX1", "RUNX1T1"}, "t8_21", "RUNX1::RUNX1T1", "Favorable", False),
    ({"BCR", "ABL1"}, "t9_22", "BCR::ABL1", "Adverse", False),
    ({"DEK", "NUP214"}, "t6_9", "DEK::NUP214", "Adverse", False),
    ({"RPN1", "MECOM"}, "inv3", "RPN1::MECOM", "Adverse", False),
    ({"GATA2", "MECOM"}, "inv3", "GATA2::MECOM", "Adverse", False),
    ({"KMT2A", "MLLT3"}, "kmt2a", "KMT2A::MLLT3", "Intermediate", False),
]


def _open_text(path: str):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _safe_int(val: Any, default: int = 0) -> int:
    if val is None:
        return default
    try:
        f = float(val)
        if f != f:  # NaN
            return default
        return int(f)
    except (TypeError, ValueError):
        return default


def _clonality(vaf: float | None) -> str:
    if vaf is None:
        return "unknown"
    if vaf >= 0.20:
        return "dominant"
    if vaf >= 0.05:
        return "subclonal"
    return "low_vaf"


def _has_codon(p: str, *patterns: str) -> bool:
    """Boundary-aware codon match (so 'G12' never false-matches 'G120')."""
    if not p:
        return False
    for pat in patterns:
        if re.search(r"(?<![A-Z0-9])" + re.escape(pat.upper()) + r"(?![0-9])", p):
            return True
    return False


def _is_benign_consequence(consequence: str) -> bool:
    """Return True if a variant has ONLY synonymous/intronic/UTR/non-coding consequences."""
    if not consequence:
        return False
    toks = [t.strip().lower() for t in re.split(r"[&,;+/]", str(consequence)) if t.strip()]
    return bool(toks) and all(t in _BENIGN_CONSEQUENCES for t in toks)


def _is_cebpa_bzip(hgvsp: str) -> bool:
    """ELN-2022 Favorable CEBPA requires an in-frame bZIP domain mutation (~codons 278-358)."""
    if not hgvsp:
        return False
    if "BZIP" in hgvsp.upper():
        return True
    nums = [int(m) for m in re.findall(r"(?<=[A-Z])(\d{2,3})", hgvsp.upper())]
    return any(275 <= n <= 358 for n in nums)


# --------------------------------------------------------------------------------------------------
# Protein-change parsing and the PATHOGENICITY RULE TABLE (Round 8 M2).
#
# A variant may set an ELN-2022 category, count as "definite", or bypass the healthy-marrow control gate
# ONLY if it looks pathogenic. Rule table (one row per gene; everything not listed keeps its canonical
# hotspot token and is "not_assessed", i.e. behaves as before and never feeds ELN/gate on its own):
#
#   TP53                   truncating (nonsense / frameshift / canonical splice) OR missense / in-frame inside the
#                          DNA-binding domain (aa 94-312) or at the tetramerization hotspots R337 / L344 (added after the
#                          BeatAML sweep); NOT the common polymorphisms P72R, P47S, V217M, R213R.
#                          ELN-2022 additionally needs VAF >= 10% (applied in infer_eln2022_hint / gate).
#   ASXL1 BCOR STAG2       truncating only (ELN-2022 myelodysplasia-related category).
#   ZRSR2 EZH2
#   RUNX1                  truncating, or missense / in-frame inside the Runt domain. Lead specified aa 50-177;
#                          widened to 50-204 so the established C-terminal DNA-binding hotspots D198/R201/R204
#                          (RUNX1b numbering) are not lost (flagged for clinical review).
#   SRSF2                  P95 missense, or in-frame indel overlapping aa 92-102 (P95_R102del, R94dup, P95delinsXX).
#   SF3B1                  missense at the HEAT-repeat hotspot codons listed in _SF3B1_HOTSPOTS.
#   U2AF1                  missense at S34, R156, Q157.
#   WT1                    truncating only (gene-level WT1 token no longer bypasses the gate).
#   PTPN11                 missense in the N-SH2 / PTP activating clusters (aa 58-80, 139, 279-285, 308, 489-510).
#   hotspot-token genes    NPM1_exon12_frameshift, FLT3_ITD/TKD/other_TKD_or_JM, IDH1_R132, IDH2_R140/R172, KIT_D816,
#                          NRAS/KRAS G12/G13/Q61, CEBPA_bZIP, DNMT3A_R882, JAK2_V617F, BRAF_V600: pathogenic by token.
#                          Their *_other / KMT2A_SNV tokens are VUS (missense/in-frame) and never anchor anything.
#   anything else          "not_assessed": token and downstream behaviour unchanged (not used for ELN, not a
#                          gate-bypass token).
# Missense / in-frame variants that fail their gene's rule are recorded as "variant of uncertain significance"
# (or "benign_polymorphism" for the TP53 list), are NOT used for ELN or gate bypass, and their token is demoted to
# `<GENE>_other` so they are never promoted to a gene-level anchor. A variant carrying no protein change and no
# consequence at all ("unannotated") is accepted as asserted by the caller (legacy behaviour) and flagged in the
# ELN reasons.
# --------------------------------------------------------------------------------------------------
PATH_LIKE, VUS, BENIGN, NOT_ASSESSED, UNANNOTATED = (
    "pathogenic_like", "vus", "benign_polymorphism", "not_assessed", "unannotated")
_NON_ACTIONABLE_SUFFIXES = ("_other", "_SNV")

_AA3_TO_1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "TER": "*", "SEC": "U"}
_AA3_RE = re.compile("|".join(_AA3_TO_1), re.IGNORECASE)

_TP53_DBD = (94, 312)
_TP53_COMMON_POLYMORPHISMS = {"P72R", "P47S", "V217M", "R213R"}
# Added beyond the lead's table after the BeatAML2 sweep (R337C / R337L were demoted): recurrent pathogenic
# tetramerization-domain residues R337 (R337C/H/L) and L344 (L344P). Flagged for clinical sign-off.
_TP53_TETRAMERIZATION_HOTSPOTS = {337, 344}
_RUNX1_RUNT = (50, 204)
_SRSF2_INFRAME_WINDOW = (92, 102)
_SF3B1_HOTSPOTS = {622, 623, 625, 626, 662, 663, 666, 700, 701, 704, 740, 741, 742, 744, 781}
_U2AF1_HOTSPOTS = {34, 156, 157}
_PTPN11_ACTIVATING = [(58, 80), (139, 139), (279, 285), (308, 308), (489, 510)]   # 139 = E139D, recurrent in JMML / Noonan
_TRUNCATING_ONLY_GENES = {"ASXL1", "BCOR", "STAG2", "ZRSR2", "EZH2"}
_CANONICAL_HOTSPOT_TOKENS = {
    "NPM1_exon12_frameshift", "FLT3_ITD", "FLT3_TKD", "FLT3_other_TKD_or_JM", "CEBPA_bZIP", "IDH1_R132",
    "IDH2_R140", "IDH2_R172", "KIT_D816", "NRAS_G12", "NRAS_G13", "NRAS_Q61", "KRAS_G12", "KRAS_G13",
    "KRAS_Q61", "JAK2_V617F", "BRAF_V600", "DNMT3A_R882", "SRSF2_P95", "U2AF1_S34", "U2AF1_Q157/R156",
    "SF3B1_K700", "SF3B1_K666",
}
_TRUNCATING_KINDS = ("frameshift", "nonsense", "splice")


def _parse_protein_change(hgvsp: Any, consequence: Any = "") -> dict[str, Any]:
    """Parse HGVS.p (1- or 3-letter, MAF `p.X225_splice`) plus the consequence term into a coarse change.

    Returns {kind, pos, pos_end, ref_aa, alt_aa, op}; kind is one of frameshift / nonsense / splice / synonymous /
    missense / inframe_indel (op = ins|dup|del|delins) / start_lost / stop_lost / unknown. A truncating consequence
    (frameshift, stop_gained, canonical splice donor/acceptor/site) overrides a protein string, because the HGVS.p
    of a splice-site variant is unreliable."""
    out: dict[str, Any] = {"kind": "unknown", "pos": None, "pos_end": None, "ref_aa": None, "alt_aa": None, "op": None}
    cons = [t.strip().lower() for t in re.split(r"[&,;+/]", str(consequence or "")) if t.strip()]
    s = "" if hgvsp is None else str(hgvsp).strip()
    if s.lower() in ("nan", "none", "."):
        s = ""
    s = s.split(":")[-1].replace("(", "").replace(")", "").strip()
    if s[:2].lower() == "p.":
        s = s[2:]
    if re.match(r"^[A-Za-z*]{3}\d", s):                       # three-letter notation: Arg175His, Trp288CysfsTer12
        s = _AA3_RE.sub(lambda m: _AA3_TO_1[m.group(0).upper()], s)
    s = s.upper()
    if "SPLICE" in s:
        m = re.search(r"(\d+)", s)
        out.update(kind="splice", pos=int(m.group(1)) if m else None)
    elif s == "=":
        out["kind"] = "synonymous"
    elif s:
        m = re.match(r"^([A-Z*])(\d+)(?:_([A-Z*])(\d+))?(.*)$", s)
        if m:
            a1, p1, _a2, p2, rest = m.groups()
            out.update(pos=int(p1), pos_end=int(p2) if p2 else int(p1), ref_aa=a1)
            if "FS" in rest:
                out["kind"] = "frameshift"
            elif "EXT" in rest:
                out["kind"] = "stop_lost"
            elif rest.startswith(("DELINS", "INS", "DUP", "DEL")):
                out.update(kind="inframe_indel", op=("delins" if rest.startswith("DELINS") else rest[:3].lower()))
            elif rest == "=":
                out["kind"] = "synonymous"
            elif rest == "?":
                out["kind"] = "start_lost" if int(p1) == 1 else "unknown"
            elif re.fullmatch(r"[A-Z*]", rest):
                out["alt_aa"] = rest
                if rest == a1:
                    out["kind"] = "synonymous"
                elif rest == "*":
                    out["kind"] = "nonsense"
                elif int(p1) == 1 and a1 == "M":
                    out["kind"] = "start_lost"
                else:
                    out["kind"] = "missense"
    trunc_frame = any(("frameshift" in t or "frame_shift" in t) for t in cons)
    trunc_stop = any(("stop_gained" in t or "nonsense" in t) for t in cons)
    trunc_splice = any(("splice_acceptor" in t or "splice_donor" in t or "splice_site" in t) for t in cons)
    if (trunc_frame or trunc_stop or trunc_splice) and out["kind"] not in _TRUNCATING_KINDS:
        out["kind"] = "frameshift" if trunc_frame else ("nonsense" if trunc_stop else "splice")
    elif out["kind"] == "unknown" and cons:
        if any("missense" in t for t in cons):
            out["kind"] = "missense"
        elif any(("inframe" in t or "in_frame" in t) for t in cons):
            out["kind"] = "inframe_indel"
        elif any(("start_lost" in t or "translation_start" in t) for t in cons):
            out["kind"] = "start_lost"
        elif any(("stop_lost" in t or "nonstop" in t) for t in cons):
            out["kind"] = "stop_lost"
        elif any(t in ("synonymous_variant", "silent") for t in cons):
            out["kind"] = "synonymous"
    return out


def _overlaps(pc: dict[str, Any], lo: int, hi: int) -> bool:
    if pc.get("pos") is None:
        return False
    end = pc["pos_end"] if pc.get("pos_end") is not None else pc["pos"]
    return pc["pos"] <= hi and end >= lo


def classify_variant(gene: str, hgvsp: Any = "", consequence: Any = "", token: str = "") -> dict[str, Any]:
    """Apply the pathogenicity rule table above. -> {category, rule, kind, position}.

    category: pathogenic_like | vus | benign_polymorphism | not_assessed | unannotated."""
    g = str(gene or "").strip().upper()
    tok = str(token or "")
    h = "" if hgvsp is None else str(hgvsp).strip()
    if h.lower() in ("nan", "none", "."):
        h = ""
    pc = _parse_protein_change(h, consequence)
    kind = pc["kind"]

    def res(cat: str, rule: str) -> dict[str, Any]:
        return {"category": cat, "rule": rule, "kind": kind, "position": pc["pos"]}

    if not h and not str(consequence or "").strip():
        return res(UNANNOTATED, "no protein change or consequence given; accepted as asserted by the caller")
    if kind == "synonymous":
        return res(BENIGN, "synonymous protein change")
    truncating = kind in _TRUNCATING_KINDS
    change = f"{pc['ref_aa']}{pc['pos']}{pc['alt_aa']}" if (kind == "missense" and pc["pos"] is not None) else ""

    if g == "TP53":
        if change in _TP53_COMMON_POLYMORPHISMS:
            return res(BENIGN, "common TP53 polymorphism (p.%s)" % change)
        if truncating:
            return res(PATH_LIKE, "TP53 truncating variant")
        if kind in ("missense", "inframe_indel") and _overlaps(pc, *_TP53_DBD):
            return res(PATH_LIKE, "TP53 missense/in-frame inside the DNA-binding domain (aa %d-%d)" % _TP53_DBD)
        if kind == "missense" and pc["pos"] in _TP53_TETRAMERIZATION_HOTSPOTS:
            return res(PATH_LIKE, "TP53 tetramerization-domain hotspot codon %s" % pc["pos"])
        return res(VUS, "TP53 non-truncating variant outside the DNA-binding domain (aa %d-%d) or position unknown" % _TP53_DBD)
    if g in _TRUNCATING_ONLY_GENES:
        if truncating:
            return res(PATH_LIKE, "%s truncating variant (ELN-2022 myelodysplasia-related)" % g)
        return res(VUS, "%s non-truncating variant: only truncating variants count for ELN-2022" % g)
    if g == "RUNX1":
        if truncating:
            return res(PATH_LIKE, "RUNX1 truncating variant")
        if kind in ("missense", "inframe_indel") and _overlaps(pc, *_RUNX1_RUNT):
            return res(PATH_LIKE, "RUNX1 missense/in-frame inside the Runt domain (aa %d-%d)" % _RUNX1_RUNT)
        return res(VUS, "RUNX1 non-truncating variant outside the Runt domain (aa %d-%d) or position unknown" % _RUNX1_RUNT)
    if g in ("SRSF2", "SF3B1", "U2AF1") and tok in _CANONICAL_HOTSPOT_TOKENS:
        return res(PATH_LIKE, "canonical hotspot token %s" % tok)
    if g == "SRSF2":
        if kind == "missense" and pc["pos"] == 95:
            return res(PATH_LIKE, "SRSF2 P95 hotspot")
        if kind == "inframe_indel" and _overlaps(pc, *_SRSF2_INFRAME_WINDOW):
            return res(PATH_LIKE, "SRSF2 in-frame indel in the P95 hotspot window (aa %d-%d)" % _SRSF2_INFRAME_WINDOW)
        return res(VUS, "SRSF2 variant outside the P95 hotspot")
    if g == "SF3B1":
        if kind == "missense" and pc["pos"] in _SF3B1_HOTSPOTS:
            return res(PATH_LIKE, "SF3B1 HEAT-repeat hotspot codon %s" % pc["pos"])
        return res(VUS, "SF3B1 variant outside the known hotspot codons")
    if g == "U2AF1":
        if kind == "missense" and pc["pos"] in _U2AF1_HOTSPOTS:
            return res(PATH_LIKE, "U2AF1 hotspot codon %s" % pc["pos"])
        return res(VUS, "U2AF1 variant outside S34 / R156 / Q157")
    if g == "WT1":
        if truncating:
            return res(PATH_LIKE, "WT1 truncating variant")
        return res(VUS, "WT1 non-truncating variant")
    if g == "PTPN11":
        if kind == "missense" and any(pc["pos"] is not None and lo <= pc["pos"] <= hi for lo, hi in _PTPN11_ACTIVATING):
            return res(PATH_LIKE, "PTPN11 missense in an activating cluster (codon %s)" % pc["pos"])
        return res(VUS, "PTPN11 variant outside the known activating clusters")
    if tok in _CANONICAL_HOTSPOT_TOKENS:
        return res(PATH_LIKE, "canonical hotspot token %s" % tok)
    if tok.endswith(_NON_ACTIONABLE_SUFFIXES):
        if truncating:
            return res(NOT_ASSESSED, "non-hotspot truncating variant (non-anchoring token %s)" % tok)
        return res(VUS, "non-hotspot missense/in-frame variant (non-anchoring token %s)" % tok)
    return res(NOT_ASSESSED, "gene has no pathogenicity rule; token and downstream behaviour unchanged")


def variant_pathogenicity(v: dict[str, Any]) -> str:
    """Category of a variant dict (parser output carries it; hand-built dicts are classified on the fly)."""
    cat = v.get("pathogenicity")
    if cat:
        return str(cat)
    return classify_variant(v.get("gene", ""), v.get("hgvsp"), v.get("consequence"), v.get("token", ""))["category"]


def _is_anchoring_variant(v: dict[str, Any]) -> bool:
    """False for VUS / polymorphisms / non-hotspot `*_other`, `KMT2A_SNV` tokens: recorded, never anchoring."""
    return (variant_pathogenicity(v) not in (VUS, BENIGN)
            and not str(v.get("token") or "").endswith(_NON_ACTIONABLE_SUFFIXES))


def _canonical_token(gene: str, hgvsp: str = "", variant_type: str = "", ref: str = "", alt: str = "") -> str:
    """Map (gene, HGVSp, ref/alt) to MOSAIC's allele-specific token (supports 1-letter and 3-letter HGVS).

    Non-hotspot variants in hotspot-driven genes emit `<GENE>_other` (and DNA SNVs in `KMT2A` emit
    `KMT2A_SNV`) so downstream layers NEVER misclassify a missense VUS or SNV as a canonical AML
    hotspot (`NPM1_exon12_frameshift`, `FLT3_ITD`, `CEBPA_bZIP`, `KMT2Ar`, `IDH1_R132`, etc.).
    """
    g = str(gene).strip().upper()
    p = str(hgvsp or "").upper()
    vt = str(variant_type or "").upper()
    vt_norm = re.sub(r"[^A-Z0-9]", "", vt)
    ref_s = str(ref or "").strip()
    alt_s = str(alt or "").split(",")[0].strip()
    ref_len = 0 if ref_s in ("", "-", ".") else len(ref_s)
    alt_len = 0 if alt_s in ("", "-", ".") else len(alt_s)
    ins_len = alt_len - ref_len

    if g == "NPM1":
        # Round 8 M5: only a frameshift / insertion / duplication in exon 12 (codon >= 280, e.g. type A
        # p.W288Cfs*12) is the NPM1c mutation. A bare missense such as p.W288C (SNV, Missense classification) is a
        # different variant: NPM1_other (VUS), never NPM1_exon12_frameshift.
        pc = _parse_protein_change(hgvsp, variant_type)
        is_fs = ("FRAMESHIFT" in vt_norm) or ("FS" in p) or pc["kind"] == "frameshift" or (ins_len == 4 and "MISSENSE" not in vt_norm)
        is_insdup = (pc["kind"] == "inframe_indel" and pc["op"] in ("ins", "dup")) or ("INFRAMEINS" in vt_norm)
        is_point = pc["kind"] in ("missense", "nonsense", "synonymous") or ("MISSENSE" in vt_norm and not is_fs)
        if "EXON12" in p:
            return "NPM1_exon12_frameshift"
        if (is_fs or is_insdup) and not is_point:
            codon = pc["pos"]
            if (codon is None and not p) or (codon is not None and codon >= 280):
                return "NPM1_exon12_frameshift"
        return "NPM1_other"
    if g == "FLT3":
        # Round 8 M5: an in-frame (multiple-of-3) insertion/duplication in the juxtamembrane region
        # (codons ~572-613) of any length >= 3 bp is an ITD; D835/I836 point mutations stay TKD.
        pc = _parse_protein_change(hgvsp, variant_type)
        in_tkd_codon = _has_codon(p, "D835", "ASP835", "I836", "ILE836")
        pure_ins = ins_len > 0 and (ref_len <= 1 or alt_s.upper().startswith(ref_s.upper()))
        prot_ins = pc["kind"] == "inframe_indel" and pc["op"] in ("ins", "dup")
        in_frame_ins = (prot_ins and (ins_len <= 0 or ins_len % 3 == 0)) or (pure_ins and ins_len % 3 == 0 and pc["kind"] != "missense")
        in_jm = pc["pos"] is not None and _overlaps(pc, 572, 613)
        long_unlocated = pc["pos"] is None and ins_len >= 9      # no protein position: legacy length rule
        if "ITD" in p or "ITD" in vt_norm or (in_frame_ins and not in_tkd_codon and (in_jm or long_unlocated)):
            return "FLT3_ITD"
        if _has_codon(p, "D835", "ASP835", "I836", "ILE836", "Y842", "TYR842", "TKD"):
            return "FLT3_TKD"
        if _has_codon(p, "N676", "ASN676", "F691", "PHE691", "K663", "LYS663", "V592", "VAL592", "D839", "ASP839", "R834", "ARG834", "S451", "SER451"):
            return "FLT3_other_TKD_or_JM"
        return "FLT3_other"
    if g == "KMT2A":
        # DNA VCF/MAF SNVs/indels in KMT2A are NEVER chromosomal 11q23 rearrangements (KMT2Ar)
        return "KMT2A_SNV"
    if g == "IDH1":
        return "IDH1_R132" if _has_codon(p, "R132", "ARG132") else "IDH1_other"
    if g == "IDH2":
        if _has_codon(p, "R140", "ARG140"):
            return "IDH2_R140"
        if _has_codon(p, "R172", "ARG172"):
            return "IDH2_R172"
        return "IDH2_other"
    if g == "KIT":
        return "KIT_D816" if _has_codon(p, "D816", "ASP816") else "KIT_other"
    if g == "DNMT3A":
        return "DNMT3A_R882" if _has_codon(p, "R882", "ARG882") else "DNMT3A"
    if g == "CEBPA":
        is_frameshift = ("FRAMESHIFT" in vt_norm) or ("FS" in p)
        is_inframe = ("INFRAME" in vt_norm or "INS" in p or "DEL" in p or "DUP" in p) and not is_frameshift
        if _is_cebpa_bzip(p) and (is_inframe or ("BZIP" in p and not is_frameshift)):
            return "CEBPA_bZIP"
        return "CEBPA_other"
    if g == "NRAS":
        for tok, pats in (("G12", ("G12", "GLY12")), ("G13", ("G13", "GLY13")), ("Q61", ("Q61", "GLN61"))):
            if _has_codon(p, *pats):
                return f"NRAS_{tok}"
        return "NRAS"
    if g == "KRAS":
        for tok, pats in (("G12", ("G12", "GLY12")), ("G13", ("G13", "GLY13")), ("Q61", ("Q61", "GLN61"))):
            if _has_codon(p, *pats):
                return f"KRAS_{tok}"
        return "KRAS"
    if g == "SRSF2" and _has_codon(p, "P95", "PRO95"):
        return "SRSF2_P95"
    if g == "U2AF1":
        if _has_codon(p, "S34", "SER34"):
            return "U2AF1_S34"
        if _has_codon(p, "Q157", "GLN157", "R156", "ARG156"):
            return "U2AF1_Q157/R156"
        return "U2AF1"
    if g == "SF3B1":
        if _has_codon(p, "K700", "LYS700"):
            return "SF3B1_K700"
        if _has_codon(p, "K666", "LYS666"):
            return "SF3B1_K666"
        return "SF3B1"
    if g == "JAK2":
        return "JAK2_V617F" if _has_codon(p, "V617", "VAL617") else "JAK2_other"
    if g == "BRAF":
        return "BRAF_V600" if _has_codon(p, "V600", "VAL600") else "BRAF_other"
    return g


def _extract_info(info_str: str) -> dict[str, str]:
    out = {}
    for item in str(info_str).split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
        elif item:
            out[item.strip()] = "1"
    return out


def _parse_header_format(header_line: str) -> list[str] | None:
    """Parse `Format: Allele|Consequence|IMPACT|SYMBOL|...` from ##INFO=<ID=CSQ/ANN,...>."""
    m = re.search(r"Format:\s*([^\"'>]+)", header_line, flags=re.IGNORECASE)
    if not m:
        return None
    return [f.strip().strip("'\" ").upper() for f in m.group(1).split("|")]


# Sample-name vocabulary for tumor/normal column selection (Round 8 M3). Short words (<= 3 letters) must match a
# whole token of the name (split on punctuation and letter/digit boundaries: BA2730_N -> BA, 2730, N); longer words
# also match as a substring (TumorBM). A sample's name score is +2 / +1 for strong / weak tumor words and
# -2 / -1 for strong / weak normal words (blood alone is weak: it is ambiguous next to a bone-marrow sample).
_TUMOR_STRONG = ("TUMOR", "TUMOUR", "TUM", "T", "PRIMARY", "LEUK", "AML", "DIAGNOSIS", "DIAG", "DX",
                 "RELAPSE", "BLAST", "CASE")
_TUMOR_WEAK = ("MARROW", "BM")
_NORMAL_STRONG = ("NORMAL", "NORM", "N", "GERMLINE", "GERM", "CONTROL", "CTRL", "REMISSION", "REMIS", "SKIN",
                  "BUCCAL", "SALIVA", "FIBROBLAST")
_NORMAL_WEAK = ("BLOOD", "PB", "PBMC")
_TUMOR_AF_MARGIN = 0.10


def _name_has(name: str, words: tuple[str, ...]) -> bool:
    u = str(name).upper()
    toks = [t for t in re.split(r"[^A-Z0-9]+|(?<=[A-Z])(?=[0-9])|(?<=[0-9])(?=[A-Z])", u) if t]
    for w in words:
        if w in toks or (len(w) >= 4 and w in u):
            return True
    return False


def _name_score(name: str) -> int:
    t = 2 if _name_has(name, _TUMOR_STRONG) else (1 if _name_has(name, _TUMOR_WEAK) else 0)
    n = -2 if _name_has(name, _NORMAL_STRONG) else (-1 if _name_has(name, _NORMAL_WEAK) else 0)
    return t + n


def _sample_mean_afs(path: str, n_samples: int) -> tuple[list[float | None], int]:
    """Mean alt-allele fraction of each sample column over PASS/unfiltered variant rows (first ALT) where at least
    one sample shows the alternate allele. Returns (per-sample means, number of rows used)."""
    sums = [0.0] * n_samples
    counts = [0] * n_samples
    used = 0
    with _open_text(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9 + n_samples or cols[6] not in ("PASS", ".", ""):
                continue
            keys = cols[8].split(":")
            row = []
            for j in range(n_samples):
                vaf, _dp = _extract_vaf_dp({}, keys, cols[9 + j].split(":"), alt_idx=0)
                row.append(vaf)
            if not any(v is not None and v > 0 for v in row):
                continue
            used += 1
            for j, v in enumerate(row):
                if v is not None:
                    sums[j] += v
                    counts[j] += 1
    return [(sums[j] / counts[j]) if counts[j] else None for j in range(n_samples)], used


def _pick_tumor_sample_idx(sample_names: list[str], afs_provider=None) -> tuple[int, str | None]:
    """Choose the tumor column of a multi-sample VCF. Returns (index, warning-or-None).

    1. Sample-name vocabulary (tumor/primary/marrow/BM/leuk/AML/diagnosis/dx/relapse vs normal/N/blood/germline/
       control/remission/skin/buccal/saliva/PB/PBMC): decides silently when exactly one sample has the top
       positive score.
    2. Otherwise the DATA: the sample with the higher mean alt-allele fraction over PASS/unfiltered variants wins
       when ahead of every other sample by >= 0.10 absolute (warning names the column and why).
    3. Otherwise the only sample not named normal/germline/control, with a warning.
    4. Otherwise the first column, with a warning that the tumor sample could not be identified.
    `afs_provider` is a zero-argument callable returning (per-sample mean AFs, n_rows); it is only called when the
    names do not decide, so single pass parsing stays the common case."""
    names = [str(n) for n in sample_names]
    if len(names) <= 1:
        return 0, None
    scores = [_name_score(n) for n in names]
    top = max(scores)
    if top >= 1 and scores.count(top) == 1:
        return scores.index(top), None
    listing = ", ".join("%d:%s" % (i + 1, n) for i, n in enumerate(names))
    afs, n_rows = (None, 0)
    if afs_provider is not None:
        try:
            afs, n_rows = afs_provider()
        except Exception:
            afs, n_rows = None, 0
    if afs and all(a is not None for a in afs):
        order = sorted(range(len(afs)), key=lambda i: afs[i], reverse=True)
        best, runner = order[0], order[1]
        if afs[best] - afs[runner] >= _TUMOR_AF_MARGIN:
            return best, (
                "Multi-sample VCF: sample names (%s) did not identify the tumor column; chose column %d '%s' because "
                "its mean alt-allele fraction over %d PASS/unfiltered variant(s) (%.2f) exceeds every other sample "
                "(next highest %.2f) by >= %.2f, the tumor being assumed to carry the higher fraction. Confirm the "
                "tumor sample, or name the columns TUMOR/NORMAL."
                % (listing, best + 1, names[best], n_rows, afs[best], afs[runner], _TUMOR_AF_MARGIN))
    not_normal = [i for i, sc in enumerate(scores) if sc >= 0]
    if len(not_normal) == 1:
        i = not_normal[0]
        return i, (
            "Multi-sample VCF: allele fractions could not settle the tumor column among (%s); chose column %d '%s' "
            "because every other sample is named as normal/germline/control. Confirm the tumor sample." % (listing, i + 1, names[i]))
    return 0, (
        "Multi-sample VCF: the tumor sample could not be identified from the sample names or from allele fractions "
        "(%s); using the first column '%s'. Variants may be missing or normal-derived: name the columns TUMOR/NORMAL "
        "or supply a single-sample VCF." % (listing, names[0]))


def _extract_vaf_dp(
    info: dict[str, str],
    fmt_keys: list[str],
    sample_vals: list[str],
    alt_idx: int = 0,
) -> tuple[float | None, int | None]:
    """Extract somatic VAF & depth prioritizing sample FORMAT (AF/VAF/FA/AD) — never gnomAD INFO/AF."""
    fmap = dict(zip(fmt_keys, sample_vals)) if fmt_keys and sample_vals else {}
    dp = None
    raw_dp = fmap.get("DP") or info.get("DP")
    if raw_dp and raw_dp != ".":
        try:
            dp = int(float(raw_dp.split(",")[0]))
        except ValueError:
            pass

    vaf = None
    # 1. Sample FORMAT allele frequency (somatic)
    for k in ("AF", "VAF", "FA"):
        raw = fmap.get(k)
        if raw and raw != ".":
            parts = raw.split(",")
            sel = parts[alt_idx] if alt_idx < len(parts) else parts[0]
            try:
                vaf = float(sel)
                if vaf > 1.0:
                    vaf /= 100.0
                break
            except ValueError:
                pass

    # 2. Sample FORMAT allelic depth (AD = ref, alt1, alt2, ...) BEFORE any INFO fallback
    if vaf is None and "AD" in fmap and fmap["AD"] != ".":
        parts = fmap["AD"].split(",")
        if len(parts) >= 2:
            try:
                counts = [float(x) for x in parts if x != "."]
                if len(counts) >= 2:
                    tot = sum(counts)
                    a_pos = min(alt_idx + 1, len(counts) - 1)
                    if tot > 0:
                        vaf = counts[a_pos] / tot
                        if dp is None:
                            dp = int(tot)
            except ValueError:
                pass

    # 3. Somatic-only INFO fallback (explicitly EXCLUDES `INFO/AF` which is gnomAD population AF!)
    if vaf is None:
        for k in ("VAF", "TVAF", "TUMOR_VAF", "SOMATIC_VAF"):
            raw = info.get(k)
            if raw and raw != ".":
                parts = raw.split(",")
                sel = parts[alt_idx] if alt_idx < len(parts) else parts[0]
                try:
                    vaf = float(sel)
                    if vaf > 1.0:
                        vaf /= 100.0
                    break
                except ValueError:
                    pass
    return vaf, dp


def _select_best_annotation(
    raw_entries: str,
    fmt_fields: list[str] | None,
    is_vep: bool,
) -> tuple[str, str, str, str]:
    """Iterate ALL comma-separated ANN/CSQ transcripts and pick the highest-impact AML driver transcript."""
    if fmt_fields:
        idx_allele = next((i for i, f in enumerate(fmt_fields) if f == "ALLELE"), 0)
        idx_cons = next((i for i, f in enumerate(fmt_fields) if f in ("CONSEQUENCE", "ANNOTATION")), 1)
        idx_imp = next((i for i, f in enumerate(fmt_fields) if f in ("IMPACT", "ANNOTATION_IMPACT")), 2)
        idx_gene = next((i for i, f in enumerate(fmt_fields) if f in ("SYMBOL", "GENE_NAME", "GENE")), 3)
        idx_hgvsp = next((i for i, f in enumerate(fmt_fields) if f in ("HGVSP", "HGVS.P")), 11 if is_vep else 10)
    else:
        idx_allele, idx_cons, idx_imp, idx_gene = 0, 1, 2, 3
        idx_hgvsp = 11 if is_vep else 10

    impact_rank = {"HIGH": 3, "MODERATE": 2, "LOW": 1, "MODIFIER": 0}
    best = None
    for entry in raw_entries.split(","):
        parts = entry.split("|")
        gene = parts[idx_gene].strip().upper() if idx_gene < len(parts) else ""
        if gene not in AML_DRIVER_GENES:
            continue
        cons = parts[idx_cons].strip() if idx_cons < len(parts) else ""
        if _is_benign_consequence(cons):
            continue
        imp = parts[idx_imp].strip().upper() if idx_imp < len(parts) else ""
        hgvsp = parts[idx_hgvsp].strip() if idx_hgvsp < len(parts) else ""
        allele = parts[idx_allele].strip() if idx_allele < len(parts) else ""
        score = (impact_rank.get(imp, 1), 1 if hgvsp else 0)
        if best is None or score > best[0]:
            best = (score, gene, cons, hgvsp, allele)
    if best is None:
        return "", "", "", ""
    return best[1], best[2], best[3], best[4]


def _match_alt_index(matched_allele: str, ref: str, alts: list[str]) -> int:
    """Resolve VEP/SnpEff annotation allele to VCF ALT index, supporting VEP anchor-stripped indels."""
    if not matched_allele or not alts:
        return 0
    if matched_allele in alts:
        return alts.index(matched_allele)
    # VEP strips the shared leading anchor base on indels (e.g. REF=AT, ALT=A -> '-'; REF=A, ALT=AG -> 'G')
    for idx, a in enumerate(alts):
        if ref and a and ref[0] == a[0]:
            stripped = a[1:] if len(a) > 1 else "-"
            if matched_allele == stripped:
                return idx
    return 0


def _gt_has_alt(fmt_keys: list[str], sample_vals: list[str], alt_idx: int) -> bool:
    """Return False when the tumor sample genotype (GT) is homozygous-reference (0/0), missing (./.),
    or does not carry the matched alt allele (Round 7 C5)."""
    if not fmt_keys or not sample_vals:
        return True
    fmap = dict(zip(fmt_keys, sample_vals))
    if fmap.get("SS") == "1":  # VCF somatic status 1 = Germline
        return False
    gt = fmap.get("GT")
    if not gt or gt == ".":
        return True
    alleles = [a.strip() for a in re.split(r"[/|]", gt) if a.strip()]
    if not alleles:
        return True
    if all(a in ("0", ".") for a in alleles):
        return False
    target_allele = str(alt_idx + 1)
    numeric = [a for a in alleles if a.isdigit()]
    if numeric and target_allele not in numeric:
        return False
    return True


def parse_vcf_variants(
    path: str,
    min_vaf: float = 0.02,
    min_dp: int = 10,
    pass_only: bool = True,
    warnings: list[str] | None = None,
    tumor_sample: str | None = None,
) -> list[dict[str, Any]]:
    """Parse annotated somatic VCF (.vcf / .vcf.gz) for protein-altering AML driver variants.

    Multi-sample (tumor-normal) VCFs: the tumor column is chosen by sample name, then by allele fraction (see
    `_pick_tumor_sample_idx`); any choice that was not made from the names alone, and any failure to identify the
    tumor, is appended to `warnings` (the caller surfaces it as report.sequencing_ingest.warnings).
    `tumor_sample` forces a column by exact (case-insensitive) sample name."""
    variants = []
    csq_fmt: list[str] | None = None
    ann_fmt: list[str] | None = None
    tumor_sample_offset = 0

    with _open_text(path) as f:
        for line in f:
            if not line:
                continue
            if line.startswith("##"):
                if "ID=CSQ" in line:
                    csq_fmt = _parse_header_format(line) or csq_fmt
                elif "ID=ANN" in line:
                    ann_fmt = _parse_header_format(line) or ann_fmt
                continue
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) >= 10:
                    names_h = hdr[9:]
                    forced = ([i for i, n in enumerate(names_h) if n.strip().lower() == str(tumor_sample).strip().lower()]
                              if tumor_sample else [])
                    if forced:
                        tumor_sample_offset = forced[0]
                    else:
                        if tumor_sample and warnings is not None:
                            warnings.append("Requested tumor sample '%s' is not a column of the VCF (%s); chose the tumor "
                                            "column automatically." % (tumor_sample, ", ".join(names_h)))
                        tumor_sample_offset, pick_warning = _pick_tumor_sample_idx(
                            names_h, afs_provider=lambda n=len(names_h): _sample_mean_afs(path, n))
                        if pick_warning and warnings is not None:
                            warnings.append(pick_warning)
                continue
            if line.startswith("#"):
                continue

            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom, pos, _vid, ref, alt_raw, _qual, flt, info_s = cols[:8]
            if pass_only and flt not in ("PASS", ".", ""):
                continue
            info = _extract_info(info_s)
            if info.get("GERMLINE") == "1" or info.get("SOMATIC") == "0":
                continue
            fmt_keys = cols[8].split(":") if len(cols) >= 10 else []
            s_col = 9 + tumor_sample_offset if (9 + tumor_sample_offset) < len(cols) else (9 if len(cols) >= 10 else -1)
            sample_vals = cols[s_col].split(":") if s_col >= 0 else []

            alts = [a.strip() for a in alt_raw.split(",") if a.strip()]
            gene = info.get("GENE") or info.get("SYMBOL") or ""
            hgvsp = info.get("HGVSP") or info.get("AA") or info.get("PROTEIN") or ""
            consequence = info.get("CONSEQUENCE") or info.get("TYPE") or ""
            matched_allele = ""

            if "CSQ" in info and (not gene or not hgvsp):
                g_c, c_c, p_c, al_c = _select_best_annotation(info["CSQ"], csq_fmt, is_vep=True)
                if g_c:
                    gene, consequence, hgvsp, matched_allele = g_c, (c_c or consequence), (p_c or hgvsp), al_c
            if "ANN" in info and (not gene or not hgvsp):
                g_a, c_a, p_a, al_a = _select_best_annotation(info["ANN"], ann_fmt, is_vep=False)
                if g_a:
                    gene, consequence, hgvsp, matched_allele = g_a, (c_a or consequence), (p_a or hgvsp), al_a

            g_up = str(gene).strip().upper()
            if g_up not in AML_DRIVER_GENES:
                continue
            if _is_benign_consequence(consequence):
                continue

            alt_idx = _match_alt_index(matched_allele, ref, alts)
            if not _gt_has_alt(fmt_keys, sample_vals, alt_idx=alt_idx):
                continue
            alt_used = alts[alt_idx] if alt_idx < len(alts) else alt_raw

            vaf, dp = _extract_vaf_dp(info, fmt_keys, sample_vals, alt_idx=alt_idx)
            if vaf is not None and vaf < min_vaf:
                continue
            if dp is not None and dp < min_dp:
                continue

            tok = _canonical_token(g_up, hgvsp=hgvsp, variant_type=consequence, ref=ref, alt=alt_used)
            cls = classify_variant(g_up, hgvsp, consequence, tok)
            if cls["category"] in (VUS, BENIGN) and not tok.endswith(_NON_ACTIONABLE_SUFFIXES):
                tok = f"{g_up}_other"          # never promoted to a gene-level anchor / ELN / gate token
            variants.append({
                "gene": g_up,
                "token": tok,
                "pathogenicity": cls["category"],
                "pathogenicity_rule": cls["rule"],
                "chrom": chrom,
                "pos": int(pos) if pos.isdigit() else pos,
                "ref": ref,
                "alt": alt_used,
                "hgvsp": hgvsp or None,
                "consequence": consequence or None,
                "vaf": None if vaf is None else round(float(vaf), 4),
                "dp": dp,
                "clonality": _clonality(vaf),
                "source": "vcf",
            })
    return variants


def parse_maf_variants(
    path: str,
    min_vaf: float = 0.02,
    min_dp: int = 10,
    pass_only: bool = True,
    sample_id: str | None = None,
) -> list[dict[str, Any]]:
    """Parse standard somatic MAF (.maf / .maf.gz / .tsv) for AML driver variants.

    Filters non-PASS FILTER rows, Mutation_Status=Germline, low depth (<min_dp), and guards against
    silently merging multi-sample cohort MAFs into a single patient (Round 7 C5).
    """
    import pandas as pd
    df = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    col_map = {c.lower(): c for c in df.columns}
    gene_c = col_map.get("hugo_symbol") or col_map.get("gene")
    if not gene_c:
        raise ValueError(f"MAF {path} missing Hugo_Symbol/gene column")

    # Guard against silently merging a multi-patient cohort MAF into one patient report
    tsb_c = col_map.get("tumor_sample_barcode") or col_map.get("sample_id") or col_map.get("sample")
    if tsb_c:
        barcodes = [str(x).strip() for x in df[tsb_c].dropna().unique() if str(x).strip()]
        if len(barcodes) > 1:
            if sample_id:
                exact = df[df[tsb_c].astype(str).str.strip() == str(sample_id).strip()]
                if len(exact) == 0:
                    exact = df[df[tsb_c].astype(str).str.contains(str(sample_id).strip(), regex=False, na=False)]
                if len(exact) == 0:
                    raise ValueError(f"MAF {path} has {len(barcodes)} samples and none matched sample_id={sample_id!r}")
                df = exact
            else:
                raise ValueError(
                    f"Multi-sample cohort MAF detected ({len(barcodes)} distinct Tumor_Sample_Barcode values, "
                    f"e.g. {', '.join(barcodes[:4])}); subset the MAF to a single patient before ingest."
                )

    p_c = col_map.get("hgvsp_short") or col_map.get("hgvsp") or col_map.get("protein_change")
    vc_c = col_map.get("variant_classification") or col_map.get("consequence")
    ref_c = col_map.get("reference_allele") or col_map.get("ref")
    alt_c = col_map.get("tumor_seq_allele2") or col_map.get("alt")
    vaf_c = col_map.get("vaf") or col_map.get("t_vaf") or col_map.get("tumor_vaf")
    t_alt_c = col_map.get("t_alt_count")
    t_ref_c = col_map.get("t_ref_count")
    t_dp_c = col_map.get("t_depth")
    flt_c = col_map.get("filter")
    mstat_c = col_map.get("mutation_status")

    out = []
    for _, row in df.iterrows():
        if pass_only and flt_c and not pd.isna(row.get(flt_c)):
            flt_val = str(row[flt_c]).strip().upper()
            if flt_val and flt_val not in ("PASS", ".", "NA", "NONE"):
                continue
        if mstat_c and not pd.isna(row.get(mstat_c)):
            ms_val = str(row[mstat_c]).strip().lower()
            if "germline" in ms_val or ms_val in ("wildtype", "wild_type", "none"):
                continue
        g = str(row.get(gene_c) or "").strip().upper()
        if g not in AML_DRIVER_GENES:
            continue
        vc = str(row.get(vc_c) or "") if vc_c else ""
        if _is_benign_consequence(vc):
            continue
        hgvsp = "" if (not p_c or pd.isna(row.get(p_c))) else str(row.get(p_c))
        ref = "" if (not ref_c or pd.isna(row.get(ref_c))) else str(row.get(ref_c))
        alt = "" if (not alt_c or pd.isna(row.get(alt_c))) else str(row.get(alt_c))
        vaf = None
        dp = None
        if vaf_c and not pd.isna(row.get(vaf_c)):
            try:
                vaf = float(row[vaf_c])
                if vaf > 1.0:
                    vaf /= 100.0
            except (TypeError, ValueError):
                pass
        if t_dp_c and not pd.isna(row.get(t_dp_c)):
            dp_raw = _safe_int(row[t_dp_c], default=-1)
            dp = dp_raw if dp_raw >= 0 else None
        elif t_alt_c and t_ref_c and not pd.isna(row.get(t_alt_c)) and not pd.isna(row.get(t_ref_c)):
            dp = _safe_int(row[t_alt_c], default=0) + _safe_int(row[t_ref_c], default=0)
        if t_alt_c and not pd.isna(row.get(t_alt_c)):
            t_alt_n = _safe_int(row[t_alt_c], default=-1)
            if t_alt_n == 0:
                continue
        if vaf is None and t_alt_c and dp and dp > 0 and not pd.isna(row.get(t_alt_c)):
            try:
                vaf = float(row[t_alt_c]) / float(dp)
            except (TypeError, ValueError):
                pass
        if vaf is not None and vaf < min_vaf:
            continue
        if dp is not None and dp < min_dp:
            continue
        tok = _canonical_token(g, hgvsp=hgvsp, variant_type=vc, ref=ref, alt=alt)
        cls = classify_variant(g, hgvsp, vc, tok)
        if cls["category"] in (VUS, BENIGN) and not tok.endswith(_NON_ACTIONABLE_SUFFIXES):
            tok = f"{g}_other"                 # never promoted to a gene-level anchor / ELN / gate token
        out.append({
            "gene": g,
            "token": tok,
            "pathogenicity": cls["category"],
            "pathogenicity_rule": cls["rule"],
            "ref": ref or None,
            "alt": alt or None,
            "hgvsp": hgvsp or None,
            "consequence": vc or None,
            "vaf": None if vaf is None else round(float(vaf), 4),
            "dp": dp,
            "clonality": _clonality(vaf),
            "source": "maf",
        })
    return out


def parse_fusions_tsv(path: str, min_support_reads: int = 3) -> list[dict[str, Any]]:
    """Parse Arriba (`fusions.tsv`) or STAR-Fusion (`star-fusion.fusion_predictions.tsv`)."""
    import pandas as pd
    df = pd.read_csv(path, sep="\t", low_memory=False)
    cols = {c.lstrip("#").strip().lower(): c for c in df.columns}
    fusions = []

    is_arriba = ("gene1" in cols and "gene2" in cols)
    is_star = ("fusionname" in cols or "fusion_name" in cols)
    if not is_arriba and not is_star:
        raise ValueError(f"Unrecognized fusion TSV columns in {path}: {list(df.columns)[:8]}")

    for _, row in df.iterrows():
        if is_arriba:
            g1 = re.split(r"[,(]", str(row[cols["gene1"]]))[0].strip().upper()
            g2 = re.split(r"[,(]", str(row[cols["gene2"]]))[0].strip().upper()
            sr1 = _safe_int(row.get(cols.get("split_reads1", "")))
            sr2 = _safe_int(row.get(cols.get("split_reads2", "")))
            disc = _safe_int(row.get(cols.get("discordant_mates", "")))
            support = sr1 + sr2 + disc
            conf_raw = row.get(cols.get("confidence", ""))
            conf = "unknown" if pd.isna(conf_raw) else str(conf_raw).strip().lower()
            caller = "arriba"
        else:
            fn = str(row[cols.get("fusionname") or cols["fusion_name"]])
            parts = re.split(r"--|::|/", fn)
            if len(parts) < 2:
                continue
            g1, g2 = parts[0].strip().upper(), parts[1].strip().upper()
            jr = _safe_int(row.get(cols.get("junctionreadcount", "")))
            sf = _safe_int(row.get(cols.get("spanningfragcount", "")))
            support = jr + sf
            conf = "high" if support >= 10 else ("medium" if support >= 5 else "low")
            caller = "star_fusion"

        pair = {g1, g2}
        is_apl = (pair == {"PML", "RARA"})
        low_conf_flag = (support < min_support_reads or conf == "low")
        # Never silently discard a PML::RARA emergency fusion if any supporting read exists;
        # flag for urgent same-day FISH/RT-PCR confirmation instead.
        if low_conf_flag and not (is_apl and support >= 1):
            continue

        cyto_flag, canonical, eln_tier, emergency = None, f"{g1}::{g2}", None, False
        if g1 == g2:
            # Self-fusions are NEVER inter-chromosomal rearrangements (Round 7 C2):
            # KMT2A::KMT2A is a partial tandem duplication (KMT2A-PTD, NOT ELN Adverse, NOT FDA-labeled revumenib).
            if g1 == "KMT2A":
                cyto_flag, canonical, eln_tier = "KMT2A_PTD", "KMT2A::KMT2A (PTD)", "Indeterminate"
            else:
                continue
        else:
            for rule_genes, flag, disp, tier, emerg in FUSION_RULES:
                if pair == rule_genes:
                    cyto_flag, canonical, eln_tier, emergency = flag, disp, tier, emerg
                    break
            if cyto_flag is None:
                if "KMT2A" in pair:
                    cyto_flag, eln_tier = "kmt2a", "Adverse"
                elif "NUP98" in pair:
                    # Round 8 M14: NUP98 rearrangement is a reported (AML-defining) finding, NOT an ELN-2022
                    # adverse-risk criterion, so it carries no ELN tier and cannot set the category.
                    cyto_flag, eln_tier = "nup98_rearranged", "Not an ELN-2022 criterion"
                elif "MECOM" in pair or "EVI1" in pair:
                    cyto_flag, eln_tier = "inv3", "Adverse"

        if cyto_flag is not None:
            # A 1-read low-confidence Arriba/STAR-Fusion PML::RARA artifact MUST NOT fire the full
            # immediate-ATRA emergency banner; flag it for urgent same-day FISH/RT-PCR confirmation instead.
            low_conf_apl = bool(is_apl and low_conf_flag)
            fusions.append({
                "gene1": g1,
                "gene2": g2,
                "fusion": canonical,
                "cyto_flag": cyto_flag,
                "eln_tier": eln_tier,
                "emergency": bool(emergency and not low_conf_apl),
                "low_confidence_urgent_confirm": low_conf_apl,
                "support_reads": support,
                "confidence": conf,
                "caller": caller,
            })
    return fusions


_ELN_RELEVANT_GENES = {"TP53", "ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2",
                       "NPM1", "FLT3", "CEBPA"}


def _fmt_variant(v: dict[str, Any]) -> str:
    chg = str(v.get("hgvsp") or v.get("consequence") or v.get("token") or "variant")
    vaf = v.get("vaf")
    return "%s %s%s" % (v.get("gene"), chg, "" if vaf is None else " (VAF %.0f%%)" % (100.0 * float(vaf)))


def infer_eln2022_hint(variants: list[dict[str, Any]], fusions: list[dict[str, Any]]) -> dict[str, Any]:
    """ELN-2022 hint: only variants that look pathogenic (see the rule table) may set the category.

    Variants of uncertain significance and known polymorphisms (TP53 p.P72R, ASXL1 p.G646W missense, BCOR/STAG2/
    ZRSR2/EZH2 missense, SF3B1/U2AF1/SRSF2 off-hotspot missense ...) are filtered out here, listed in
    `excluded_variants` and named in `reasons`; they cannot make a category "definite". NUP98 rearrangements are
    reported in `non_eln_findings` and never set the category (not an ELN-2022 criterion)."""
    usable: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []
    unannotated: list[dict[str, Any]] = []
    for v in variants or []:
        cat = variant_pathogenicity(v)
        if cat in (VUS, BENIGN):
            excluded.append(v)
        else:
            usable.append(v)
            if cat == UNANNOTATED and str(v.get("gene") or "").upper() in _ELN_RELEVANT_GENES:
                unannotated.append(v)
    hint = _infer_eln2022_core(usable, fusions)
    reasons = list(hint.get("reasons") or [])
    if excluded:
        reasons.append("Not used for ELN-2022 (variant of uncertain significance / known polymorphism, no pathogenic-looking "
                       "evidence): " + "; ".join(_fmt_variant(v) for v in excluded))
    if unannotated:
        reasons.append("Accepted as asserted (no protein change or consequence in the input, so the pathogenicity rule "
                       "could not be applied): " + "; ".join(_fmt_variant(v) for v in unannotated))
    nup98 = sorted({f.get("fusion") for f in (fusions or []) if f.get("cyto_flag") == "nup98_rearranged"})
    if nup98:
        reasons.append("NUP98 rearrangement (" + ", ".join(nup98) + ") reported as a finding; ELN-2022 has no NUP98r risk "
                       "criterion, so it does not set the category")
        hint["non_eln_findings"] = nup98
    hint["reasons"] = reasons
    if excluded:
        hint["excluded_variants"] = [{"gene": v.get("gene"), "change": v.get("hgvsp") or v.get("consequence"),
                                      "vaf": v.get("vaf"), "classification": variant_pathogenicity(v)} for v in excluded]
    return hint


def _infer_eln2022_core(variants: list[dict[str, Any]], fusions: list[dict[str, Any]]) -> dict[str, Any]:
    """Deterministic ELN-2022 risk hint from observed (already pathogenicity-filtered) DNA variants + RNA fusions.

    Follows ELN-2022 hierarchy:
      1. PML::RARA -> APL emergency (urgent ATRA/ATO).
      2. Core-binding factor fusions (inv(16), t(8;21)) -> Favorable.
      3. Adverse cytogenetics (inv(3), t(6;9), t(9;22), non-MLLT3 KMT2Ar) or TP53 -> Adverse
         (checked BEFORE NPM1 favorable, per ELN-2022!). NUP98r is NOT an ELN-2022 criterion.
      4. NPM1 without FLT3-ITD, or in-frame CEBPA bZIP -> Favorable.
      5. Myelodysplasia-related gene mutations (without favorable NPM1/CBF) -> Adverse.
      6. FLT3-ITD or t(9;11) KMT2A::MLLT3 -> Intermediate (definite=True).
      7. Otherwise -> Provisional / Karyotype required (definite=False; never fabricates Intermediate).
    """
    tokens = {v["token"] for v in variants}
    genes = {v["gene"] for v in variants}
    flags = {f["cyto_flag"] for f in fusions}
    reasons = []

    # Only confirmed (medium/high-confidence) PML::RARA triggers the immediate APL emergency classification;
    # low-confidence 1-read artifacts stay provisional pending same-day FISH/RT-PCR confirmation.
    conf_apl = any(f.get("cyto_flag") == "t15_17" and not f.get("low_confidence_urgent_confirm") for f in fusions)
    low_conf_apl_f = any(f.get("cyto_flag") == "t15_17" and f.get("low_confidence_urgent_confirm") for f in fusions)
    if conf_apl:
        return {"eln_2022": "Favorable (APL — Urgent ATRA/ATO)", "emergency": True, "definite": True,
                "reasons": ["PML::RARA fusion detected (acute promyelocytic leukemia)"]}
    if low_conf_apl_f:
        reasons.append("Low-confidence PML::RARA RNA fusion read detected (urgent same-day FISH/RT-PCR confirmation required; not yet definite APL)")

    # Keep TP53 strictly separate from MDS-related adverse genes so sub-10% VAF TP53 never falls through!
    mds_related_genes = {"ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2"}
    adverse_flags = {"inv3", "t6_9", "t9_22"}          # NUP98r deliberately absent (Round 8 M14)
    has_cbf = bool(flags & {"inv16", "t8_21"})
    # Only canonical NPM1 exon-12 frameshift/indel mutations (or bare manual NPM1 token without missense
    # consequence) qualify for ELN-2022 favorable; missense VUSs (NPM1_other) must NOT override adverse genes.
    has_npm1 = any(
        v.get("gene") == "NPM1" and v.get("token") != "NPM1_other" and (
            v.get("token") == "NPM1_exon12_frameshift"
            or "frame" in str(v.get("consequence") or "").lower()
            or "ins" in str(v.get("consequence") or "").lower()
            or "w288" in str(v.get("hgvsp") or "").lower()
            or "trp288" in str(v.get("hgvsp") or "").lower()
            or (v.get("consequence") in (None, "") and v.get("hgvsp") in (None, ""))
        )
        for v in variants
    )
    has_cebpa_bzip = "CEBPA_bZIP" in tokens
    has_flt3_itd = "FLT3_ITD" in tokens
    mds_muts = sorted(genes & mds_related_genes)
    adv_fusions = [f["fusion"] for f in fusions if f.get("eln_tier") == "Adverse" or f.get("cyto_flag") in adverse_flags]
    kmt2a_mllt3 = any(f.get("fusion") == "KMT2A::MLLT3" for f in fusions)

    if has_cbf:
        reasons.append("Core-binding factor fusion (" + ", ".join(sorted(flags & {"inv16", "t8_21"})) + ")")
        if "KIT_D816" in tokens:
            reasons.append("Co-occurring KIT D816 mutation (increased relapse risk)")
        return {"eln_2022": "Favorable", "emergency": False, "definite": True, "reasons": reasons}

    # ELN-2022: TP53 (VAF >= 10% criterion) and adverse cytogenetics override NPM1!
    tp53_vars = [v for v in variants if v["gene"] == "TP53"]
    tp53_high_vaf = any(v.get("vaf") is None or v["vaf"] >= 0.10 for v in tp53_vars)
    if tp53_vars or adv_fusions:
        if tp53_vars:
            if tp53_high_vaf:
                reasons.append("TP53 mutation (ELN-2022 Adverse, VAF >= 10% or VAF unannotated)")
            else:
                reasons.append("TP53 mutation detected at VAF < 10% (ELN-2022 Adverse criterion requires VAF >= 10%; confirm clonality & karyotype)")
        if adv_fusions:
            reasons.append("Adverse-risk fusion(s): " + ", ".join(sorted(set(adv_fusions))))
        if mds_muts:
            reasons.append("Myelodysplasia-related gene mutation(s): " + ", ".join(mds_muts))
        if tp53_high_vaf or adv_fusions:
            return {"eln_2022": "Adverse", "emergency": False, "definite": True, "reasons": reasons}

    # ELN-2022: NPM1 (without FLT3-ITD) and CEBPA bZIP are Favorable ONLY in the absence of
    # adverse-risk cytogenetics (complex, -7, -5, del(17p)) — never mark definite=True without karyotype!
    if has_npm1 and not has_flt3_itd:
        reasons.append("NPM1 mutated without FLT3-ITD or detected adverse fusion/TP53>=10% (provisional Favorable — conventional karyotype required to exclude adverse cytogenetics)")
        return {"eln_2022": "Provisional Favorable (karyotype required)", "provisional_tier": "Favorable",
                "emergency": False, "definite": False, "reasons": reasons}
    if has_cebpa_bzip:
        reasons.append("CEBPA in-frame bZIP mutation (provisional Favorable — conventional karyotype required to exclude adverse cytogenetics)")
        return {"eln_2022": "Provisional Favorable (karyotype required)", "provisional_tier": "Favorable",
                "emergency": False, "definite": False, "reasons": reasons}
    # ELN-2022: MDS-related gene mutations are Adverse whenever not overridden by Favorable
    # CBF / NPM1-without-FLT3-ITD / CEBPA_bZIP (already returned above). In particular,
    # NPM1 + FLT3-ITD + ASXL1/SRSF2/etc. is ELN-2022 Adverse (Round 6 H2).
    if mds_muts:
        reasons.append("Myelodysplasia-related gene mutation(s): " + ", ".join(mds_muts))
        return {"eln_2022": "Adverse", "emergency": False, "definite": True, "reasons": reasons}
    if has_flt3_itd or kmt2a_mllt3:
        if has_flt3_itd:
            reasons.append("FLT3-ITD (provisional ELN-2022 Intermediate — conventional karyotype required to exclude adverse cytogenetics)")
        if kmt2a_mllt3:
            reasons.append("t(9;11) KMT2A::MLLT3 (ELN-2022 Intermediate)")
        # t(9;11) KMT2A::MLLT3 is a definite Intermediate cytogenetic lesion; FLT3-ITD alone without
        # karyotype stays provisional because adverse cytogenetics override Intermediate -> Adverse (Round 5 H4).
        if kmt2a_mllt3:
            return {"eln_2022": "Intermediate", "emergency": False, "definite": True, "reasons": reasons}
        return {"eln_2022": "Provisional Intermediate (karyotype required)", "provisional_tier": "Intermediate",
                "emergency": False, "definite": False, "reasons": reasons}
    if tp53_vars and not tp53_high_vaf:
        return {
            "eln_2022": "Indeterminate (subclonal TP53 VAF < 10%; karyotype required)",
            "emergency": False,
            "definite": False,
            "reasons": reasons,
        }
    return {
        "eln_2022": "Indeterminate (karyotype required)",
        "emergency": False,
        "definite": False,
        "reasons": reasons or ["No ELN-2022 defining lesion detected in supplied sequencing files; conventional karyotype/FISH required"],
    }


def _vus_row(v: dict[str, Any]) -> dict[str, Any]:
    """Report row for a variant recorded but not used: gene, protein change (or consequence), VAF, why."""
    return {
        "gene": v.get("gene"),
        "change": v.get("hgvsp") or v.get("consequence") or v.get("token"),
        "vaf": v.get("vaf"),
        "classification": variant_pathogenicity(v),
        "rule": v.get("pathogenicity_rule") or classify_variant(
            v.get("gene", ""), v.get("hgvsp"), v.get("consequence"), v.get("token", ""))["rule"],
    }


def build_genetic_witness_result(
    variants: list[dict[str, Any]] | None = None,
    fusions: list[dict[str, Any]] | None = None,
    witness_name: str = "dna_rna_sequencing",
) -> AgentResult:
    """Wrap parsed VCF/MAF variants and RNA fusions into a deterministic MOSAIC `AgentResult`."""
    variants = list(variants or [])
    fusions = list(fusions or [])

    # Never inject low-confidence 1-2 read artifact fusions (e.g. low-conf Arriba PML::RARA) into
    # confirmed `present_tokens`, `present_genes`, or `targetable` — keep them strictly in
    # `low_confidence_fusions` so they trigger urgent FISH/RT-PCR confirmation without firing
    # immediate ATRA emergency, bypassing the control gate, or anchoring arbiter/therapy (Round 5 C1).
    confirmed_fusions = [f for f in fusions if not f.get("low_confidence_urgent_confirm")]
    low_conf_fusions = [f for f in fusions if f.get("low_confidence_urgent_confirm")]

    # Variants of uncertain significance, known polymorphisms and non-hotspot `*_other` / `KMT2A_SNV` variants are
    # RECORDED (variants, variants_of_uncertain_significance, benign_polymorphisms) but never become a present
    # token / gene anchor, so they cannot masquerade as canonical hotspot drivers, chromosomal rearrangements or
    # gene-level drivers, and they do not land in the "unrecognized mutations" list either (Round 8 M2).
    anchoring = [v for v in variants if _is_anchoring_variant(v)]
    vus_variants = [_vus_row(v) for v in variants if variant_pathogenicity(v) == VUS]
    benign_variants = [_vus_row(v) for v in variants if variant_pathogenicity(v) == BENIGN]
    present_tokens = sorted({v["token"] for v in anchoring} | {f["cyto_flag"] for f in confirmed_fusions})
    present_genes = sorted({v["gene"] for v in anchoring} | {f["cyto_flag"] for f in confirmed_fusions})
    eln = infer_eln2022_hint(variants, fusions)

    targetable = {}
    for v in anchoring:
        if v["gene"] in {"FLT3", "IDH1", "IDH2", "NPM1", "KIT", "TP53", "BRAF"}:
            targetable[v["token"]] = {"vaf": v.get("vaf"), "clonality": v.get("clonality"), "hgvsp": v.get("hgvsp")}
    for f in confirmed_fusions:
        if f["cyto_flag"] in {"t15_17", "inv16", "t8_21", "kmt2a", "t9_22", "nup98_rearranged"}:
            targetable[f["cyto_flag"]] = {"fusion": f["fusion"], "support_reads": f["support_reads"]}

    notes = []
    if eln["emergency"]:
        notes.append("CLINICAL EMERGENCY: PML::RARA fusion detected -> initiate ATRA immediately and confirm by FISH/RT-PCR.")
    for v in anchoring:
        vaf_s = f" (VAF {v['vaf']:.1%}, {v.get('clonality', 'unknown')})" if v.get("vaf") is not None else ""
        notes.append(f"Sequenced {v['token']}{vaf_s}")
    for row in vus_variants:
        vaf_s = f" (VAF {row['vaf']:.1%})" if row.get("vaf") is not None else ""
        notes.append(f"Variant of uncertain significance, not used for ELN/gate: {row['gene']} {row['change']}{vaf_s}")
    for row in benign_variants:
        vaf_s = f" (VAF {row['vaf']:.1%})" if row.get("vaf") is not None else ""
        notes.append(f"Known polymorphism / benign, not used for ELN/gate: {row['gene']} {row['change']}{vaf_s}")
    for f in fusions:
        low_s = " [LOW SUPPORT — URGENT CONFIRM]" if f.get("low_confidence_urgent_confirm") else ""
        notes.append(f"RNA fusion {f['fusion']} ({f['cyto_flag']}, {f['support_reads']} reads, {f['caller']}){low_s}")

    evidence = {
        "status": "ok",
        "present": present_genes,
        "present_tokens": present_tokens,
        "variants": variants,
        "variants_of_uncertain_significance": vus_variants,
        "benign_polymorphisms": benign_variants,
        "fusions": fusions,
        "low_confidence_fusions": low_conf_fusions,
        "targetable": targetable,
        "eln_2022_hint": eln,
        # Leave therapy_biomarkers empty: arbiter harvests therapy_biomarkers as surface-marker
        # flow-pending therapies; genetic therapies are routed via `present` + `therapy.py`.
        "therapy_biomarkers": [],
        "validation_claims": (["cytogenetics"] if fusions else []),
        "descriptive_context": notes[:12],
    }
    opinion = {
        "reliability_weight": 1.0,
        "confidence": 0.99 if present_tokens else 0.70,
        "summary": (
            f"Observed {len(anchoring)} somatic AML driver variant(s) and {len(fusions)} cytogenetic fusion(s)"
            + (f" ({len(vus_variants) + len(benign_variants)} variant(s) of uncertain significance / polymorphism "
               "recorded but not used)" if (vus_variants or benign_variants) else "")
            + f"; ELN-2022 hint: {eln['eln_2022']}."
        ),
    }
    return AgentResult(
        name=witness_name,
        domain="genetic",
        grounding="deterministic_fact",
        independence="independent",
        status="ok",
        evidence=evidence,
        opinion=opinion,
    )
