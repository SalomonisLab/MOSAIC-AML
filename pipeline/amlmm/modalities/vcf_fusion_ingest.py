"""Direct DNA variant (.vcf / .vcf.gz / .maf) and RNA-seq fusion (Arriba / STAR-Fusion) ingest.

Replaces manual comma-separated `--mutations` strings with structured, VAF-aware somatic
variant and cytogenetic fusion parsing that produces:
  1. Exact MOSAIC mutation/cytogenetic tokens for `ingest_patient.py` and `therapy.py`
     (e.g., `FLT3_ITD`, `FLT3_TKD`, `IDH1_R132`, `KIT_D816`, `t15_17`, `inv16`, `t8_21`, `kmt2a`).
  2. VAF & clonality metadata (`dominant` >=0.20, `subclonal` 0.05-0.20, `low_vaf` <0.05).
  3. An ELN-2022 risk hint derived from observed DNA + cytogenetic fusions.
  4. A compliant `amlmm.agent.AgentResult` (`domain="genetic"`, `grounding="deterministic_fact"`,
     `independence="independent"`) ready to append to `amlmm.ledger.Ledger`.
"""
from __future__ import annotations

import gzip
import os
import re
from typing import Any

from ..agent import AgentResult

AML_DRIVER_GENES = {
    "NPM1", "FLT3", "DNMT3A", "IDH1", "IDH2", "TET2", "TP53", "NRAS", "KRAS",
    "RUNX1", "ASXL1", "SRSF2", "SF3B1", "U2AF1", "CEBPA", "KIT", "WT1", "PTPN11",
    "BCOR", "STAG2", "EZH2", "PHF6", "RAD21", "SMC1A", "SMC3", "CBL", "CSF3R",
    "JAK2", "BRAF", "ETV6", "GATA2", "DDX41", "ZRSR2", "KMT2A",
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


def _clonality(vaf: float | None) -> str:
    if vaf is None:
        return "unknown"
    if vaf >= 0.20:
        return "dominant"
    if vaf >= 0.05:
        return "subclonal"
    return "low_vaf"


def _has_codon(p: str, *patterns: str) -> bool:
    return any(pat in p for pat in patterns)


def _canonical_token(gene: str, hgvsp: str = "", variant_type: str = "", ref: str = "", alt: str = "") -> str:
    """Map (gene, HGVSp, ref/alt) to MOSAIC's allele-specific token (supports 1-letter and 3-letter HGVS)."""
    g = str(gene).strip().upper()
    p = str(hgvsp or "").upper()
    vt = str(variant_type or "").upper()
    if g == "FLT3":
        if "ITD" in p or "ITD" in vt or (len(alt) - len(ref) >= 9 and not _has_codon(p, "D835", "ASP835", "I836", "ILE836")):
            return "FLT3_ITD"
        if _has_codon(p, "D835", "ASP835", "I836", "ILE836", "Y842", "TYR842", "TKD"):
            return "FLT3_TKD"
        return "FLT3"
    if g == "IDH1":
        return "IDH1_R132" if _has_codon(p, "R132", "ARG132") else "IDH1"
    if g == "IDH2":
        if _has_codon(p, "R140", "ARG140"):
            return "IDH2_R140"
        if _has_codon(p, "R172", "ARG172"):
            return "IDH2_R172"
        return "IDH2"
    if g == "KIT":
        return "KIT_D816" if _has_codon(p, "D816", "ASP816") else "KIT"
    if g == "DNMT3A":
        return "DNMT3A_R882" if _has_codon(p, "R882", "ARG882") else "DNMT3A"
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
    if g == "U2AF1" and _has_codon(p, "S34", "SER34"):
        return "U2AF1_S34"
    if g == "SF3B1" and _has_codon(p, "K700", "LYS700"):
        return "SF3B1_K700"
    if g == "BRAF" and _has_codon(p, "V600", "VAL600"):
        return "BRAF_V600"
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


def _extract_vaf_dp(info: dict[str, str], fmt_keys: list[str], sample_vals: list[str]) -> tuple[float | None, int | None]:
    fmap = dict(zip(fmt_keys, sample_vals)) if fmt_keys and sample_vals else {}
    dp = None
    for k in ("DP",):
        raw = fmap.get(k) or info.get(k)
        if raw and raw != ".":
            try:
                dp = int(float(raw.split(",")[0]))
                break
            except ValueError:
                pass
    vaf = None
    for k in ("AF", "VAF", "FA"):
        raw = fmap.get(k) or info.get(k)
        if raw and raw != ".":
            try:
                vaf = float(raw.split(",")[0])
                if vaf > 1.0:
                    vaf /= 100.0
                break
            except ValueError:
                pass
    if vaf is None and "AD" in fmap and fmap["AD"] != ".":
        parts = fmap["AD"].split(",")
        if len(parts) >= 2:
            try:
                r0, r1 = float(parts[0]), float(parts[1])
                tot = r0 + r1
                if tot > 0:
                    vaf = r1 / tot
                    if dp is None:
                        dp = int(tot)
            except ValueError:
                pass
    return vaf, dp


def parse_vcf_variants(path: str, min_vaf: float = 0.02, min_dp: int = 10, pass_only: bool = True) -> list[dict[str, Any]]:
    """Parse annotated somatic VCF (.vcf / .vcf.gz) for AML driver variants (SnpEff ANN, VEP CSQ, or GENE/AA INFO)."""
    variants = []
    with _open_text(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom, pos, _vid, ref, alt, _qual, flt, info_s = cols[:8]
            if pass_only and flt not in ("PASS", ".", ""):
                continue
            info = _extract_info(info_s)
            fmt_keys = cols[8].split(":") if len(cols) >= 10 else []
            sample_vals = cols[9].split(":") if len(cols) >= 10 else []

            gene = info.get("GENE") or info.get("SYMBOL") or ""
            hgvsp = info.get("HGVSP") or info.get("AA") or info.get("PROTEIN") or ""
            consequence = info.get("CONSEQUENCE") or info.get("TYPE") or ""

            if not gene and "ANN" in info:
                ann_parts = info["ANN"].split(",")[0].split("|")
                if len(ann_parts) >= 4:
                    consequence = consequence or ann_parts[1]
                    gene = ann_parts[3]
                if len(ann_parts) >= 11:
                    hgvsp = hgvsp or ann_parts[10]
            if not gene and "CSQ" in info:
                csq_parts = info["CSQ"].split(",")[0].split("|")
                if len(csq_parts) >= 4:
                    consequence = consequence or csq_parts[1]
                    gene = csq_parts[3]
                if len(csq_parts) >= 11:
                    hgvsp = hgvsp or csq_parts[10]

            g_up = str(gene).strip().upper()
            if g_up not in AML_DRIVER_GENES:
                continue
            vaf, dp = _extract_vaf_dp(info, fmt_keys, sample_vals)
            if vaf is not None and vaf < min_vaf:
                continue
            if dp is not None and dp < min_dp:
                continue

            tok = _canonical_token(g_up, hgvsp=hgvsp, variant_type=consequence, ref=ref, alt=alt)
            variants.append({
                "gene": g_up,
                "token": tok,
                "chrom": chrom,
                "pos": int(pos) if pos.isdigit() else pos,
                "ref": ref,
                "alt": alt,
                "hgvsp": hgvsp or None,
                "consequence": consequence or None,
                "vaf": None if vaf is None else round(float(vaf), 4),
                "dp": dp,
                "clonality": _clonality(vaf),
                "source": "vcf",
            })
    return variants


def parse_maf_variants(path: str, min_vaf: float = 0.02) -> list[dict[str, Any]]:
    """Parse standard somatic MAF (.maf / .tsv) for AML driver variants."""
    import pandas as pd
    df = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    col_map = {c.lower(): c for c in df.columns}
    gene_c = col_map.get("hugo_symbol") or col_map.get("gene")
    if not gene_c:
        raise ValueError(f"MAF {path} missing Hugo_Symbol/gene column")
    p_c = col_map.get("hgvsp_short") or col_map.get("hgvsp") or col_map.get("protein_change")
    vc_c = col_map.get("variant_classification") or col_map.get("consequence")
    vaf_c = col_map.get("vaf") or col_map.get("t_vaf") or col_map.get("tumor_vaf")
    t_alt_c = col_map.get("t_alt_count")
    t_dp_c = col_map.get("t_depth")

    out = []
    for _, row in df.iterrows():
        g = str(row.get(gene_c) or "").strip().upper()
        if g not in AML_DRIVER_GENES:
            continue
        vc = str(row.get(vc_c) or "") if vc_c else ""
        if vc.lower() in ("silent", "intron", "3'utr", "5'utr", "igr"):
            continue
        hgvsp = str(row.get(p_c) or "") if p_c else ""
        vaf = None
        dp = None
        if vaf_c and row.get(vaf_c) is not None:
            try:
                vaf = float(row[vaf_c])
                if vaf > 1.0:
                    vaf /= 100.0
            except (TypeError, ValueError):
                pass
        if t_dp_c and row.get(t_dp_c) is not None:
            try:
                dp = int(float(row[t_dp_c]))
            except (TypeError, ValueError):
                pass
        if vaf is None and t_alt_c and dp and dp > 0:
            try:
                vaf = float(row[t_alt_c]) / float(dp)
            except (TypeError, ValueError):
                pass
        if vaf is not None and vaf < min_vaf:
            continue
        tok = _canonical_token(g, hgvsp=hgvsp, variant_type=vc)
        out.append({
            "gene": g,
            "token": tok,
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
            sr1 = int(float(row.get(cols.get("split_reads1", ""), 0) or 0))
            sr2 = int(float(row.get(cols.get("split_reads2", ""), 0) or 0))
            disc = int(float(row.get(cols.get("discordant_mates", ""), 0) or 0))
            support = sr1 + sr2 + disc
            conf = str(row.get(cols.get("confidence", ""), "unknown")).lower()
            caller = "arriba"
        else:
            fn = str(row[cols.get("fusionname") or cols["fusion_name"]])
            parts = re.split(r"--|::|/", fn)
            if len(parts) < 2:
                continue
            g1, g2 = parts[0].strip().upper(), parts[1].strip().upper()
            jr = int(float(row.get(cols.get("junctionreadcount", ""), 0) or 0))
            sf = int(float(row.get(cols.get("spanningfragcount", ""), 0) or 0))
            support = jr + sf
            conf = "high" if support >= 10 else ("medium" if support >= 5 else "low")
            caller = "star_fusion"

        if support < min_support_reads:
            continue
        if conf == "low":
            continue

        pair = {g1, g2}
        cyto_flag, canonical, eln_tier, emergency = None, f"{g1}::{g2}", None, False
        for rule_genes, flag, disp, tier, emerg in FUSION_RULES:
            if pair == rule_genes:
                cyto_flag, canonical, eln_tier, emergency = flag, disp, tier, emerg
                break
        if cyto_flag is None:
            if "KMT2A" in pair:
                cyto_flag, eln_tier = "kmt2a", "Adverse"
            elif "NUP98" in pair:
                cyto_flag, eln_tier = "nup98_rearranged", "Adverse"
            elif "MECOM" in pair or "EVI1" in pair:
                cyto_flag, eln_tier = "inv3", "Adverse"

        if cyto_flag is not None:
            fusions.append({
                "gene1": g1,
                "gene2": g2,
                "fusion": canonical,
                "cyto_flag": cyto_flag,
                "eln_tier": eln_tier,
                "emergency": emergency,
                "support_reads": support,
                "confidence": conf,
                "caller": caller,
            })
    return fusions


def infer_eln2022_hint(variants: list[dict[str, Any]], fusions: list[dict[str, Any]]) -> dict[str, Any]:
    """Deterministic ELN-2022 risk hint from observed DNA variants + RNA-seq fusions."""
    tokens = {v["token"] for v in variants}
    genes = {v["gene"] for v in variants}
    flags = {f["cyto_flag"] for f in fusions}
    reasons = []

    if "t15_17" in flags:
        return {"eln_2022": "Favorable (APL — Urgent ATRA/ATO)", "emergency": True,
                "reasons": ["PML::RARA fusion detected (acute promyelocytic leukemia)"]}

    adverse_genes = {"TP53", "ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2"}
    adverse_flags = {"inv3", "t6_9", "t9_22", "nup98_rearranged"}
    has_cbf = bool(flags & {"inv16", "t8_21"})
    has_npm1 = "NPM1" in genes
    has_flt3_itd = "FLT3_ITD" in tokens
    adv_muts = sorted(genes & adverse_genes)
    adv_cyto = sorted(flags & adverse_flags)

    if has_cbf:
        reasons.append("Core-binding factor fusion (" + ", ".join(sorted(flags & {"inv16", "t8_21"})) + ")")
        if "KIT_D816" in tokens:
            reasons.append("Co-occurring KIT D816 mutation (increased relapse risk)")
        return {"eln_2022": "Favorable", "emergency": False, "reasons": reasons}
    if has_npm1 and not has_flt3_itd and "TP53" not in genes:
        return {"eln_2022": "Favorable", "emergency": False, "reasons": ["NPM1 mutated without FLT3-ITD"]}
    if "TP53" in genes or adv_cyto or (adv_muts and not has_npm1):
        if "TP53" in genes:
            reasons.append("TP53 mutation")
        if adv_cyto:
            reasons.append("Adverse fusion: " + ", ".join(adv_cyto))
        if adv_muts:
            reasons.append("Myelodysplasia-related gene mutation(s): " + ", ".join(adv_muts))
        return {"eln_2022": "Adverse", "emergency": False, "reasons": reasons}
    if has_flt3_itd or "kmt2a" in flags:
        reasons.append("FLT3-ITD or KMT2A::MLLT3 (ELN-2022 Intermediate)")
        return {"eln_2022": "Intermediate", "emergency": False, "reasons": reasons}
    return {"eln_2022": "Intermediate", "emergency": False,
            "reasons": ["No defining favorable or adverse lesion detected in panel"]}


def build_genetic_witness_result(
    variants: list[dict[str, Any]] | None = None,
    fusions: list[dict[str, Any]] | None = None,
    witness_name: str = "dna_rna_sequencing",
) -> AgentResult:
    """Wrap parsed VCF/MAF variants and RNA fusions into a deterministic MOSAIC `AgentResult`."""
    variants = list(variants or [])
    fusions = list(fusions or [])

    present_tokens = sorted({v["token"] for v in variants} | {f["cyto_flag"] for f in fusions})
    present_genes = sorted({v["gene"] for v in variants} | {f["cyto_flag"] for f in fusions})
    eln = infer_eln2022_hint(variants, fusions)

    targetable = {}
    for v in variants:
        if v["gene"] in {"FLT3", "IDH1", "IDH2", "NPM1", "KIT", "TP53", "BRAF", "KMT2A"}:
            targetable[v["token"]] = {"vaf": v.get("vaf"), "clonality": v.get("clonality"), "hgvsp": v.get("hgvsp")}
    for f in fusions:
        if f["cyto_flag"] in {"t15_17", "inv16", "t8_21", "kmt2a", "t9_22"}:
            targetable[f["cyto_flag"]] = {"fusion": f["fusion"], "support_reads": f["support_reads"]}

    notes = []
    if eln["emergency"]:
        notes.append("CLINICAL EMERGENCY: PML::RARA fusion detected -> initiate ATRA immediately and confirm by FISH/RT-PCR.")
    for v in variants:
        vaf_s = f" (VAF {v['vaf']:.1%}, {v['clonality']})" if v.get("vaf") is not None else ""
        notes.append(f"Sequenced {v['token']}{vaf_s}")
    for f in fusions:
        notes.append(f"RNA fusion {f['fusion']} ({f['cyto_flag']}, {f['support_reads']} reads, {f['caller']})")

    evidence = {
        "status": "ok",
        "present": present_genes,
        "present_tokens": present_tokens,
        "variants": variants,
        "fusions": fusions,
        "targetable": targetable,
        "eln_2022_hint": eln,
        "therapy_biomarkers": present_tokens,
        "validation_claims": (["cytogenetics"] if fusions else []),
        "descriptive_context": notes[:12],
    }
    opinion = {
        "reliability_weight": 1.0,
        "confidence": 0.99 if present_tokens else 0.70,
        "summary": (
            f"Observed {len(variants)} somatic AML driver variant(s) and {len(fusions)} cytogenetic fusion(s); "
            f"ELN-2022 hint: {eln['eln_2022']}."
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
