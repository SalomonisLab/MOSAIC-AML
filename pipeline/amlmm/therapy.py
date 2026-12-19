"""Therapy hypotheses + confirmatory tests — closes the loop from a MOSAIC-AML call to an action.

RESEARCH DECISION SUPPORT ONLY. Everything here is a hypothesis generated from drivers that were
either PREDICTED from expression (never sequenced — must be confirmed before they mean anything) or
SUPPLIED as known calls. This is not medical advice and is not a prescribing tool.

Two panels are produced from a report's mutation calls:
  * treatments — per driver, the targeted agents that driver implicates, with an evidence tier and a
    clear predicted-vs-confirmed status. Keyed at the VARIANT level where the variant changes the drug
    (e.g. FLT3-ITD vs FLT3-TKD: type-II inhibitors like quizartinib do not cover TKD; gilteritinib does).
  * tests — what to order to confirm/refute the calls, prioritised. Deliberately also recommends testing
    HIGH-VALUE actionable drivers the model is UNRELIABLE about (abstain / low AUROC): the point of the
    loop is to sequence exactly what the model can't settle.

The loop closes by feeding confirmed results back in via `--mutations`, which engages the deterministic
genetic anchor on the next run.
"""
from __future__ import annotations
import json
import os

_D = lambda name, cls, tier, note="": {"drug": name, "class": cls, "tier": tier, "note": note}

# ---- variant-level rules (the variant changes the answer) -----------------------------------------
BY_CATEGORY = {
    "FLT3_ITD": {
        "drugs": [_D("gilteritinib", "FLT3 inhibitor (type I)", "approved · R/R", "covers ITD and TKD"),
                  _D("midostaurin", "FLT3 inhibitor (type I)", "approved · newly dx + chemo"),
                  _D("quizartinib", "FLT3 inhibitor (type II)", "approved · newly dx, ITD", "ITD only — no TKD activity")],
        "test": "FLT3-ITD PCR with allelic ratio",
        "why": "ITD allelic ratio guides inhibitor choice and transplant decisions",
    },
    "FLT3_TKD_D835/I836": {
        "drugs": [_D("gilteritinib", "FLT3 inhibitor (type I)", "approved · R/R", "type I — active against TKD"),
                  _D("midostaurin", "FLT3 inhibitor (type I)", "approved · newly dx + chemo")],
        "test": "FLT3 TKD (D835/I836) sequencing",
        "why": "type-II inhibitors (quizartinib) are NOT active against TKD — the variant changes the drug",
    },
    "FLT3_other_TKD_or_JM": {
        "drugs": [_D("gilteritinib", "FLT3 inhibitor (type I)", "approved · R/R")],
        "test": "FLT3 full-gene NGS", "why": "non-canonical FLT3 activation; confirm the exact residue",
    },
    "IDH1_R132": {
        "drugs": [_D("ivosidenib", "IDH1 inhibitor", "approved"),
                  _D("olutasidenib", "IDH1 inhibitor", "approved")],
        "test": "IDH1 R132 hotspot NGS", "why": "IDH1 inhibitors require a confirmed R132 variant",
    },
    "IDH2_R140": {
        "drugs": [_D("enasidenib", "IDH2 inhibitor", "approved")],
        "test": "IDH2 R140/R172 hotspot NGS", "why": "IDH2 inhibitor requires a confirmed variant",
    },
    "IDH2_R172": {
        "drugs": [_D("enasidenib", "IDH2 inhibitor", "approved")],
        "test": "IDH2 R140/R172 hotspot NGS", "why": "IDH2 inhibitor requires a confirmed variant",
    },
    "NPM1_exon12_frameshift": {
        "drugs": [_D("intensive 7+3 chemo (fit) / HMA + venetoclax (unfit)", "frontline standard of care", "guideline · newly dx"),
                  _D("revumenib / ziftomenib", "menin inhibitor", "approved / trial · R/R NPM1-mutant")],
        "test": "NPM1 exon-12 PCR", "why": "favorable-risk driver (in FLT3-ITD-negative AML) and best MRD marker",
    },
    "KMT2A_fusion": {
        "drugs": [_D("revumenib", "menin inhibitor", "approved · R/R KMT2A-rearranged")],
        "test": "karyotype + KMT2A FISH / fusion RNA panel", "why": "identifies the partner and confirms rearrangement",
    },
    "KMT2A_PTD": {
        "drugs": [_D("menin inhibitor", "menin inhibitor", "investigational · KMT2A-PTD")],
        "test": "KMT2A-PTD assay", "why": "PTD is missed by standard SNV panels",
    },
    "KIT_D816": {
        "drugs": [_D("avapritinib", "KIT inhibitor", "approved (SM) · CBF-AML investigational"),
                  _D("dasatinib", "multi-kinase / KIT", "investigational · CBF-AML")],
        "test": "KIT D816 NGS (CBF-AML context)", "why": "KIT mutation worsens CBF-AML prognosis; note KIT D816 is resistant to imatinib",
    },
    "JAK2_V617F": {
        "drugs": [_D("ruxolitinib", "JAK1/2 inhibitor", "approved (MPN) · secondary-AML context")],
        "test": "JAK2 V617F PCR", "why": "suggests an MPN-derived / secondary AML",
    },
    "TP53_hotspot_DBD": {
        "drugs": [_D("clinical trial", "—", "preferred", "no approved TP53-directed agent"),
                  _D("HMA (with/without venetoclax)", "hypomethylating +/- BCL2", "standard option · limited OS benefit",
                     "VIALE-A showed no OS gain for AZA+Ven over AZA alone in TP53-mutant AML")],
        "test": "TP53 NGS + karyotype/FISH (allelic state)", "why": "adverse risk; allelic state (mono vs bi) drives prognosis",
    },
    "TP53_LOF/splice/frameshift": {
        "drugs": [_D("clinical trial", "—", "preferred", "no approved TP53-directed agent"),
                  _D("HMA (with/without venetoclax)", "hypomethylating +/- BCL2", "standard option · limited OS benefit",
                     "VIALE-A showed no OS gain for AZA+Ven over AZA alone in TP53-mutant AML")],
        "test": "TP53 NGS + karyotype/FISH (allelic state)", "why": "adverse risk; commonly with complex karyotype",
    },
    "CEBPA_bZIP": {
        "drugs": [_D("intensive 7+3 + HiDAC consolidation", "standard chemotherapy", "guideline · ELN-2022 favorable",
                     "in-frame bZIP CEBPA mutations confer favorable risk in fit patients without adverse cytogenetics")],
        "test": "CEBPA full-exon NGS (confirm in-frame bZIP domain)", "why": "ELN-2022 favorable-risk marker (confirm karyotype)",
    },
    "BRAF_V600": {
        "drugs": [_D("vemurafenib / dabrafenib + trametinib", "BRAF / MEK inhibitor", "investigational · BRAF V600 AML",
                     "BRAF V600-specific only; BRAF inhibitors are contraindicated in RAS-mutant / BRAF-wild-type AML")],
        "test": "BRAF V600 hotspot NGS", "why": "rare targetable BRAF V600 driver; confirm exact V600 residue before considering BRAF inhibition",
    },
}

# splicing factors — investigational repositioning target (note: first-gen H3B-8800 discontinued after Phase 1)
for _c in ("SF3B1_K700", "SF3B1_K666", "U2AF1_S34", "U2AF1_Q157/R156", "SRSF2", "SRSF2_P95", "ZRSR2"):
    BY_CATEGORY[_c] = {
        "drugs": [_D("clinical trial (next-gen spliceosome / RBM39 / PRMT5)", "splicing-targeted", "investigational",
                     "preclinical/early-phase repositioning target in spliceosome-mutant AML")],
        "test": "splicing-factor NGS (SF3B1 / SRSF2 / U2AF1 / ZRSR2)",
        "why": "ELN-2022 myelodysplasia-related adverse-risk marker; confirm by NGS",
    }

# cytogenetic categories. The shipped bulk caller has none of these; a cohort adapter
# (amlmm/cohort_adapter.py) can add them. Wording follows knowledge/biomarker_drug.tsv.
BY_CATEGORY.update({
    "t15_17": {
        "drugs": [_D("ATRA + arsenic trioxide", "differentiation therapy", "guideline · APL")],
        "test": "PML::RARA FISH / RT-PCR — same day",
        "why": "APL is a coagulopathy emergency; guideline practice starts ATRA on clinical suspicion while "
               "confirmation is pending",
    },
    "inv16": {
        "drugs": [_D("intensive 7+3 + gemtuzumab ozogamicin", "chemo + anti-CD33 ADC", "guideline · favorable CBF-AML",
                     "Category 1 OS benefit with GO + HiDAC consolidation")],
        "test": "CBFB::MYH11 FISH / RT-PCR", "why": "favorable-risk CBF-AML; the fusion transcript is the MRD marker",
    },
    "t8_21": {
        "drugs": [_D("intensive 7+3 + gemtuzumab ozogamicin", "chemo + anti-CD33 ADC", "guideline · favorable CBF-AML",
                     "Category 1 OS benefit with GO + HiDAC consolidation")],
        "test": "RUNX1::RUNX1T1 FISH / RT-PCR", "why": "favorable-risk CBF-AML; the fusion transcript is the MRD marker",
    },
    "del7": {
        "drugs": [_D("HMA + venetoclax", "hypomethylating + BCL2", "heuristic · adverse risk"),
                  _D("allogeneic transplant / clinical trial", "—", "consider")],
        "test": "karyotype + chromosome 7 FISH", "why": "monosomy 7 / del(7q) is ELN adverse-risk",
    },
    "complex": {
        "drugs": [_D("HMA + venetoclax", "hypomethylating + BCL2", "heuristic · adverse risk"),
                  _D("allogeneic transplant / clinical trial", "—", "consider")],
        "test": "karyotype + FISH panel (and TP53 NGS)", "why": "complex karyotype is ELN adverse-risk, often TP53-mutant",
    },
    "trisomy8": {
        "drugs": [_D("standard of care", "—", "prognostic")],
        "test": "karyotype + chromosome 8 FISH", "why": "common secondary lesion; no targeted agent",
    },
    "inv3": {
        "drugs": [_D("clinical trial", "—", "preferred", "no effective targeted agent")],
        "test": "karyotype + MECOM FISH", "why": "inv(3)/t(3;3) MECOM rearrangement is ELN adverse-risk",
    },
    "t9_22": {
        "drugs": [_D("dasatinib / ponatinib + AML therapy", "BCR-ABL1 TKI", "guideline · BCR::ABL1 AML")],
        "test": "BCR::ABL1 FISH / RT-PCR", "why": "BCR::ABL1 AML is ELN-2022 adverse-risk and requires TKI addition",
    },
    "t6_9": {
        "drugs": [_D("allogeneic transplant / clinical trial", "—", "consider · ELN adverse")],
        "test": "karyotype + DEK::NUP214 FISH / RT-PCR", "why": "t(6;9) DEK::NUP214 is ELN-2022 adverse-risk (frequently co-occurs with FLT3-ITD)",
    },
    "nup98_rearranged": {
        "drugs": [_D("revumenib / menin inhibitor (clinical trial)", "menin inhibitor", "investigational · NUP98-rearranged")],
        "test": "NUP98 FISH / RNA fusion confirmation", "why": "NUP98 rearrangement is an AML-defining finding (HOXA/MEIS1-driven, menin-inhibitor trials); it is NOT an ELN-2022 risk criterion, so it does not set the ELN category",
    },
    "kmt2a": {
        "drugs": [_D("revumenib", "menin inhibitor", "approved · R/R KMT2A-rearranged")],
        "test": "karyotype + KMT2A FISH / fusion RNA panel", "why": "identifies the partner and confirms rearrangement",
    },
})

# ---- gene-level fallback (variant doesn't change the answer) --------------------------------------
_RAS = {
    "drugs": [_D("trametinib", "MEK inhibitor", "investigational · RAS-pathway"),
              _D("SHP2 inhibitor", "SHP2", "investigational")],
    "test": "RAS-pathway NGS (NRAS/KRAS/PTPN11/NF1/CBL)",
    "why": "RAS-pathway activation is linked to venetoclax resistance and relapse",
}
BY_GENE = {
    "NRAS": _RAS, "KRAS": _RAS, "PTPN11": _RAS, "NF1": _RAS, "CBL": _RAS,
    "DNMT3A": {"drugs": [_D("hypomethylating agent (unfit / non-intensive context)", "HMA", "context / investigational")],
               "test": "DNMT3A NGS (R882 vs non-R882)",
               "why": "R882 is the functionally distinct hotspot; HMA consideration applies to older/unfit patients"},
    "ASXL1": {"drugs": [_D("standard of care", "—", "prognostic")], "test": "myeloid NGS panel",
              "why": "adverse-risk marker (ELN); no targeted agent"},
    "RUNX1": {"drugs": [_D("standard of care", "—", "prognostic")], "test": "myeloid NGS panel",
              "why": "adverse-risk marker (ELN); no targeted agent"},
    "TET2": {"drugs": [_D("hypomethylating agent (unfit / non-intensive context)", "HMA", "context / investigational")],
             "test": "myeloid NGS panel", "why": "clonal-haematopoiesis driver; HMA context for non-intensive patients"},
    "WT1": {"drugs": [_D("standard of care", "—", "prognostic")], "test": "myeloid NGS panel + WT1 MRD",
            "why": "WT1 transcript can serve as an MRD marker"},
}

# always-order baseline workup
BASELINE_TESTS = [
    {"test": "Karyotype + FISH", "why": "cytogenetic risk (inv16, t(8;21), -5/-7, complex) — bulk/pseudobulk RNA fusion signatures are screening leads only and must be confirmed by karyotype/FISH",
     "priority": "baseline"},
    {"test": "Targeted myeloid NGS panel", "why": "the ground truth this panel's predictions must be confirmed against",
     "priority": "baseline"},
    {"test": "Flow cytometry immunophenotype", "why": "blast %, lineage, and an MRD baseline", "priority": "baseline"},
]

ABSTAIN_AUC = 0.65        # below this the model is unreliable for that category
# Evidence grade of a PREDICTED (unsequenced) driver, from its model's AUROC. A drug is suggested only for
# strong or moderate predictions whose calibrated posterior probability meets MIN_THERAPY_CAL_PROB;
# lower-confidence predicted hits become confirmatory NGS tests instead of therapy suggestions (Round 4 H1 fix).
STRONG_AUC, MODERATE_AUC = 0.90, 0.75
MIN_THERAPY_CAL_PROB = 0.40


def _eff_auc_with_source(p):
    """Explicit None-safe AUROC fallback returning `(auroc, source_label)` so BeatAML internal CV
    is NEVER misrepresented as external held-out AUROC and NEVER overrides a weaker measured
    external gene-level AUROC (Round 5 C3 fix — prevents KRAS_G13 / IDH2_R172 CV-overfit upgrades)."""
    if p.get("external_auroc") is not None:
        return float(p["external_auroc"]), "external AUROC"
    if p.get("external_gene_auroc") is not None:
        eg = float(p["external_gene_auroc"])
        cv = p.get("cv_auroc")
        # Conservative ceiling: external gene-level AUROC constrains overfit small-n BeatAML CV!
        eff = min(eg, float(cv)) if isinstance(cv, (int, float)) else eg
        return eff, "external gene AUROC"
    if p.get("heldout_auc") is not None:
        return float(p["heldout_auc"]), "held-out AUROC"
    if p.get("cv_auroc") is not None:
        return float(p["cv_auroc"]), "BeatAML CV AUROC"
    return None, "unmeasured"


def _eff_auc(p):
    """Explicit None-safe AUROC fallback: external_auroc -> heldout_auc -> cv_auroc."""
    return _eff_auc_with_source(p)[0]


def evidence_grade(auc):
    """'strong' (AUROC >= 0.90), 'moderate' (>= 0.75), 'weak' (below), or 'unknown' when no AUROC is recorded."""
    if not isinstance(auc, (int, float)):
        return "unknown"
    return "strong" if auc >= STRONG_AUC else ("moderate" if auc >= MODERATE_AUC else "weak")


def _predicted_status(auc, auc_source="BeatAML CV AUROC"):
    g = evidence_grade(auc)
    return "PREDICTED (%s evidence%s) — confirm before acting" % (
        g, "" if g == "unknown" else ", %s %.2f" % (auc_source, auc))


def _gene_of(cat):
    return str(cat).split("_")[0].split("-")[0].upper()


def _rule_for(cat):
    r = BY_CATEGORY.get(cat)
    if r:
        return r, "variant"
    r = BY_GENE.get(_gene_of(cat))
    return (r, "gene") if r else (None, None)


def _fallback_explanation(t, co_drivers):
    """Deterministic explanation — always present, and what you get with --no-llm."""
    drugs = ", ".join(d["drug"] for d in t.get("drugs", []))
    conf = t.get("confidence")
    auc = t.get("reliability_auc")
    if t.get("predicted"):
        basis = ("This driver was PREDICTED from expression (model score %s, reliability AUROC %s) and has "
                 "NOT been sequenced — %s is implicated only if the call is confirmed."
                 % ("%.2f" % conf if isinstance(conf, (int, float)) else "n/a",
                    "%.2f" % auc if isinstance(auc, (int, float)) else "n/a", drugs))
    else:
        basis = "This driver was sequenced and confirmed, which is what implicates %s." % drugs
    why = t.get("rationale") or ""
    co = ""
    if co_drivers:
        co = " Co-occurring calls on this sample: %s." % ", ".join(co_drivers[:4])
    return (basis + (" " + why if why else "") + co).strip()


def _agent_json(client, prompt, max_tokens):
    """Ask for JSON WITHOUT response_format, then parse leniently.

    llm.py's chat_json() forces response_format={"type":"json_object"}; vllm/gpt-oss stalls on that
    guided decoding and the request dies at the 180s timeout. Plain completions come back in ~2s and do
    emit valid JSON when asked for it — so ask plainly and tolerate fences / trailing prose.
    """
    txt = client.chat(prompt, max_tokens=max_tokens)
    s = (txt or "").strip()
    if "```" in s:                                    # strip a ```json fence if present
        parts = s.split("```")
        for p in parts:
            p = p.strip()
            if p.lower().startswith("json"):
                p = p[4:].strip()
            if p.startswith("{"):
                s = p
                break
    i, j = s.find("{"), s.rfind("}")                  # tolerate prose around the object
    if i >= 0 and j > i:
        s = s[i:j + 1]
    return json.loads(s)


def explain_treatments(client, treatments, context=None):
    """Agent narration for WHY each implicated therapy follows from the driver.

    Constrained exactly like the arbiter's narrator: the deterministic rules ALREADY chose the drugs.
    The agent may only EXPLAIN them — it must not add, drop or substitute an agent, must not invent
    evidence, and must not treat a PREDICTED driver as confirmed. Every treatment gets a deterministic
    explanation first, so a missing/failed LLM degrades to a real answer rather than nothing.
    """
    if not treatments:
        return treatments
    co = [t["driver"] for t in treatments]
    for t in treatments:                                   # deterministic baseline for every row
        t["explanation"] = _fallback_explanation(t, [c for c in co if c != t["driver"]])
        t["explained_by"] = "rules"
    if client is None:
        return treatments

    brief = [{"driver": t["driver"], "status": t["status"], "model_score": t.get("confidence"),
              "reliability_auroc": t.get("reliability_auc"),
              "drugs": [d["drug"] for d in t.get("drugs", [])],
              "drug_tiers": [d.get("tier") for d in t.get("drugs", [])],
              "rule_rationale": t.get("rationale")} for t in treatments]
    allowed = {t["driver"]: {d["drug"] for d in t.get("drugs", [])} for t in treatments}
    try:
        out = _agent_json(client,
            "You are the AML tumor-board pharmacologist. A deterministic rule engine has ALREADY decided "
            "which agents each driver implicates; your ONLY job is to explain WHY, for a clinician. "
            "Panel (with this patient's evidence): %s. %s"
            "For each driver write 2-3 sentences: what the driver does biologically, why THOSE agents "
            "follow from it, and how much weight to put on it given the evidence shown. "
            "HARD RULES: (1) never name an agent that is not in that driver's drug list; (2) never add, "
            "drop or substitute a therapy; (3) if status says PREDICTED, state plainly that it is "
            "inferred from expression and must be confirmed by sequencing before it guides treatment; "
            "(4) invent no evidence, numbers or trial claims beyond what is given. "
            'Return ONLY JSON {"explanations": {"<driver>": "<text>"}}.'
            % (json.dumps(brief, default=str)[:3000],
               ("Sample context: %s. " % json.dumps(context, default=str)[:400]) if context else ""),
            # bounded budget: llm.py defaults to 500k, which vllm will not finish
            int(os.environ.get("AMLMM_THERAPY_MAX_TOKENS", "3000")))
        got = out.get("explanations") or {}
        for t in treatments:
            txt = got.get(t["driver"])
            if not isinstance(txt, str) or not txt.strip():
                continue
            # honesty guard: reject narration that names a drug outside this driver's decided list
            low = txt.lower()
            other = set()
            for d2, ds in allowed.items():
                if d2 == t["driver"]:
                    continue
                other |= ds
            leaked = [x for x in sorted(other - allowed[t["driver"]]) if x.lower() in low and len(x) > 4]
            if leaked:
                continue                                   # keep the deterministic text instead
            if t.get("predicted") and "confirm" not in low and "sequenc" not in low:
                txt = txt.strip() + " (Predicted from expression — confirm by sequencing before acting.)"
            t["explanation"] = txt.strip()[:900]
            t["explained_by"] = "agent"
    except Exception:
        pass                                               # deterministic explanations already in place
    return treatments


def build_panels(predictions, supplied=None, client=None, context=None, class_calls=None):
    """predictions: the report's mutation_predictions list (each: mutation, call, probability,
    confidence, heldout_auc/cv_auroc). supplied: user-provided (sequenced) drivers, gene-level.
    class_calls: CohortAdapter.drug_classes() output. A drug class with an available class call is
    suggested from that call, not from its trigger mutations' own calls; sequenced drivers are unaffected.
    -> {"treatments": [...], "tests": [...], "note": ...}"""
    preds = list(predictions or [])
    classes = [c for c in (class_calls or []) if c.get("available")]

    def _governed(cat):                       # the drug-class model decides for this predicted driver
        return next((c for c in classes if cat in c.get("categories", [])), None)
    supplied = [str(s).upper() for s in (supplied or [])]
    sup_set = set(supplied)

    def _is_non_actionable_tok(t):
        tu = str(t).upper()
        return tu.endswith("_OTHER") or tu.endswith("_SNV")

    def _exact(cat):
        """True if exact variant category was supplied, OR `cat` is a whole-gene category
        (no variant suffix, e.g. SRSF2/DNMT3A/ASXL1) and a canonical variant of that gene
        (e.g. SRSF2_P95) was sequenced (Round 6 H3)."""
        cu = str(cat).upper()
        if cu in sup_set:
            return True
        if "_" not in cu and "/" not in cu:
            return any(
                s.startswith(cu + "_") and not _is_non_actionable_tok(s)
                for s in sup_set
            )
        return False

    def _bare_gene_sup(cat):
        """True ONLY when the bare gene token (e.g. 'FLT3') was supplied without specifying the variant."""
        return _gene_of(cat) in sup_set

    def _confirmed_for_rule(cat):
        """Variant-level categories require exact variant confirmation; whole-gene categories accept gene supply."""
        if _exact(cat):
            return True
        return ("_" not in str(cat) and "/" not in str(cat)) and _bare_gene_sup(cat)

    treatments, tests, seen_t, seen_x = [], [], set(), set()

    # 1) drivers the model CALLS PRESENT (confident), or whose exact variant was SUPPLIED -> therapy
    #    NB a bare GENE-level supply (e.g. "FLT3") must NOT bypass the <40% calibrated filter on a
    #    specific variant class (e.g. FLT3_TKD) or mark variant-specific sequencing as "done" (Round 7 M4).
    for p in preds:
        cat = p.get("mutation")
        conf_ok = str(p.get("confidence", "")) == "ok"
        called = p.get("call") == "present"
        if not ((called and conf_ok) or _exact(cat)):
            continue
        if not _confirmed_for_rule(cat) and _governed(cat):
            continue
        rule, level = _rule_for(cat)
        if not rule:
            continue
        key = (cat,)
        if key in seen_t:
            continue
        seen_t.add(key)
        auc, auc_src = _eff_auc_with_source(p)
        cal_p = p.get("calibrated_probability")
        exact_confirmed = _confirmed_for_rule(cat)
        low_cal_prob = (not exact_confirmed and isinstance(cal_p, (int, float)) and float(cal_p) < MIN_THERAPY_CAL_PROB)
        if not exact_confirmed and (evidence_grade(auc) == "weak" or low_cal_prob):
            # Too weak or low calibrated probability (<40%) to suggest a drug: order confirmatory NGS instead
            t = rule.get("test")
            if t and t not in seen_x:
                seen_x.add(t)
                why_demote = (
                    "low calibrated likelihood (%.0f%%; %s %.2f): confirm by sequencing before considering %s"
                    % (100.0 * float(cal_p), auc_src, auc or 0.0, ", ".join(d["drug"] for d in rule["drugs"]))
                    if low_cal_prob else
                    "weak prediction (%s %.2f): test before considering %s"
                    % (auc_src, auc or 0.0, ", ".join(d["drug"] for d in rule["drugs"]))
                )
                tests.append({"test": t, "why": rule.get("why", ""), "driver": cat, "priority": "confirm",
                              "reason": why_demote})
            continue
        if exact_confirmed:
            status = "confirmed (sequenced)"
        elif _bare_gene_sup(cat):
            status = "gene confirmed · variant predicted"
        else:
            status = _predicted_status(auc, auc_src)
        treatments.append({
            "driver": cat, "match": level, "status": status,
            "predicted": not exact_confirmed, "evidence": "sequenced" if exact_confirmed else evidence_grade(auc),
            "confidence": p.get("probability"),
            "calibrated_probability": cal_p,
            "reliability_auc": auc, "reliability_auc_source": auc_src,
            "drugs": rule["drugs"], "rationale": rule.get("why", ""),
        })
        # the matching confirmatory test, highest priority
        t = rule.get("test")
        if t and t not in seen_x:
            seen_x.add(t)
            tests.append({"test": t, "why": rule.get("why", ""), "driver": cat,
                          "priority": "done" if exact_confirmed else "confirm",
                          "reason": ("already sequenced — no action" if exact_confirmed
                                     else "confirm the exact predicted variant before any targeted decision")})

    # 1b) drug classes called present by a class model -> one row per class, named after the trigger
    #     the per-mutation models rank highest (the class model says "one of these", not which one)
    for c in classes:
        cats = c.get("categories", [])
        if c.get("call") != "present" or any(t["driver"] in cats for t in treatments):
            continue
        cand = [p for p in preds if p.get("mutation") in cats and _rule_for(p.get("mutation"))[0]]
        best = max(cand, key=lambda p: p.get("probability") or 0.0)["mutation"] if cand else cats[0]
        rule, _ = _rule_for(best)
        if not rule:
            continue
        ho = c.get("held_out") or {}
        cauc = ho.get("class_auroc") if ho.get("class_auroc") is not None else c.get("cv_auroc")
        if evidence_grade(cauc) == "weak":
            t = rule.get("test")
            if t and t not in seen_x:
                seen_x.add(t)
                tests.append({"test": t, "why": rule.get("why", ""), "driver": c["drug_class"], "priority": "confirm",
                              "reason": "weak class prediction (held-out AUROC %.2f): test %s before considering %s"
                                        % (cauc, " / ".join(c.get("triggers", [])), ", ".join(d["drug"] for d in rule["drugs"]))})
            continue
        treatments.append({
            "driver": c["drug_class"], "match": "drug class", "most_likely_driver": best,
            "status": _predicted_status(cauc), "predicted": True, "evidence": evidence_grade(cauc),
            "confidence": c.get("probability"), "reliability_auc": cauc,
            "drugs": rule["drugs"], "rationale": rule.get("why", ""),
            "class_model": {"triggers": c.get("triggers"), "held_out_precision": ho.get("precision"),
                            "held_out_recall": ho.get("recall")},
        })
        t = rule.get("test")
        if t and t not in seen_x:
            seen_x.add(t)
            tests.append({"test": t, "why": rule.get("why", ""), "driver": c["drug_class"], "priority": "confirm",
                          "reason": "confirm which of %s is present before any targeted decision" % " / ".join(c.get("triggers", []))})

    # 1c) Sequenced drivers that were NOT called present by RNA (never drop confirmed genetics!).
    #     Non-hotspot VUS / SNV tokens (`*_other`, `KMT2A_SNV`) are NEVER promoted to hotspot drugs
    #     via `_CANON_FOR_GENE` (Round 6 C3, Round 7 C2/C3).
    _CANON_FOR_GENE = {
        "FLT3": "FLT3_ITD", "NPM1": "NPM1_exon12_frameshift", "IDH1": "IDH1_R132",
        "IDH2": "IDH2_R140", "TP53": "TP53_hotspot_DBD", "KIT": "KIT_D816",
        "JAK2": "JAK2_V617F", "SF3B1": "SF3B1_K700",
        "U2AF1": "U2AF1_S34", "SRSF2": "SRSF2", "CEBPA": "CEBPA_bZIP",
    }
    covered_genes = {_gene_of(t["driver"]) for t in treatments}
    for tok in supplied:
        # Never promote non-hotspot VUS / non-rearrangement DNA SNVs to hotspot therapies
        if _is_non_actionable_tok(tok):
            continue
        # Try exact BY_CATEGORY match (case-insensitive) first
        exact_cat = next((k for k in BY_CATEGORY if k.upper() == tok), None)
        if exact_cat and (exact_cat,) not in seen_t:
            rule = BY_CATEGORY[exact_cat]
            seen_t.add((exact_cat,)); covered_genes.add(_gene_of(exact_cat))
            treatments.append({
                "driver": exact_cat, "match": "variant", "status": "confirmed (sequenced)",
                "predicted": False, "evidence": "sequenced",
                "confidence": 1.0, "reliability_auc": None,
                "drugs": rule["drugs"], "rationale": rule.get("why", ""),
            })
            continue
        # Otherwise, if a bare gene OR variant token whose category is whole-gene (e.g. SRSF2_P95 -> SRSF2)
        # was sequenced and no row for that gene exists yet, emit one clean row (Round 5 C5 fix).
        g_up = _gene_of(tok)
        if g_up in covered_genes:
            continue
        rule = BY_GENE.get(g_up) or BY_CATEGORY.get(g_up)
        level = "variant" if (g_up in BY_CATEGORY and "_" in tok) else "gene"
        drv_name = tok if (g_up in BY_CATEGORY and "_" in tok) else g_up
        # Only use _CANON_FOR_GENE when the user explicitly supplied a BARE gene name (not an unknown variant suffix)
        if rule is None and "_" not in tok and g_up in _CANON_FOR_GENE:
            c_cat = _CANON_FOR_GENE[g_up]
            rule = BY_CATEGORY.get(c_cat)
            level = "gene_to_canonical"
            drv_name = g_up
        if rule:
            seen_t.add((drv_name,)); covered_genes.add(g_up)
            note_extra = (" (gene-level sequencing supplied — confirm exact variant/subtype where drug choice depends on it)"
                          if level == "gene_to_canonical" else "")
            treatments.append({
                "driver": drv_name, "match": level, "status": "confirmed (sequenced)",
                "predicted": False, "evidence": "sequenced",
                "confidence": 1.0, "reliability_auc": None,
                "drugs": rule["drugs"], "rationale": (rule.get("why", "") + note_extra).strip(),
            })

    # 2) actionable drivers the model is UNRELIABLE about -> sequence them anyway (this is the point)
    for p in preds:
        cat = p.get("mutation")
        if _confirmed_for_rule(cat):
            continue
        auc = _eff_auc(p)
        weak = (auc is None) or (isinstance(auc, (int, float)) and auc < ABSTAIN_AUC) \
            or str(p.get("confidence", "")).startswith("abstain")
        if not weak:
            continue
        rule, _ = _rule_for(cat)
        if not rule or cat not in BY_CATEGORY:      # only chase genuinely actionable variants
            continue
        t = rule.get("test")
        if not t or t in seen_x:
            continue
        seen_x.add(t)
        tests.append({"test": t, "why": rule.get("why", ""), "driver": cat, "priority": "resolve",
                      "reason": "actionable driver the model cannot settle (AUROC %s) — sequence it"
                                % ("n/a" if auc is None else round(float(auc), 2))})

    # 3) baseline workup
    for b in BASELINE_TESTS:
        if b["test"] not in seen_x:
            seen_x.add(b["test"])
            tests.append({**b, "driver": None, "reason": "standard workup"})

    order = {"confirm": 0, "resolve": 1, "baseline": 2, "done": 3}
    tests.sort(key=lambda x: order.get(x.get("priority"), 9))
    treatments.sort(key=lambda t: (t["status"].startswith("PREDICTED"), -(t.get("confidence") or 0)))
    explain_treatments(client, treatments, context)        # agent explains; rules already decided

    return {
        "treatments": treatments,
        "tests": tests,
        "note": "RESEARCH DECISION SUPPORT — not medical advice. Drivers marked PREDICTED were inferred "
                "from expression and have NOT been sequenced; confirm them before any targeted decision. "
                "Close the loop: re-run with --mutations <confirmed drivers> to engage the deterministic "
                "genetic anchor.",
    }
