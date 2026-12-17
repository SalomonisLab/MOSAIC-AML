import { test } from "node:test";
import assert from "node:assert/strict";
import { mutationRows, summaryFindings, survivalCurve, splitCategory, remission, drugsOf, likelihoodLabel, referenceMismatchOf, consensusOf, sequencingOf, bulkFusionsOf } from "../src/lib/report.js";

const bulk = {
  mutation_predictions: [
    { mutation: "JAK2_V617F", call: "absent", probability: 0.97, calibrated_probability: 0.03, source: "bulk_rna (BeatAML-trained, variant-level)" },
    { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.99, calibrated_probability: 0.93, source: "bulk_rna (BeatAML-trained, variant-level)" },
    { mutation: "NRAS_G13", call: "present", probability: 0.98, calibrated_probability: 0.21, source: "bulk_rna (BeatAML-trained, variant-level)" },
  ],
  survival: { available: true, risk_group: "high", survival_probability: { "1y": 0.5, "2y": 0.3, "5y": 0.1 } },
  drug_response: { available: true, top_by_tier: { approved_AML: [{ inhibitor: "Venetoclax", prob_sensitive: 0.8 }] } },
};
const sc = { ...bulk, control_gate: { call: "not_excluded", p_diseased: 0.97 },
  panel: [{ witness: "composition", evidence: { status: "ok", patient_prediction: "Inv16", patient_probability: 0.7, cohort_balanced_accuracy: 0.63, patient_top_cellstates: { "Mono-1": 0.2 } } }] };

test("mutationRows puts calibrated present calls first", () => {
  const r = mutationRows(bulk);
  assert.deepEqual(r.map((x) => x.category), ["NPM1_exon12_frameshift", "NRAS_G13", "JAK2_V617F"]);
  assert.equal(r[0].gene, "NPM1"); assert.equal(r[0].variant, "exon 12 frameshift");
});

test("summaryFindings returns 3 to 5 findings for bulk and single-cell reports", () => {
  for (const rep of [bulk, sc]) {
    const f = summaryFindings(rep);
    assert.ok(f.length >= 3 && f.length <= 5, f.join(" | "));
    assert.match(f[0], /NPM1/);
  }
  assert.ok(summaryFindings(sc).some((s) => /Inv16/.test(s)));
});

test("summaryFindings warns about healthy marrow only on a control call and suppresses AML findings", () => {
  const healthy = /healthy marrow/;
  assert.ok(!summaryFindings(sc).some((s) => healthy.test(s)));
  assert.ok(!summaryFindings({ ...sc, control_gate: { call: "diseased", p_diseased: 0.9 } }).some((s) => healthy.test(s)));
  const ctrlF = summaryFindings({ ...sc, control_gate: { call: "control", p_diseased: 0.1 } });
  assert.equal(ctrlF.length, 1);
  assert.match(ctrlF[0], healthy);
  assert.doesNotMatch(ctrlF[0], /NPM1/);
});

test("summaryFindings survives an empty report", () => {
  const f = summaryFindings({});
  assert.equal(f[0], "No mutation was called from expression.");
});

test("survivalCurve starts at 1 and keeps the reported points", () => {
  assert.deepEqual(survivalCurve(bulk).map((p) => p.years), [0, 1, 2, 5]);
  assert.deepEqual(survivalCurve({ survival: { available: false } }), []);
});

test("splitCategory names FLT3-ITD and plain genes", () => {
  assert.deepEqual(splitCategory("FLT3_ITD"), { gene: "FLT3", variant: "ITD" });
  assert.deepEqual(splitCategory("SRSF2"), { gene: "SRSF2", variant: "" });
});

test("remission and drugs report why they are unavailable", () => {
  assert.equal(remission({}).available, false);
  assert.match(remission({ treatment_response: [{ available: false, reason: "platform guard" }] }).reason, /platform guard/);
  assert.equal(drugsOf({ drug_response: { available: false, reason: "FileNotFoundError: bundle" } }).available, false);
});

test("likelihoodLabel bands", () => {
  assert.equal(likelihoodLabel({ calibrated_probability: 0.95 }).level, "high");
  assert.equal(likelihoodLabel({ calibrated_probability: 0.6 }).level, "medium");
  assert.equal(likelihoodLabel({}).level, "unrated");
});

test("mutationRows and summaryFindings distinguish weak (abstain) calls from confident calls", () => {
  const rep = {
    mutation_predictions: [
      { mutation: "SRSF2_P95", call: "present", probability: 0.99, calibrated_probability: 0.9, confidence: "abstain: weak (CV AUROC 0.58)" },
      { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.92, calibrated_probability: 0.85, confidence: "ok" },
      { mutation: "TP53_LOF", call: "absent", probability: 0.2, confidence: "ok" },
    ],
  };
  const rows = mutationRows(rep);
  assert.equal(rows[0].category, "NPM1_exon12_frameshift");
  assert.equal(rows[0].confidentPresent, true);
  assert.equal(rows[0].weak, false);
  assert.equal(rows[1].category, "SRSF2_P95");
  assert.equal(rows[1].confidentPresent, false);
  assert.equal(rows[1].weak, true);

  const weakOnly = {
    mutation_predictions: [
      { mutation: "SRSF2_P95", call: "present", probability: 0.99, calibrated_probability: 0.9, confidence: "abstain: weak (CV AUROC 0.58)" },
    ],
  };
  const f = summaryFindings(weakOnly);
  assert.match(f[0], /weak/i);
  assert.doesNotMatch(f[0], /Likely mutation/);
});

test("referenceMismatchOf, consensusOf, and drugsOf mechanism flag", () => {
  const rep = {
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.9, confidence: "ok",
        reference_mismatch: { flag: "reference does not describe this specimen", mean_abs_z: 21.25, expected: 0.798, reference: "sc", ratio: 26.6 } },
    ],
    consensus: { leading_hypothesis: "Inv16", overall_confidence: "moderate", leading_confirmed_by_genetics: true },
    drug_response: { available: true, reference_bundle: "missing: mechanism evidence", mechanism_available: false, top_by_tier: { approved_AML: [], trial: [{ inhibitor: "Entospletinib", prob_sensitive: 0.7 }] } },
  };
  assert.equal(referenceMismatchOf(rep).mean_abs_z, 21.25);
  assert.ok(summaryFindings(rep).some((s) => /Out-of-distribution/i.test(s)));
  assert.equal(consensusOf(rep).hypothesis, "Inv16");
  assert.equal(drugsOf(rep).mechanismAvailable, false);
  assert.equal(drugsOf(rep).trial.length, 1);
});

test("sequencingOf surfaces PML::RARA APL emergency and non-intensive CR reads clinical_supplied.induction & never falls back to intensive_cr when abstained", () => {
  const rep = {
    control_gate: { call: "control", p_diseased: 0.1 },
    clinical_supplied: { induction: "non_intensive" },
    sequencing_ingest: {
      vcf: "p.vcf", fusions_file: "f.tsv", emergency_apl: true,
      variants: [{ gene: "FLT3", token: "FLT3_ITD", vaf: 0.35, dp: 200, clonality: "dominant" }],
      fusions: [{ fusion: "PML::RARA", cyto_flag: "t15_17", emergency: true, support_reads: 30 }],
      eln_2022_hint: { eln_2022: "Favorable (APL — Urgent ATRA/ATO)", emergency: true, definite: true, reasons: ["PML::RARA"] },
    },
    survival: { available: true },
    treatment_response: [
      { name: "intensive_cr", available: true, probability: 0.72 },
      { name: "non_intensive_cr", available: true, probability: 0.58 },
    ],
  };
  const seq = sequencingOf(rep);
  assert.equal(seq.emergencyApl, true);
  assert.equal(seq.variants.length, 1);
  assert.equal(seq.fusions.length, 1);
  const findings = summaryFindings(rep);
  assert.match(findings[0], /CLINICAL EMERGENCY/i);
  assert.ok(!findings.some((s) => /healthy marrow/.test(s)));
  const rem = remission(rep);
  assert.equal(rem.name, "non_intensive_cr");
  assert.equal(rem.probability, 0.58);
  assert.equal(rem.others.length, 1);

  // Critical C4 regression test: when non_intensive_cr abstains, NEVER fall back to intensive_cr!
  const repAbstain = {
    clinical_supplied: { induction: "non_intensive" },
    treatment_response: [
      { name: "intensive_cr", available: true, probability: 0.72 },
      { name: "non_intensive_cr", available: false, abstained: true, reason: "Abstained: LOCO 0.543 < 0.60" },
    ],
  };
  const remAb = remission(repAbstain);
  assert.equal(remAb.available, false);
  assert.equal(remAb.abstained, true);
  assert.equal(remAb.name, "non_intensive_cr");
  assert.match(remAb.reason, /0\.543/);

  // Round 4 H6: elderly patient (>=70) with blank induction gets explicit age_caution on intensive_cr
  const repOld = {
    clinical_supplied: { age: 78, induction: null },
    treatment_response: [{ name: "intensive_cr", available: true, probability: 0.68 }],
  };
  const remOld = remission(repOld);
  assert.equal(remOld.available, true);
  assert.match(remOld.age_caution || "", /78 years old.*intensive 7\+3/i);

  // Round 5 H5: CHIP-gated healthy marrow shows gated summary + chip_warning (never "No mutation was called")
  const repChip = {
    control_gate: { call: "control", p_diseased: 0.10, chip_warning: "Supplied variant(s) (DNMT3A) are CHIP-ambiguous" },
    mutation_caller: { gated: true },
    ingest: { mutations_supplied: ["DNMT3A"] },
    mutation_predictions: [],
  };
  const chipFindings = summaryFindings(repChip);
  assert.ok(chipFindings.some((s) => /healthy marrow/i.test(s)));
  assert.ok(chipFindings.some((s) => /CHIP-ambiguous/i.test(s)));
  assert.ok(!chipFindings.some((s) => /No mutation was called/i.test(s)));
});

test("bulkFusionsOf surfaces suspected APL warning and predicted fusion signatures without overriding sequenced truth", () => {
  const rep = {
    bulk_fusion_predictions: {
      available: true,
      suspected_apl: true,
      gene_overlap: 0.99,
      predictions: [
        { fusion: "t15_17", label: "PML::RARA (t(15;17) APL)", call: "present", calibrated_probability: 0.91, urgent_apl_screen: true, confirmatory_test: "PML::RARA FISH / RT-PCR — SAME DAY" },
        { fusion: "inv16", label: "CBFB::MYH11 (inv(16))", call: "absent", calibrated_probability: 0.01, urgent_apl_screen: false, confirmatory_test: "CBFB::MYH11 FISH / RT-PCR" },
      ],
    },
    mutation_predictions: [],
  };
  const bf = bulkFusionsOf(rep);
  assert.equal(bf.available, true);
  assert.equal(bf.suspectedApl, true);
  assert.equal(bf.called.length, 1);
  const findings = summaryFindings(rep);
  assert.match(findings[0], /Suspected PML::RARA/i);
  assert.match(findings[0], /not sequenced/i);
});

test("summaryFindings does not hide AML findings when --force-aml or text --mutations override control gate", () => {
  const forced = {
    control_gate: { call: "control", p_diseased: 0.12 },
    clinical_supplied: { force_aml: true },
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.91, confidence: "ok" },
    ],
    survival: { available: true, risk_group: "intermediate", survival_probability: { "2y": 0.55 } },
  };
  const f1 = summaryFindings(forced);
  assert.ok(f1.some((s) => /--force-aml/i.test(s)));
  assert.ok(f1.some((s) => /NPM1/i.test(s)));
  assert.ok(!f1.some((s) => /suppressed/i.test(s)));

  const textMut = {
    control_gate: { call: "control", p_diseased: 0.12 },
    ingest: { mutations_supplied: ["NPM1"] },
    mutation_predictions: [
      { mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.91, confidence: "ok" },
    ],
  };
  const f2 = summaryFindings(textMut);
  assert.ok(f2.some((s) => /NPM1/i.test(s)));
  assert.ok(!f2.some((s) => /suppressed/i.test(s)));
});

test("Round 6 C4 & H1: low-conf PML::RARA surfaces even when gated, and contraindicated drugs never headline", () => {
  const hypocellularApl = {
    control_gate: { call: "control", p_diseased: 0.08 },
    mutation_caller: { gated: true },
    sequencing_ingest: {
      emergency_apl: false,
      variants: [],
      fusions: [{ fusion: "PML::RARA", cyto_flag: "t15_17", low_confidence_urgent_confirm: true, support_reads: 1 }],
    },
    consensus: {
      urgent_confirm_alert: "URGENT CONFIRMATION: Low-support PML::RARA RNA fusion read detected — order SAME-DAY PML::RARA FISH / RT-PCR to exclude hypocellular APL.",
    },
  };
  const fApl = summaryFindings(hypocellularApl);
  assert.ok(fApl.some((s) => /URGENT CONFIRMATION.*PML::RARA/i.test(s)));
  assert.ok(fApl.some((s) => /healthy marrow/i.test(s)));

  const contraRep = {
    mutation_predictions: [],
    drug_response: {
      available: true,
      top_by_tier: {
        approved_AML: [
          { inhibitor: "Quizartinib", prob_sensitive: 0.88, contraindications: ["Type-II FLT3i inactive on FLT3-TKD"] },
          { inhibitor: "Gilteritinib", prob_sensitive: 0.75, contraindications: [] },
        ],
      },
    },
  };
  const fDrug = summaryFindings(contraRep);
  assert.ok(fDrug.some((s) => /Gilteritinib/.test(s)));
  assert.ok(!fDrug.some((s) => /Quizartinib/.test(s)));
});
