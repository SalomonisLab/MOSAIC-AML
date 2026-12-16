import { test } from "node:test";
import assert from "node:assert/strict";
import { mutationRows, summaryFindings, survivalCurve, splitCategory, remission, drugsOf, likelihoodLabel, referenceMismatchOf, consensusOf } from "../src/lib/report.js";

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
