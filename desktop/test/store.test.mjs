import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { makeId, summaryFromReport, createStore, slug } = require("../electron/store.js");

const tmp = () => fs.mkdtempSync(path.join(os.tmpdir(), "mosaic-store-"));

test("uniqueIds: same name twice gives two folders", () => {
  const s = createStore(tmp());
  const a = s.create({ name: "AML 7" }), b = s.create({ name: "AML 7" });
  assert.notEqual(a.id, b.id);
  assert.match(a.id, /^aml-7-[0-9a-f]{6}$/);
  assert.equal(s.list().length, 2);
});

test("makeId retries when an id exists", () => {
  let n = 0;
  const id = makeId("x", () => n++ < 2);
  assert.match(id, /^x-[0-9a-f]{6}$/); assert.equal(n, 3);
});

test("slug handles empty and odd names", () => {
  assert.equal(slug(""), "patient"); assert.equal(slug("  ##  "), "patient"); assert.equal(slug("Pt/01 (dx)"), "pt-01-dx");
});

test("summaryFromReport: likely calls (50% or more) by calibrated strength, skips weak abstain calls, remission, risk", () => {
  const rep = {
    mutation_predictions: [
      { mutation: "SRSF2_P95", call: "present", probability: 0.99, calibrated_probability: 0.95, confidence: "abstain: weak (CV AUROC 0.55)" },
      { mutation: "NRAS_G13", call: "present", probability: 0.98, calibrated_probability: 0.2, confidence: "ok" },
      { mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.97, calibrated_probability: 0.9, confidence: "ok" },
      { mutation: "TP53", call: "absent", probability: 0.5, confidence: "ok" },
    ],
    treatment_response: [{ available: true, probability: 0.42 }],
    survival: { available: true, risk_group: "high" },
  };
  const s = summaryFromReport(rep);
  // NRAS_G13 was called present by the model's cut-off, but at 20% it is only "possible": the sidebar lists likely findings
  assert.deepEqual(s.mutations, ["NPM1_exon12_frameshift"]);
  assert.equal(s.remission, 0.42); assert.equal(s.risk, "high");
});

test("v0.2.2: the sidebar lists a mutation from 50% likelihood up, whatever the model's cut-off call; a report made before calibration keeps its calls", () => {
  const row = (m, call, p) => ({ mutation: m, call, probability: 0.95, calibrated_probability: p, confidence: "ok" });
  const s = summaryFromReport({ mutation_predictions: [row("KRAS_G12", "present", 0.04), row("FLT3_TKD_D835/I836", "present", 0.36), row("RUNX1_LOF", "present", 0.77), row("FLT3_ITD", "absent", 0.5), row("IDH1_R132", "present", 0.4999), row("KMT2A_fusion", "present", 0.959)] });
  assert.deepEqual(s.mutations, ["KMT2A_fusion", "RUNX1_LOF", "FLT3_ITD"]);
  const old = summaryFromReport({ mutation_predictions: [{ mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.97, confidence: "ok" }, { mutation: "TP53", call: "absent", probability: 0.5, confidence: "ok" }] });
  assert.deepEqual(old.mutations, ["NPM1_exon12_frameshift"]);
});

test("summaryFromReport tolerates missing sections and never shows intensive CR for abstained non-intensive patients", () => {
  const s = summaryFromReport({ survival: { available: false } });
  assert.deepEqual(s, { mutations: [], sequenced: [], gated: false, emergencyApl: false, remission: null, risk: null });
  const gated = summaryFromReport({ mutation_caller: { gated: true }, survival: { available: false } });
  assert.equal(gated.gated, true);
  const apl = summaryFromReport({ sequencing_ingest: { emergency_apl: true }, ingest: { mutations_supplied: ["t15_17"] } });
  assert.equal(apl.emergencyApl, true);
  assert.deepEqual(apl.sequenced, ["t15_17"]);
  const ni = summaryFromReport({
    clinical_supplied: { induction: "non_intensive" },
    treatment_response: [
      { name: "intensive_cr", available: true, probability: 0.72 },
      { name: "non_intensive_cr", available: false, abstained: true },
    ],
    survival: { available: true, risk_group: "intermediate" },
  });
  assert.equal(ni.remission, null);
  assert.equal(ni.risk, "intermediate");
});

test("B2: a possible-APL alert reaches the sidebar headline even when the control gate gated the models", () => {
  const gated = { mutation_caller: { gated: true }, control_gate: { call: "control", p_diseased: 0.08 } };
  const consensus = summaryFromReport({ ...gated, consensus: { urgent_confirm_alert: "URGENT CONFIRMATION: low-support PML::RARA read" } });
  assert.equal(consensus.possibleApl, true);
  assert.equal(consensus.gated, true);
  assert.equal(consensus.emergencyApl, false);
  const fusion = summaryFromReport({ ...gated, sequencing_ingest: { fusions: [{ fusion: "PML::RARA", low_confidence_urgent_confirm: true }] } });
  assert.equal(fusion.possibleApl, true);
  const rna = summaryFromReport({ ...gated, bulk_fusion_predictions: { available: true, suspected_apl: true, predictions: [] } });
  assert.equal(rna.possibleApl, true);
  // no alert: the headline keeps its compact shape
  assert.equal("possibleApl" in summaryFromReport(gated), false);
});

test("B2: every emergency source the report page honors also sets emergencyApl in the headline", () => {
  assert.equal(summaryFromReport({ consensus: { emergency_alert: "CLINICAL EMERGENCY" } }).emergencyApl, true);
  assert.equal(summaryFromReport({ sequencing_ingest: { eln_2022_hint: { emergency: true } } }).emergencyApl, true);
  const both = summaryFromReport({ sequencing_ingest: { emergency_apl: true }, consensus: { urgent_confirm_alert: "x" } });
  assert.equal(both.emergencyApl, true);
  assert.equal("possibleApl" in both, false, "an emergency is not reported twice");
});

test("B4: a failed input check empties the sidebar's mutation, remission and risk; a warning keeps them", () => {
  const rep = {
    mutation_predictions: [{ mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.9, confidence: "ok" }],
    treatment_response: [{ available: true, probability: 0.42 }],
    survival: { available: true, risk_group: "high" },
  };
  const fail = summaryFromReport({ ...rep, input_qc: { status: "fail" } });
  assert.deepEqual([fail.mutations, fail.remission, fail.risk, fail.inputQc], [[], null, null, "fail"]);
  const warn = summaryFromReport({ ...rep, input_qc: { status: "warn" } });
  assert.deepEqual([warn.mutations, warn.remission, warn.risk, warn.inputQc], [["NPM1_exon12_frameshift"], 0.42, "high", "warn"]);
  assert.equal("inputQc" in summaryFromReport({ ...rep, input_qc: { status: "ok" } }), false);
});

test("L10: the sidebar headline records a check that failed only on gene coverage, and nothing else", () => {
  const rep = { mutation_predictions: [], survival: { available: false } };
  const cov = summaryFromReport({ ...rep, input_qc: { status: "fail", fail_cause: "coverage" } });
  assert.equal(cov.inputQc, "fail");
  assert.equal(cov.inputQcCause, "coverage");
  for (const cause of ["profile", "degenerate", "unmatched", "both", null, undefined]) {
    const s = summaryFromReport({ ...rep, input_qc: { status: "fail", fail_cause: cause } });
    assert.equal("inputQcCause" in s, false, `a '${cause}' failure must keep the plain failed-check label`);
  }
  // only a failure carries it, even when the field is present
  assert.equal("inputQcCause" in summaryFromReport({ ...rep, input_qc: { status: "warn", fail_cause: "coverage" } }), false);
  assert.equal("inputQcCause" in summaryFromReport({ ...rep, input_qc: { status: "ok" } }), false);
});

test("B3: the sidebar headline lists only the mutations the engine accepted", () => {
  const s = summaryFromReport({ ingest: { mutations_supplied: ["NPM1"], unrecognized_mutations: ["FOO1"] } });
  assert.deepEqual(s.sequenced, ["NPM1"]);
});

test("Round 10 L4: one report that cannot be summarised leaves that patient without a headline and every other patient listed", () => {
  const s = createStore(tmp());
  const good = s.create({ name: "good" }), odd = s.create({ name: "odd" }), gone = s.create({ name: "gone" });
  const put = (id, report) => {
    s.update(id, { state: "done" });
    fs.mkdirSync(path.dirname(s.reportPath(id)), { recursive: true });
    fs.writeFileSync(s.reportPath(id), typeof report === "string" ? report : JSON.stringify(report));
  };
  put(good.id, { mutation_predictions: [{ mutation: "NPM1_exon12_frameshift", call: "present", calibrated_probability: 0.9, confidence: "ok" }] });
  put(odd.id, { mutation_predictions: [null, 7, "x"], ingest: { mutations_supplied: "NPM1" }, survival: null });   // a null entry and a non-list used to throw
  s.update(gone.id, { state: "done" });                                                                       // done, but its report file is missing
  const listed = s.list();
  assert.equal(listed.length, 3);
  assert.deepEqual(listed.find((m) => m.id === good.id).headline.mutations, ["NPM1_exon12_frameshift"]);
  assert.equal(listed.find((m) => m.id === odd.id).headline, null);
  assert.equal(listed.find((m) => m.id === gone.id).headline, null);
  assert.doesNotThrow(() => s.failStale(new Set()));                // start-up calls this; it must survive the odd report too
  put(odd.id, "{ not json");
  assert.equal(s.list().length, 3);
});

test("staleRunningBecomesFailed", () => {
  const s = createStore(tmp());
  const a = s.create({ name: "a" }), b = s.create({ name: "b" });
  s.failStale(new Set([b.id]));
  assert.equal(s.meta(a.id).state, "failed");
  assert.equal(s.meta(b.id).state, "running");
});

test("store refuses path traversal on remove, meta, report, update, and runRoot (Round 7 H7)", () => {
  const s = createStore(tmp());
  for (const bad of ["../x", "..\\x", "a/b", "BAD_ID", ""]) {
    assert.throws(() => s.remove(bad));
    assert.throws(() => s.meta(bad));
    assert.throws(() => s.report(bad));
    assert.throws(() => s.update(bad, { state: "done" }));
    assert.throws(() => s.runRoot(bad));
  }
});

test("v0.2.10: the sidebar follows the Mutations table for a row the reads rate alone: a rated row, listed only from 50% up; a row the reads could not rate is never listed", () => {
  const base = { mutation: "CBL", call: "absent", probability: 0.31, threshold: 0.8, confidence: "abstain: weak (CV AUROC 0.33)", calibration_scope: "reads_only" };
  const listed = (row) => summaryFromReport({ mutation_predictions: [{ ...base, ...row }] }).mutations;
  // what the engine writes today stays under 50%, so it is not listed
  assert.deepEqual(listed({ calibrated_probability: 0.49 }), []);
  assert.deepEqual(listed({ calibrated_probability: 0.0114 }), []);
  // the rule is the table's, so the two cannot disagree if the ceiling is ever raised: a reads-only row with a likelihood is rated like any other row
  assert.deepEqual(listed({ calibrated_probability: 0.55, call: "present" }), ["CBL"]);
  // a weak model's row is never listed, whatever its call, and the scope alone, without a likelihood, does not lift the abstention
  for (const odd of [{ calibration_scope: "abstained", calibrated_probability: null, call: "present" }, { calibrated_probability: null, call: "present" }, { calibrated_probability: "0.9", call: "present" }, { calibration_scope: "expression+reads", calibrated_probability: 0.9, call: "present" }]) {
    assert.deepEqual(listed(odd), [], JSON.stringify(odd));
  }
});
