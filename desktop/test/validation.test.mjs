// The report quotes how often its words were right (src/lib/validation.js). Those numbers are measured on the shipped models, so they are
// only true while those models are the ones in the build. These tests tie the three together: the quoted numbers, the full record in
// deliverables/accuracy_evidence.json, and the model files themselves. Retrain a model and the second and third no longer agree, so this
// fails until scripts/accuracy_audit/run_all.sh has been run again and the new numbers (and the wording that leans on them) are reviewed.
import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";
import { VALIDATION } from "../src/lib/validation.js";

const here = path.dirname(fileURLToPath(import.meta.url));
const repo = path.resolve(here, "..", "..");
const evidence = JSON.parse(fs.readFileSync(path.join(repo, "deliverables", "accuracy_evidence.json"), "utf8"));
const sha = (rel, text = false) => {
  let bytes = fs.readFileSync(path.join(repo, rel));
  if (text) bytes = Buffer.from(bytes.toString("latin1").replace(/\r\n/g, "\n"), "latin1");     // a Windows checkout may have CRLF
  return crypto.createHash("sha256").update(bytes).digest("hex");
};

test("accuracy evidence: the quoted numbers are the ones in the full record", () => {
  assert.equal(VALIDATION.generated, evidence.generated);
  assert.deepEqual(VALIDATION.models, evidence.models);
  assert.equal(VALIDATION.cv.specimens, evidence.cohorts.cv.specimens);                    // BeatAML rows are specimens, not patients
  assert.equal(VALIDATION.cv.donors, evidence.cohorts.cv.donors);
  assert.equal(VALIDATION.external.patients, evidence.cohorts.external.patients);
  for (const tag of ["cv", "external"]) {
    for (const word of ["likely", "possible", "unlikely"]) {
      const full = evidence.mutation_words.calibrated_without_tcga[tag][word];
      assert.deepEqual(VALIDATION.mutationWords[tag][word], { rows: full.rows, mutated: full.mutated }, `${tag} ${word}`);
    }
  }
  const slim = (f) => ({
    patients: f.patients, positives: f.positives, found: f.found, false_alarms: f.false_alarms,
    rated_likely: { real: f.likely.real, false: f.likely.rows - f.likely.real },
    rated_possible_or_more: { real: f.likely.real + f.possible.real, false: (f.likely.rows + f.possible.rows) - (f.likely.real + f.possible.real) },
    accuracy_if_never_present: f.accuracy_if_never_present,
  });
  for (const [name, f] of Object.entries(evidence.fusions)) {
    assert.deepEqual(VALIDATION.fusions[name].tcga, slim(f), `${name} TCGA-LAML`);
    assert.deepEqual(VALIDATION.fusions[name].target, f.target ? slim(f.target) : null, `${name} TARGET-AML`);
  }
  if (evidence.cohort_children) assert.deepEqual(VALIDATION.children, { name: evidence.cohort_children.name, patients: evidence.cohort_children.patients });
  else assert.equal(VALIDATION.children, undefined);
  assert.deepEqual(Object.keys(VALIDATION.fusions).sort(), Object.keys(evidence.fusions).sort());
});

test("accuracy evidence: the numbers add up", () => {
  for (const [set, byTag] of Object.entries(evidence.mutation_words)) {
    for (const [tag, t] of Object.entries(byTag)) {
      assert.equal(t.likely.rows + t.possible.rows + t.unlikely.rows, t.rows, `${set} ${tag}: bands cover every row`);
      assert.equal(t.likely.mutated + t.possible.mutated + t.unlikely.mutated, t.mutated, `${set} ${tag}: bands cover every mutated row`);
    }
  }
  const all = evidence.mutation_words.all_rated, a = evidence.mutation_words.calibrated_without_tcga, b = evidence.mutation_words.calibrated_with_tcga;
  for (const tag of ["cv", "external"]) assert.equal(a[tag].rows + b[tag].rows, all[tag].rows, `${tag}: the 8 calibrated with TCGA plus the rest are all rated rows`);
  assert.equal(b.cv.categories, evidence.calibrated_with_tcga.length);
  for (const [name, f] of Object.entries(evidence.fusions)) {
    assert.ok(f.found <= f.positives && f.found + f.missed === f.positives, `${name}: found and missed add up`);
    assert.equal(f.likely.rows + f.possible.rows + f.unlikely.rows, f.patients, `${name}: bands cover every patient`);
    assert.equal(f.likely.real + f.possible.real + f.unlikely.real, f.positives, `${name}: bands cover every real case`);
    // every figure has its same-answer-every-time baseline beside it, and the catch counts are consistent with the words
    for (const [tag, c] of [["TCGA-LAML", f], ["TARGET-AML", f.target]].filter(([, c]) => c)) {
      assert.equal(c.accuracy_if_never_present, Math.round(10000 * (1 - c.positives / c.patients)) / 10000, `${name} ${tag}: the always-no accuracy is 1 - prevalence`);
      assert.ok(c.found <= c.positives && c.false_alarms <= c.patients - c.positives, `${name} ${tag}: counts are possible`);
      assert.ok(c.likely.real <= c.likely.rows && c.possible.real <= c.possible.rows && c.unlikely.real <= c.unlikely.rows, `${name} ${tag}: real cases are rows`);
    }
  }
  for (const tag of ["cv", "external"]) {
    const t = evidence.mutation_words.calibrated_without_tcga[tag];
    assert.equal(t.accuracy_if_never_a_mutation, Math.round(10000 * (1 - t.mutated / t.rows)) / 10000, `${tag}: the always-no accuracy of the mutation rows is 1 - prevalence`);
  }
});

test("accuracy evidence: it was measured on the models in this build", () => {
  const now = {
    "pipeline/bulk_mutation_predictor.pkl": sha("pipeline/bulk_mutation_predictor.pkl"),
    "pipeline/bulk_fusion_caller.pkl": sha("pipeline/bulk_fusion_caller.pkl"),
    "desktop/engine/calibration.json": sha("desktop/engine/calibration.json", true),
  };
  assert.deepEqual(now, evidence.models,
    "A model or the external calibration changed since the accuracy evidence was measured. Run scripts/accuracy_audit/run_all.sh, review deliverables/accuracy_evidence.json, and check the words in the report still say no more than the new numbers do.");
});

test("accuracy evidence: what the report says about 'likely' is not stronger than what was measured", () => {
  const W = VALIDATION.mutationWords;
  const share = (t) => t.mutated / t.rows;
  // The report never uses a word above "likely" because "likely" rows were right about half the time in a cohort no model was fitted to.
  assert.ok(share(W.external.likely) < 0.7, "if 'likely' rows start to be right 70% of the time in the independent cohort, the wording can be revisited, not before");
  assert.ok(share(W.cv.likely) > share(W.cv.possible) && share(W.cv.possible) > share(W.cv.unlikely), "the words order the rows in cross-validation");
  assert.ok(share(W.external.likely) > share(W.external.possible) && share(W.external.possible) > share(W.external.unlikely), "and in the independent cohort");
  assert.ok(share(W.external.unlikely) < 0.05 && share(W.cv.unlikely) < 0.05, "'unlikely' rows are almost never mutated, which is what lets a reader skip them");
});
