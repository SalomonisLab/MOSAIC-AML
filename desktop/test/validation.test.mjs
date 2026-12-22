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

// the one line of a fusion signature's record that the report quotes (counts for one cohort)
const slim = (f) => ({
  patients: f.patients, positives: f.positives, found: f.found, false_alarms: f.false_alarms,
  rated_likely: { real: f.likely.real, false: f.likely.rows - f.likely.real },
  rated_possible_or_more: { real: f.likely.real + f.possible.real, false: (f.likely.rows + f.possible.rows) - (f.likely.real + f.possible.real) },
  accuracy_if_never_present: f.accuracy_if_never_present,
});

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
  for (const [name, f] of Object.entries(evidence.fusions)) {
    assert.deepEqual(VALIDATION.fusions[name].tcga, slim(f), `${name} TCGA-LAML`);
    assert.deepEqual(VALIDATION.fusions[name].target, f.target ? slim(f.target) : null, `${name} TARGET-AML`);
    assert.deepEqual(VALIDATION.fusions[name].leucegene, slim(f.leucegene), `${name} Leucegene`);
    assert.deepEqual(VALIDATION.fusions[name].shanghai, slim(f.shanghai), `${name} Shanghai`);
  }
  assert.deepEqual(VALIDATION.leucegene, { name: evidence.cohort_leucegene.name, specimens: evidence.cohort_leucegene.specimens });
  // every Shanghai figure is the measured one (exp55), not a copy that could drift from it
  const ruijin = JSON.parse(fs.readFileSync(path.join(repo, "scripts", "accuracy_audit", "results", "exp55_ruijin_fusions.json"), "utf8"));
  const blasts = Math.round(ruijin.sample.bm_blasts_median_percent);
  assert.deepEqual(VALIDATION.shanghai, { name: evidence.cohort_shanghai.name, patients: evidence.cohort_shanghai.patients,
    note: `They were newly diagnosed patients of one hospital, and the median marrow had ${blasts}% blasts.` });
  const r4 = (x) => (x === null ? null : Math.round(10000 * x) / 10000);
  for (const [name, f] of Object.entries(evidence.fusions)) {
    const m = ruijin.signatures[name], s = f.shanghai;
    assert.deepEqual([s.found, s.positives, s.false_alarms, s.patients, s.auroc, s.recall_95, s.precision_95], [m.found, m.cases, m.false_alarms, m.cases + m.non_cases, r4(m.auroc), m.recall_95.map(r4), m.precision_95 && m.precision_95.map(r4)], `${name} Shanghai against exp55`);
    assert.deepEqual(slim(s).rated_likely, m.rated_likely, `${name} Shanghai likely`);
    assert.deepEqual(slim(s).rated_possible_or_more, m.rated_possible_or_more, `${name} Shanghai possible or more`);
  }
  // the APL-only series is quoted as measured, on the APL row alone
  const series = evidence.fusions.t15_17.apl_series;
  assert.deepEqual(VALIDATION.fusions.t15_17.aplSeries, { name: series.name, patients: series.patients, found: series.found });
  assert.ok(series.found <= series.patients && series.found_rated_likely <= series.found_rated_possible_or_more, "counts are possible");
  assert.deepEqual(Object.entries(VALIDATION.fusions).filter(([, f]) => f.aplSeries).map(([name]) => name), ["t15_17"]);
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
    for (const [tag, c] of [["TCGA-LAML", f], ["TARGET-AML", f.target], ["AMLCG", f.amlcg], ["Leucegene", f.leucegene], ["Shanghai", f.shanghai]].filter(([, c]) => c)) {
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

// ---- AMLCG: the fourth cohort (246 adults, GEO GSE146173). The same discipline: what the report quotes is what was measured, on the models in this build. ----
const amlcgFile = JSON.parse(fs.readFileSync(path.join(repo, "deliverables", "validation_amlcg.json"), "utf8"));

test("AMLCG evidence: the quoted numbers are the ones in the full record, and the file the engine reads is that record", () => {
  const E = evidence.cohort_amlcg, W = evidence.mutation_words_amlcg;
  assert.deepEqual(VALIDATION.external2, { name: E.name, patients: E.patients, genes: W.genes });
  for (const word of ["likely", "possible", "unlikely"]) {
    assert.deepEqual(VALIDATION.mutationWords.external2[word], { rows: W[word].rows, mutated: W[word].mutated }, `AMLCG ${word}`);
  }
  assert.equal(W.likely.rows + W.possible.rows + W.unlikely.rows, W.rows, "the bands cover every row");
  assert.equal(W.likely.mutated + W.possible.mutated + W.unlikely.mutated, W.mutated, "and every mutated row");
  assert.equal(W.reliability.reduce((n, r) => n + r.rows, 0), W.rows, "the reliability bins cover every row too");
  for (const [name, f] of Object.entries(evidence.fusions)) {
    assert.deepEqual(VALIDATION.fusions[name].amlcg, f.amlcg ? slim(f.amlcg) : null, `${name} AMLCG`);
    if (!f.amlcg) continue;
    assert.ok(f.amlcg.found <= f.amlcg.positives && f.amlcg.found + f.amlcg.missed === f.amlcg.positives, `${name}: found and missed add up`);
    assert.equal(f.amlcg.likely.rows + f.amlcg.possible.rows + f.amlcg.unlikely.rows, f.amlcg.patients, `${name}: the bands cover every patient`);
  }
  assert.equal(VALIDATION.fusions.t15_17.amlcg, null, "AMLCG has no APL case: the trials excluded it, so the app says no cases rather than a number");
  // the file the engine reads (survival and the healthy-vs-AML check quote it) is the record
  assert.deepEqual(amlcgFile.cohort, { name: E.name, patients: E.patients, source: E.source, median_age_years: E.median_age_years });
  const S = evidence.survival_on_amlcg;
  assert.deepEqual({ ...amlcgFile.survival, model: undefined }, { n: S.n, deaths: S.deaths, arms: S.arms, gain_over_age_eln: S.gain_over_age_eln, auc: S.auc, groups: S.groups, model: undefined });
  assert.deepEqual(amlcgFile.survival.model, S.model);
  assert.deepEqual(amlcgFile.healthy_vs_aml_check.aml_in_amlcg, evidence.healthy_vs_aml_check_on_amlcg);
  const R = evidence.healthy_vs_aml_check_on_rnaseq_marrow;
  assert.deepEqual(amlcgFile.healthy_vs_aml_check.rnaseq_marrow, { model: R.model, zones: R.zones, sample_types: R.sample_types, cohorts: R.cohorts, healthy_marrow: R.healthy_marrow, cd34_normal_progenitors: R.cd34_normal_progenitors, aml_marrow: R.aml_marrow, non_aml_disease_marrow: R.non_aml_disease_marrow });
});

test("AMLCG evidence: the survival gains and the marrow totals add up from the parts", () => {
  const S = evidence.survival_on_amlcg;
  for (const arm of ["molecular", "full", "deployed_no_tx", "clin"]) {
    assert.ok(Math.abs(S.gain_over_age_eln[arm].delta_c - (S.arms[arm].c_index - S.arms.age_eln.c_index)) < 1.5e-4, `${arm}: the gain is the difference of the two C-indexes`);
  }
  for (const [arm, a] of Object.entries(S.arms)) assert.ok(a.ci95[0] <= a.c_index && a.c_index <= a.ci95[1], `${arm}: the interval holds its estimate`);
  const R = evidence.healthy_vs_aml_check_on_rnaseq_marrow;
  const sum = (labels) => {
    const t = { n: 0, control: 0, indeterminate: 0, not_excluded: 0 };
    for (const byLabel of Object.values(R.cohorts)) for (const [label, c] of Object.entries(byLabel)) {
      assert.equal(c.control + c.indeterminate + c.not_excluded, c.n, `${label}: the three zones cover every sample`);
      if (labels.includes(label)) for (const k of Object.keys(t)) t[k] += c[k];
    }
    return t;
  };
  assert.deepEqual(sum(["healthy"]), R.healthy_marrow, "healthy marrows");
  // the 8 CD34+ normal cell samples of GSE327386 are sorted progenitors, not whole marrow: counted on their own, never as healthy marrow
  assert.deepEqual(sum(["CD34_normal"]), R.cd34_normal_progenitors, "CD34+ normal cells");
  assert.equal(R.cd34_normal_progenitors.n, 8);
  assert.ok(!Object.keys(R.cohorts.GSE327386).includes("healthy"), "GSE327386 has no whole healthy marrow");
  assert.deepEqual(sum(["AML_diagnosis", "AML_relapse"]), R.aml_marrow, "AML marrows");
  assert.deepEqual(sum(["CMML", "MDS"]), R.non_aml_disease_marrow, "CMML and MDS marrows");
  // the check on the 246 AMLCG patients is the AMLCG row of the same table
  assert.deepEqual(evidence.healthy_vs_aml_check_on_amlcg.calls, { control: R.cohorts.AMLCG.AML_diagnosis.control, indeterminate: R.cohorts.AMLCG.AML_diagnosis.indeterminate, not_excluded: R.cohorts.AMLCG.AML_diagnosis.not_excluded });
});

test("AMLCG evidence: it was measured on the models in this build", () => {
  const rn = amlcgFile.healthy_vs_aml_check.rnaseq_marrow.model;
  assert.deepEqual(rn, { "pipeline/bulk_control_gate.pkl": sha("pipeline/bulk_control_gate.pkl") },
    "The healthy-vs-AML check changed since it was scored on the RNA-seq marrows. Run scripts/accuracy_audit/score_healthy.py and make_evidence.py, and check the sentences that quote it.");
  assert.deepEqual(amlcgFile.survival.model, { "pipeline/survival_model.pkl": sha("pipeline/survival_model.pkl"), "pipeline/bulk_mutation_predictor.pkl": sha("pipeline/bulk_mutation_predictor.pkl") },
    "The survival model or the mutation caller changed since AMLCG was scored. Run scripts/accuracy_audit/exp33_amlcg_survival.py and make_evidence.py, and check the sentences that quote it.");
  // the mutation and fusion words were scored by the models and calibration of the main record
  assert.equal(evidence.models["pipeline/bulk_mutation_predictor.pkl"], sha("pipeline/bulk_mutation_predictor.pkl"));
});

test("AMLCG evidence: what the report says about its words and checks is not stronger than what AMLCG showed", () => {
  const W = VALIDATION.mutationWords.external2, share = (t) => t.mutated / t.rows;
  assert.ok(share(W.likely) < 0.95, "'likely' is not near-certain in any cohort measured; if it ever is, the wording can be revisited with the interval, not before");
  assert.ok(share(W.likely) > share(W.possible) && share(W.possible) > share(W.unlikely), "the words order the rows in AMLCG too");
  assert.ok(share(W.unlikely) < 0.1, "'unlikely' rows are mostly not mutated in AMLCG as well");
  // no healthy RNA-seq marrow was cleared by the check, and the card says so: that count is the one the sentence quotes
  const h = evidence.healthy_vs_aml_check_on_rnaseq_marrow.healthy_marrow;
  assert.equal(h.control, 0);
  assert.equal(h.n, 83, "two public cohorts of whole healthy marrow (64 aspirates, 19 mononuclear-cell samples); the 8 CD34+ cell samples of a third are not among them");
  assert.match(evidence.healthy_vs_aml_check_on_rnaseq_marrow.sample_types.GSE327386, /CD34\+/, "the record says what GSE327386's normal controls are");
  // the survival model adds no measurable accuracy over age + ELN alone in AMLCG, and the card must not claim a gain it did not show
  const g = evidence.survival_on_amlcg.gain_over_age_eln.deployed_no_tx;
  assert.ok(g.ci95[0] < 0 && g.ci95[1] > 0, "the interval of the gain over age + ELN holds zero in AMLCG; the app quotes it as is");
});
