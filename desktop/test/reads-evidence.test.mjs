// The report quotes what the patient's RNA reads add (src/lib/readsEvidence.js). Those numbers are measured with the shipped catalogue and
// likelihood ratios, so they are only true while those are the files in the build. These tests tie the quoted numbers, the full record in
// deliverables/rna_reads_evidence.json and the two shipped files together: change a ratio or a site and the hashes no longer agree, and this
// fails until scripts/rna_reads/fit_rates.py and make_evidence.py have been run again and the new numbers have been looked at.
import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";
import { READS_EVIDENCE } from "../src/lib/readsEvidence.js";
import { loadUi, html, text } from "./render-helper.mjs";

const here = path.dirname(fileURLToPath(import.meta.url));
const repo = path.resolve(here, "..", "..");
const record = JSON.parse(fs.readFileSync(path.join(repo, "deliverables", "rna_reads_evidence.json"), "utf8"));
const rates = JSON.parse(fs.readFileSync(path.join(repo, "pipeline", "rna_reads_rates.json"), "utf8"));
const sha = (rel) => {
  const bytes = Buffer.from(fs.readFileSync(path.join(repo, rel)).toString("latin1").replace(/\r\n/g, "\n"), "latin1");     // a Windows checkout may have CRLF
  return crypto.createHash("sha256").update(bytes).digest("hex");
};
const WORDS = ["likely", "possible", "unlikely"];
const slim = (w) => ({ rows: w.rows, carriers: w.carriers, likely: w.likely, possible: w.possible, unlikely: w.unlikely });

test("reads evidence: the quoted numbers are the ones in the full record", () => {
  assert.equal(READS_EVIDENCE.generated, record.generated);
  assert.deepEqual(READS_EVIDENCE.files, record.files);
  assert.deepEqual(READS_EVIDENCE.grade, { alt_reads: record.settings.grade.strong_min_alt_reads, share: record.settings.grade.strong_min_share });
  const b = record.beataml;
  assert.equal(READS_EVIDENCE.beataml.specimens, b.specimens);
  assert.equal(READS_EVIDENCE.beataml.donors, b.donors);
  assert.equal(READS_EVIDENCE.beataml.categories, b.categories_evaluated);
  assert.equal(READS_EVIDENCE.beataml.categories_with_reads, b.categories_with_reads);
  assert.deepEqual(READS_EVIDENCE.beataml.expression, slim(b.expression_only));
  assert.deepEqual(READS_EVIDENCE.beataml.reads, slim(b.reads));
  assert.equal(READS_EVIDENCE.beataml.hotspot.categories, b.hotspot_categories.categories.length);
  assert.deepEqual(READS_EVIDENCE.beataml.hotspot.expression, slim(b.hotspot_categories.expression_only));
  assert.deepEqual(READS_EVIDENCE.beataml.hotspot.reads, slim(b.hotspot_categories.reads));
  assert.equal(READS_EVIDENCE.beataml.panel.categories, b.whole_panel.categories);
  assert.equal(READS_EVIDENCE.beataml.panel.without_reads, b.whole_panel.without_read_source.length);
  assert.deepEqual(READS_EVIDENCE.beataml.panel.expression, slim(b.whole_panel.expression_only));
  assert.deepEqual(READS_EVIDENCE.beataml.panel.reads, slim(b.whole_panel.reads));
  const f = Object.values(record.findings_by_source);
  const sum = (k) => f.reduce((n, x) => n + x[k], 0);
  assert.deepEqual(READS_EVIDENCE.beataml.findings, { strong: { real: sum("found_strong"), not_mutated: sum("false_strong") }, weak: { real: sum("found_weak"), not_mutated: sum("false_weak") } });
  const seeds = Object.values(record.donor_fold_seeds);
  for (const k of ["likely_real", "unlikely_real", "false_likely"]) assert.deepEqual(READS_EVIDENCE.beataml.donor_folds[k], [Math.min(...seeds.map((s) => s[k])), Math.max(...seeds.map((s) => s[k]))], k);
  assert.equal(READS_EVIDENCE.tcga.cases, record.tcga.cases);
  assert.deepEqual(READS_EVIDENCE.tcga.expression, slim(record.tcga.before));
  assert.deepEqual(READS_EVIDENCE.tcga.reads, slim(record.tcga.after_positive_only));
  assert.deepEqual(READS_EVIDENCE.tcga.findings, record.tcga.findings_by_grade);
});

test("reads evidence: the record was measured with the rates and the catalogue that ship", () => {
  assert.equal(record.files["pipeline/rna_reads_rates.json"], sha("pipeline/rna_reads_rates.json"), "rates changed since the record was made");
  assert.equal(record.files["pipeline/rna_reads_catalogue.json"], sha("pipeline/rna_reads_catalogue.json"), "catalogue changed since the record was made");
  assert.equal(rates.catalogue_version, record.catalogue_version);
  assert.deepEqual(rates.settings, record.settings);
  const used = Object.entries(record.categories).filter(([, c]) => c.reads_used).map(([k]) => k).sort();
  assert.deepEqual(Object.keys(rates.categories).sort(), used, "the categories with a ratio are the ones the record says use the reads");
  assert.equal(record.beataml.categories_with_reads, used.length);
  // no category is chosen by how it scored: the reads are used wherever the model rates the category and there are enough carriers
  for (const [cat, c] of Object.entries(record.categories)) {
    assert.equal(c.reads_used, !c.abstained && c.carriers_covered >= record.settings.min_carriers, cat);
  }
});

test("reads evidence: the numbers add up and the reads did not make the headline worse", () => {
  for (const [name, w] of [["beataml expression", record.beataml.expression_only], ["beataml reads", record.beataml.reads], ["beataml ungraded", record.beataml.reads_not_graded],
    ["panel expression", record.beataml.whole_panel.expression_only], ["panel reads", record.beataml.whole_panel.reads],
    ["hotspot expression", record.beataml.hotspot_categories.expression_only], ["hotspot reads", record.beataml.hotspot_categories.reads],
    ["tcga expression", record.tcga.before], ["tcga reads", record.tcga.after_positive_only]]) {
    assert.equal(WORDS.reduce((n, k) => n + w[k].rows, 0), w.rows, `${name}: the words cover every row`);
    assert.equal(WORDS.reduce((n, k) => n + w[k].mutated, 0), w.carriers, `${name}: the words cover every real mutation`);
  }
  // the headline: more real mutations are rated likely, fewer are rated unlikely, the likely ratings are right more often, and there are no more false ones
  for (const [name, x, r] of [["BeatAML", record.beataml.expression_only, record.beataml.reads], ["BeatAML hotspot categories", record.beataml.hotspot_categories.expression_only, record.beataml.hotspot_categories.reads],
    ["BeatAML whole panel", record.beataml.whole_panel.expression_only, record.beataml.whole_panel.reads]]) {
    assert.ok(r.likely.mutated > x.likely.mutated && r.unlikely.mutated < x.unlikely.mutated, `${name}: catch rose, misses fell`);
    assert.ok(r.precision_likely > x.precision_likely && r.log_loss < x.log_loss && r.accuracy_at_50 > x.accuracy_at_50, `${name}: precision, log-loss and accuracy improved`);
    assert.ok(r.false_likely <= x.false_likely, `${name}: no more false 'likely' ratings than expression alone`);
  }
  const t0 = record.tcga.before, t1 = record.tcga.after_positive_only;
  assert.ok(t1.likely.mutated > t0.likely.mutated && t1.unlikely.mutated < t0.unlikely.mutated && t1.precision_likely > t0.precision_likely && t1.log_loss < t0.log_loss, "TCGA-LAML: catch, misses, precision and log-loss improved");
  // a strong finding is right more often than a weak one, in both cohorts
  const share = (f) => f.real / (f.real + f.not_mutated);
  assert.ok(share(READS_EVIDENCE.beataml.findings.strong) > share(READS_EVIDENCE.beataml.findings.weak));
  assert.ok(share(READS_EVIDENCE.tcga.findings.strong) > share(READS_EVIDENCE.tcga.findings.weak));
  // grading is worth it: fewer false 'likely' ratings than one ratio for every finding
  assert.ok(record.beataml.reads.false_likely < record.beataml.reads_not_graded.false_likely);
  // where the grade limits sit changes the counts by little
  const sens = record.grade_sensitivity.filter((s) => s.alt_reads > 0);
  assert.ok(Math.max(...sens.map((s) => s.likely_real)) - Math.min(...sens.map((s) => s.likely_real)) < 0.03 * record.beataml.reads.carriers);
});

test("reads evidence: every rate is a ratio the app can use", () => {
  const g = rates.settings.grade;
  for (const [cat, r] of Object.entries(rates.categories)) {
    assert.ok(r.lr_positive_strong >= 1 && r.lr_positive_weak >= 1 && r.lr_negative > 0 && r.lr_negative <= 1, cat);
    assert.equal(r.strong_min_alt_reads, g.strong_min_alt_reads, cat);
    assert.equal(r.strong_min_vaf, r.source === "itd" ? g.flt3_itd_strong_min_share : g.strong_min_share, cat);
  }
  for (const cat of Object.keys(rates.not_used)) assert.ok(!(cat in rates.categories), `${cat}: not both used and not used`);
});

const render = async (props) => { const ui = await loadUi(); return html(ui, ui.createElement(ui.Mutations, props)); };
const rep = (rr) => ({ schema_version: 2, calibration: { method: "oof_platt" }, rna_reads: rr,
  mutation_predictions: [{ mutation: "FLT3_ITD", call: "present", calibrated_probability: 0.7, confidence: "ok" }] });

test("reads evidence: the Mutations section shows the measured table only when the reads were used, with the record's counts", async () => {
  const on = text(await render({ report: rep({ available: true, profile: { validated: true }, categories_with_reads: 3, probabilities_changed: 1, notes: [] }) }));
  const pct = (k, n) => `${n ? Math.round((100 * k) / n) : 0}% (${k.toLocaleString("en-US")} of ${n.toLocaleString("en-US")})`;
  for (const c of [READS_EVIDENCE.beataml, READS_EVIDENCE.tcga]) {
    assert.ok(on.includes(`Mutation really there, ${c.name}`), c.name);
    for (const w of WORDS) {
      assert.ok(on.includes(pct(c.expression[w].mutated, c.expression[w].rows)), `${c.name} ${w} expression alone`);
      assert.ok(on.includes(pct(c.reads[w].mutated, c.reads[w].rows)), `${c.name} ${w} with reads`);
    }
  }
  assert.match(on, /expression alone/);
  assert.match(on, /with RNA reads/);
  assert.match(on, /a model that always answered no would be right for \d+\.\d% of the BeatAML cross-validation rows and \d+\.\d% of the TCGA-LAML rows and find none of the real mutations/i);
  assert.match(on, /Rows rated likely that were not mutated: BeatAML cross-validation \d+ with expression alone, \d+ with reads; TCGA-LAML \d+ with expression alone, \d+ with reads\./);
  assert.match(on, /not a promise for new data/);
  assert.match(on, /independent; hotspot categories only; positive findings only/);
  assert.match(on, /no category was left out for looking worse/);
  const strong = (f) => `${Math.round((100 * f.real) / (f.real + f.not_mutated))}%`;
  assert.ok(on.includes(`(strong) was right for ${strong(READS_EVIDENCE.beataml.findings.strong)} of the BeatAML findings and ${strong(READS_EVIDENCE.tcga.findings.strong)} of the TCGA-LAML ones; any other finding (weak) for ${strong(READS_EVIDENCE.beataml.findings.weak)} and ${strong(READS_EVIDENCE.tcga.findings.weak)}`));
  assert.match(on, /Like for like: TCGA-LAML can only be read at the hotspot sites\. On the \d+ hotspot categories alone, BeatAML reads rate \d+% of the real mutations likely \(expression alone \d+%\)/);
  assert.match(on, /On all 50 categories of the panel on the same specimens \(6 have no read evidence and stay as they were\)/);
  const off = text(await render({ report: rep(undefined) }));
  assert.doesNotMatch(off, /with RNA reads/);
  const failed = text(await render({ report: rep({ available: false, reason: "No index." }) }));
  assert.doesNotMatch(failed, /with RNA reads/);
});
