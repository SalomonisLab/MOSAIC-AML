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
  const b = record.beataml;
  assert.equal(READS_EVIDENCE.beataml.specimens, b.specimens);
  assert.equal(READS_EVIDENCE.beataml.donors, b.donors);
  assert.equal(READS_EVIDENCE.beataml.categories, b.categories_evaluated);
  assert.equal(READS_EVIDENCE.beataml.categories_with_reads, b.categories_with_reads);
  assert.deepEqual(READS_EVIDENCE.beataml.expression, slim(b.expression_only));
  assert.deepEqual(READS_EVIDENCE.beataml.reads, slim(b.reads_where_they_help));
  assert.equal(READS_EVIDENCE.tcga.cases, record.tcga.cases);
  assert.deepEqual(READS_EVIDENCE.tcga.expression, slim(record.tcga.before));
  assert.deepEqual(READS_EVIDENCE.tcga.reads, slim(record.tcga.after_positive_only));
});

test("reads evidence: the record was measured with the rates and the catalogue that ship", () => {
  assert.equal(record.files["pipeline/rna_reads_rates.json"], sha("pipeline/rna_reads_rates.json"), "rates changed since the record was made");
  assert.equal(record.files["pipeline/rna_reads_catalogue.json"], sha("pipeline/rna_reads_catalogue.json"), "catalogue changed since the record was made");
  assert.equal(rates.catalogue_version, record.catalogue_version);
  const used = Object.entries(record.categories).filter(([, c]) => c.way !== "none").map(([k]) => k).sort();
  assert.deepEqual(Object.keys(rates.categories).sort(), used, "the categories with a ratio are the ones the record says use the reads");
  assert.equal(record.beataml.categories_with_reads, used.length);
});

test("reads evidence: the numbers add up and nothing the record says is used got worse", () => {
  for (const [name, w] of [["beataml expression", record.beataml.expression_only], ["beataml reads", record.beataml.reads_where_they_help], ["tcga expression", record.tcga.before], ["tcga reads", record.tcga.after_positive_only]]) {
    assert.equal(WORDS.reduce((n, k) => n + w[k].rows, 0), w.rows, `${name}: the words cover every row`);
    assert.equal(WORDS.reduce((n, k) => n + w[k].mutated, 0), w.carriers, `${name}: the words cover every real mutation`);
  }
  for (const [cat, c] of Object.entries(record.categories)) {
    if (c.way === "none") continue;
    const b = c.expression_only, a = c[c.way];
    assert.ok(a.likely.mutated >= b.likely.mutated, `${cat}: real mutations rated likely did not fall`);
    assert.ok(a.unlikely.mutated <= b.unlikely.mutated, `${cat}: real mutations rated unlikely did not rise`);
    assert.ok(a.auroc === null || b.auroc === null || a.auroc >= b.auroc - record.settings.auroc_tolerance, `${cat}: AUROC did not fall`);
    assert.ok(a.log_loss <= b.log_loss + record.settings.log_loss_tolerance, `${cat}: log-loss did not rise`);
  }
  // the headline: more real mutations are rated likely, fewer are rated unlikely, and the likely ratings are right more often
  const x = record.beataml.expression_only, r = record.beataml.reads_where_they_help;
  assert.ok(r.likely.mutated > x.likely.mutated && r.unlikely.mutated < x.unlikely.mutated);
  assert.ok(r.precision_likely > x.precision_likely && r.log_loss < x.log_loss && r.accuracy_at_50 > x.accuracy_at_50);
  assert.ok(r.false_likely <= x.false_likely, "BeatAML: no more false 'likely' ratings than expression alone");
});

test("reads evidence: every rate is a ratio the app can use", () => {
  for (const [cat, r] of Object.entries(rates.categories)) {
    assert.ok(r.lr_positive > 1 && r.lr_negative > 0 && r.lr_negative <= 1, cat);
    assert.equal(r.lr_negative < 1, r.negative_findings === "used", cat);
  }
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
  const off = text(await render({ report: rep(undefined) }));
  assert.doesNotMatch(off, /with RNA reads/);
  const failed = text(await render({ report: rep({ available: false, reason: "No index." }) }));
  assert.doesNotMatch(failed, /with RNA reads/);
});
