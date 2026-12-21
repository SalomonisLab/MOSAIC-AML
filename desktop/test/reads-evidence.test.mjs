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
  assert.deepEqual(READS_EVIDENCE.beataml.reads_alone, b.reads_alone_categories);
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
  const ms = record.missense_scan;
  assert.deepEqual(READS_EVIDENCE.beataml.missense, { categories: ms.categories, ceiling: record.settings.missense_only_ceiling,
    only: { real: ms.carriers_found_only_by_the_scan, not_mutated: ms.non_carriers_found_only_by_the_scan } });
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
  // no category is chosen by how it scored: the reads are used wherever there are enough carriers, and where the expression model abstains the reads rate the category alone
  for (const [cat, c] of Object.entries(record.categories)) {
    assert.equal(c.reads_used, c.carriers_covered >= record.settings.min_carriers, cat);
    if (c.reads_used) assert.equal(Boolean(rates.categories[cat].reads_only), Boolean(c.abstained), `${cat}: the reads rate it alone exactly when the expression model abstains`);
  }
  // a category rated by the reads alone starts from its carrier rate and is held below "likely"
  const alone = Object.entries(rates.categories).filter(([, r]) => r.reads_only);
  assert.deepEqual(alone.map(([k]) => k).sort(), ["CBL", "SMC1A"]);
  for (const [cat, r] of alone) {
    assert.equal(r.reads_only.ceiling, record.settings.reads_alone_ceiling, cat);
    assert.ok(r.reads_only.ceiling < 0.5, `${cat}: the reads alone never reach "likely"`);
    assert.ok(r.reads_only.prior > 0 && r.reads_only.prior < 0.1, `${cat}: the carrier rate`);
    // the rates carry what the record measured: the AUROC of the reads alone with its range, and the start counted in donors
    const a = record.reads_alone_auroc[cat], s = record.reads_alone_start.carrier_rate[cat];
    assert.deepEqual([r.reads_only.auroc, r.reads_only.auroc_ci95, r.reads_only.carrier_specimens, r.reads_only.carrier_donors], [a.auroc, a.ci95, a.carrier_specimens, a.carrier_donors], `${cat}: the AUROC and its range`);
    assert.deepEqual([r.reads_only.prior, r.reads_only.donors_positive, r.reads_only.donors], [s.rate, s.donors_positive, s.donors], `${cat}: the start is the carrier rate counted in donors`);
    assert.ok(s.donors < s.specimens && s.donors_positive <= s.specimens_positive, `${cat}: a patient can have several specimens`);
    assert.equal(r.auroc_with_reads, undefined, `${cat}: the model does not rate it, so no AUROC of model and reads together`);
    assert.equal(r.auroc_expression_only, undefined, `${cat}: nor one of the model`);
  }
});

test("reads evidence: how far the reads-alone result depends on the carrier rate it starts from, and the donors and ranges behind the two categories", () => {
  const s = record.reads_alone_start;
  assert.deepEqual(s.categories, ["CBL", "SMC1A"]);
  assert.ok(s.seeds.length >= 5, "five donor-fold seeds at least");
  for (const name of ["training_cohort", "fold_left_out"]) {
    const d = s[name].difference;
    assert.deepEqual(Object.keys(s[name].per_seed), s.seeds.map(String), name);
    // the ceiling keeps the two categories out of "likely", however the carrier rate is set
    for (const k of ["likely_real", "false_likely"]) assert.deepEqual([d[k].min, d[k].max], [0, 0], `${name}: ${k}`);
    // and in every seed the reads move real mutations out of "unlikely" and the log-loss down
    assert.equal(d.unlikely_real.seeds_below_zero, s.seeds.length, name);
    assert.equal(d.log_loss.seeds_below_zero, s.seeds.length, name);
  }
  // the shipped side is the record's own headline (seed 0), rated and not rated
  assert.equal(s.training_cohort.per_seed["0"].rated.unlikely_real, record.beataml.reads.unlikely.mutated);
  assert.equal(s.training_cohort.per_seed["0"].not_rated.unlikely_real, record.beataml.reads_without_reads_alone.unlikely.mutated);
  assert.equal(s.training_cohort.per_seed["0"].rated.log_loss, record.beataml.reads.log_loss);
  // the donors behind the carriers, and the AUROC ranges
  for (const [cat, donors] of [["CBL", 5], ["SMC1A", 7]]) {
    assert.equal(record.categories[cat].carrier_donors, donors, cat);
    assert.equal(record.categories[cat].carriers, 7, cat);
    const a = record.reads_alone_auroc[cat];
    assert.equal(a.carrier_donors, donors, cat);
    assert.equal(a.carrier_specimens, record.categories[cat].carriers, cat);
    assert.equal(a.auroc, Math.round(record.categories[cat].reads.auroc * 1e4) / 1e4, `${cat}: the AUROC is the record's`);
    assert.ok(a.ci95[0] <= a.auroc && a.auroc <= a.ci95[1], `${cat}: the range holds the AUROC`);
  }
  assert.ok(record.reads_alone_auroc.CBL.ci95[0] < 0.5, "CBL's range includes chance, and the prose says so");
  // the two documents quote these numbers
  const one = (x) => x.toFixed(1);
  const effect = (name) => { const d = s[name].difference.unlikely_real; return `${one(d.mean)} (${d.min} to ${d.max})`; };
  const logLoss = (name) => s[name].difference.log_loss.mean.toFixed(5);
  const auroc = (cat) => { const a = record.reads_alone_auroc[cat]; return `${a.auroc.toFixed(2)} (${a.ci95[0].toFixed(2)} to ${a.ci95[1].toFixed(2)}`; };
  // the other starts (half, twice, 1%, 3%): the effect and the log-loss, as one table row's two cells
  const otherRow = (name) => { const d = s.other_starts[name].difference; return `| ${one(d.unlikely_real.mean)} (${d.unlikely_real.min} to ${d.unlikely_real.max}) | ${d.log_loss.mean.toFixed(5)} |`; };
  assert.deepEqual(Object.keys(s.other_starts).sort(), ["constant_1_percent", "constant_3_percent", "double", "half"]);
  for (const name of Object.keys(s.other_starts)) {
    const d = s.other_starts[name].difference;
    for (const k of ["likely_real", "false_likely"]) assert.deepEqual([d[k].min, d[k].max], [0, 0], `${name}: ${k}`);
    assert.equal(d.unlikely_real.seeds_below_zero, s.seeds.length, name);
    assert.equal(d.log_loss.seeds_below_zero, s.seeds.length, name);
  }
  // the start is a rate over patients: 10 of 566 for both categories, as the rates file ships it
  const rate = s.carrier_rate;
  assert.deepEqual([rate.CBL.donors_positive, rate.CBL.donors, rate.SMC1A.donors_positive, rate.SMC1A.donors], [10, 566, 10, 566]);
  for (const cat of ["CBL", "SMC1A"]) assert.equal(rates.categories[cat].reads_only.prior, rate[cat].rate, `${cat}: the shipped prior is the record's carrier rate`);
  const thirty = record.reads_alone_effect.seeds;
  const thirtyCell = `${one(thirty.difference.unlikely_real.mean)} (${thirty.difference.unlikely_real.min} to ${thirty.difference.unlikely_real.max}), lower in all ${thirty.count}`;
  for (const file of ["scripts/rna_reads/README.md", "deliverables/ACCURACY_PLAN.md"]) {
    const doc = fs.readFileSync(path.join(repo, file), "utf8").replace(/\r\n/g, "\n");
    for (const needle of [effect("training_cohort"), effect("fold_left_out"), logLoss("training_cohort"), logLoss("fold_left_out"), auroc("CBL"), auroc("SMC1A"),
      "7 specimens from 5 donors", "7 specimens from 7 donors", ...Object.keys(s.other_starts).map(otherRow), thirtyCell,
      `${rate.CBL.donors_positive} of ${rate.CBL.donors}`, `${(100 * rate.CBL.rate).toFixed(1)}%`]) {
      assert.ok(doc.includes(needle), `${file} quotes ${needle}`);
    }
    // the place where each document first says what the start is: patients, with the rate (the README names the two categories, the plan says both)
    const startFor = file.startsWith("scripts") ? "for CBL and for SMC1A;" : "for both;";
    assert.ok(doc.includes(`(${rate.CBL.donors_positive} of ${rate.CBL.donors}, ${(100 * rate.CBL.rate).toFixed(1)}%, ${startFor}`), `${file} gives the start in patients where the category is first rated alone`);
    if (file.startsWith("scripts")) assert.ok(doc.includes(`reads alone CV ${auroc("CBL")})`), `${file} shows the chip of CBL as the record has it`);
    for (const [cat, has] of [["CBL", "has an AUROC of "], ["SMC1A", "has "]]) {      // the paragraph that says what each AUROC rests on
      const c = record.categories[cat];
      assert.ok(doc.includes(`${cat} (${c.carriers} real mutations in ${c.carriers + c.non_carriers} rows, from ${c.carrier_donors} patients) ${has}${auroc(cat)}`), `${file} says ${cat}'s AUROC with its range where it says how many carriers it rests on`);
    }
    // what an earlier version said about the start, and the sentence that CBL's other six were not examined, are gone
    for (const stale of ["CBL 13 of 615", "13 of 615", "2.1%; SMC1A", "-10.5 (-12 to -8)", "was not examined", "-11.2 (-12 to -8)"]) {
      assert.ok(!doc.includes(stale), `${file} no longer says "${stale}"`);
    }
  }
});

test("reads evidence: how many rows of CBL and SMC1A reach possible in each seed, what stands behind their likelihoods, and that the two documents say exactly that", () => {
  const p = record.reads_alone_possible, f = record.reads_alone_facts;
  const seeds = record.reads_alone_effect.seeds;
  const one = (x) => x.toFixed(1), pc = (x) => `${Math.round(100 * x)}%`;
  assert.equal(p.seeds, seeds.count);
  assert.deepEqual(Object.keys(p.categories).sort(), ["CBL", "SMC1A"]);
  assert.deepEqual(Object.keys(f).sort(), ["CBL", "SMC1A"]);
  const stats = (v) => ({ mean: Math.round(100 * v.reduce((a, b) => a + b, 0) / v.length) / 100, min: Math.min(...v), max: Math.max(...v) });
  for (const [cat, d] of Object.entries(p.categories)) {
    for (const k of ["real", "not_mutated"]) {
      assert.equal(d[k].per_seed.length, p.seeds, `${cat} ${k}`);
      assert.deepEqual({ mean: d[k].mean, min: d[k].min, max: d[k].max }, stats(d[k].per_seed), `${cat} ${k}: the summary is the per-seed counts'`);
    }
    // seed 0 is the headline's own count of rows rated possible
    const poss = record.categories[cat].reads.possible;
    assert.equal(d.real.per_seed[0], poss.mutated, `${cat}: real rows rated possible in seed 0`);
    assert.equal(d.not_mutated.per_seed[0], poss.rows - poss.mutated, `${cat}: not mutated rows rated possible in seed 0`);
    // and the facts' carriers are the carriers of the record, in the states the record counts
    assert.equal(f[cat].carriers.specimens, record.categories[cat].carriers, cat);
    assert.equal(f[cat].carriers.donors, record.categories[cat].carrier_donors, cat);
    for (const [state, n] of Object.entries(record.categories[cat].states6_carriers)) assert.equal(f[cat].carrier_states[state].specimens, n, `${cat} ${state}`);
    assert.equal(f[cat].carrier_likelihoods_seed_0.length, f[cat].carriers.specimens, cat);
    assert.equal(f[cat].carrier_likelihoods_seed_0.filter((x) => x >= 0.2).length, d.real.per_seed[0], `${cat}: the carriers rated possible at seed 0 are the real rows at possible`);
    assert.ok(Math.max(...f[cat].carrier_likelihoods_seed_0) <= record.settings.reads_alone_ceiling, `${cat}: no carrier is above the ceiling`);
  }
  // the two together are the sums, and the real ones are exactly what the 30-seed effect says the reads move out of "unlikely" (nothing else differs between the two fits)
  const sum = (k) => p.categories.CBL[k].per_seed.map((n, i) => n + p.categories.SMC1A[k].per_seed[i]);
  assert.deepEqual(p.both.real.per_seed, sum("real"));
  assert.deepEqual(p.both.not_mutated.per_seed, sum("not_mutated"));
  const u = seeds.difference.unlikely_real;
  assert.deepEqual([-p.both.real.max, -p.both.real.min], [u.min, u.max]);
  assert.ok(Math.abs(-p.both.real.mean - u.mean) < 0.005, "the mean change in real rows rated unlikely is the mean count of real rows rated possible");
  // no finding in a non-carrier has an identifier, and every coordinate is left out
  assert.ok(!/chr[0-9XY]+:|sid|donor":"/.test(JSON.stringify(f).replace(/"donors":\d+/g, "")), "no coordinate or identifier in the facts");
  // what the two documents say
  const cbl = f.CBL, smc = f.SMC1A, pc7 = p.categories.CBL, ps = p.categories.SMC1A;
  const poss = (cat) => record.categories[cat].reads.possible;
  const short = (x) => x.change.split(" ").pop();
  const nonScan = (c) => c.non_carrier_findings.filter((x) => x.found_by === "scan");
  const stop = cbl.non_carrier_findings.find((x) => x.change.includes("nonsense")), del = cbl.non_carrier_findings.find((x) => x.change.includes("inframe del"));
  const half = nonScan(cbl).filter((x) => x.vaf >= 0.45 && x.vaf <= 0.6), y371 = cbl.non_carrier_findings.find((x) => x.change.includes("Y371H"));
  assert.equal(short(stop), "R206*");
  assert.equal(half.length, 4);
  assert.ok(cbl.carrier_scan_findings.some((x) => x.change.includes("Y371H")), "Y371H is also a carrier's change");
  const smcSites = smc.carrier_scan_findings.map((x) => (x.specimens > 1 ? `${short(x)} in ${x.specimens} specimens` : short(x))).join(", ");
  const seen = {}; for (const x of nonScan(smc)) seen[x.change] = (seen[x.change] || 0) + 1;
  const smcOnce = Object.values(seen).filter((n) => n === 1).length;
  const germline = nonScan(smc).filter((x) => x.vaf >= 0.75);
  const lows = cbl.carrier_likelihoods_seed_0.filter((x) => x < 0.01);
  const needles = [
    `At seed 0, ${poss("CBL").rows} rows are rated *possible* and ${poss("CBL").mutated} of them is real`,
    `the other ${cbl.carriers.specimens - poss("CBL").mutated} real mutations stay *unlikely*`,
    `${cbl.carrier_states.M.specimens} of them have a missense or in-frame finding and are rated ${pc(cbl.carrier_likelihoods_seed_0.filter((x) => x >= 0.1 && x < 0.2)[0])}`,
    `(those ${cbl.carrier_states.M.specimens} specimens are from ${cbl.carrier_states.M.donors} patients: ${cbl.carrier_scan_findings[0].specimens} specimens of one at Y371H, ${cbl.carrier_scan_findings[1].specimens} of the other at R420Q)`,
    `and ${cbl.carrier_states.N.specimens} show no finding in the reads that cover the gene (${(100 * lows[0]).toFixed(1)}% and ${(100 * lows[1]).toFixed(1)}%)`,
    `over the 30 seeds ${one(pc7.real.mean)} of the 7 (${pc7.real.min} to ${pc7.real.max}) are *possible*, beside ${one(pc7.not_mutated.mean)} (${pc7.not_mutated.min} to ${pc7.not_mutated.max}) rows that are not mutated`,
    `${poss("SMC1A").rows} rows are *possible* in every seed and all ${poss("SMC1A").mutated} real mutations are among them`,
    `beside ${poss("SMC1A").rows - poss("SMC1A").mutated} rows that are not mutated`,
    `the two categories put ${poss("CBL").rows + poss("SMC1A").rows} rows at *possible* and ${poss("CBL").mutated + poss("SMC1A").mutated} of them are real mutations (${Math.round(100 * (poss("CBL").mutated + poss("SMC1A").mutated) / (poss("CBL").rows + poss("SMC1A").rows))}%)`,
    `${one(p.both.real.mean)} on average (${p.both.real.min} to ${p.both.real.max}) over the 30 seeds, with ${poss("CBL").rows - poss("CBL").mutated + poss("SMC1A").rows - poss("SMC1A").mutated} rows that are not mutated rated *possible* beside them (${one(p.both.not_mutated.mean)} on average over the 30 seeds)`,
    `The gain is ${p.both.real.min} to ${p.both.real.max} of ${record.beataml.expression_only.carriers} real mutations`,
    `its truncating finding is ${cbl.carriers_with_own_finding.specimens} carrier (and ${cbl.non_carrier_findings.filter((x) => x.found_by === "own").length} non-carriers), and "no finding" is ${cbl.carrier_states.N.specimens} carriers`,
    `a stop-gain at R206 in ${stop.alt_reads} reads (${pc(stop.vaf)})`,
    `a 3-base in-frame deletion in ${del.alt_reads} of ${del.depth} reads (${pc(del.vaf)})`,
    `four have missense changes on about half of their reads (${pc(Math.min(...half.map((x) => x.vaf)))} to ${pc(Math.max(...half.map((x) => x.vaf)))})`,
    `the same Y371H change as a carrier patient, in ${y371.alt_reads} of ${y371.depth} reads (${pc(y371.vaf)})`,
    `SMC1A's ${smc.carriers.specimens} carriers share ${smc.carrier_scan_findings.length} changes (${smcSites})`,
    `its ${nonScan(smc).length} false missense or in-frame findings are at ${Object.keys(seen).length} positions seen once each`,
    `${germline.length} of those ${nonScan(smc).length} findings fill ${pc(Math.min(...germline.map((x) => x.vaf)))} to ${pc(Math.max(...germline.map((x) => x.vaf)))} of the reads`,
  ];
  assert.equal(smcOnce, Object.keys(seen).length, "every one of SMC1A's false findings is at a position seen once");
  for (const file of ["scripts/rna_reads/README.md", "deliverables/ACCURACY_PLAN.md"]) {
    const doc = fs.readFileSync(path.join(repo, file), "utf8").replace(/\r\n/g, "\n");
    for (const needle of needles) assert.ok(doc.includes(needle), `${file} says "${needle}"`);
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

test("missense scan: every ratio is one the app can use, a missense change alone stays below likely, and the record counts what the scan found", () => {
  const ceiling = record.settings.missense_only_ceiling;
  assert.ok(ceiling > 0 && ceiling < 0.5, "a missense or in-frame change alone is shown below the line the word likely starts at");
  const scanned = Object.entries(rates.categories).filter(([, r]) => r.missense);
  assert.ok(scanned.length >= 20, "the scan has ratios for the loss-of-function categories");
  for (const [cat, r] of scanned) {
    const lr = r.missense.lr;
    assert.deepEqual(Object.keys(lr).sort(), ["M", "N", "Ts", "TsM", "Tw", "TwM"], cat);
    assert.ok(lr.N <= 1 && ["Tw", "Ts", "M", "TwM", "TsM"].every((s) => lr[s] >= 1), `${cat}: a finding never lowers a likelihood and no finding never raises one`);
    assert.ok(lr.TwM >= Math.max(lr.Tw, lr.M) && lr.TsM >= Math.max(lr.Ts, lr.M), `${cat}: two findings are worth at least as much as either alone`);
    assert.equal(r.missense.ceiling, ceiling, cat);
    for (const s of Object.keys(lr)) assert.ok(r.missense.false_positive_rate[s] >= 0.003 && r.missense.sensitivity[s] <= 0.97, `${cat} ${s}`);
  }
  const ms = record.missense_scan;
  assert.ok(scanned.every(([c]) => record.categories[c].reads_used) && ms.categories >= scanned.length, "the ratios of the scan are for categories the reads are used in");
  // what a missense or in-frame change alone is worth: right far more often than the base rate (it is evidence), but less than half the time (so it is held below likely)
  const only = ms.carriers_found_only_by_the_scan / (ms.carriers_found_only_by_the_scan + ms.non_carriers_found_only_by_the_scan);
  const base = ms.carriers / (ms.carriers + ms.non_carriers);
  assert.ok(ms.carriers_found_only_by_the_scan > 0 && only > 3 * base, "a change the scan alone finds is real far more often than the base rate");
  assert.ok(only < 0.5, "a change the scan alone finds is real less than half the time, which is why it is held below likely");
  // the scan is measured against the same reads without it: a catch that rose, and a record that says what the no-scan run gave
  assert.ok(record.beataml.reads.unlikely.mutated < record.beataml.reads_without_missense_scan.unlikely.mutated, "real mutations rated unlikely fell with the scan");
  assert.ok(record.beataml.reads.log_loss < record.beataml.reads_without_missense_scan.log_loss, "log-loss fell with the scan");
});

test("fusion junction reads: the quoted numbers are the ones in the full record, and the reads never cost a case or add a false alarm", () => {
  const z = record.fusions;
  assert.ok(z, "the record has a fusions section");
  const F = READS_EVIDENCE.fusions;
  assert.equal(F.specimens, z.specimens);
  assert.equal(F.found_min_fragments, z.settings.found_min_fragments);
  assert.deepEqual(F.categories.map((c) => c.category), ["t15_17", "inv16", "t8_21", "kmt2a"]);
  for (const c of F.categories) {
    const x = z.cross_fit.all[c.category];
    assert.equal(c.label, z.categories[c.category].label, c.category);
    assert.equal(c.cases, x.signature.cases, c.category);
    assert.equal(c.n, x.signature.n, c.category);
    assert.deepEqual(c.signature, { found: x.signature.found, false_alarms: x.signature.false_alarms, unlikely_real: x.signature.unlikely_real }, c.category);
    assert.deepEqual(c.reads, { found: x.with_reads.found, false_alarms: x.with_reads.false_alarms, unlikely_real: x.with_reads.unlikely_real }, c.category);
    assert.deepEqual(c.reads_only, x.reads_only, c.category);
    // a finding only raises a likelihood: no case the signature found is lost, no false alarm is added, and no real case is rated unlikely that was not before
    assert.ok(c.reads.found >= c.signature.found, `${c.category}: found`);
    assert.ok(c.reads.false_alarms <= c.signature.false_alarms, `${c.category}: false alarms`);
    assert.ok(c.reads.unlikely_real <= c.signature.unlikely_real, `${c.category}: real cases rated unlikely`);
    // and what the reads found alone is a finding of real cases
    assert.ok(c.reads_only.found_carriers > c.reads_only.found_non_carriers, `${c.category}: findings are mostly real cases`);
  }
  const m = z.mutation_table_kmt2a_row;
  assert.deepEqual(F.mutation_row.cases, m.expression_only.cases);
  assert.equal(F.mutation_row.expression.found, m.expression_only.found);
  assert.equal(F.mutation_row.reads.found, m.with_reads.found);
  assert.ok(F.mutation_row.reads.found >= F.mutation_row.expression.found && F.mutation_row.reads.unlikely_real <= F.mutation_row.expression.unlikely_real);
});

test("fusion junction reads: every ratio is one the app can use, one per category of the screen, fitted for the catalogue that ships", () => {
  const f = rates.fusions;
  assert.ok(f, "the rates have a fusions section");
  assert.deepEqual(Object.keys(f.categories).sort(), ["inv16", "kmt2a", "t15_17", "t8_21"]);
  for (const [cat, r] of Object.entries(f.categories)) {
    assert.ok(r.lr_found >= 1, `${cat}: a finding never lowers a likelihood`);
    assert.ok(r.sensitivity > 0 && r.sensitivity <= 0.97 && r.false_positive_rate >= 0.003, cat);
    assert.equal(r.carriers, record.fusions.categories[cat].carriers, cat);
  }
  assert.equal(f.settings.found_min_fragments, JSON.parse(fs.readFileSync(path.join(repo, "pipeline", "rna_reads_catalogue.json"), "utf8")).rule.fusion.found_min_fragments);
  assert.equal(rates.catalogue_version, record.catalogue_version);
});

test("fusion junction reads: the Mutations section shows what the junctions add only when they were searched, with the record's counts", async () => {
  const ui = await loadUi();
  const rep = (rr) => ({ schema_version: 2, calibration: { method: "oof_platt" }, mutation_predictions: [],
    bulk_fusion_predictions: { available: true, predictions: [{ fusion: "inv16", label: "CBFB::MYH11 (inv(16))", call: "absent", calibrated_probability: 0.01 }], ...(rr ? { rna_reads: rr } : {}) } });
  const on = html(ui, ui.createElement(ui.Mutations, { report: rep({ scanned: true, found: [], probabilities_changed: 0 }) }));
  assert.match(on, /data-fusion-reads-accuracy/);
  const page = text(on);
  const F = READS_EVIDENCE.fusions;
  for (const c of F.categories) {
    assert.ok(page.includes(c.label), c.label);
    assert.ok(page.includes(`${c.signature.found} / ${c.signature.false_alarms} false alarm`), `${c.category} signature alone`);
    assert.ok(page.includes(`${c.reads.found} / ${c.reads.false_alarms} false alarm`), `${c.category} with reads`);
    assert.ok(page.includes(`${c.reads_only.found_carriers} of ${c.cases} cases; ${c.reads_only.found_non_carriers} of the ${F.specimens - c.cases} others`), `${c.category} reads alone`);
  }
  assert.ok(page.includes(`${F.specimens} BeatAML specimens with an RNA BAM`));
  assert.match(page, /Answering no for everyone would be right for \d+% \(PML::RARA\)/);
  assert.match(page, /Measured on past data in one cohort, not a promise for new data\./);
  assert.ok(page.includes(`The mutation table's KMT2A fusion row uses the same reads: ${F.mutation_row.expression.found} of ${F.mutation_row.cases} cases rated likely with expression alone, ${F.mutation_row.reads.found} with reads`));
  for (const off of [rep(undefined), rep({ scanned: false, found: [] })]) assert.doesNotMatch(html(ui, ui.createElement(ui.Mutations, { report: off })), /data-fusion-reads-accuracy|data-fusion-reads-note/);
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
  const bb = READS_EVIDENCE.beataml, left = bb.categories - bb.categories_with_reads;
  assert.deepEqual(bb.reads_alone, ["CBL", "SMC1A"]);
  assert.ok(on.includes(`The reads refine the likelihood of ${bb.categories_with_reads - bb.reads_alone.length} of the ${bb.categories} categories checked and rate CBL and SMC1A from the reads alone, which the expression model cannot rate; ${left === 1 ? "the other category has" : `the other ${left} categories have`} too few carriers; no category was left out for looking worse.`));
  assert.doesNotMatch(on, /the expression model does not rate them and the reads do not create a rating/);          // the sentence of v0.2.9: no longer true
  const strong = (f) => `${Math.round((100 * f.real) / (f.real + f.not_mutated))}%`;
  assert.ok(on.includes(`(strong) was right for ${strong(READS_EVIDENCE.beataml.findings.strong)} of the BeatAML findings and ${strong(READS_EVIDENCE.tcga.findings.strong)} of the TCGA-LAML ones; any other finding (weak) for ${strong(READS_EVIDENCE.beataml.findings.weak)} and ${strong(READS_EVIDENCE.tcga.findings.weak)}`));
  const m = READS_EVIDENCE.beataml.missense;
  assert.ok(on.includes(`A missense or in-frame change on its own, with no truncating finding in the category, was right for ${strong(m.only)} of the BeatAML findings (${m.only.real} real, ${m.only.not_mutated} not mutated) and is shown as at most ${Math.round(100 * m.ceiling)}%.`));
  assert.match(on, /Like for like: TCGA-LAML can only be read at the hotspot sites\. On the \d+ hotspot categories alone, BeatAML reads rate \d+% of the real mutations likely \(expression alone \d+%\)/);
  assert.match(on, /On all 50 categories of the panel on the same specimens \(6 have no read evidence and stay as they were\)/);
  const off = text(await render({ report: rep(undefined) }));
  assert.doesNotMatch(off, /with RNA reads/);
  const failed = text(await render({ report: rep({ available: false, reason: "No index." }) }));
  assert.doesNotMatch(failed, /with RNA reads/);
});
