import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { createRequire } from "node:module";
import { loadUi, html, text } from "./render-helper.mjs";
const require = createRequire(import.meta.url);
const { cleanVersion, compareVersions, versionOf } = require("../electron/version.js");
const { planRerun, createRerunQueue, describeChanges, headlineFacts } = require("../electron/rerun.js");
const { createStore } = require("../electron/store.js");

const tmp = () => fs.mkdtempSync(path.join(os.tmpdir(), "mosaic-rerun-"));
const always = () => true;
const done = (id, analyzedWith, extra = {}) => ({ id, name: id.toUpperCase(), state: "done", analyzedWith, input: "C:/data/a.tsv", ...extra });

// --- versions -------------------------------------------------------------------------------------------------------------

test("cleanVersion reads the forms the app writes and refuses everything else", () => {
  assert.equal(cleanVersion("0.2.1"), "0.2.1");
  assert.equal(cleanVersion("v0.2.1"), "0.2.1");
  assert.equal(cleanVersion(" V1.10.0 "), "1.10.0");
  assert.equal(cleanVersion("0.2.1-beta.3"), "0.2.1");
  for (const bad of ["", "latest", "0.2", "x.y.z", null, undefined, 3, {}]) assert.equal(cleanVersion(bad), null, String(bad));
});

test("compareVersions compares numbers, not text (0.10.0 is newer than 0.9.0)", () => {
  assert.equal(compareVersions("0.9.0", "0.10.0"), -1);
  assert.equal(compareVersions("v0.2.1", "0.2.1"), 0);
  assert.equal(compareVersions("1.0.0", "0.99.99"), 1);
  assert.equal(compareVersions("0.2.0", "garbage"), null);
});

test("versionOf trusts the stamp inside the report over the patient's own record", () => {
  assert.equal(versionOf({ analyzedWith: "0.1.0" }, { app_version: "0.2.0" }), "0.2.0");
  assert.equal(versionOf({ analyzedWith: "0.1.0" }, { }), "0.1.0");
  assert.equal(versionOf({}, null), null);
});

// --- who is offered a re-run ----------------------------------------------------------------------------------------------

test("planRerun offers finished patients made by an older version, and no one else", () => {
  const plan = planRerun([
    done("old", "0.1.2"), done("same", "0.2.0"), done("newer", "0.3.0"),
    { id: "failed", name: "F", state: "failed", analyzedWith: "0.1.0" },
    { id: "busy", name: "B", state: "running", analyzedWith: "0.1.0" },
  ], "0.2.0", always);
  assert.equal(plan.current, "0.2.0");
  assert.deepEqual(plan.eligible.map((p) => p.id), ["old"]);
  assert.equal(plan.eligible[0].from, "0.1.2");
  assert.deepEqual(plan.skipped, []);
});

test("planRerun treats a result with no recorded version as older, and an app version with a v prefix as itself", () => {
  const plan = planRerun([done("unknown", null), done("garbled", "banana"), done("same", "v0.2.0")], "v0.2.0", always);
  assert.deepEqual(plan.eligible.map((p) => p.id).sort(), ["garbled", "unknown"]);
  assert.equal(plan.eligible[0].from, null);
});

test("planRerun with an unusable current version offers nothing", () => {
  assert.deepEqual(planRerun([done("a", "0.1.0")], "dev", always), { current: null, eligible: [], skipped: [] });
  assert.deepEqual(planRerun(null, "0.2.0", always), { current: "0.2.0", eligible: [], skipped: [] });
});

test("planRerun lists, with the reason, a patient whose input file has moved, and checks every input the analysis reads", () => {
  const seen = [];
  const exists = (p) => { seen.push(p); return !/gone/.test(p); };
  const plan = planRerun([
    done("fine", "0.1.0", { maf: "C:/data/x.maf", vcf: "C:/data/x.vcf" }),
    done("moved", "0.1.0", { input: "C:/data/gone.tsv" }),
    done("moved-maf", "0.1.0", { maf: "C:/data/gone-calls.maf", fusions: "C:/data/gone-fus.tsv" }),
  ], "0.2.0", exists);
  assert.deepEqual(plan.eligible.map((p) => p.id), ["fine"]);
  assert.deepEqual(plan.skipped.map((p) => p.id), ["moved", "moved-maf"]);
  assert.match(plan.skipped[0].reason, /no longer where it was \(gone\.tsv\)/);
  assert.match(plan.skipped[1].reason, /gone-calls\.maf, gone-fus\.tsv/);
  for (const p of ["C:/data/x.maf", "C:/data/x.vcf"]) assert.ok(seen.includes(p), `${p} was checked`);
});

test("planRerun checks the patient's RNA-read file too: a re-run without it would drop what the reads added", () => {
  const exists = (p) => !/gone/.test(p);
  const plan = planRerun([done("has-bam", "0.1.0", { bam: "C:/reads/p1.bam" }), done("lost-bam", "0.1.0", { bam: "C:/reads/gone-p2.bam" })], "0.2.0", exists);
  assert.deepEqual(plan.eligible.map((p) => p.id), ["has-bam"]);
  assert.deepEqual(plan.skipped.map((p) => p.id), ["lost-bam"]);
  assert.match(plan.skipped[0].reason, /gone-p2\.bam/);
});

// --- the queue ------------------------------------------------------------------------------------------------------------

function fakeQueue() {
  const launched = [], finishers = {}, states = [];
  const q = createRerunQueue({ launch: (id, finish) => { launched.push(id); finishers[id] = finish; }, onChange: (s) => states.push(s) });
  return { q, launched, finishers, states };
}

test("the queue runs one patient at a time, in order, and counts failures", () => {
  const { q, launched, finishers } = fakeQueue();
  q.start(["a", "b", "c"]);
  assert.deepEqual(launched, ["a"], "only the first starts");
  assert.deepEqual(q.state(), { running: true, total: 3, finished: 0, failed: 0, current: "a", stopped: false, remaining: 2 });
  finishers.a(true);
  assert.deepEqual(launched, ["a", "b"]);
  finishers.b(false);
  assert.deepEqual(launched, ["a", "b", "c"]);
  finishers.c(true);
  assert.deepEqual(q.state(), { running: false, total: 3, finished: 3, failed: 1, current: null, stopped: false, remaining: 0 });
});

test("the queue ignores a patient that is already waiting or running, and ids that are not text", () => {
  const { q, launched, finishers } = fakeQueue();
  q.start(["a", "a", "b", 7, null]);
  q.start(["a", "b", "c"]);
  assert.equal(q.state().total, 3);
  finishers.a(true); finishers.b(true); finishers.c(true);
  assert.deepEqual(launched, ["a", "b", "c"]);
});

test("finishing the same patient twice counts once", () => {
  const { q, launched, finishers } = fakeQueue();
  q.start(["a", "b"]);
  finishers.a(true); finishers.a(false);
  assert.equal(q.state().finished, 1);
  assert.equal(q.state().failed, 0);
  assert.deepEqual(launched, ["a", "b"]);
});

test("stop lets the running patient finish and drops the rest", () => {
  const { q, launched, finishers } = fakeQueue();
  q.start(["a", "b", "c"]);
  q.stop();
  assert.deepEqual(q.state(), { running: true, total: 3, finished: 0, failed: 0, current: "a", stopped: true, remaining: 0 });
  finishers.a(true);
  assert.deepEqual(launched, ["a"]);
  const st = q.state();
  assert.equal(st.running, false); assert.equal(st.finished, 1); assert.equal(st.stopped, true);
});

test("a launch that throws counts as a failure and the queue goes on", () => {
  const launched = [];
  const q = createRerunQueue({ launch: (id, finish) => { launched.push(id); if (id === "a") throw new Error("boom"); finish(true); } });
  q.start(["a", "b"]);
  assert.deepEqual(launched, ["a", "b"]);
  assert.deepEqual(q.state(), { running: false, total: 2, finished: 2, failed: 1, current: null, stopped: false, remaining: 0 });
});

test("a launch that finishes at once (a patient that cannot start) does not stall or recurse forever", () => {
  const q = createRerunQueue({ launch: (id, finish) => finish(false) });
  q.start(Array.from({ length: 500 }, (_, i) => `p${i}`));
  assert.equal(q.state().finished, 500); assert.equal(q.state().failed, 500); assert.equal(q.state().running, false);
});

test("a second run after the first finished starts the counts over; a listener that throws does not break the queue", () => {
  const launched = [];
  let finish;
  const q = createRerunQueue({ launch: (id, f) => { launched.push(id); finish = f; }, onChange: () => { throw new Error("listener"); } });
  q.start(["a"]); finish(false);
  assert.equal(q.state().failed, 1);
  q.start(["b"]);
  assert.deepEqual(q.state(), { running: true, total: 1, finished: 0, failed: 0, current: "b", stopped: false, remaining: 0 });
  finish(true);
  assert.deepEqual(launched, ["a", "b"]);
});

test("a patient added while the queue is running joins it", () => {
  const { q, launched, finishers } = fakeQueue();
  q.start(["a"]);
  q.start(["b"]);
  assert.equal(q.state().total, 2);
  finishers.a(true); finishers.b(true);
  assert.deepEqual(launched, ["a", "b"]); assert.equal(q.state().running, false);
});

// --- what changed ---------------------------------------------------------------------------------------------------------

const report = (over = {}) => ({
  mutation_predictions: [{ mutation: "NPM1_exon12_frameshift", call: "present", probability: 0.97, calibrated_probability: 0.9, confidence: "ok" }],
  treatment_response: [{ available: true, probability: 0.62 }],
  survival: { available: true, risk_group: "intermediate" },
  input_qc: { status: "pass" },
  ...over,
});

test("describeChanges says 'same' for two reports with the same headline", () => {
  assert.deepEqual(describeChanges(report(), report()), { same: true, items: [] });
});

test("describeChanges lists only the headline items that differ", () => {
  const after = report({ survival: { available: true, risk_group: "high" }, treatment_response: [{ available: true, probability: 0.5 }], bulk_fusion_predictions: { available: true, called_fusions: ["RUNX1::RUNX1T1"] } });
  const d = describeChanges(report(), after);
  assert.equal(d.same, false);
  assert.deepEqual(d.items.map((i) => i.label), ["Survival risk group", "Chance of complete remission", "RNA signatures called"]);
  const risk = d.items.find((i) => i.label === "Survival risk group");
  assert.equal(risk.before, "intermediate"); assert.equal(risk.after, "high");
  assert.equal(d.items.find((i) => i.label === "Chance of complete remission").after, "50%");
  assert.equal(d.items.find((i) => i.label === "RNA signatures called").before, "none");
});

test("describeChanges copes with a report that is missing or odd", () => {
  assert.doesNotThrow(() => describeChanges(null, {}));
  assert.doesNotThrow(() => describeChanges({ mutation_predictions: "x", survival: 5 }, undefined));
  const f = headlineFacts(undefined);
  assert.equal(f["Survival risk group"], "not estimated"); assert.equal(f["APL alert"], "none"); assert.equal(f["Input check"], "not run");
});

test("describeChanges reports a new APL alert and a changed ELN hint", () => {
  const after = report({ sequencing_ingest: { eln_2022_hint: { eln_2022: "Favorable" }, emergency_apl: true } });
  const d = describeChanges(report(), after);
  assert.deepEqual(d.items.map((i) => i.label).sort(), ["APL alert", "ELN-2022 hint"]);
  assert.equal(d.items.find((i) => i.label === "APL alert").after, "emergency");
});

// --- the store: version stamp, kept result, interrupted re-run -------------------------------------------------------------

function seedPatient(s, name, reportBody, metaExtra = {}) {
  const m = s.create({ name, state: "done", pct: 100, ...metaExtra });
  fs.mkdirSync(path.join(s.runRoot(m.id), "run"), { recursive: true });
  if (reportBody) fs.writeFileSync(s.reportPath(m.id), JSON.stringify(reportBody));
  return m;
}

test("list() says which version made each finished result, from the report first", () => {
  const s = createStore(tmp());
  const a = seedPatient(s, "stamped", { ...report(), app_version: "0.1.2" }, { analyzedWith: "0.0.1" });
  const b = seedPatient(s, "fallback", report(), { analyzedWith: "v0.1.5" });
  const c = seedPatient(s, "none", report());
  const d = s.create({ name: "running", state: "running", analyzedWith: "0.1.0" });
  const by = Object.fromEntries(s.list().map((p) => [p.id, p.analyzedWith]));
  assert.equal(by[a.id], "0.1.2"); assert.equal(by[b.id], "0.1.5"); assert.equal(by[c.id], null); assert.equal(by[d.id], "0.1.0");
});

test("archiveRun keeps the result a re-run is about to replace, with the version that made it", () => {
  const s = createStore(tmp());
  const m = seedPatient(s, "p", { ...report(), app_version: "0.1.2" });
  assert.equal(s.previous(m.id), null);
  assert.equal(s.archiveRun(m.id), true);
  const prev = s.previous(m.id);
  assert.equal(prev.version, "0.1.2");
  assert.equal(prev.report.app_version, "0.1.2");
  assert.ok(prev.archived);
  // the new result replaces the one in run/, the archived copy does not change
  fs.writeFileSync(s.reportPath(m.id), JSON.stringify({ ...report(), app_version: "0.2.0" }));
  assert.equal(s.previous(m.id).report.app_version, "0.1.2");
  assert.equal(s.report(m.id).app_version, "0.2.0");
  // no leftover temp file
  assert.deepEqual(fs.readdirSync(path.join(s.runRoot(m.id), "previous")).sort(), ["info.json", "patient_report.json"]);
});

test("archiveRun on a patient with no readable report does nothing and does not throw", () => {
  const s = createStore(tmp());
  const m = seedPatient(s, "empty", null);
  assert.equal(s.archiveRun(m.id), false);
  fs.writeFileSync(s.reportPath(m.id), "{ not json");
  assert.equal(s.archiveRun(m.id), false);
  assert.equal(s.previous(m.id), null);
});

test("a re-run cut short by the app closing leaves the patient on the earlier result, not as failed", () => {
  const s = createStore(tmp());
  const m = seedPatient(s, "cut", { ...report(), app_version: "0.1.2" }, { state: "running", rerunning: true });
  const plain = seedPatient(s, "plain", { ...report(), app_version: "0.1.2" }, { state: "running" });
  const noReport = seedPatient(s, "noreport", null, { state: "running", rerunning: true });
  s.failStale(new Set());
  const cut = s.meta(m.id);
  assert.equal(cut.state, "done"); assert.equal(cut.rerunning, false); assert.match(cut.rerunError, /closed before the re-run finished/);
  assert.equal(s.meta(plain.id).state, "failed", "an ordinary interrupted analysis is still failed");
  assert.equal(s.meta(noReport.id).state, "failed", "a re-run with no earlier result to fall back on is failed");
  // and that patient is offered the re-run again
  const plan = planRerun(s.list(), "0.2.0", always);
  assert.ok(plan.eligible.some((p) => p.id === m.id));
});

test("a patient whose re-run is still going is not failed by failStale", () => {
  const s = createStore(tmp());
  const m = seedPatient(s, "live", report(), { state: "running", rerunning: true });
  s.failStale(new Set([m.id]));
  assert.equal(s.meta(m.id).state, "running");
});

// --- the screens ----------------------------------------------------------------------------------------------------------

const plan = (n, extra = {}) => ({ current: "0.2.1", eligible: Array.from({ length: n }, (_, i) => ({ id: `p${i}`, name: `Patient ${i}`, from: i % 2 ? "0.2.0" : "0.1.2" })), skipped: [], ...extra });
const idle = { running: false, total: 0, finished: 0, failed: 0, current: null, stopped: false, remaining: 0 };

test("the offer banner names how many patients, which versions, and keeps the promise that earlier results are kept", async () => {
  const ui = await loadUi();
  const t = text(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(3), state: idle, patients: [], dismissed: false, acknowledged: true })));
  assert.match(t, /3 patients were analysed with an older version \(v0\.1\.2 and v0\.2\.0\)/);
  assert.match(t, /Re-run them on v0\.2\.1/);
  assert.match(t, /earlier result is kept/i);
  assert.match(t, /Re-run 3 patients/); assert.match(t, /Not now/);
});

test("the offer banner reads naturally for one patient, and for a result with no recorded version", async () => {
  const ui = await loadUi();
  const one = text(html(ui, ui.createElement(ui.RerunBanner, { plan: { current: "0.2.1", eligible: [{ id: "a", name: "A", from: null }], skipped: [] }, state: idle, patients: [], dismissed: false, acknowledged: true })));
  assert.match(one, /1 patient was analysed with an older version \(an unrecorded version\)/);
  assert.match(one, /Re-run it on v0\.2\.1/); assert.match(one, /Re-run this patient/);
});

test("the offer banner is gone once dismissed, and when nothing is old", async () => {
  const ui = await loadUi();
  assert.equal(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(2), state: idle, patients: [], dismissed: true, acknowledged: true })), "");
  assert.equal(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(0), state: idle, patients: [], dismissed: false, acknowledged: true })), "");
  assert.equal(html(ui, ui.createElement(ui.RerunBanner, { plan: null, state: idle, patients: [], dismissed: false, acknowledged: true })), "");
});

test("the offer banner says why a patient cannot be re-run", async () => {
  const ui = await loadUi();
  const p = plan(1, { skipped: [{ id: "x", name: "Gone Patient", from: "0.1.2", reason: "the input file is no longer where it was (a.tsv)" }] });
  const t = text(html(ui, ui.createElement(ui.RerunBanner, { plan: p, state: idle, patients: [], dismissed: false, acknowledged: true })));
  assert.match(t, /1 older report cannot be re-run: Gone Patient \(the input file is no longer where it was \(a\.tsv\)\)/);
  const only = text(html(ui, ui.createElement(ui.RerunBanner, { plan: { current: "0.2.1", eligible: [], skipped: p.skipped }, state: idle, patients: [], dismissed: false, acknowledged: true })));
  assert.doesNotMatch(only, /Re-run \d+ patients/); assert.match(only, /cannot be re-run/);
});

test("while re-running the banner shows progress, the patient being done, and a stop button", async () => {
  const ui = await loadUi();
  const st = { running: true, total: 4, finished: 1, failed: 0, current: "p1", stopped: false, remaining: 2 };
  const m = html(ui, ui.createElement(ui.RerunBanner, { plan: plan(3), state: st, patients: [{ id: "p1", name: "Patient One" }], dismissed: true, acknowledged: true }));
  const t = text(m);
  assert.match(t, /1 of 4 done/); assert.match(t, /Now: Patient One/); assert.match(t, /Stop after this one/);
  assert.match(m, /width:25%/);
});

test("when the re-run ends the banner says how it went until the person clicks OK", async () => {
  const ui = await loadUi();
  const st = { running: false, total: 3, finished: 3, failed: 1, current: null, stopped: false, remaining: 0 };
  const t = text(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(1), state: st, patients: [], dismissed: false, acknowledged: false })));
  assert.match(t, /Re-ran 2 patients on v0\.2\.1/); assert.match(t, /1 patient could not be re-run and keep the earlier result/); assert.match(t, /OK/);
  const after = text(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(0), state: st, patients: [], dismissed: false, acknowledged: true })));
  assert.equal(after.trim(), "");
});

test("one patient re-run from its own page leaves no result banner, unless it failed", async () => {
  const ui = await loadUi();
  const one = { running: false, total: 1, finished: 1, failed: 0, current: null, stopped: false, remaining: 0 };
  const t = text(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(2), state: one, patients: [], dismissed: false, acknowledged: false })));
  assert.match(t, /2 patients were analysed with an older version/, "the offer for the others is what shows");
  assert.doesNotMatch(t, /Re-ran/);
  const bad = text(html(ui, ui.createElement(ui.RerunBanner, { plan: plan(2), state: { ...one, failed: 1 }, patients: [], dismissed: false, acknowledged: false })));
  assert.match(bad, /1 patient could not be re-run/);
});

test("the patient page card lists what a re-run changed, or says the headline is the same", async () => {
  const ui = await loadUi();
  const changed = text(html(ui, ui.createElement(ui.RerunChanges, { changes: { from: "0.1.2", to: "0.2.1", same: false, items: [{ label: "Survival risk group", before: "intermediate", after: "high" }] }, meta: { rerun: { from: "0.1.2", at: "2026-12-19T10:00:00Z" } } })));
  assert.match(changed, /1 headline result is different from v0\.1\.2/); assert.match(changed, /Survival risk group: intermediate .*high/);
  const same = text(html(ui, ui.createElement(ui.RerunChanges, { changes: { from: "0.1.2", to: "0.2.1", same: true, items: [] }, meta: {} })));
  assert.match(same, /Same headline results as v0\.1\.2/);
  assert.equal(html(ui, ui.createElement(ui.RerunChanges, { changes: null, meta: {} })), "");
});

test("a re-run that did not finish is shown on the patient page with the reason", async () => {
  const ui = await loadUi();
  const t = text(html(ui, ui.createElement(ui.RerunError, { meta: { rerunError: "input not found: a.tsv" }, version: "0.2.1" })));
  assert.match(t, /re-run on v0\.2\.1 did not finish: input not found: a\.tsv/); assert.match(t, /still shows the earlier result/);
  assert.equal(html(ui, ui.createElement(ui.RerunError, { meta: { rerunError: null }, version: "0.2.1" })), "");
});
