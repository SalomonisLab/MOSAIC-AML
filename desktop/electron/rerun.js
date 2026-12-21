// Re-running patients after an update: who was analysed with an older version, a one-at-a-time queue, and what changed.
// Pure Node (no Electron) so node:test can run it.
const fs = require("fs");
const path = require("path");
const { cleanVersion, compareVersions } = require("./version");
const { summaryFromReport } = require("./store");

// Every file a patient's analysis reads. A re-run needs all of them to still be where they were.
const INPUT_KEYS = ["input", "vcf", "maf", "fusions", "bam"];

// patients: store.list() entries (each has state and analyzedWith). A patient is offered a re-run when its result is finished
// and was made by an older version, or by a version that was never recorded. One made by this version or a newer one is left
// alone (the app may have been rolled back). A patient whose input file has moved cannot be re-run: it is listed with the reason.
function planRerun(patients, currentVersion, exists = fs.existsSync) {
  const current = cleanVersion(currentVersion);
  const eligible = [], skipped = [];
  if (!current) return { current: null, eligible, skipped };
  for (const p of Array.isArray(patients) ? patients : []) {
    if (!p || p.state !== "done") continue;
    const from = cleanVersion(p.analyzedWith);
    if (from && compareVersions(from, current) >= 0) continue;
    const missing = INPUT_KEYS.filter((k) => p[k] && !exists(String(p[k]))).map((k) => path.basename(String(p[k])));
    if (missing.length) skipped.push({ id: p.id, name: p.name, from, reason: `the input file is no longer where it was (${missing.join(", ")})` });
    else eligible.push({ id: p.id, name: p.name, from });
  }
  return { current, eligible, skipped };
}

// One patient at a time: the analysis loads the models into memory, so a long list must not start them all together.
// launch(id, finish) starts one analysis and calls finish(ok) when it ends. onChange(state) fires after every change.
function createRerunQueue({ launch, onChange = () => {} }) {
  let pending = [], total = 0, finished = 0, failed = 0, current = null, stopped = false;
  const state = () => ({ running: current !== null || pending.length > 0, total, finished, failed, current, stopped, remaining: pending.length });
  const notify = () => { try { onChange(state()); } catch { /* a listener must not break the queue */ } };
  function pump() {
    if (current !== null) return;
    if (!pending.length) { notify(); return; }
    const id = pending.shift();
    current = id;
    notify();
    let settled = false;
    const finish = (ok) => {
      if (settled) return;
      settled = true;
      current = null; finished++; if (!ok) failed++;
      pump();
    };
    try { launch(id, finish); } catch { finish(false); }
  }
  return {
    // Ids already waiting or running are not added twice. Starting a new list while none runs starts the counts over.
    start(ids) {
      const fresh = (Array.isArray(ids) ? ids : []).filter((id, i, a) => typeof id === "string" && a.indexOf(id) === i && id !== current && !pending.includes(id));
      if (!fresh.length) { notify(); return; }
      if (current === null && pending.length === 0) { total = 0; finished = 0; failed = 0; stopped = false; }
      total += fresh.length;
      pending.push(...fresh);
      pump();
    },
    // The one running now finishes; the others stay where they were (on the older version).
    stop() { if (pending.length) stopped = true; pending = []; notify(); },
    state,
  };
}

const pct = (x) => (typeof x === "number" && Number.isFinite(x) ? `${Math.round(x * 100)}%` : null);
const words = (a) => (a && a.length ? a.join(", ") : "none");

// The headline facts a clinician would look at first, as short text, for one report.
function headlineFacts(report) {
  let h;
  try { h = summaryFromReport(report || {}); } catch { h = {}; }      // an odd or damaged report has no headline; it must not stop the comparison
  const seq = (report && report.sequencing_ingest) || {};
  const hint = seq.eln_2022_hint && typeof seq.eln_2022_hint === "object" ? seq.eln_2022_hint.eln_2022 : null;
  const bf = (report && report.bulk_fusion_predictions) || {};
  return {
    "Survival risk group": h.risk || "not estimated",
    "Chance of complete remission": pct(h.remission) || "not estimated",
    "Likely mutations": words(h.mutations),
    "APL alert": h.emergencyApl ? "emergency" : h.possibleApl ? "possible APL" : "none",
    "ELN-2022 hint": hint || "none",
    "RNA signatures called": words(Array.isArray(bf.called_fusions) ? bf.called_fusions.slice().sort() : []),
    "Input check": (report && report.input_qc && report.input_qc.status) || "not run",
  };
}

// What differs between the result made before a re-run and the one made by it. Only changes are listed.
function describeChanges(before, after) {
  const a = headlineFacts(before), b = headlineFacts(after);
  const items = Object.keys(b).filter((k) => a[k] !== b[k]).map((k) => ({ label: k, before: a[k], after: b[k] }));
  return { same: items.length === 0, items };
}

module.exports = { INPUT_KEYS, planRerun, createRerunQueue, describeChanges, headlineFacts };
