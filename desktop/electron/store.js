// Patient store: one folder per patient under <root>/<id>/ with meta.json and run/patient_report.json.
// Pure Node (no Electron) so it can be tested with node:test.
const fs = require("fs");
const path = require("path");
const crypto = require("crypto");
const { cleanVersion, versionOf } = require("./version");

function slug(name) {
  const s = String(name || "patient").toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-+|-+$/g, "").slice(0, 40);
  return s || "patient";
}

function makeId(name, exists = () => false) {
  for (;;) {
    const id = `${slug(name)}-${crypto.randomBytes(3).toString("hex")}`;
    if (!exists(id)) return id;
  }
}

const num = (v) => (typeof v === "number" && Number.isFinite(v) ? v : null);

// The calibrated chance a call is right when the app has one, otherwise the caller's own number.
function callStrength(r) {
  return num(r.calibrated_probability) ?? num(r.probability) ?? 0;
}

function remissionOf(report) {
  const tr = report && report.treatment_response;
  const list = Array.isArray(tr) ? tr : tr ? [tr] : [];
  const induction =
    (report && report.clinical_supplied && report.clinical_supplied.induction) ||
    (report && report.survival && report.survival.clinical_supplied && report.survival.clinical_supplied.induction) ||
    null;
  const isNonInt = typeof induction === "string" && /non[_-]?intensive|palliat|hma|ven|ldac/i.test(induction);
  if (isNonInt) {
    const ni = list.find((m) => m && /non[_-]?intensive|venetoclax|hma/i.test(String(m.name || "")));
    return (ni && ni.available !== false && num(ni.probability) !== null) ? ni.probability : null;
  }
  const ok = list.find((m) => m && m.available !== false && num(m.probability) !== null && /intensive_cr|^intensive$/i.test(String(m.name || "")))
    || list.find((m) => m && m.available !== false && num(m.probability) !== null);
  return ok ? ok.probability : null;
}

function isWeakCall(r) {
  // an "abstain" row that the patient's RNA reads rate alone (scope "reads_only") is a rated row: the same rule as src/lib/report.js
  return Boolean(r && typeof r.confidence === "string" && r.confidence.startsWith("abstain") && !(r.calibration_scope === "reads_only" && num(r.calibrated_probability) !== null));
}

// A call is listed as a finding when it is "likely" (50% or more), the same band the Summary names; a report made before
// calibration has no likelihood to judge by, so its calls are listed as the model made them.
const LIKELY_AT = 0.5;

function summaryFromReport(report) {
  const preds = (report && report.mutation_predictions) || [];
  const present = preds
    .filter((r) => !isWeakCall(r) && (num(r.calibrated_probability) === null ? r.call === "present" : r.calibrated_probability >= LIKELY_AT))
    .sort((a, b) => callStrength(b) - callStrength(a));
  const surv = (report && report.survival) || {};
  const seq = (report && report.sequencing_ingest) || {};
  const supplied = ((report && report.ingest && report.ingest.mutations_supplied) || []).filter(Boolean);
  const gated = Boolean(report && report.mutation_caller && report.mutation_caller.gated);
  const consensus = (report && report.consensus) || {};
  const emergencyApl = Boolean(
    seq.emergency_apl || supplied.includes("t15_17")
    || (seq.eln_2022_hint && seq.eln_2022_hint.emergency) || consensus.emergency_alert,
  );
  // A low-support PML::RARA read, or the RNA signature for APL, must outrank a "healthy marrow (gated)" label.
  const bulkFusion = (report && report.bulk_fusion_predictions) || {};
  const possibleApl = !emergencyApl && Boolean(
    consensus.urgent_confirm_alert
    || (Array.isArray(seq.fusions) && seq.fusions.some((f) => f && f.low_confidence_urgent_confirm))
    || (bulkFusion.available && bulkFusion.suspected_apl),
  );
  const qc = report && report.input_qc && report.input_qc.status;
  const qcFail = qc === "fail";
  const out = {
    mutations: qcFail ? [] : present.slice(0, 4).map((r) => r.mutation),
    sequenced: supplied.slice(0, 4),
    gated,
    emergencyApl,
    remission: qcFail ? null : remissionOf(report),
    risk: qcFail || surv.available === false ? null : surv.risk_group || null,
  };
  // Optional flags are only present when set, so an ordinary report keeps the compact headline shape.
  if (possibleApl) out.possibleApl = true;
  if (qc === "fail" || qc === "warn") out.inputQc = qc;
  // the check failed only because the table lacks too many of the genes the models need (engine field input_qc.fail_cause)
  if (qc === "fail" && report.input_qc.fail_cause === "coverage") out.inputQcCause = "coverage";
  return out;
}

function readJSON(p) {
  try { return JSON.parse(fs.readFileSync(p, "utf8")); } catch { return null; }
}

function writeJSON(p, obj) {
  fs.mkdirSync(path.dirname(p), { recursive: true });
  const tmp = p + ".tmp";
  fs.writeFileSync(tmp, JSON.stringify(obj, null, 1));
  fs.renameSync(tmp, p);
}

function assertSafeId(id) {
  if (typeof id !== "string" || !/^[a-z0-9-]+$/.test(id)) {
    throw new Error("bad id");
  }
  return id;
}

function createStore(root) {
  fs.mkdirSync(root, { recursive: true });
  const dir = (id) => path.join(root, assertSafeId(id));
  const metaPath = (id) => path.join(dir(id), "meta.json");
  const reportPath = (id) => path.join(dir(id), "run", "patient_report.json");

  return {
    root,
    runRoot: (id) => dir(id),
    reportPath,
    create(fields) {
      const id = makeId(fields.name, (x) => fs.existsSync(dir(x)));
      const meta = { id, created: new Date().toISOString(), state: "running", stage: "queued", pct: 0, message: "", ...fields };
      writeJSON(metaPath(id), meta);
      return meta;
    },
    update(id, patch) {
      const m = readJSON(metaPath(id));
      if (!m) return null;
      const next = { ...m, ...patch };
      writeJSON(metaPath(id), next);
      return next;
    },
    meta: (id) => readJSON(metaPath(id)),
    report: (id) => readJSON(reportPath(id)),
    list() {
      if (!fs.existsSync(root)) return [];
      return fs.readdirSync(root, { withFileTypes: true }).filter((d) => d.isDirectory() && /^[a-z0-9-]+$/.test(d.name))
        .map((d) => readJSON(metaPath(d.name))).filter(Boolean)
        .map((m) => {
          // One patient whose report cannot be summarised (an odd or damaged file) must not take the whole list, or app start-up,
          // down with it: that patient simply has no headline, and its own page says what is wrong.
          let headline = null, analyzedWith = cleanVersion(m.analyzedWith);
          if (m.state === "done") {
            try {
              const rep = readJSON(reportPath(m.id));
              headline = rep ? summaryFromReport(rep) : null;
              analyzedWith = versionOf(m, rep);          // which version made the result on disk (null when it never said)
            } catch { headline = null; }
          }
          return { ...m, headline, analyzedWith };
        })
        .sort((a, b) => String(b.created).localeCompare(String(a.created)));
    },
    // Jobs that were "running" when the app last closed cannot still be running: mark them failed.
    failStale(liveIds = new Set()) {
      for (const m of this.list()) {
        if (m.state === "running" && !liveIds.has(m.id)) {
          if (m.rerunning && fs.existsSync(reportPath(m.id))) {
            // A re-run that was cut short keeps the result it had before: the old report is still on disk.
            this.update(m.id, { state: "done", rerunning: false, message: "", rerunError: "the app closed before the re-run finished, so this is the earlier result" });
          } else {
            this.update(m.id, { state: "failed", message: "the app closed before this analysis finished" });
          }
        }
      }
    },
    // Before a re-run replaces a result, keep the one it replaces next to it (previous/), so the two can be compared.
    archiveRun(id) {
      const src = reportPath(id);
      const rep = readJSON(src);
      if (!rep) return false;
      const to = path.join(dir(id), "previous");
      fs.mkdirSync(to, { recursive: true });
      const tmp = path.join(to, "patient_report.json.tmp");
      fs.copyFileSync(src, tmp);
      fs.renameSync(tmp, path.join(to, "patient_report.json"));
      writeJSON(path.join(to, "info.json"), { version: versionOf(readJSON(metaPath(id)), rep), archived: new Date().toISOString() });
      return true;
    },
    previous(id) {
      const to = path.join(dir(id), "previous");
      const report = readJSON(path.join(to, "patient_report.json"));
      if (!report) return null;
      const info = readJSON(path.join(to, "info.json")) || {};
      return { version: cleanVersion(info.version), archived: info.archived || null, report };
    },
    remove(id) {
      fs.rmSync(dir(id), { recursive: true, force: true });
    },
  };
}

module.exports = { slug, makeId, summaryFromReport, callStrength, remissionOf, createStore };
