// The decisions behind main.js that do not need Electron, kept here so the tests can run them.
const fs = require("fs");
const zlib = require("zlib");

// Test hooks run a second copy next to a real one (CI smoke test, screenshots, PDF check): they skip the
// single-instance lock, which would otherwise make them quit at once whenever the app is already open.
const TEST_HOOK_VARS = ["MOSAIC_SNAPSHOT", "MOSAIC_PDF_TEST", "MOSAIC_TEST_ADD", "MOSAIC_DATA_DIR"];
function wantsSingleInstance(env = process.env) {
  return !TEST_HOOK_VARS.some((k) => env[k]);
}

// The print page (PrintReport.jsx) sets document.documentElement.dataset.printReady to "1" once the report is
// drawn, or to "error" when it could not be. Poll for that instead of guessing a delay: printing before it is
// ready saves a blank PDF. `evaluate` runs the read in the page; it may throw while the page is still loading.
async function waitForPrintReady(evaluate, { timeoutMs = 20000, intervalMs = 150, sleep = (ms) => new Promise((r) => setTimeout(r, ms)), now = Date.now } = {}) {
  const t0 = now();
  let lastError = null;
  for (;;) {
    let v = null;
    try { v = await evaluate(); lastError = null; } catch (e) { lastError = e; }
    if (v === "1") return;
    if (v === "error") throw new Error("The report page could not be prepared for printing, so no PDF was saved.");
    if (now() - t0 >= timeoutMs) {
      throw new Error(`The report did not finish loading within ${Math.round(timeoutMs / 1000)} seconds, so no PDF was saved.`
        + (lastError ? ` (${lastError.message || lastError})` : ""));
    }
    await sleep(intervalMs);
  }
}

// What main.js asks the print page, and what it prints with.
const PRINT_READY_PROBE = "document.documentElement.dataset.printReady || ''";
const PDF_OPTIONS = { pageSize: "Letter", printBackground: true, margins: { marginType: "default" } };

// Everything exportPdf does with the hidden print window, with the window handed in so that a test can drive it: load the print
// page, wait until it says it is drawn ("1") or broken ("error"), only then print, and ALWAYS destroy the window.
// `win` needs webContents.executeJavaScript / printToPDF, isDestroyed() and destroy(); `load` puts the print page into it;
// `wait` is passed to waitForPrintReady (timeout, interval, clock).
async function renderReportPdf({ win, load, wait = {}, options = PDF_OPTIONS }) {
  try {
    await load();
    await waitForPrintReady(() => win.webContents.executeJavaScript(PRINT_READY_PROBE), wait);
    return await win.webContents.printToPDF(options);       // awaited here, not returned: the window must not be destroyed while it prints
  } finally {
    if (!win.isDestroyed()) win.destroy();
  }
}

// ---- the column list offered when a bulk RNA table is chosen (Add patient) -------------------------------------------------

const SNIFF_BYTES = 262144;                              // only the start of the file is ever looked at, whatever its size

// The start of the file as text, SNIFF_BYTES of it at most. Only the first SNIFF_BYTES bytes are read from the disk. A .gz is
// decompressed as a stream that stops as soon as SNIFF_BYTES of text have come out, so a huge file, or a booby-trapped one (a few
// KB that inflate to gigabytes), costs a bounded amount of time and memory and never blocks the main process.
// finishFlush lets a file that is cut in the middle of its compressed data (every big file is, at 256 KB) give what was decoded.
function sniffText(filePath, { fsImpl = fs, zlibImpl = zlib } = {}) {
  return new Promise((resolve, reject) => {
    const input = fsImpl.createReadStream(filePath, { start: 0, end: SNIFF_BYTES - 1 });
    const gunzip = String(filePath).toLowerCase().endsWith(".gz") ? zlibImpl.createGunzip({ finishFlush: zlibImpl.constants.Z_SYNC_FLUSH }) : null;
    const source = gunzip || input, parts = [];
    let size = 0, finished = false;
    const finish = (err) => {
      if (finished) return;
      finished = true;
      input.destroy(); if (gunzip) gunzip.destroy();
      if (err) reject(err); else resolve(Buffer.concat(parts).toString("utf8", 0, SNIFF_BYTES));
    };
    source.on("data", (chunk) => { if (finished) return; parts.push(chunk); size += chunk.length; if (size >= SNIFF_BYTES) finish(); });
    source.on("end", () => finish());
    input.on("error", finish);
    if (gunzip) { gunzip.on("error", finish); input.pipe(gunzip); }
  });
}

// A line of binary data or noise is not a line of a table: control characters other than tab and line breaks, and U+FFFD (what bytes that are not
// UTF-8 decode to), are over 2% of random bytes' characters and none of a real table's. Only the header and the first row are judged: a table may be
// followed by anything (the tests cut a gzip after a short table and some incompressible bytes). Without this, 5,000 random bytes were read as a
// table about 1 time in 100 (a short first line, then a second "column" that happened to be a lone digit), which failed the noise test at random.
function looksBinary(line) {
  const odd = (line.match(/[\u0000-\u0008\u000b\u000c\u000e-\u001f\ufffd]/g) || []).length;
  return line.length > 0 && odd / line.length > 0.02;
}

// The numeric sample columns in the text at the start of a table.
function columnsFromText(raw) {
  const lines = raw.split(/\r?\n/).map((l) => l.trim()).filter((l) => l && !l.startsWith("#"));
  if (lines.length < 2) return [];
  if (looksBinary(lines[0]) || looksBinary(lines[1])) return [];
  const sep = lines[0].includes("\t") ? "\t" : (lines[0].includes(",") ? "," : /\s+/);
  const splitRow = (line) => {
    if (sep !== ",") return line.split(sep).map((s) => s.replace(/^"|"$/g, "").trim());
    // RFC-4180 quote-aware CSV splitter (fixes Round 5 L3)
    const out = []; let cur = "", inQ = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (ch === '"') { inQ = !inQ; continue; }
      if (ch === "," && !inQ) { out.push(cur.trim()); cur = ""; } else cur += ch;
    }
    out.push(cur.trim());
    return out;
  };
  const headers = splitRow(lines[0]);
  const sampleRows = lines.slice(1, 100).map(splitRow);
  // Support 1-sample R write.table where header has 1 column and data rows have 2 (rowname + value; Round 7 L4)
  const rStyle = Boolean(sampleRows[0] && sampleRows[0].length === headers.length + 1);
  if (headers.length < 1 || (!rStyle && headers.length < 2)) return [];
  const offset = rStyle ? 0 : 1;
  const cols = [];
  for (let i = offset; i < headers.length; i++) {
    const colIdx = offset === 0 ? i + 1 : i;
    const numericHits = sampleRows.filter((r) => r[colIdx] !== undefined && r[colIdx] !== "" && Number.isFinite(Number(r[colIdx]))).length;
    if (numericHits > 0) cols.push(headers[i]);
  }
  return cols;
}

// Never throws and never blocks: a file that cannot be read, or that is not a table, gives [] (no columns found).
async function readBulkColumns(filePath, opts) {
  try { return columnsFromText(await sniffText(filePath, opts)); } catch { return []; }
}

// Closing the window (or quitting) while an analysis runs asks first, instead of silently killing it.
// intercept(event, proceed) is called from the window's 'close' and the app's 'before-quit' handlers: with a job
// running it cancels the event, asks, and calls proceed() only if the person chose to stop the analysis.
function createQuitGuard({ jobCount, confirmStop }) {
  let confirmed = false, asking = false;
  return {
    get confirmed() { return confirmed; },
    allow() { confirmed = true; },                      // the installer is already running: nothing to ask
    intercept(event, proceed) {
      if (confirmed || jobCount() === 0) return false;  // let the close/quit happen
      event.preventDefault();
      if (asking) return true;                          // one question at a time
      asking = true;
      Promise.resolve().then(() => confirmStop(jobCount())).then((ok) => {
        asking = false;
        if (ok) { confirmed = true; proceed(); }
      }, () => { asking = false; });
      return true;
    },
  };
}

module.exports = { TEST_HOOK_VARS, wantsSingleInstance, waitForPrintReady, createQuitGuard, renderReportPdf, PRINT_READY_PROBE, PDF_OPTIONS,
                   readBulkColumns, columnsFromText, SNIFF_BYTES };
