import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import zlib from "node:zlib";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";
import { build } from "esbuild";
const require = createRequire(import.meta.url);
const { TEST_HOOK_VARS, wantsSingleInstance, waitForPrintReady, createQuitGuard, renderReportPdf, PRINT_READY_PROBE, PDF_OPTIONS,
        readBulkColumns, columnsFromText, SNIFF_BYTES } = require("../electron/main-helpers.js");

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

// ---- B17: single instance ---------------------------------------------------------------------------------------

test("B17: the single-instance lock is wanted for a normal launch and skipped by every test hook", () => {
  assert.equal(wantsSingleInstance({}), true);
  assert.equal(wantsSingleInstance({ PATH: "x", MOSAIC_NO_AUTOUPDATE: "1" }), true);
  assert.deepEqual(TEST_HOOK_VARS.slice().sort(), ["MOSAIC_DATA_DIR", "MOSAIC_PDF_TEST", "MOSAIC_SNAPSHOT", "MOSAIC_TEST_ADD"]);
  for (const k of TEST_HOOK_VARS) assert.equal(wantsSingleInstance({ [k]: "x" }), false, k);
  assert.equal(wantsSingleInstance({ MOSAIC_DATA_DIR: "" }), true, "an empty variable is not a hook");
});

// ---- B21: the PDF waits for the report, and fails loudly instead of saving a blank page ----------------------------

// a clock the test controls, so a 20 s timeout takes no time
function fakeClock() {
  let t = 0;
  return { now: () => t, sleep: async (ms) => { t += ms; } };
}

test("B21: waitForPrintReady returns as soon as the page says '1', polling until then", async () => {
  const clock = fakeClock();
  const seen = [null, "", "0", "1"];
  let polls = 0;
  await waitForPrintReady(async () => seen[polls++], { ...clock, intervalMs: 100 });
  assert.equal(polls, 4);
});

test("B21: waitForPrintReady rejects at once, with a readable message, when the page says 'error'", async () => {
  const clock = fakeClock();
  let polls = 0;
  await assert.rejects(waitForPrintReady(async () => (++polls < 3 ? "" : "error"), clock),
    (e) => /could not be prepared for printing/.test(e.message) && /no PDF was saved/.test(e.message));
  assert.equal(polls, 3);
  assert.ok(clock.now() < 20000, "did not wait for the timeout");
});

test("B21: waitForPrintReady rejects after 20 s when the page never says '1' (a PDF now would be blank)", async () => {
  const clock = fakeClock();
  let polls = 0;
  await assert.rejects(waitForPrintReady(async () => { polls++; return ""; }, { ...clock, intervalMs: 150 }),
    (e) => /within 20 seconds/.test(e.message) && /no PDF was saved/.test(e.message));
  assert.ok(polls > 100, `polled ${polls} times`);
  assert.ok(clock.now() >= 20000 && clock.now() < 20400, `gave up at ${clock.now()} ms`);
});

test("B21: a page that is still loading (executeJavaScript throws) is waited for, and its last error is reported on timeout", async () => {
  const clock = fakeClock();
  let n = 0;
  await waitForPrintReady(async () => { if (++n < 5) throw new Error("not ready yet"); return "1"; }, clock);
  await assert.rejects(waitForPrintReady(async () => { throw new Error("Object has been destroyed"); }, { ...clock, timeoutMs: 1000 }),
    /within 1 seconds.*Object has been destroyed/);
});

test("B21: waitForPrintReady works with the real clock too", async () => {
  let n = 0;
  const t0 = Date.now();
  await waitForPrintReady(async () => (++n < 3 ? "" : "1"), { intervalMs: 20 });
  assert.ok(Date.now() - t0 >= 35);
  await assert.rejects(waitForPrintReady(async () => "", { timeoutMs: 120, intervalMs: 20 }), /did not finish loading/);
});

// ---- B22: closing the window while an analysis runs asks first ---------------------------------------------------

const fakeEvent = () => ({ prevented: false, preventDefault() { this.prevented = true; } });

test("B22: with no analysis running a close or quit goes straight through", () => {
  const g = createQuitGuard({ jobCount: () => 0, confirmStop: () => { throw new Error("must not ask"); } });
  const e = fakeEvent();
  assert.equal(g.intercept(e, () => { throw new Error("nothing to proceed with"); }), false);
  assert.equal(e.prevented, false);
});

test("B22: with an analysis running the close is cancelled and the person is asked; 'keep running' leaves everything alone", async () => {
  let asked = 0, proceeded = 0, jobs = 1;
  const g = createQuitGuard({ jobCount: () => jobs, confirmStop: async (n) => { asked++; assert.equal(n, 1); return false; } });
  const e = fakeEvent();
  assert.equal(g.intercept(e, () => { proceeded++; }), true);
  assert.equal(e.prevented, true, "the close must be stopped, not just delayed");
  await sleep(20);
  assert.equal(asked, 1);
  assert.equal(proceeded, 0);
  assert.equal(g.confirmed, false);
  // asking again later works (the first question has been answered)
  const e2 = fakeEvent();
  assert.equal(g.intercept(e2, () => { proceeded++; }), true);
  await sleep(20);
  assert.equal(asked, 2);
});

test("B22: 'stop and close' lets the close happen, once", async () => {
  let proceeded = 0;
  const g = createQuitGuard({ jobCount: () => 2, confirmStop: async () => true });
  const e = fakeEvent();
  assert.equal(g.intercept(e, () => { proceeded++; }), true);
  await sleep(20);
  assert.equal(proceeded, 1);
  assert.equal(g.confirmed, true);
  const again = fakeEvent();                                       // proceed() closes the window, which fires 'close' again
  assert.equal(g.intercept(again, () => { proceeded++; }), false);
  assert.equal(again.prevented, false);
  assert.equal(proceeded, 1);
});

test("B22: a second close while the question is open does not open a second question", async () => {
  let asked = 0, release;
  const g = createQuitGuard({ jobCount: () => 1, confirmStop: () => { asked++; return new Promise((r) => { release = r; }); } });
  const a = fakeEvent(), b = fakeEvent();
  g.intercept(a, () => {}); await sleep(5);
  assert.equal(g.intercept(b, () => {}), true);
  assert.equal(b.prevented, true);
  assert.equal(asked, 1);
  release(false); await sleep(5);
});

test("B22: allow() (the installer is already running) skips the question", () => {
  const g = createQuitGuard({ jobCount: () => 1, confirmStop: () => { throw new Error("must not ask"); } });
  g.allow();
  const e = fakeEvent();
  assert.equal(g.intercept(e, () => {}), false);
  assert.equal(e.prevented, false);
});

// ---- main.js uses them (Electron cannot run inside node:test, so the wiring is pinned by reading the source) ----------

const MAIN = fs.readFileSync(path.join(path.dirname(fileURLToPath(import.meta.url)), "..", "electron", "main.js"), "utf8");

test("main.js is wired to the helpers: lock, print wait, quit question, forced update check, update state folder", () => {
  assert.match(MAIN, /!wantsSingleInstance\(\) \|\| app\.requestSingleInstanceLock\(\)/);
  assert.match(MAIN, /app\.on\("second-instance"/);
  assert.match(MAIN, /if \(!gotLock\) return;/, "a second copy must not run the startup (it would failStale the first copy's jobs)");
  assert.match(MAIN, /renderReportPdf\(\{ win: pw, load: \(\) => loadApp\(pw, `\/print\/\$\{id\}`\) \}\)/);
  assert.doesNotMatch(MAIN, /setTimeout\(resolve, 15000\)/, "no more saving whatever is on screen after 15 s");
  assert.match(MAIN, /win\.on\("close", \(e\) => \{ quitGuard\.intercept\(e/);
  assert.match(MAIN, /app\.on\("before-quit", \(e\) => \{\s*if \(quitGuard\.intercept\(e/);
  assert.match(MAIN, /quitGuard\.allow\(\); app\.quit\(\)/);
  assert.match(MAIN, /checkOnce\(\{ force: true \}\)/);
  assert.match(MAIN, /stateDir: app\.getPath\("userData"\)/);
});

// ==== M5 (hardening round): tests that must fail when the line they protect is broken =========================================

const DESKTOP = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const TEMP = [];
const mkTemp = (prefix) => { const d = fs.mkdtempSync(path.join(os.tmpdir(), prefix)); TEMP.push(d); return d; };
after(() => { for (const d of TEMP) fs.rmSync(d, { recursive: true, force: true, maxRetries: 5, retryDelay: 50 }); });

// ---- M5c: exportPdf prints only after the page says it is ready, and always destroys the hidden window -------------------

// A hidden BrowserWindow as renderReportPdf uses it. `answers` is what the page says to each poll (the last answer repeats);
// `events` records the order in which things happened.
function fakePrintWindow({ answers = ["1"], printMs = 0, printError = null, loadError = null, probeError = null, destroyed = false } = {}) {
  const events = [];
  let polls = 0, printing = false, gone = destroyed;
  const win = {
    events,
    load: async () => { events.push("load"); if (loadError) throw loadError; },
    webContents: {
      executeJavaScript: async (code) => {
        events.push("poll"); win.probe = code;
        if (probeError) throw probeError;
        return answers[Math.min(polls++, answers.length - 1)];
      },
      printToPDF: async (options) => {
        events.push("print"); win.printOptions = options; printing = true;
        try {
          if (printError) throw printError;
          await sleep(printMs);
          events.push("printed");
          return Buffer.from("%PDF-1.4 fake");
        } finally { printing = false; }
      },
    },
    isDestroyed: () => gone,
    destroy() { events.push(printing ? "destroy-during-print" : "destroy"); gone = true; },
  };
  return win;
}

test("M5c: the PDF is printed only after the page says it is ready, and the window is destroyed afterwards", async () => {
  const win = fakePrintWindow({ answers: ["", "", "0", "1"], printMs: 5 });
  const pdf = await renderReportPdf({ win, load: win.load, wait: { ...fakeClock(), intervalMs: 100 } });
  assert.equal(pdf.toString(), "%PDF-1.4 fake");
  assert.deepEqual(win.events, ["load", "poll", "poll", "poll", "poll", "print", "printed", "destroy"]);
  assert.equal(win.probe, PRINT_READY_PROBE);
  assert.deepEqual(win.printOptions, { pageSize: "Letter", printBackground: true, margins: { marginType: "default" } });
  assert.deepEqual(PDF_OPTIONS, win.printOptions);
});

test("M5c: when the page says 'error' nothing is printed, the reason reaches the caller, and the window is destroyed", async () => {
  const win = fakePrintWindow({ answers: ["", "error"] });
  await assert.rejects(renderReportPdf({ win, load: win.load, wait: { ...fakeClock(), intervalMs: 100 } }),
    (e) => /could not be prepared for printing/.test(e.message) && /no PDF was saved/.test(e.message));
  assert.deepEqual(win.events, ["load", "poll", "poll", "destroy"]);
});

test("M5c: a page that never says ready ends with a clear error after 20 s, prints nothing, and the window is destroyed", async () => {
  const clock = fakeClock();
  const win = fakePrintWindow({ answers: [""] });
  await assert.rejects(renderReportPdf({ win, load: win.load, wait: { ...clock, intervalMs: 150 } }),
    (e) => /did not finish loading within 20 seconds/.test(e.message) && /no PDF was saved/.test(e.message));
  assert.ok(clock.now() >= 20000 && clock.now() < 20400, `gave up at ${clock.now()} ms`);
  assert.ok(!win.events.includes("print"), "nothing was printed");
  assert.equal(win.events.at(-1), "destroy");
  // a page that cannot even be asked (its renderer crashed): the same, with the last error in the message
  const dead = fakePrintWindow({ probeError: new Error("Object has been destroyed") });
  await assert.rejects(renderReportPdf({ win: dead, load: dead.load, wait: { ...fakeClock(), timeoutMs: 1000 } }), /within 1 seconds.*Object has been destroyed/);
  assert.ok(!dead.events.includes("print"));
  assert.equal(dead.events.at(-1), "destroy");
});

test("M5c: the hidden window is destroyed exactly once on every path, and never while it is still printing", async () => {
  const wait = () => ({ ...fakeClock(), intervalMs: 100, timeoutMs: 1000 });
  const paths = {
    "success": { win: fakePrintWindow({ answers: ["1"], printMs: 20 }), ok: true },
    "the page says error": { win: fakePrintWindow({ answers: ["error"] }) },
    "the page never answers": { win: fakePrintWindow({ answers: [""] }) },
    "the print page cannot be loaded": { win: fakePrintWindow({ loadError: new Error("ERR_FILE_NOT_FOUND") }) },
    "printToPDF fails": { win: fakePrintWindow({ answers: ["1"], printError: new Error("printing failed") }) },
  };
  for (const [label, { win, ok }] of Object.entries(paths)) {
    const run = renderReportPdf({ win, load: win.load, wait: wait() });
    if (ok) await run; else await assert.rejects(run, undefined, label);
    assert.deepEqual(win.events.filter((e) => e.startsWith("destroy")), ["destroy"], label);
  }
  // a window that is already gone (closed by the person, or its renderer died) is not destroyed a second time
  const gone = fakePrintWindow({ answers: ["1"], destroyed: true });
  await renderReportPdf({ win: gone, load: gone.load, wait: wait() });
  assert.ok(!gone.events.some((e) => e.startsWith("destroy")));
});

test("M5c: what the print page writes is what the main process reads (PRINT_READY_PROBE and setPrintReady agree on the property)", async () => {
  const P = await loadPrintModule();
  const read = (doc) => new Function("document", `return ${PRINT_READY_PROBE}`)(doc);
  const doc = { documentElement: { dataset: {} } };
  assert.equal(read(doc), "", "nothing yet");
  P.setPrintReady(doc, "1");
  assert.equal(read(doc), "1");
  P.setPrintReady(doc, "error");
  assert.equal(read(doc), "error");
});

// ---- M5d: the print page's ready signal ----------------------------------------------------------------------------------
// render-helper.mjs only passes four names of PrintReport.jsx through, so this bundles the module the same way for the names it needs.

// PrintReport.jsx gets a React whose hooks a test can watch. While a test has set globalThis.__hooks, useEffect only records its callback and
// useState answers with __hooks.state, so the page and the ready signal can be called as plain functions (no browser, no new package).
// With no __hooks set it is the real React, and everything else in the bundle always is.
const hooksSpy = {
  name: "hooks-spy",
  setup(b) {
    b.onResolve({ filter: /^react$/ }, (args) => (args.importer.endsWith("PrintReport.jsx") ? { path: "react", namespace: "hooks-spy" } : null));
    b.onLoad({ filter: /.*/, namespace: "hooks-spy" }, () => ({
      resolveDir: path.join(DESKTOP, "src"),
      contents: [
        'import * as R from "react";',
        "const React = R.default || R;",
        "export default React;",
        "export const useEffect = (fn, deps) => (globalThis.__hooks ? void globalThis.__hooks.effects.push(fn) : React.useEffect(fn, deps));",
        "export const useState = (init) => (globalThis.__hooks && globalThis.__hooks.state ? [globalThis.__hooks.state, () => {}] : React.useState(init));",
      ].join("\n"),
    }));
  },
};

let printModule = null;
async function loadPrintModule() {
  if (printModule) return printModule;
  globalThis.window = globalThis.window || { mosaic: {}, location: { hash: "" }, addEventListener() {}, removeEventListener() {} };
  const entry = [
    'export { createElement, Children } from "react";',
    'export { renderToStaticMarkup } from "react-dom/server";',
    'export { default as PrintReport, PrintTree, PrintDocument, ReadySignal, announceReady, setPrintReady } from "./views/PrintReport.jsx";',
  ].join("\n");
  const out = await build({
    stdin: { contents: entry, resolveDir: path.join(DESKTOP, "src"), sourcefile: "print-entry.js", loader: "js" },
    bundle: true, write: false, format: "cjs", platform: "node", logLevel: "silent", plugins: [hooksSpy],
    define: { "process.env.NODE_ENV": '"production"' }, absWorkingDir: DESKTOP,
  });
  const dir = mkTemp("mosaic-print-test-");
  const file = path.join(dir, "print.cjs");
  fs.writeFileSync(file, out.outputFiles[0].text);
  printModule = require(file);
  return printModule;
}

const PRINT_PROPS = { meta: { name: "Print Test", kind: "bulk", created: "2026-12-01T10:00:00Z" }, report: { schema_version: 2, survival: {} }, appVersion: "0.2.0" };

test("M5d: the print tree is the report inside the error boundary with the ready signal last, in the same boundary", async () => {
  const P = await loadPrintModule();
  const tree = P.PrintTree(PRINT_PROPS);                               // a component without hooks: calling it gives the element tree it renders
  assert.equal(typeof tree.type, "function");
  assert.equal(typeof tree.type.getDerivedStateFromError, "function", "the root of the print tree is an error boundary");
  const kids = P.Children.toArray(tree.props.children);
  assert.equal(kids.length, 2, "the report and the ready signal, nothing else");
  assert.equal(kids[0].type, P.PrintDocument);
  assert.equal(kids[kids.length - 1].type, P.ReadySignal, "the ready signal is the last thing inside the boundary");
  assert.deepEqual(kids[0].props, PRINT_PROPS);
  // the tree draws (a static render runs no effects, so the signal itself draws nothing)
  const markup = P.renderToStaticMarkup(P.createElement(P.PrintTree, PRINT_PROPS));
  assert.match(markup, /MOSAIC-AML report/);
  assert.match(markup, /<h1>Print Test<\/h1>/);
});

test("M5d: when a section cannot be drawn the boundary says 'error' at once, so the PDF export does not wait 20 s", async () => {
  const P = await loadPrintModule();
  const Boundary = P.PrintTree(PRINT_PROPS).type;
  const doc = { documentElement: { dataset: {} } };
  globalThis.document = doc;                                           // the boundary writes to the page's own document
  try {
    assert.deepEqual(Boundary.getDerivedStateFromError(new Error("a section threw")), { failed: true });
    const boundary = new Boundary({ children: null });
    assert.equal(doc.documentElement.dataset.printReady, undefined);
    boundary.componentDidCatch(new Error("a section threw"));
    assert.equal(doc.documentElement.dataset.printReady, "error");
    boundary.state = { failed: true };
    assert.match(P.renderToStaticMarkup(boundary.render()), /This report could not be drawn\./);
  } finally { delete globalThis.document; }
});

test("M5d: the ready signal says '1' and calls the bridge once the report is painted (two frames), and never over an 'error'", async () => {
  const P = await loadPrintModule();
  const frames = [], raf = (cb) => frames.push(cb), step = () => frames.shift()();
  const doc = { documentElement: { dataset: {} } };
  let told = 0;
  const bridge = { printReady: () => { told++; } };
  P.announceReady(doc, bridge, raf);
  assert.equal(doc.documentElement.dataset.printReady, undefined, "not at once");
  step();
  assert.equal(doc.documentElement.dataset.printReady, undefined, "one frame is not enough: the report may not be painted yet");
  assert.equal(told, 0);
  step();
  assert.equal(doc.documentElement.dataset.printReady, "1");
  assert.equal(told, 1);
  const failed = { documentElement: { dataset: { printReady: "error" } } };
  told = 0;
  P.announceReady(failed, bridge, raf); step(); step();
  assert.equal(failed.documentElement.dataset.printReady, "error", "an error that was announced stays an error");
  assert.equal(told, 0);
});

test("M5d: the page itself draws the print tree, and the ready signal's effect counts two frames with the page's own document and bridge", async () => {
  const P = await loadPrintModule();
  const sent = [], frames = [], doc = { documentElement: { dataset: {} } };
  const bridge = globalThis.window.mosaic;
  bridge.printReady = () => { sent.push("printReady"); };
  globalThis.document = doc;
  globalThis.requestAnimationFrame = (cb) => { frames.push(cb); };
  globalThis.__hooks = { effects: [], state: { phase: "ok", ...PRINT_PROPS } };
  try {
    const page = P.PrintReport({ id: "p1" });                          // the default export, with its report already loaded
    assert.equal(page.type, P.PrintTree, "the page is the print tree (boundary, report, ready signal), not a tree of its own");
    assert.deepEqual(page.props, PRINT_PROPS);
    globalThis.__hooks = { effects: [] };
    assert.equal(P.ReadySignal(), null, "the ready signal draws nothing");
    assert.equal(globalThis.__hooks.effects.length, 1, "it starts its work in one effect");
    globalThis.__hooks.effects[0]();                                   // what React does once the signal is on screen
    assert.equal(frames.length, 1, "it waits for an animation frame of the page");
    frames.shift()();
    assert.equal(frames.length, 1, "and another");
    assert.equal(doc.documentElement.dataset.printReady, undefined);
    assert.deepEqual(sent, []);
    frames.shift()();
    assert.equal(doc.documentElement.dataset.printReady, "1", "then the page says ready, in its own document");
    assert.deepEqual(sent, ["printReady"], "and tells the main process through the window.mosaic bridge");
  } finally {
    delete globalThis.__hooks; delete globalThis.document; delete globalThis.requestAnimationFrame; delete bridge.printReady;
  }
});

// ---- M5e: choosing a bulk table never freezes or crashes the main process -------------------------------------------------

const TABLE = "gene\tS1\tS2\tnote\nG1\t1.5\t2\tx\nG2\t3\t4\ty\n";

test("M5e: bulk columns come from a plain table, the same table gzipped, a CSV with quotes, and an R-style one-sample table", async () => {
  const dir = mkTemp("mosaic-cols-");
  const put = (name, data) => { const f = path.join(dir, name); fs.writeFileSync(f, data); return f; };
  assert.deepEqual(await readBulkColumns(put("a.tsv", TABLE)), ["S1", "S2"]);
  assert.deepEqual(await readBulkColumns(put("a.tsv.gz", zlib.gzipSync(TABLE))), ["S1", "S2"]);
  assert.deepEqual(await readBulkColumns(put("A.TSV.GZ", zlib.gzipSync(TABLE))), ["S1", "S2"], "the extension is not case sensitive");
  assert.deepEqual(await readBulkColumns(put("b.csv", 'gene,"Sample, one",S2\nG1,1,2\nG2,3,4\n')), ["Sample, one", "S2"]);
  assert.deepEqual(await readBulkColumns(put("r.txt", "S1\nG1 5\nG2 6\n")), ["S1"], "write.table of one sample: one header column fewer than the rows");
  assert.deepEqual(await readBulkColumns(put("c.tsv", `# a comment\n${TABLE}`)), ["S1", "S2"]);
  assert.deepEqual(await readBulkColumns(put("d.tsv", "gene\tS1\n")), [], "a header and no rows");
  assert.deepEqual(await readBulkColumns(put("e.tsv", "")), []);
});

test("M5e: a big .gz that is cut in the middle of its data at 256 KB still gives its columns", async () => {
  const dir = mkTemp("mosaic-cols-");
  // A short real table, then a lot of incompressible bytes: the file is bigger than the 256 KB that is read, and the first 256 KB decode to
  // LESS than 256 KB, so only the end of the stream (not the size cap) can finish the read.
  const gz = zlib.gzipSync(Buffer.concat([Buffer.from("gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4\n"), crypto.randomBytes(600 * 1024)]));
  const file = path.join(dir, "big.tsv.gz");
  fs.writeFileSync(file, gz);
  assert.ok(gz.length > SNIFF_BYTES, "bigger than the part that is read");
  const decoded = zlib.gunzipSync(gz.subarray(0, SNIFF_BYTES), { finishFlush: zlib.constants.Z_SYNC_FLUSH }).length;
  assert.ok(decoded < SNIFF_BYTES, `set-up check: the first 256 KB decode to ${decoded} bytes, below the cap`);
  assert.deepEqual(await readBulkColumns(file), ["S1", "S2"]);
});

test("M5e: a few KB that inflate to 32 MB are read for 256 KB of text and no more: a gzip bomb cannot freeze or fill the app", { timeout: 30000 }, async () => {
  const dir = mkTemp("mosaic-cols-");
  const bomb = zlib.gzipSync(Buffer.alloc(32 * 1024 * 1024));
  const file = path.join(dir, "bomb.tsv.gz");
  fs.writeFileSync(file, bomb);
  assert.ok(bomb.length < 256 * 1024, `${bomb.length} bytes on disk`);
  let produced = 0;
  const spy = { ...zlib, createGunzip: (o) => { const g = zlib.createGunzip(o); g.on("data", (c) => { produced += c.length; }); return g; } };
  const t0 = Date.now();
  assert.deepEqual(await readBulkColumns(file, { zlibImpl: spy }), []);
  assert.ok(produced >= SNIFF_BYTES && produced <= SNIFF_BYTES + 256 * 1024, `${produced} bytes were inflated out of 32 MB`);
  assert.ok(Date.now() - t0 < 10000);
});

test("M5e: a file that is not really gzip is refused after its first bytes: never read whole, never inflated whole", async () => {
  const dir = mkTemp("mosaic-cols-");
  const file = path.join(dir, "fake.tsv.gz");
  fs.writeFileSync(file, crypto.randomBytes(24 * 1024 * 1024));          // 24 MB of noise with a .gz name
  let diskBytes = 0, wholeReads = 0;
  const asked = [];                                                      // the byte range asked of the disk, for each file opened
  const spy = { ...fs,
    createReadStream: (p, o) => { asked.push({ start: o && o.start, end: o && o.end }); const s = fs.createReadStream(p, o); s.on("data", (c) => { diskBytes += c.length; }); return s; },
    readFileSync: (...a) => { wholeReads++; return fs.readFileSync(...a); } };
  assert.deepEqual(await readBulkColumns(file, { fsImpl: spy }), []);
  assert.equal(wholeReads, 0, "the whole file must not be read");
  assert.ok(diskBytes <= SNIFF_BYTES, `${diskBytes} bytes were read from the disk`);
  // a plain table is also read for its first 256 KB only
  const big = path.join(dir, "big.tsv");
  fs.writeFileSync(big, TABLE + "G9\t1\t2\tx\n".repeat(2 * 1024 * 1024 / 10));
  diskBytes = 0;
  assert.deepEqual(await readBulkColumns(big, { fsImpl: spy }), ["S1", "S2"]);
  assert.ok(diskBytes <= SNIFF_BYTES, `${diskBytes} bytes were read from the disk`);
  assert.deepEqual(asked, [{ start: 0, end: SNIFF_BYTES - 1 }, { start: 0, end: SNIFF_BYTES - 1 }], "only the first 256 KB is ever asked of the disk, for either kind of file");
});

test("M5e: a missing file, a folder, noise, an empty file or a cut-off header give no columns instead of an error", async () => {
  const dir = mkTemp("mosaic-cols-");
  const put = (name, data) => { const f = path.join(dir, name); fs.writeFileSync(f, data); return f; };
  assert.deepEqual(await readBulkColumns(path.join(dir, "nope.tsv")), []);
  assert.deepEqual(await readBulkColumns(dir), []);
  assert.deepEqual(await readBulkColumns(put("noise.tsv", crypto.randomBytes(5000))), []);
  // the same through the text reader on 300 fixed noise buffers (a seeded generator, so this cannot fail at random): random bytes were once read as a
  // table about 1 time in 100 (a short first line, then a lone digit as a second "column")
  let seed = 123456789;
  const next = () => { seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5; return (seed >>> 0) & 255; };
  for (let i = 0; i < 300; i++) assert.deepEqual(columnsFromText(Buffer.from(Array.from({ length: 5000 }, next)).toString("utf8")), [], `noise #${i}`);
  assert.deepEqual(columnsFromText("gene\ts1\ts2\nA\t1\t2\nB\t3\t4\n"), ["s1", "s2"], "a real table is still read");
  assert.deepEqual(columnsFromText("gene\ts1\ts2\nA\t1\t2\u0000\nB\t3\t4\n"), [], "a NUL byte is not text");
  assert.deepEqual(await readBulkColumns(put("empty.gz", "")), []);
  assert.deepEqual(await readBulkColumns(put("cut.gz", zlib.gzipSync(TABLE).subarray(0, 6))), []);
  assert.deepEqual(await readBulkColumns(put("fake.gz", "this is not gzip")), []);
});

// ---- the wiring that the tests above cannot reach (Electron cannot run inside node:test) -----------------------------------

test("M4/M5: main.js gives the updater Electron's net.fetch, prints only through renderReportPdf, and reads column files only through readBulkColumns", () => {
  assert.match(MAIN, /const \{[^}]*\bnet\b[^}]*\} = require\("electron"\);/);
  assert.match(MAIN, /fetchImpl: \(url, opts\) => net\.fetch\(url, opts\)/, "update requests use Chromium's network stack: the Windows proxy settings and certificate store");
  assert.doesNotMatch(MAIN, /globalThis\.fetch|[^.\w]fetch\(/, "no plain Node fetch is left in main.js");
  assert.doesNotMatch(MAIN, /printToPDF/, "main.js must not print by itself: only renderReportPdf does, after waiting for the page");
  assert.match(MAIN, /ipcMain\.handle\("bulk:columns", \(_e, filePath\) => \(filePath && fs\.existsSync\(filePath\) \? readBulkColumns\(filePath\) : \[\]\)\)/);
  assert.doesNotMatch(MAIN, /gunzipSync|readFileSync\(filePath|require\("zlib"\)/, "no synchronous decompression or whole-file read on the main process");
});
