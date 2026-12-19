// MOSAIC-AML desktop: window, patient store, local analysis jobs, PDF export.
const { app, BrowserWindow, Menu, ipcMain, dialog, shell } = require("electron");
const fs = require("fs");
const path = require("path");
const zlib = require("zlib");
const { createStore } = require("./store");
const { runIngest } = require("./jobs");
const { createUpdater } = require("./updater");
const { wantsSingleInstance, waitForPrintReady, createQuitGuard } = require("./main-helpers");

const DEV_ROOT = path.resolve(__dirname, "..");               // desktop/
const REPO = path.resolve(DEV_ROOT, "..");                       // MOSAIC-AML/

function enginePaths() {
  if (app.isPackaged) {
    const r = process.resourcesPath;
    return { python: { cmd: path.join(r, "python", "python.exe"), args: [] },
             engine: path.join(r, "mosaic", "desktop", "engine", "mosaic_engine.py"),
             pipeline: path.join(r, "mosaic", "pipeline") };
  }
  const py = process.env.MOSAIC_PYTHON;
  return { python: py ? { cmd: py, args: [] } : { cmd: "py", args: ["-3.12"] },
           engine: path.join(DEV_ROOT, "engine", "mosaic_engine.py"), pipeline: path.join(REPO, "pipeline") };
}

let win = null;
let store = null;
let updater = null;
const jobs = new Map();                                          // id -> {kill}

// A second copy of the app would mark the first copy's running analyses as failed (failStale) and write into the
// same patient folders. The second launch quits and the first window comes to the front. Test hooks skip this.
const gotLock = !wantsSingleInstance() || app.requestSingleInstanceLock();
if (!gotLock) app.quit();
else app.on("second-instance", () => {
  if (!win || win.isDestroyed()) return;
  if (win.isMinimized()) win.restore();
  win.show(); win.focus();
});

async function confirmStop(n) {
  const opts = { type: "warning", buttons: ["Keep running", "Stop and close"], defaultId: 0, cancelId: 0, noLink: true,
                 title: "An analysis is still running",
                 message: n === 1 ? "An analysis is still running." : `${n} analyses are still running.`,
                 detail: "Closing MOSAIC-AML now stops it. The patient will show as failed and you can run it again, but the work done so far is lost." };
  const r = win && !win.isDestroyed() ? await dialog.showMessageBox(win, opts) : await dialog.showMessageBox(opts);
  return r.response === 1;
}
const quitGuard = createQuitGuard({ jobCount: () => jobs.size, confirmStop });

function send(channel, payload) {
  for (const w of BrowserWindow.getAllWindows()) if (!w.isDestroyed()) w.webContents.send(channel, payload);
}

function lockDown(w) {
  w.webContents.setWindowOpenHandler(() => ({ action: "deny" }));
  w.webContents.on("will-navigate", (e) => e.preventDefault());
}

function loadApp(w, hash = "") {
  return w.loadFile(path.join(DEV_ROOT, "dist", "index.html"), { hash });
}

function createWindow() {
  Menu.setApplicationMenu(null);                 // no File/Edit/View/Window/Help bar: the app draws its own UI
  win = new BrowserWindow({
    width: 1360, height: 880, minWidth: 980, minHeight: 640, show: false, backgroundColor: "#f6f7f9",
    title: "MOSAIC-AML",
    webPreferences: { preload: path.join(__dirname, "preload.js"), contextIsolation: true, nodeIntegration: false, sandbox: true },
  });
  lockDown(win);
  win.on("close", (e) => { quitGuard.intercept(e, () => win.close()); });
  const snap = process.env.MOSAIC_SNAPSHOT;                     // test hook: save a screenshot of a route and quit
  if (!snap) win.once("ready-to-show", () => win.show());
  loadApp(win, process.env.MOSAIC_SNAPSHOT_HASH || "").then(async () => {
    if (!snap) return;
    await new Promise((r) => setTimeout(r, Number(process.env.MOSAIC_SNAPSHOT_WAIT || 2500)));
    fs.writeFileSync(snap, (await win.webContents.capturePage()).toPNG());
    app.quit();
  });
}

function startJob(meta) {
  const p = enginePaths();
  let lastPct = meta.pct || 0;
  const handle = runIngest({ ...p, outRoot: store.runRoot(meta.id), runId: "run", job: meta, appVersion: app.getVersion() }, (ev) => {
    if (ev.event === "progress") {
      if (typeof ev.pct === "number") lastPct = ev.pct;
      store.update(meta.id, { stage: ev.stage, message: ev.message, pct: ev.pct });
      send("job", { id: meta.id, state: "running", stage: ev.stage, message: ev.message, pct: ev.pct });
    } else {
      jobs.delete(meta.id);
      const done = ev.event === "done";
      store.update(meta.id, { state: done ? "done" : "failed", pct: done ? 100 : lastPct, message: done ? "" : ev.message,
                              finished: new Date().toISOString() });
      send("job", { id: meta.id, state: done ? "done" : "failed", message: ev.message || "" });
      if (updater && jobs.size === 0 && updater.state().status === "waiting") updater.checkOnce();   // a deferred update can go now
    }
  });
  jobs.set(meta.id, handle);
}

const KINDS = {
  bulk: { title: "Choose a bulk RNA table", filters: [{ name: "Expression table", extensions: ["tsv", "txt", "csv", "gz"] }], props: ["openFile"] },
  sc: { title: "Choose a single-cell sample (.h5ad, 10x .h5, or a 10x folder)", filters: [{ name: "Single-cell", extensions: ["h5ad", "h5"] }], props: ["openFile"] },
  scdir: { title: "Choose a 10x folder", filters: [], props: ["openDirectory"] },
  vcf: { title: "Choose somatic DNA variants (.vcf, .vcf.gz, or .maf)", filters: [{ name: "Variant file", extensions: ["vcf", "gz", "maf", "tsv"] }], props: ["openFile"] },
  fusions: { title: "Choose RNA fusions TSV (Arriba or STAR-Fusion)", filters: [{ name: "Fusion TSV", extensions: ["tsv", "txt"] }], props: ["openFile"] },
};

function optionalNum(v, label, min, max) {
  if (v === "" || v === null || v === undefined) return null;
  const n = Number(v);
  if (!Number.isFinite(n) || n < min || n > max) throw new Error(`${label} must be a number between ${min} and ${max}.`);
  return n;
}

function readBulkColumns(filePath) {
  try {
    let raw;
    const SNIFF_BYTES = 262144;
    if (String(filePath).toLowerCase().endsWith(".gz")) {
      // Read only the first 256 KB compressed chunk so huge .gz matrices never freeze the main UI thread
      const fd = fs.openSync(filePath, "r");
      const cbuf = Buffer.alloc(SNIFF_BYTES);
      const n = fs.readSync(fd, cbuf, 0, cbuf.length, 0);
      fs.closeSync(fd);
      try {
        raw = zlib.gunzipSync(cbuf.subarray(0, n), { finishFlush: zlib.constants.Z_SYNC_FLUSH }).toString("utf8", 0, SNIFF_BYTES);
      } catch {
        raw = zlib.gunzipSync(fs.readFileSync(filePath)).toString("utf8", 0, SNIFF_BYTES);
      }
    } else {
      const fd = fs.openSync(filePath, "r");
      const buf = Buffer.alloc(SNIFF_BYTES);
      const n = fs.readSync(fd, buf, 0, buf.length, 0);
      fs.closeSync(fd);
      raw = buf.toString("utf8", 0, n);
    }
    const lines = raw.split(/\r?\n/).map((l) => l.trim()).filter((l) => l && !l.startsWith("#"));
    if (lines.length < 2) return [];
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
  } catch {
    return [];
  }
}

function registerIpc() {
  ipcMain.handle("patients:list", () => store.list());
  ipcMain.handle("patients:report", (_e, id) => store.report(id));
  ipcMain.handle("patients:meta", (_e, id) => store.meta(id));
  ipcMain.handle("patients:delete", (_e, id) => {
    const j = jobs.get(id); if (j) { j.kill(); jobs.delete(id); }
    store.remove(id); return true;
  });
  ipcMain.handle("patients:add", (_e, f) => {
    const name = String(f.name || "").trim();
    if (!name) throw new Error("Give the patient a name.");
    if (!f.input || !fs.existsSync(f.input)) throw new Error("Choose an input file that exists.");
    if (!["bulk", "sc"].includes(f.kind)) throw new Error("Unknown sample type.");
    const age = optionalNum(f.age, "Age", 0, 120);
    const wbc = optionalNum(f.wbc, "WBC", 0, 1000);
    const blasts_bm = optionalNum(f.blasts_bm, "Bone marrow blasts %", 0, 100);
    const blasts_pb = optionalNum(f.blasts_pb, "Peripheral blood blasts %", 0, 100);
    const vcfPath = f.vcf ? String(f.vcf).trim() : null;
    const mafPath = f.maf ? String(f.maf).trim() : null;
    const fusPath = f.fusions ? String(f.fusions).trim() : null;
    if (vcfPath && !fs.existsSync(vcfPath)) throw new Error("Selected VCF/MAF file does not exist.");
    if (mafPath && !fs.existsSync(mafPath)) throw new Error("Selected MAF file does not exist.");
    if (fusPath && !fs.existsSync(fusPath)) throw new Error("Selected fusion TSV does not exist.");
    const isMaf = vcfPath && /\.(maf|tsv)(\.gz)?$/i.test(vcfPath);
    const meta = store.create({
      name, kind: f.kind, input: f.input, bulkColumn: f.bulkColumn ? String(f.bulkColumn).trim() : null,
      mutations: String(f.mutations || "").trim(), age, eln: f.eln || null,
      sex: f.sex || null, wbc, blasts_bm, blasts_pb, induction: f.induction || null,
      diseaseStage: f.diseaseStage ? String(f.diseaseStage).trim() : null,
      vcf: isMaf ? null : vcfPath, maf: mafPath || (isMaf ? vcfPath : null), fusions: fusPath,
      forceAml: Boolean(f.forceAml),
    });
    startJob(meta);
    return { id: meta.id };
  });
  ipcMain.handle("patients:retry", (_e, id, opts) => {
    const m = store.meta(id); if (!m || jobs.has(id)) return false;
    const patch = { state: "running", stage: "queued", pct: 0, message: "" };
    if (opts && typeof opts.forceAml === "boolean") patch.forceAml = opts.forceAml;
    startJob(store.update(id, patch)); return true;
  });
  ipcMain.handle("dialog:pick", async (_e, kind) => {
    const k = KINDS[kind] || KINDS.bulk;
    const r = await dialog.showOpenDialog(win, { title: k.title, filters: k.filters, properties: k.props });
    return r.canceled ? null : r.filePaths[0];
  });
  ipcMain.handle("bulk:columns", (_e, filePath) => (filePath && fs.existsSync(filePath) ? readBulkColumns(filePath) : []));
  ipcMain.handle("app:info", () => ({ version: app.getVersion(), dataDir: store.root, packaged: app.isPackaged }));
  ipcMain.handle("app:openDataDir", () => shell.openPath(store.root));
  ipcMain.handle("pdf:export", async (_e, id) => exportPdf(id));
  ipcMain.handle("update:state", () => (updater ? updater.state() : { status: "off", version: app.getVersion() }));
  // the check button in the app is a person asking: it retries an update that failed earlier
  ipcMain.handle("update:check", async () => { if (updater) await updater.checkOnce({ force: true }); return updater ? updater.state() : null; });
}

async function exportPdf(id, fixedPath = null) {
  const meta = store.meta(id); if (!meta) return null;
  const pw = new BrowserWindow({ show: false, width: 900, height: 1200,
    webPreferences: { preload: path.join(__dirname, "preload.js"), contextIsolation: true, nodeIntegration: false, sandbox: true } });
  lockDown(pw);
  let pdf;
  try {
    await loadApp(pw, `/print/${id}`);
    // PrintReport.jsx sets <html data-print-ready> to "1" when the report is drawn, "error" when it cannot be.
    // Anything else after 20 s is an error: a PDF printed before that point would be blank.
    await waitForPrintReady(() => pw.webContents.executeJavaScript("document.documentElement.dataset.printReady || ''"));
    pdf = await pw.webContents.printToPDF({ pageSize: "Letter", printBackground: true, margins: { marginType: "default" } });
  } finally {
    if (!pw.isDestroyed()) pw.destroy();
  }
  if (fixedPath) { fs.writeFileSync(fixedPath, pdf); return fixedPath; }
  const r = await dialog.showSaveDialog(win, { title: "Save report", defaultPath: `${meta.name.replace(/[^\w.-]+/g, "_")}_MOSAIC_report.pdf`,
                                               filters: [{ name: "PDF", extensions: ["pdf"] }] });
  if (r.canceled || !r.filePath) return null;
  fs.writeFileSync(r.filePath, pdf);
  return r.filePath;
}

app.whenReady().then(() => {
  if (!gotLock) return;                                            // a copy is already open (see above)
  store = createStore(process.env.MOSAIC_DATA_DIR || path.join(app.getPath("userData"), "patients"));
  store.failStale(new Set());
  registerIpc();
  if (process.env.MOSAIC_TEST_ADD) {                               // test hook: add one patient, wait, record, quit
    const meta = store.create(JSON.parse(process.env.MOSAIC_TEST_ADD));
    startJob(meta);
    const t = setInterval(() => {
      const m = store.meta(meta.id);
      if (m && m.state !== "running") {
        clearInterval(t);
        fs.writeFileSync(process.env.MOSAIC_TEST_OUT, JSON.stringify({ meta: m, report: !!store.report(meta.id), python: enginePaths().python.cmd }, null, 1));
        app.quit();
      }
    }, 500);
    return;
  }
  if (process.env.MOSAIC_PDF_TEST) {                               // test hook: export one patient's PDF and quit
    exportPdf(process.env.MOSAIC_PDF_TEST, process.env.MOSAIC_PDF_OUT).then(() => app.quit(), (e) => {
      console.error(`PDF export failed: ${e && e.message || e}`);
      app.exit(1);
    });
    return;
  }
  createWindow();
  updater = createUpdater({ currentVersion: app.getVersion(), isPackaged: app.isPackaged, isBusy: () => jobs.size > 0,
                            quit: () => { quitGuard.allow(); app.quit(); },        // the installer is already running: no question
                            notify: (st) => send("update", st), stateDir: app.getPath("userData") });
  if (!process.env.MOSAIC_SNAPSHOT) updater.start();
  app.on("activate", () => { if (BrowserWindow.getAllWindows().length === 0) createWindow(); });
});

app.on("before-quit", (e) => {
  if (quitGuard.intercept(e, () => app.quit())) return;            // an analysis is running: ask first
  if (updater) updater.stop();
  for (const j of jobs.values()) j.kill();
});
app.on("window-all-closed", () => { if (process.platform !== "darwin") app.quit(); });
