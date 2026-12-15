// MOSAIC-AML desktop: window, patient store, local analysis jobs, PDF export.
const { app, BrowserWindow, ipcMain, dialog, shell } = require("electron");
const fs = require("fs");
const path = require("path");
const { createStore } = require("./store");
const { runIngest } = require("./jobs");
const { createUpdater } = require("./updater");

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
  win = new BrowserWindow({
    width: 1360, height: 880, minWidth: 980, minHeight: 640, show: false, backgroundColor: "#f6f7f9",
    title: "MOSAIC-AML",
    webPreferences: { preload: path.join(__dirname, "preload.js"), contextIsolation: true, nodeIntegration: false, sandbox: true },
  });
  lockDown(win);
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
  const handle = runIngest({ ...p, outRoot: store.runRoot(meta.id), runId: "run", job: meta }, (ev) => {
    if (ev.event === "progress") {
      store.update(meta.id, { stage: ev.stage, message: ev.message, pct: ev.pct });
      send("job", { id: meta.id, state: "running", stage: ev.stage, message: ev.message, pct: ev.pct });
    } else {
      jobs.delete(meta.id);
      const done = ev.event === "done";
      store.update(meta.id, { state: done ? "done" : "failed", pct: done ? 100 : meta.pct, message: done ? "" : ev.message,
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
};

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
    const age = f.age === "" || f.age === null || f.age === undefined ? null : Number(f.age);
    if (age !== null && !(age >= 0 && age <= 120)) throw new Error("Age must be a number between 0 and 120.");
    const meta = store.create({ name, kind: f.kind, input: f.input, mutations: String(f.mutations || "").trim(),
                                age, eln: f.eln || null });
    startJob(meta);
    return { id: meta.id };
  });
  ipcMain.handle("patients:retry", (_e, id) => {
    const m = store.meta(id); if (!m || jobs.has(id)) return false;
    startJob(store.update(id, { state: "running", stage: "queued", pct: 0, message: "" })); return true;
  });
  ipcMain.handle("dialog:pick", async (_e, kind) => {
    const k = KINDS[kind] || KINDS.bulk;
    const r = await dialog.showOpenDialog(win, { title: k.title, filters: k.filters, properties: k.props });
    return r.canceled ? null : r.filePaths[0];
  });
  ipcMain.handle("app:info", () => ({ version: app.getVersion(), dataDir: store.root, packaged: app.isPackaged }));
  ipcMain.handle("app:openDataDir", () => shell.openPath(store.root));
  ipcMain.handle("pdf:export", async (_e, id) => exportPdf(id));
  ipcMain.handle("update:state", () => (updater ? updater.state() : { status: "off", version: app.getVersion() }));
  ipcMain.handle("update:check", async () => { if (updater) await updater.checkOnce(); return updater ? updater.state() : null; });
}

async function exportPdf(id, fixedPath = null) {
  const meta = store.meta(id); if (!meta) return null;
  const pw = new BrowserWindow({ show: false, width: 900, height: 1200,
    webPreferences: { preload: path.join(__dirname, "preload.js"), contextIsolation: true, nodeIntegration: false, sandbox: true } });
  lockDown(pw);
  const ready = new Promise((resolve) => {
    const h = (e) => { if (e.sender === pw.webContents) { ipcMain.removeListener("print:ready", h); resolve(); } };
    ipcMain.on("print:ready", h); setTimeout(resolve, 15000);
  });
  await loadApp(pw, `/print/${id}`);
  await ready;
  const pdf = await pw.webContents.printToPDF({ pageSize: "Letter", printBackground: true, margins: { marginType: "default" } });
  pw.destroy();
  if (fixedPath) { fs.writeFileSync(fixedPath, pdf); return fixedPath; }
  const r = await dialog.showSaveDialog(win, { title: "Save report", defaultPath: `${meta.name.replace(/[^\w.-]+/g, "_")}_MOSAIC_report.pdf`,
                                               filters: [{ name: "PDF", extensions: ["pdf"] }] });
  if (r.canceled || !r.filePath) return null;
  fs.writeFileSync(r.filePath, pdf);
  return r.filePath;
}

app.whenReady().then(() => {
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
    exportPdf(process.env.MOSAIC_PDF_TEST, process.env.MOSAIC_PDF_OUT).then(() => app.quit());
    return;
  }
  createWindow();
  updater = createUpdater({ currentVersion: app.getVersion(), isPackaged: app.isPackaged, isBusy: () => jobs.size > 0,
                            quit: () => app.quit(), notify: (st) => send("update", st) });
  if (!process.env.MOSAIC_SNAPSHOT) updater.start();
  app.on("activate", () => { if (BrowserWindow.getAllWindows().length === 0) createWindow(); });
});

app.on("before-quit", () => { if (updater) updater.stop(); for (const j of jobs.values()) j.kill(); });
app.on("window-all-closed", () => { if (process.platform !== "darwin") app.quit(); });
