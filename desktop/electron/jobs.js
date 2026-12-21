// Runs the Python engine for one patient and turns its JSON-line output into events.
const { spawn, execFileSync } = require("child_process");

function parseLines(buffer, onLine) {
  const parts = buffer.split(/\r?\n/);
  const rest = parts.pop();
  for (const p of parts) if (p.trim()) onLine(p);
  return rest;
}

function killProcessTree(child) {
  if (!child || !child.pid) return;
  if (process.platform === "win32") {
    try {
      execFileSync("taskkill", ["/pid", String(child.pid), "/T", "/F"], { windowsHide: true, timeout: 4000, stdio: "ignore" });
      return;
    } catch {}
  }
  try { child.kill("SIGTERM"); } catch {}
}

// An analysis that prints nothing for this long is hung (the engine reports every stage change); it is stopped
// so that it cannot block updates and the app for ever.
const WATCHDOG_MS = 60 * 60 * 1000;

// Right after an update the app can be open before the installer has finished copying the engine's files: the program is written
// first and the folder of Python's standard library last, so an analysis started in between stops within a second with
// "ModuleNotFoundError: No module named 'urllib'". Seen on the first machine that updated: all eight re-runs failed that way 17
// seconds before the installer wrote that folder, and the same analysis worked a minute later. A job that stops with an error of
// this kind is therefore tried again every few seconds, for about two minutes, saying why, before it is reported as failed.
const START_RETRY = { tries: 24, waitMs: 5000 };
const MISSING_FILES = /ModuleNotFoundError|No module named|ImportError|DLL load failed|could not start Python|can't open file/i;
const INCOMPLETE_HINT = "Part of MOSAIC-AML's analysis engine could not be loaded. If the app has just been updated, wait a minute and run it again; " +
  "if this keeps happening, install the latest release again.";

function humanDuration(ms) {
  return ms >= 60000 ? `${Math.round(ms / 60000)} minutes` : `${Math.max(1, Math.round(ms / 1000))} seconds`;
}

// python: {cmd, args} ; engine: path to mosaic_engine.py ; job: {kind, input, name, mutations, age, eln, ...}
// watchdogMs: stop the analysis (whole process tree) and report it as failed after this long without an output event.
// startRetry: {tries, waitMs}: how often, and how long apart, a job that stops for want of engine files is started again.
function runIngest({ python, engine, pipeline, outRoot, runId = "run", job, watchdogMs = WATCHDOG_MS, appVersion = "", startRetry = START_RETRY }, onEvent) {
  // Use `--flag=value` for free-text arguments so hyphen-prefixed names/columns (e.g. "-1", "--foo")
  // never crash Python argparse (Round 7 M7).
  const args = [
    ...python.args, engine, "ingest",
    `--kind=${job.kind}`, `--input=${job.input}`, `--name=${job.name}`,
    `--out-root=${outRoot}`, `--run-id=${runId}`,
  ];
  if (job.bulkColumn && job.kind === "bulk") args.push(`--bulk-column=${String(job.bulkColumn)}`);
  if (job.mutations) args.push(`--mutations=${job.mutations}`);
  if (job.vcf) args.push(`--vcf=${String(job.vcf)}`);
  if (job.maf) args.push(`--maf=${String(job.maf)}`);
  if (job.fusions) args.push(`--fusions=${String(job.fusions)}`);
  if (job.bam) args.push(`--bam=${String(job.bam)}`);
  if (job.age !== undefined && job.age !== null && job.age !== "") args.push(`--age=${String(job.age)}`);
  if (job.eln) args.push(`--eln=${job.eln}`);
  if (job.sex) args.push(`--sex=${String(job.sex)}`);
  if (job.wbc !== undefined && job.wbc !== null && job.wbc !== "") args.push(`--wbc=${String(job.wbc)}`);
  if (job.blasts_bm !== undefined && job.blasts_bm !== null && job.blasts_bm !== "") args.push(`--blasts-bm=${String(job.blasts_bm)}`);
  if (job.blasts_pb !== undefined && job.blasts_pb !== null && job.blasts_pb !== "") args.push(`--blasts-pb=${String(job.blasts_pb)}`);
  if (job.induction) args.push(`--induction=${String(job.induction)}`);
  if (job.diseaseStage) args.push(`--disease-stage=${String(job.diseaseStage)}`);
  if (job.forceAml) args.push("--force-aml");
  const env = { ...process.env, PYTHONIOENCODING: "utf-8", PYTHONNOUSERSITE: "1" };
  delete env.PYTHONPATH; delete env.PYTHONHOME;
  if (pipeline) env.MOSAIC_PIPELINE = pipeline;
  if (appVersion) env.MOSAIC_APP_VERSION = String(appVersion);   // the engine writes it into the report it produces

  let child = null, running = false, finished = false, cancelled = false, watchdog = null, retryTimer = null, attempt = 0;
  const finish = (ev) => { if (!finished) { finished = true; clearTimeout(watchdog); clearTimeout(retryTimer); onEvent(ev); } };

  const launch = () => {
    attempt += 1;
    let out = "", err = "", settled = false;
    // One verdict per attempt ('error' and 'close' can both fire for a process that never started). A stop for want of the
    // engine's files is not the verdict while there are attempts left: the next one is scheduled instead.
    const end = (ev) => {
      if (settled || finished) return;
      settled = true;
      clearTimeout(watchdog);
      if (ev.event !== "error" || cancelled || !MISSING_FILES.test(String(ev.message || ""))) { finish(ev); return; }
      if (attempt >= startRetry.tries) { finish({ ...ev, message: `${ev.message}. ${INCOMPLETE_HINT}` }); return; }
      onEvent({ event: "progress", stage: "starting", pct: 0, message: `waiting for the update to finish installing (attempt ${attempt + 1} of ${startRetry.tries})` });
      retryTimer = setTimeout(launch, startRetry.waitMs);
    };
    const arm = () => {                                 // every output event pushes the deadline back
      if (settled || finished) return;
      clearTimeout(watchdog);
      watchdog = setTimeout(() => {
        killProcessTree(child);
        end({ event: "error", message: `the analysis stopped responding (no progress for ${humanDuration(watchdogMs)}) and was cancelled` });
      }, watchdogMs);
    };
    try {
      child = spawn(python.cmd, args, { env, windowsHide: true });
    } catch (e) {
      setImmediate(() => end({ event: "error", message: `could not start Python: ${e.message}` }));
      return;
    }
    running = true;
    arm();
    child.stdout.on("data", (d) => {
      out = parseLines(out + d.toString("utf8"), (line) => {
        let ev;
        try { ev = JSON.parse(line); } catch { return; }
        arm();
        if (ev.event === "done" || ev.event === "error") end(ev); else if (!settled && !finished) onEvent(ev);
      });
    });
    child.stderr.on("data", (d) => { err = (err + d.toString("utf8")).slice(-4000); });
    child.on("error", (e) => { running = false; end({ event: "error", message: `could not start Python (${python.cmd}): ${e.message}` }); });
    child.on("close", (code) => {
      running = false;
      if (cancelled) end({ event: "error", message: "the analysis was cancelled" });
      else if (code === 0) end({ event: "error", message: "the analysis ended without a result" });
      else end({ event: "error", message: (err.trim().split(/\r?\n/).pop() || `the analysis stopped (exit code ${code})`) });
    });
  };
  launch();
  return {
    kill() {
      cancelled = true;
      clearTimeout(retryTimer);
      if (child && running) killProcessTree(child);
      else finish({ event: "error", message: "the analysis was cancelled" });   // between two attempts nothing is running to report it
    },
    get pid() { return child ? child.pid : undefined; },
  };
}

module.exports = { runIngest, parseLines, killProcessTree, WATCHDOG_MS, START_RETRY, MISSING_FILES };
