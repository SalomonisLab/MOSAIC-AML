import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { runIngest, parseLines, WATCHDOG_MS, START_RETRY, MISSING_FILES } = require("../electron/jobs.js");

const ENGINE = path.join(path.dirname(fileURLToPath(import.meta.url)), "fixtures", "fake-engine.cjs");
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
async function until(cond, ms = 5000) {
  const t0 = Date.now();
  while (!cond()) { if (Date.now() - t0 > ms) throw new Error("timed out waiting"); await sleep(10); }
}
const TEMP = [];
after(() => { for (const d of TEMP) fs.rmSync(d, { recursive: true, force: true }); });
const alive = (pid) => { try { process.kill(pid, 0); return true; } catch { return false; } };

// Runs the fake engine (node playing Python) through the real runIngest: a real child process, real pipes.
function run(name, { job = {}, watchdogMs, python = { cmd: process.execPath, args: [] }, startRetry } = {}) {
  const outRoot = fs.mkdtempSync(path.join(os.tmpdir(), "jobs-")); TEMP.push(outRoot);
  const events = [];
  let handle;
  const finished = new Promise((resolve) => {
    handle = runIngest({ python, engine: ENGINE, pipeline: "PIPE-DIR", outRoot, runId: "run", watchdogMs, startRetry,
                         job: { kind: "bulk", input: "in.tsv", name, ...job } },
                       (ev) => { events.push(ev); if (ev.event !== "progress") resolve(ev); });
  });
  return { events, finished, handle, outRoot };
}
// a hung job must fail the test quickly (and not leave its process behind), never hang the suite
async function within(r, ms = 8000) {
  const end = await Promise.race([r.finished, sleep(ms).then(() => null)]);
  if (end === null) { r.handle.kill(); assert.fail(`the job did not finish within ${ms} ms`); }
  return end;
}
const terminal = (events) => events.filter((e) => e.event !== "progress");
const argvOf = (events) => JSON.parse(events.find((e) => e.stage === "args").message);

test("parseLines splits on LF and CRLF and returns the unfinished remainder", () => {
  const got = [];
  const rest = parseLines('{"a":1}\r\n\n{"b":2}\n{"c"', (l) => got.push(l));
  assert.deepEqual(got, ['{"a":1}', '{"b":2}']);
  assert.equal(rest, '{"c"');
});

test("a successful run streams progress events, ignores stray output, and ends with exactly one done", async () => {
  const r = run("ok");
  const end = await r.finished;
  await sleep(150);                                              // the process exits after done: nothing more may arrive
  assert.equal(end.event, "done");
  assert.equal(end.run_dir, path.join(r.outRoot, "run"));
  assert.deepEqual(r.events.filter((e) => e.event === "progress").map((e) => e.stage), ["args", "env", "drug_layer"]);
  assert.equal(terminal(r.events).length, 1);
  assert.equal(r.events.at(-1).event, "done");
  const argv = argvOf(r.events);
  assert.equal(argv[0], "ingest");
  for (const want of ["--kind=bulk", "--input=in.tsv", "--name=ok", `--out-root=${r.outRoot}`, "--run-id=run"]) assert.ok(argv.includes(want), want);
  const env = JSON.parse(r.events.find((e) => e.stage === "env").message);
  assert.equal(env.MOSAIC_PIPELINE, "PIPE-DIR");
  assert.equal(env.PYTHONIOENCODING, "utf-8");
  assert.equal(env.PYTHONNOUSERSITE, "1");
  assert.equal(env.PYTHONPATH, null);
});

test("free-text values that start with a hyphen reach the engine as --flag=value, and 0 is not dropped", async () => {
  const r = run("ok", { job: { bulkColumn: "--odd", mutations: "-FLT3", age: 0, wbc: "", eln: "Adverse", sex: "F",
                               blasts_bm: 0, forceAml: true, vcf: "-v.vcf", diseaseStage: "-x" } });
  await r.finished;
  const argv = argvOf(r.events);
  for (const want of ["--bulk-column=--odd", "--mutations=-FLT3", "--age=0", "--eln=Adverse", "--sex=F", "--blasts-bm=0", "--force-aml",
                      "--vcf=-v.vcf", "--disease-stage=-x"]) assert.ok(argv.includes(want), `${want} in ${argv}`);
  assert.ok(!argv.some((a) => a.startsWith("--wbc")), "an empty field is not sent");
  const dash = run("-1");                                        // a patient called "-1" must not become an option
  await dash.finished;
  assert.ok(argvOf(dash.events).includes("--name=-1"));
});

test("the patient's RNA-read file reaches the engine as --bam=path, also when it starts with a hyphen, and is left out when there is none", async () => {
  const withBam = run("ok", { job: { bam: "-reads/P1.bam" } });
  await withBam.finished;
  assert.ok(argvOf(withBam.events).includes("--bam=-reads/P1.bam"));
  const without = run("ok");
  await without.finished;
  assert.ok(!argvOf(without.events).some((a) => a.startsWith("--bam")));
});

test("a crash ends the job once, with the last line the engine wrote to stderr", async () => {
  const r = run("crash");
  const end = await r.finished;
  await sleep(100);
  assert.equal(end.event, "error");
  assert.equal(end.message, "ValueError: boom");
  assert.equal(terminal(r.events).length, 1);
});

test("an error event from the engine is passed on once, not replaced by the exit code", async () => {
  const r = run("engine-error");
  const end = await r.finished;
  await sleep(100);
  assert.equal(end.message, "input not found: x.tsv");
  assert.equal(terminal(r.events).length, 1);
});

test("an engine that exits 0 without a result is a failure, not a success", async () => {
  const end = await run("silent-exit").finished;
  assert.equal(end.event, "error");
  assert.match(end.message, /ended without a result/);
});

test("a missing Python is reported as such", async () => {
  const r = run("ok", { python: { cmd: path.join(os.tmpdir(), "no-such-python.exe"), args: [] }, startRetry: { tries: 1, waitMs: 1 } });
  const end = await r.finished;
  assert.equal(end.event, "error");
  assert.match(end.message, /could not start Python/);
});

// ------------------------------------------------------------------------- an update that is still being installed
// After an update the app can be open before the installer has copied the engine's last files: an analysis started then stopped
// at once with "ModuleNotFoundError: No module named 'urllib'" (all eight re-runs, 17 seconds before the installer wrote that
// folder; the same re-run worked a minute later). Such a stop is not the end of the job while there are attempts left.
const attemptsOf = (r) => Number(fs.readFileSync(path.join(r.outRoot, "attempts.txt"), "utf8"));

test("a job that stops for want of an engine file is started again, says why, and finishes once the files are there", async () => {
  const r = run("flaky-2", { startRetry: { tries: 6, waitMs: 20 } });
  const end = await within(r);
  assert.equal(end.event, "done");
  assert.equal(attemptsOf(r), 3, "two stops, then the working start");
  const waiting = r.events.filter((e) => e.event === "progress" && /waiting for the update to finish installing/.test(e.message));
  assert.deepEqual(waiting.map((e) => e.message), [
    "waiting for the update to finish installing (attempt 2 of 6)", "waiting for the update to finish installing (attempt 3 of 6)"]);
  assert.equal(terminal(r.events).length, 1, "the two stops were not reported as failures");
});

test("the defaults wait about two minutes, and the error class is a missing module or file, not any failure", () => {
  assert.ok(START_RETRY.tries * START_RETRY.waitMs >= 100000 && START_RETRY.tries * START_RETRY.waitMs <= 180000);
  for (const m of ["ModuleNotFoundError: No module named 'urllib'", "ImportError: DLL load failed while importing _multiarray_umath",
                   "could not start Python (C:\\x\\python.exe): spawn C:\\x\\python.exe ENOENT", "python.exe: can't open file 'C:\\x\\mosaic_engine.py': [Errno 2]"]) {
    assert.ok(MISSING_FILES.test(m), m);
  }
  for (const m of ["ValueError: boom", "input not found: x.tsv", "the analysis ended without a result", "MemoryError",
                   "FileNotFoundError: [Errno 2] No such file or directory: 'in.tsv'"]) {
    assert.ok(!MISSING_FILES.test(m), m);
  }
});

test("a job that keeps stopping that way is given up on, with the engine's own words and what to do", async () => {
  const r = run("flaky-99", { startRetry: { tries: 3, waitMs: 10 } });
  const end = await within(r);
  assert.equal(end.event, "error");
  assert.match(end.message, /ModuleNotFoundError: No module named 'urllib'/);
  assert.match(end.message, /wait a minute and run it again/);
  assert.equal(attemptsOf(r), 3);
  assert.equal(terminal(r.events).length, 1);
});

test("a crash that is not a missing file is not tried again", async () => {
  const r = run("crash", { startRetry: { tries: 5, waitMs: 10 } });
  const end = await within(r);
  assert.equal(end.message, "ValueError: boom");
  assert.ok(!r.events.some((e) => /waiting for the update/.test(e.message || "")), "no waiting message for a real error");
});

test("cancelling while the job waits for the next attempt ends it at once and starts nothing more", async () => {
  const r = run("flaky-99", { startRetry: { tries: 50, waitMs: 5000 } });
  await until(() => r.events.some((e) => /waiting for the update/.test(e.message || "")));
  r.handle.kill();
  const end = await within(r, 2000);
  assert.equal(end.event, "error");
  assert.match(end.message, /was cancelled/);
  await sleep(250);
  assert.equal(attemptsOf(r), 1, "no attempt after the cancel");
  assert.equal(terminal(r.events).length, 1);
});

test("B22: WATCHDOG_MS is 60 minutes", () => {
  assert.equal(WATCHDOG_MS, 60 * 60 * 1000);
});

test("B22: a job that prints nothing past the deadline is killed and reported as failed with a clear message", async () => {
  const r = run("hang", { watchdogMs: 500 });
  const end = await within(r);
  assert.equal(end.event, "error");
  assert.match(end.message, /stopped responding/);
  assert.match(end.message, /no progress for/);
  assert.match(end.message, /cancelled/);
  assert.equal(terminal(r.events).length, 1);
  const pid = Number(fs.readFileSync(path.join(r.outRoot, "pid.txt"), "utf8"));
  await until(() => !alive(pid));
  assert.equal(alive(pid), false, "the hung process must be gone");
});

test("B22: the watchdog kills the whole process tree, not only the process it started", { skip: process.platform !== "win32" && "tree kill is a Windows taskkill /T feature" }, async () => {
  const r = run("hang-tree", { watchdogMs: 1200 });
  await until(() => fs.existsSync(path.join(r.outRoot, "pid.txt")) && fs.existsSync(path.join(r.outRoot, "grandchild.txt")));
  const pids = ["pid.txt", "grandchild.txt"].map((f) => Number(fs.readFileSync(path.join(r.outRoot, f), "utf8")));
  assert.ok(pids.every(alive), "both processes run before the deadline");
  await within(r);
  await until(() => pids.every((p) => !alive(p)));
  assert.deepEqual(pids.map(alive), [false, false]);
});

// ------------------------------------------------------------------------- the real thing: python.exe starting python.exe
// The engine is a python.exe that starts python.exe children (ingest_patient.py, then worker processes). If one of them
// survives a cancel, python.exe stays locked and the analysis keeps running. The fixture above is node; these tests use Python.
// Every level of this tree writes a heartbeat to its own file every 100 ms and keeps that file open, with the shared folder as
// its working directory, so a survivor shows three ways: its PID still exists, its heartbeat file still grows, and the folder
// cannot be deleted (Windows refuses while a process has it as its working directory or holds a file in it).
function findPython() {
  for (const [cmd, args] of [[process.env.MOSAIC_TEST_PYTHON, []], ["python", []], ["py", ["-3"]], ["python3", []]]) {
    if (!cmd) continue;
    const r = spawnSync(cmd, [...args, "-c", "import sys, subprocess"], { encoding: "utf8" });
    if (r.status === 0) return { cmd, args };
  }
  return null;
}
const PY = findPython();
const PY_SKIP = process.platform !== "win32" ? "tree kill is a Windows taskkill /T feature" : !PY && !process.env.CI ? "needs a Python 3 on PATH" : false;
const ROLES = ["engine", "ingest", "worker"];                    // engine (run by jobs.js) -> ingest -> worker: three Pythons deep
const TREE_PY = String.raw`
import json, os, subprocess, sys, time

ROLES = ["engine", "ingest", "worker"]
out = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--out-root=")), None)   # jobs.js starts the engine like this
role = "engine"
if out is None:
    out, role = sys.argv[1], sys.argv[2]                                                      # the engine starts the others like this
os.chdir(out)
with open(role + ".pid", "w") as f:
    f.write(str(os.getpid()))
below = ROLES.index(role) + 1
if role == "engine":
    print(json.dumps({"event": "progress", "stage": "starting", "message": "engine started", "pct": 1}), flush=True)
if below < len(ROLES):
    subprocess.Popen([sys.executable, "-u", os.path.join(out, "tree.py"), out, ROLES[below]])
if role == "engine":                                  # report while the tree starts and once the deepest process is beating, then stay silent like a hung job
    last = 0.0
    while not (os.path.exists("worker.hb") and open("worker.hb").read().count("\n") >= 2):
        if time.time() - last > 0.4:                  # a slow start must not run into the watchdog: it counts from the last event
            print(json.dumps({"event": "progress", "stage": "starting", "message": "waiting for the worker", "pct": 2}), flush=True)
            last = time.time()
        time.sleep(0.05)
    print(json.dumps({"event": "progress", "stage": "running", "message": "tree is up", "pct": 5}), flush=True)
beat = open(role + ".hb", "a", buffering=1)
while True:
    beat.write("%d\n" % time.time_ns())
    time.sleep(0.1)
`;

// how: "cancel" (the user closes the window or deletes the patient: handle.kill()) or "watchdog" (no output for watchdogMs)
async function pythonTree(how) {
  assert.ok(PY, "no Python 3 found (MOSAIC_TEST_PYTHON, python, py -3, python3): CI must have one");
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "jobs-py-")); TEMP.push(dir);
  fs.writeFileSync(path.join(dir, "tree.py"), TREE_PY);
  const events = [];
  let handle;
  const finished = new Promise((resolve) => {
    handle = runIngest({ python: PY, engine: path.join(dir, "tree.py"), pipeline: "PIPE-DIR", outRoot: dir, runId: "run",
                         watchdogMs: how === "watchdog" ? 2500 : undefined, job: { kind: "bulk", input: "in.tsv", name: "tree" } },
                       (ev) => { events.push(ev); if (ev.event !== "progress") resolve(ev); });
  });
  const beats = (role) => { try { return fs.readFileSync(path.join(dir, `${role}.hb`), "utf8").split("\n").length - 1; } catch { return 0; } };
  const pids = () => ROLES.map((role) => { try { return Number(fs.readFileSync(path.join(dir, `${role}.pid`), "utf8")); } catch { return NaN; } });
  try {
    await until(() => ROLES.every((role) => beats(role) >= 3), 20000);              // the whole tree is up and beating
    const all = pids();
    assert.ok(all.every((p) => Number.isInteger(p) && p > 0 && alive(p)), `three live Python processes before the kill, got ${all}`);
    assert.equal(new Set(all).size, 3);
    assert.ok(Number.isInteger(handle.pid) && alive(handle.pid), "runIngest hands out the PID of the process it started");
    if (how === "cancel") handle.kill();
    const end = await within({ finished, handle }, 15000);
    assert.equal(end.event, "error");
    assert.match(end.message, how === "cancel" ? /was cancelled/ : /stopped responding/);
    assert.equal(events.filter((e) => e.event !== "progress").length, 1);

    // every level is gone within a few seconds, and nothing keeps running or keeps a handle
    try { await until(() => all.every((p) => !alive(p)), 8000); } catch { /* reported below */ }
    assert.deepEqual(all.filter(alive), [], "these processes of the engine's tree survived the kill");
    assert.equal(alive(handle.pid), false, "the process jobs.js started is gone");
    const before = ROLES.map(beats);
    await sleep(600);                                                                // six heartbeat periods
    assert.deepEqual(ROLES.map(beats), before, "a heartbeat was written after the kill");
    fs.rmSync(dir, { recursive: true, maxRetries: 10, retryDelay: 100 });            // EBUSY / EPERM that does not go away in a second = a process still holds the folder (a virus scanner lets go sooner)
    assert.equal(fs.existsSync(dir), false);
  } finally {
    for (const p of [...pids(), handle.pid]) if (Number.isInteger(p) && alive(p)) { try { process.kill(p, "SIGKILL"); } catch { /* gone */ } }   // never leave this test's own processes behind
  }
}

test("B22: cancelling a job ends a real Python tree (python.exe -> python.exe -> python.exe): no process, heartbeat or handle is left", { skip: PY_SKIP }, async () => {
  await pythonTree("cancel");
});

test("B22: the watchdog ends a real Python tree the same way", { skip: PY_SKIP }, async () => {
  await pythonTree("watchdog");
});

test("B22: every output event pushes the deadline back, so a slow but working job is not killed", async () => {
  const r = run("chatty", { watchdogMs: 1000 });                 // the fixture reports every 80 ms: 12 times the margin, so a loaded machine cannot trip it
  await sleep(3200);                                             // more than three deadlines of steady output
  assert.equal(terminal(r.events).length, 0, "a job that keeps reporting is left alone");
  assert.ok(r.events.length >= 8);
  const pid = Number(fs.readFileSync(path.join(r.outRoot, "pid.txt"), "utf8"));
  assert.ok(alive(pid));
  r.handle.kill();                                               // what closing the window or deleting the patient does
  const end = await r.finished;
  assert.equal(end.event, "error");
  assert.match(end.message, /cancelled/);
  assert.doesNotMatch(end.message, /stopped responding/);
  await until(() => !alive(pid));
});

test("B22: a job that finished normally is never reported as hung afterwards", async () => {
  const r = run("ok", { watchdogMs: 1500 });                     // long enough that a slow start of the fixture on a loaded machine is not "hung"
  await r.finished;
  await sleep(2500);                                             // past the deadline: a watchdog that was not disarmed would have fired by now
  assert.equal(terminal(r.events).length, 1);
  assert.ok(!r.events.some((e) => /stopped responding/.test(e.message || "")));
});
