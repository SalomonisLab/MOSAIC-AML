import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { TEST_HOOK_VARS, wantsSingleInstance, waitForPrintReady, createQuitGuard } = require("../electron/main-helpers.js");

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
  assert.match(MAIN, /waitForPrintReady\(\(\) => pw\.webContents\.executeJavaScript\(/);
  assert.match(MAIN, /dataset\.printReady/);
  assert.doesNotMatch(MAIN, /setTimeout\(resolve, 15000\)/, "no more saving whatever is on screen after 15 s");
  assert.match(MAIN, /win\.on\("close", \(e\) => \{ quitGuard\.intercept\(e/);
  assert.match(MAIN, /app\.on\("before-quit", \(e\) => \{\s*if \(quitGuard\.intercept\(e/);
  assert.match(MAIN, /quitGuard\.allow\(\); app\.quit\(\)/);
  assert.match(MAIN, /checkOnce\(\{ force: true \}\)/);
  assert.match(MAIN, /stateDir: app\.getPath\("userData"\)/);
});
