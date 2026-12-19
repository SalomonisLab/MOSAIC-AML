// The decisions behind main.js that do not need Electron, kept here so the tests can run them.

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

module.exports = { TEST_HOOK_VARS, wantsSingleInstance, waitForPrintReady, createQuitGuard };
