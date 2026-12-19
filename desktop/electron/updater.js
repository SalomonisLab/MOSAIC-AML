// Self-update from the latest GitHub Release, the way LabDash does it.
//
// Each release carries the Windows installer under a fixed name plus SHA256SUMS. A download is run only if
// its SHA-256 matches the SHA256SUMS of the same release; the installer then runs silently, replaces the app
// and starts it again. The installer is NOT code-signed (the lab ships unsigned installers); the checksum
// file is the integrity check. Strict mode is opt-in: MOSAIC_REQUIRE_SIGNED_AUTOUPDATE=1 (or a publisher
// thumbprint in MOSAIC_UPDATE_CERT_THUMBPRINT) additionally requires a valid Authenticode signature.
// Nothing about patients is sent: the only requests are for the public release metadata and its two files.
// Updates wait while an analysis is running, so a job is never cut off.
//
// Every attempt that gets as far as a downloaded installer is written to <userData>/update-attempts.json, so a
// failing installer cannot loop (download, quit, relaunch, download ...): the same tag is not retried
// automatically for 24 hours while the app is still older, and never downloaded twice in one launch.
// The "check" button in the app forces a retry.
const crypto = require("crypto");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { spawn, execFile } = require("child_process");

const DEFAULT_REPO = "SalomonisLab/MOSAIC-AML";
const DEFAULT_API = "https://api.github.com";
const ASSET = "MOSAIC-AML-Setup-x64.exe";
const CHECK_EVERY_MS = 10 * 60 * 1000;          // GitHub allows 60 unauthenticated requests an hour; this uses 6
const RETRY_WINDOW_MS = 24 * 60 * 60 * 1000;    // a tag that was already tried is not retried by itself within this time
const SPAWN_TIMEOUT_MS = 15000;                  // the installer must report that it started within this time
const QUIT_DELAY_MS = 800;
const TMP_PREFIX = "mosaic-update-";
const ATTEMPTS_FILE = "update-attempts.json";
const KEEP_ATTEMPTS = 10;

// Test hooks (a stand-in GitHub, another repository) are honoured in development builds and under
// MOSAIC_TEST_MODE=1 only: a packaged app always asks the real repository, whatever the environment says.
function resolveConfig({ isPackaged, env = process.env } = {}) {
  const hooks = !isPackaged || env.MOSAIC_TEST_MODE === "1";
  const repo = hooks && /^[\w.-]+\/[\w.-]+$/.test(String(env.MOSAIC_UPDATE_REPO || "")) ? env.MOSAIC_UPDATE_REPO : DEFAULT_REPO;
  const api = hooks && env.MOSAIC_UPDATE_API ? String(env.MOSAIC_UPDATE_API).replace(/\/+$/, "") : DEFAULT_API;
  return { repo, api };
}

// Strict mode only ever tightens: it is honoured in every build.
function signatureRequired(env = process.env) {
  return env.MOSAIC_REQUIRE_SIGNED_AUTOUPDATE === "1" || Boolean(String(env.MOSAIC_UPDATE_CERT_THUMBPRINT || "").trim());
}

// Asynchronous Authenticode check (never blocks the Electron main thread), with an optional publisher
// thumbprint pin. Used in strict mode only; nothing in the environment can switch it off.
function defaultVerifySignature(filePath, { env = process.env, platform = process.platform, execFileImpl = execFile } = {}) {
  if (platform !== "win32") return Promise.resolve(false);
  const wantThumb = String(env.MOSAIC_UPDATE_CERT_THUMBPRINT || "").trim().toUpperCase();
  const ps = `$sig = Get-AuthenticodeSignature -LiteralPath '${String(filePath).replace(/'/g, "''")}'; Write-Output "$($sig.Status)|$($sig.SignerCertificate.Thumbprint)"`;
  return new Promise((resolve) => {
    execFileImpl(
      "powershell.exe",
      ["-NoProfile", "-NonInteractive", "-Command", ps],
      { encoding: "utf8", timeout: 10000, windowsHide: true },
      (err, stdout) => {
        if (err) return resolve(false);
        const [status, thumb] = String(stdout || "").trim().split("|");
        if (status !== "Valid") return resolve(false);
        if (wantThumb && String(thumb || "").trim().toUpperCase() !== wantThumb) return resolve(false);
        return resolve(true);
      }
    );
  });
}

function parseVer(v) {
  const m = /^v?(\d+)\.(\d+)\.(\d+)$/.exec(String(v || "").trim());
  return m ? m.slice(1).map(Number) : null;
}

function newer(a, b) {                          // is version a newer than b?
  const x = parseVer(a), y = parseVer(b);
  if (!x || !y) return false;
  for (let i = 0; i < 3; i++) if (x[i] !== y[i]) return x[i] > y[i];
  return false;
}

// "<hex>  <name>" lines (sha256sum format; a leading '*' on the name is allowed)
function expectedSum(sums, name) {
  for (const line of String(sums).split(/\r?\n/)) {
    const [h, n] = line.trim().split(/\s+/);
    if (h && n && n.replace(/^\*/, "") === name && /^[0-9a-f]{64}$/i.test(h)) return h.toLowerCase();
  }
  return null;
}

const sha256 = (buf) => crypto.createHash("sha256").update(buf).digest("hex");

function sha256File(file) {
  return new Promise((resolve, reject) => {
    const h = crypto.createHash("sha256");
    fs.createReadStream(file).on("data", (d) => h.update(d)).on("error", reject).on("end", () => resolve(h.digest("hex")));
  });
}

// What was tried, kept in <userData>/update-attempts.json as {attempts:[{tag, startedAt, outcome}]}.
// Written atomically (temp file, then rename) so a crash cannot leave half a file; a damaged file reads as empty.
function createAttemptStore(dir, now) {
  const file = dir ? path.join(dir, ATTEMPTS_FILE) : null;
  let attempts = [];
  if (file) {
    try {
      const j = JSON.parse(fs.readFileSync(file, "utf8"));
      attempts = (Array.isArray(j && j.attempts) ? j.attempts : []).filter((a) =>
        a && typeof a.tag === "string" && typeof a.outcome === "string" && Number.isFinite(Date.parse(a.startedAt)));
    } catch { attempts = []; }
  }
  const save = () => {
    if (!file) return;
    fs.mkdirSync(dir, { recursive: true });
    const tmp = `${file}.${process.pid}.tmp`;
    fs.writeFileSync(tmp, JSON.stringify({ attempts }, null, 1));
    fs.renameSync(tmp, file);
  };
  return {
    file,
    all: () => attempts.slice(),
    // Throws when the record cannot be written: an update that cannot be recorded is not started, because a
    // failing installer would then loop with nothing to stop it.
    begin(tag, outcome = "started") {
      const rec = { tag, startedAt: new Date(now()).toISOString(), outcome };
      attempts = [...attempts, rec].slice(-KEEP_ATTEMPTS);
      save();
      return rec;
    },
    finish(rec, outcome) { rec.outcome = outcome; try { save(); } catch {} },
    // the newest attempt for this tag inside the retry window (a start time in the future is not trusted)
    recent(tag) {
      const t = now();
      for (let i = attempts.length - 1; i >= 0; i--) {
        const a = attempts[i], age = t - Date.parse(a.startedAt);
        if (a.tag === tag && age >= 0 && age < RETRY_WINDOW_MS) return a;
      }
      return null;
    },
  };
}

const WHY = {
  started: "the installer was started but the app did not update",
  "installer-started": "the installer ran but the app did not update",
  "spawn-error": "the installer could not be started",
  "checksum-mismatch": "the download did not match its checksum",
  "signature-rejected": "the installer is not validly signed",
  "download-failed": "the download or its temporary folder failed",
};

function createUpdater({ currentVersion, isPackaged, isBusy, quit, notify, fetchImpl = globalThis.fetch, tmpdir = os.tmpdir(),
                         spawnImpl = spawn, verifySignatureImpl = defaultVerifySignature, stateDir = null, env = process.env,
                         requireSigned = signatureRequired(env), now = Date.now, quitDelayMs = QUIT_DELAY_MS,
                         spawnTimeoutMs = SPAWN_TIMEOUT_MS }) {
  const { repo: REPO, api: API } = resolveConfig({ isPackaged, env });
  const attempts = createAttemptStore(stateDir, now);
  const triedThisLaunch = new Map();                 // tag -> attempt record: one download per tag per launch
  let etag = null, latest = null, ready = null;      // ready: a verified installer waiting for the analysis to finish
  let state = { status: "idle", version: currentVersion, latest: null, message: "", retry: false }, timer = null, initTimer = null, running = false;
  const set = (patch) => { state = { ...state, ...patch }; notify && notify(state); };
  const rmDir = (d) => { if (d) { try { fs.rmSync(d, { recursive: true, force: true }); } catch {} } };
  const discardReady = () => { if (ready) { rmDir(ready.dir); ready = null; } };
  const failedState = (tag, rec) => ({
    status: "failed", retry: true,
    message: `update to ${tag} did not complete (${WHY[rec.outcome] || rec.outcome}); tap to retry`,
  });

  async function latestRelease() {
    const headers = { "Accept": "application/vnd.github+json", "User-Agent": "MOSAIC-AML-desktop" };
    if (etag) headers["If-None-Match"] = etag;          // "no new release" answers 304 and costs nothing
    const r = await fetchImpl(`${API}/repos/${REPO}/releases/latest`, { headers });
    if (r.status === 304 && latest) return latest;
    if (r.status === 404) return null;                    // no release yet
    if (!r.ok) throw new Error(`GitHub answered ${r.status}`);
    etag = r.headers.get("etag"); latest = await r.json();
    return latest;
  }

  async function download(url) {
    const r = await fetchImpl(url, { headers: { "User-Agent": "MOSAIC-AML-desktop", "Accept": "application/octet-stream" } });
    if (!r.ok) throw new Error(`download failed (${r.status})`);
    return Buffer.from(await r.arrayBuffer());
  }

  // Start the installer and wait until the operating system reports that it is running (or that it could not be).
  function launch(file) {
    return new Promise((resolve, reject) => {
      let child, settled = false;
      const done = (fn, v) => { if (!settled) { settled = true; clearTimeout(timeout); fn(v); } };
      const timeout = setTimeout(() => done(reject, new Error("the installer did not start in time")), spawnTimeoutMs);
      try {
        // NSIS: /S = silent; --updated keeps the install location; --force-run starts the app again afterwards
        child = spawnImpl(file, ["/S", "--updated", "--force-run"], { detached: true, stdio: "ignore", windowsHide: true });
        child.on("error", (e) => done(reject, e));      // stays attached: a later error must not become an uncaught exception
        child.once("spawn", () => { try { if (child.unref) child.unref(); } catch {} done(resolve, child); });   // the app may exit; the installer goes on
      } catch (e) { done(reject, e); }
    });
  }

  // A download that was rejected is remembered like any other attempt (so it is not downloaded again), but failing to
  // write that note must not hide the real reason it was rejected.
  function noteRejected(tag, outcome) {
    try { triedThisLaunch.set(tag, attempts.begin(tag, outcome)); }
    catch { triedThisLaunch.set(tag, { tag, outcome, startedAt: new Date(now()).toISOString() }); }
  }

  // One check. Returns what happened: "none" | "busy" | "installing" | "unsigned" | "dev" | "failed".
  // force: the person asked (the check button), so a tag that was already tried is tried again.
  async function checkOnce({ force = false } = {}) {
    if (running) return "busy";
    running = true;
    let dir = null;                                        // a temp dir this call made and still owns: removed on any exit
    let downloadTag = null;                                // set once a ~190 MB download is about to start for this tag
    try {
      set({ status: "checking", message: "", retry: false });
      const rel = await latestRelease();
      const tag = rel && rel.tag_name;
      if (!tag || !newer(tag, currentVersion)) { set({ status: "current", latest: tag || null }); return "none"; }
      set({ latest: tag });
      if (!isPackaged) { set({ status: "available", message: "update available (development build: not installed)" }); return "dev"; }
      if (!force) {
        const prior = triedThisLaunch.get(tag) || attempts.recent(tag);
        if (prior) { set(failedState(tag, prior)); return "failed"; }
      }
      if (isBusy()) { set({ status: "waiting", message: `v${parseVer(tag).join(".")} will install when the running analysis finishes` }); return "busy"; }

      let file, want, verified = false;
      if (ready && ready.tag === tag && fs.existsSync(ready.file)) {      // downloaded and checked earlier, was waiting for a quiet moment
        ({ file, dir, want, verified } = ready); ready = null;
      } else {
        discardReady();
        const assets = rel.assets || [];
        const inst = assets.find((a) => a.name === ASSET), sums = assets.find((a) => a.name === "SHA256SUMS");
        if (!inst || !sums) throw new Error(`release ${tag} has no ${inst ? "SHA256SUMS" : ASSET}`);
        downloadTag = tag;
        set({ status: "downloading", message: `downloading ${tag}` });
        want = expectedSum((await download(sums.browser_download_url)).toString("utf8"), ASSET);
        if (!want) throw new Error(`SHA256SUMS has no line for ${ASSET}`);
        const bytes = await download(inst.browser_download_url);
        if (sha256(bytes) !== want) {
          noteRejected(tag, "checksum-mismatch");
          throw new Error(`${ASSET} failed its checksum; not run`);
        }
        dir = fs.mkdtempSync(path.join(tmpdir, TMP_PREFIX));
        file = path.join(dir, ASSET);
        fs.writeFileSync(file, bytes);
      }

      // Strict mode (opt-in): the checksum proves the file is the release's file; this also proves who built it.
      if (requireSigned && !verified) {
        if (!(await Promise.resolve(verifySignatureImpl(file)))) {
          noteRejected(tag, "signature-rejected");
          set({ status: "error", message: `${tag} is not validly signed; not installed (signature checking is required on this computer)` });
          return "unsigned";
        }
        verified = true;
      }
      // The file is what the checksum said when it was downloaded; confirm it is still the same bytes on disk.
      if ((await sha256File(file)) !== want) {
        noteRejected(tag, "checksum-mismatch");
        throw new Error(`${ASSET} changed on disk after it was verified; not run`);
      }
      // Close the check-then-install race: an analysis started during the download or the checks above must
      // never be cut off. Nothing below this line waits before the installer is started.
      if (isBusy()) {
        ready = { tag, dir, file, want, verified };
        dir = null;                                        // kept for the next check, not downloaded again
        set({ status: "waiting", message: `v${parseVer(tag).join(".")} will install when the running analysis finishes` });
        return "busy";
      }
      const rec = attempts.begin(tag, "started");           // written before the installer runs: a crash cannot hide the attempt
      triedThisLaunch.set(tag, rec);
      try {
        await launch(file);
      } catch (e) {
        attempts.finish(rec, "spawn-error");
        set({ status: "failed", retry: true, message: `could not start the installer for ${tag} (${e.message}); tap to retry` });
        return "failed";
      }
      attempts.finish(rec, "installer-started");
      dir = null;                                          // the installer is running from it: removed by a later launch
      set({ status: "installing", message: `installing ${tag}; MOSAIC-AML will restart` });
      setTimeout(quit, quitDelayMs);                       // only now, after the installer has started
      return "installing";
    } catch (e) {
      // A failure after the download began (network cut, unwritable temp folder, full disk) is remembered like any other
      // attempt, so the next hourly check does not fetch the installer again; the check button still forces a retry.
      if (downloadTag && !triedThisLaunch.has(downloadTag)) noteRejected(downloadTag, "download-failed");
      set({ status: "error", message: String(e.message || e) });
      return "none";
    } finally {
      rmDir(dir);
      running = false;
    }
  }

  // Remove update folders an earlier launch left behind (the installer that ran from one has long finished).
  function cleanStale(olderThanMs = 10 * 60 * 1000) {
    let removed = 0, names = [];
    try { names = fs.readdirSync(tmpdir); } catch {}
    for (const n of names) {
      if (!n.startsWith(TMP_PREFIX)) continue;
      const p = path.join(tmpdir, n);
      if (ready && ready.dir === p) continue;
      try {
        if (now() - fs.statSync(p).mtimeMs > olderThanMs) { fs.rmSync(p, { recursive: true, force: true }); removed++; }
      } catch {}
    }
    return removed;
  }

  return {
    checkOnce,
    cleanStale,
    state: () => state,
    attempts: () => attempts.all(),
    start() {
      if (env.MOSAIC_NO_AUTOUPDATE) { set({ status: "off" }); return; }
      cleanStale();
      initTimer = setTimeout(() => checkOnce(), 5000);
      timer = setInterval(() => checkOnce(), CHECK_EVERY_MS);
      initTimer.unref && initTimer.unref(); timer.unref && timer.unref();
    },
    stop() {
      if (initTimer) { clearTimeout(initTimer); initTimer = null; }
      if (timer) { clearInterval(timer); timer = null; }
      discardReady();                                      // a verified installer nobody ran is not left in the temp folder
    },
  };
}

module.exports = { createUpdater, newer, parseVer, expectedSum, sha256, ASSET, resolveConfig, signatureRequired,
                   defaultVerifySignature, ATTEMPTS_FILE, TMP_PREFIX };
