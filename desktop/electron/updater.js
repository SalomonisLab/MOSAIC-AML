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
//
// The network: main.js hands in Electron's net.fetch as fetchImpl, which is Chromium's network stack: it follows the Windows
// proxy settings and the system certificate store that a hospital network usually needs (plain Node fetch follows neither).
// Plain Node fetch, the default here, is what the unit tests and development use. Nothing waits for the network forever: the
// release check gives up after 20 s, a download after 60 s without a byte or 60 min in all, and each of these ends as a plain
// sentence in the update line, never as a hung "checking" state. When GitHub answers "too many requests" (403 or 429 with
// x-ratelimit-remaining: 0, x-ratelimit-reset or Retry-After) no request is made until GitHub says the wait is over.
const crypto = require("crypto");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { spawn, execFile } = require("child_process");

const DEFAULT_REPO = "SalomonisLab/MOSAIC-AML";
const DEFAULT_API = "https://api.github.com";
const ASSET = "MOSAIC-AML-Setup-x64.exe";
// GitHub allows 60 unauthenticated API requests an hour per IP address, and every computer in a lab or a hospital shares the
// address of its network: one check an hour (plus one at launch) leaves room for the others. An answer of 304 ("nothing new")
// does not count against the limit.
const CHECK_EVERY_MS = 60 * 60 * 1000;
const RETRY_WINDOW_MS = 24 * 60 * 60 * 1000;    // a tag that was already tried is not retried by itself within this time
const SPAWN_TIMEOUT_MS = 15000;                  // the installer must report that it started within this time
const API_TIMEOUT_MS = 20 * 1000;                // GitHub must answer the release question (a few KB) within this
const DOWNLOAD_FIRST_BYTE_MS = 10 * 60 * 1000;   // a download may take this long to deliver its FIRST byte (a proxy that scans the whole file before it passes any of it on needs minutes) ...
const DOWNLOAD_STALL_MS = 60 * 1000;             // ... after that it is cancelled when no bytes arrive for this long ...
const DOWNLOAD_TOTAL_MS = 60 * 60 * 1000;        // ... or when it has taken this long in all (190 MB in an hour is 0.4 Mbit/s: a slow line still finishes, the stall limit catches a dead one)
const LIMIT_MIN_WAIT_MS = 60 * 1000;             // after "too many requests" no new request sooner than this ...
const LIMIT_MAX_WAIT_MS = 2 * 60 * 60 * 1000;    // ... and none later than this is waited for (a wrong clock or an odd proxy must not switch checks off)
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

// ---- the network: nothing waits for it forever, and every failure is a sentence a person can read -------------------

// kind: "unreachable" | "timeout" | "stalled" | "too-slow" | "unreadable" | "http" | "rate-limited".
// retry: the automatic checks will not try this again soon, so the sentence tells the person to tap the update line.
// waitMs: for "rate-limited", how long GitHub asked us to stay away.
class UpdateNetError extends Error {
  constructor(kind, message, { retry = false, waitMs = 0, cause } = {}) {
    super(message, cause === undefined ? undefined : { cause });
    this.name = "UpdateNetError"; this.kind = kind; this.retry = retry; this.waitMs = waitMs;
  }
}

const lasting = (ms) => {
  const s = Math.max(1, Math.round(ms / 1000));
  return s > 119 ? `${Math.round(s / 60)} minutes` : `${s} second${s === 1 ? "" : "s"}`;
};
const clockTime = (ms) => new Date(ms).toLocaleTimeString([], { hour: "numeric", minute: "2-digit" });

// The text of the update line. The window shows `message` (src/App.jsx, UPDATE_TEXT; for status "error" it puts
// "update check failed: " in front of it).
const TEXT = {
  unreachable: "Could not reach GitHub to check for updates (no internet connection, a firewall or a proxy?). Will try again later.",
  downloadCut: "Could not download the update from GitHub: the connection failed or was cut (no internet connection, a firewall or a proxy?); tap to retry.",
  apiTimeout: (ms) => `GitHub did not answer within ${lasting(ms)}, so the update check was stopped (slow connection, a firewall or a proxy?). Will try again later.`,
  stalled: (ms) => `The update download stopped (no data for ${lasting(ms)}) and was cancelled; tap to retry.`,
  tooSlow: (ms) => `The update download was cancelled after ${lasting(ms)} because the connection is too slow; tap to retry.`,
  unreadable: "GitHub's answer could not be read (a sign-in page or a proxy in the way?). Will try again later.",
  refused: (status) => `GitHub answered ${status} when checking for updates${status === 403 ? " (is a firewall or a proxy blocking github.com?)" : ""}. Will try again later.`,
  limiting: "GitHub is limiting update checks (too many requests)",
  limited: (until) => `GitHub is limiting update checks from this network (too many requests). MOSAIC-AML will check again after ${clockTime(until)}.`,
};

// One network exchange that cannot hang. Its AbortSignal goes to fetch. When a timer runs out it aborts that signal AND rejects
// `dead`, and every wait goes through race(): so a fetch or a body read that never finishes, or a fetch that ignores the
// signal, still ends. totalMs ends the exchange at that time whatever is happening; stallMs (downloads) ends it when touch()
// has not been called for that long, that is when no bytes arrived. Until the first touch() (the first byte) the longer
// firstByteMs applies instead, so that a proxy that holds the whole file back while it scans it is not taken for a dead line.
function makeWatchdog({ totalMs, totalError, stallMs = 0, stallError, firstByteMs = stallMs }) {
  const ctl = new AbortController();
  let tripped = null, stopped = false, failAll, totalTimer, stallTimer;
  const dead = new Promise((_, reject) => { failAll = reject; });
  dead.catch(() => {});                                  // an exchange that already ended must not leave an unhandled rejection
  const trip = (err) => { if (tripped || stopped) return; tripped = err; ctl.abort(err); failAll(err); };
  const arm = (ms) => {
    clearTimeout(stallTimer);
    stallTimer = setTimeout(() => trip(stallError(ms)), ms);
  };
  const touch = () => {
    if (!stallMs || tripped || stopped) return;
    arm(stallMs);
  };
  totalTimer = setTimeout(() => trip(totalError()), totalMs);
  if (stallMs) arm(Math.max(firstByteMs, stallMs));
  return {
    signal: ctl.signal,
    get tripped() { return tripped; },
    race: (p) => Promise.race([p, dead]),
    touch,
    stop() { stopped = true; clearTimeout(totalTimer); clearTimeout(stallTimer); },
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
                         spawnTimeoutMs = SPAWN_TIMEOUT_MS, apiTimeoutMs = API_TIMEOUT_MS, downloadStallMs = DOWNLOAD_STALL_MS,
                         downloadFirstByteMs = DOWNLOAD_FIRST_BYTE_MS, downloadTotalMs = DOWNLOAD_TOTAL_MS }) {
  const { repo: REPO, api: API } = resolveConfig({ isPackaged, env });
  const attempts = createAttemptStore(stateDir, now);
  const triedThisLaunch = new Map();                 // tag -> attempt record: one download per tag per launch
  let etag = null, latest = null, ready = null;      // ready: a verified installer waiting for the analysis to finish
  let limitedUntil = 0;                              // GitHub said "too many requests": no request before this time (ms since 1970)
  let state = { status: "idle", version: currentVersion, latest: null, message: "", retry: false }, timer = null, initTimer = null, running = false;
  const set = (patch) => { state = { ...state, ...patch }; notify && notify(state); };
  const rmDir = (d) => { if (d) { try { fs.rmSync(d, { recursive: true, force: true }); } catch {} } };
  const discardReady = () => { if (ready) { rmDir(ready.dir); ready = null; } };
  const failedState = (tag, rec) => ({
    status: "failed", retry: true,
    message: `update to ${tag} did not complete (${WHY[rec.outcome] || rec.outcome}); tap to retry`,
  });

  // Every request goes through here: it ends in a result or in an UpdateNetError, never in a hang. phase "check" is the small
  // release question (one time limit); phase "download" is a file (a stall limit that every chunk restarts, and a total limit).
  async function guarded(phase, fn) {
    const check = phase === "check";
    const w = check
      ? makeWatchdog({ totalMs: apiTimeoutMs, totalError: () => new UpdateNetError("timeout", TEXT.apiTimeout(apiTimeoutMs)) })
      : makeWatchdog({ totalMs: downloadTotalMs, totalError: () => new UpdateNetError("too-slow", TEXT.tooSlow(downloadTotalMs), { retry: true }),
                       stallMs: downloadStallMs, firstByteMs: downloadFirstByteMs,
                       stallError: (ms) => new UpdateNetError("stalled", TEXT.stalled(ms), { retry: true }) });
    const cut = (e) => new UpdateNetError("unreachable", check ? TEXT.unreachable : TEXT.downloadCut, { retry: !check, cause: e });
    // no cache (Chromium would keep a 190 MB installer on disk and could answer from it) and no cookies: nothing about the person is sent
    const get = async (url, init) => {
      try { return await w.race(fetchImpl(url, { ...init, signal: w.signal, cache: "no-store", credentials: "omit" })); }
      catch (e) { throw w.tripped || cut(e); }
    };
    // A stream when the response has one (each chunk restarts the stall timer), else the whole body in one wait.
    const read = async (r) => {
      try {
        if (!(r.body && typeof r.body.getReader === "function")) return Buffer.from(await w.race(r.arrayBuffer()));
        const reader = r.body.getReader(), parts = [];
        try {
          for (;;) {
            const { done, value } = await w.race(reader.read());
            if (done) break;
            if (value && value.length) { parts.push(value); w.touch(); }
          }
        } finally { try { reader.cancel().catch(() => {}); } catch {} }
        return Buffer.concat(parts);
      } catch (e) { throw w.tripped || cut(e); }
    };
    try { return await fn({ get, read, race: w.race }); }
    catch (e) { throw w.tripped || e; }
    finally { w.stop(); }
  }

  // How long GitHub wants to be left alone, in ms, or null when the answer is not about a rate limit at all (a firewall's 403).
  // Retry-After (seconds or an HTTP date) wins; else x-ratelimit-reset (epoch seconds) when x-ratelimit-remaining is 0; a 429,
  // or a 403 whose text says "rate limit" (GitHub's secondary limits), with neither header waits the minimum. Never less than
  // a minute, never more than two hours.
  async function limitWait(r, race) {
    const header = (k) => { try { return r.headers.get(k); } catch { return null; } };
    const t = now();
    let ms = null;
    const retryAfter = String(header("retry-after") || "").trim();
    if (retryAfter) {
      const v = /^\d+$/.test(retryAfter) ? Number(retryAfter) * 1000 : Date.parse(retryAfter) - t;
      if (Number.isFinite(v)) ms = v;
    }
    if (ms === null && String(header("x-ratelimit-remaining") || "").trim() === "0") {
      const reset = Number(header("x-ratelimit-reset"));
      ms = Number.isFinite(reset) && reset > 0 ? reset * 1000 - t : LIMIT_MIN_WAIT_MS;
    }
    if (ms === null && r.status === 429) ms = LIMIT_MIN_WAIT_MS;
    if (ms === null) {
      try { if (/rate limit/i.test(await race(r.text()))) ms = LIMIT_MIN_WAIT_MS; } catch {}
    }
    return ms === null ? null : Math.min(LIMIT_MAX_WAIT_MS, Math.max(LIMIT_MIN_WAIT_MS, ms));
  }

  async function latestRelease() {
    const headers = { "Accept": "application/vnd.github+json", "User-Agent": "MOSAIC-AML-desktop" };
    if (etag) headers["If-None-Match"] = etag;          // "no new release" answers 304 and costs nothing
    return guarded("check", async ({ get, race }) => {
      const r = await get(`${API}/repos/${REPO}/releases/latest`, { headers });
      if (r.status === 304 && latest) return latest;
      if (r.status === 404) return null;                    // no release yet
      if (r.status === 403 || r.status === 429) {
        const waitMs = await limitWait(r, race);
        if (waitMs !== null) throw new UpdateNetError("rate-limited", TEXT.limiting, { waitMs });
      }
      if (!r.ok) throw new UpdateNetError("http", TEXT.refused(r.status));
      let body;
      try { body = await race(r.json()); } catch (e) { throw new UpdateNetError("unreadable", TEXT.unreadable, { cause: e }); }
      etag = r.headers.get("etag"); latest = body;
      return latest;
    });
  }

  async function download(url) {
    return guarded("download", async ({ get, read }) => {
      const r = await get(url, { headers: { "User-Agent": "MOSAIC-AML-desktop", "Accept": "application/octet-stream" } });
      if (!r.ok) throw new Error(`download failed (${r.status})`);
      return read(r);
    });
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

  // One check. Returns what happened: "none" | "busy" | "installing" | "unsigned" | "dev" | "failed" | "limited".
  // force: the person asked (the check button), so a tag that was already tried is tried again. It does not override GitHub's
  // "too many requests": until the time GitHub named, "limited" is answered without any request.
  async function checkOnce({ force = false } = {}) {
    if (running) return "busy";
    if (limitedUntil) {
      if (now() < limitedUntil) {
        if (force) set({ status: "error", message: TEXT.limited(limitedUntil), retry: false });
        return "limited";
      }
      limitedUntil = 0;
    }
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
      if (e && e.kind === "rate-limited") {
        limitedUntil = now() + e.waitMs;
        set({ status: "error", message: TEXT.limited(limitedUntil), retry: false });
        return "limited";
      }
      set({ status: "error", message: String((e && e.message) || e), retry: Boolean(e && e.retry) });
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
                   defaultVerifySignature, ATTEMPTS_FILE, TMP_PREFIX, CHECK_EVERY_MS, API_TIMEOUT_MS, DOWNLOAD_FIRST_BYTE_MS,
                   DOWNLOAD_STALL_MS, DOWNLOAD_TOTAL_MS };
