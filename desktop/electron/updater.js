// Self-update from the latest GitHub Release, the way LabDash does it.
//
// Each release carries the Windows installer under a fixed name plus SHA256SUMS. A download is run only if
// its checksum matches; the installer runs silently, replaces the app and starts it again. Nothing about
// patients is sent: the only requests are for the public release metadata and its two files.
// Updates wait while an analysis is running, so a job is never cut off.
const crypto = require("crypto");
const fs = require("fs");
const os = require("os");
const path = require("path");
const { spawn, execFile } = require("child_process");

const REPO = process.env.MOSAIC_UPDATE_REPO || "SalomonisLab/MOSAIC-AML";
const API = process.env.MOSAIC_UPDATE_API || "https://api.github.com";   // test hook: a stand-in for GitHub
const ASSET = "MOSAIC-AML-Setup-x64.exe";
const CHECK_EVERY_MS = 10 * 60 * 1000;          // GitHub allows 60 unauthenticated requests an hour; this uses 6

// Asynchronous Authenticode check (never blocks Electron main thread) with optional publisher thumbprint pin (Round 7 H6)
function defaultVerifySignature(filePath) {
  if (process.env.MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE === "1") return Promise.resolve(true);
  if (process.platform !== "win32") return Promise.resolve(false);
  const wantThumb = String(process.env.MOSAIC_UPDATE_CERT_THUMBPRINT || "").trim().toUpperCase();
  const ps = `$sig = Get-AuthenticodeSignature -LiteralPath '${String(filePath).replace(/'/g, "''")}'; Write-Output "$($sig.Status)|$($sig.SignerCertificate.Thumbprint)"`;
  return new Promise((resolve) => {
    execFile(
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

function createUpdater({ currentVersion, isPackaged, isBusy, quit, notify, fetchImpl = globalThis.fetch, tmpdir = os.tmpdir(),
                         spawnImpl = spawn, verifySignatureImpl = defaultVerifySignature }) {
  let etag = null, latest = null, unsignedSkipTag = null;
  let state = { status: "idle", version: currentVersion, latest: null, message: "" }, timer = null, initTimer = null, running = false;
  const set = (patch) => { state = { ...state, ...patch }; notify && notify(state); };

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

  // One check. Returns what happened: "none" | "busy" | "installing" | "unsigned" | "dev".
  async function checkOnce() {
    if (running) return "busy";
    running = true;
    try {
      set({ status: "checking", message: "" });
      const rel = await latestRelease();
      const tag = rel && rel.tag_name;
      if (!tag || !newer(tag, currentVersion)) { set({ status: "current", latest: tag || null }); return "none"; }
      set({ latest: tag });
      // Never re-download an unsigned release tag every 10 minutes (fixes Round 5 H1 bandwidth/temp-dir leak loop)
      if (unsignedSkipTag === tag) {
        set({ status: "available", message: `${tag} is available on GitHub Releases (unsigned installer; install manually)` });
        return "unsigned";
      }
      if (!isPackaged) { set({ status: "available", message: "update available (development build: not installed)" }); return "dev"; }
      if (isBusy()) { set({ status: "waiting", message: `v${parseVer(tag).join(".")} will install when the running analysis finishes` }); return "busy"; }
      const assets = rel.assets || [];
      const inst = assets.find((a) => a.name === ASSET), sums = assets.find((a) => a.name === "SHA256SUMS");
      if (!inst || !sums) throw new Error(`release ${tag} has no ${inst ? "SHA256SUMS" : ASSET}`);
      set({ status: "downloading", message: `downloading ${tag}` });
      const want = expectedSum((await download(sums.browser_download_url)).toString("utf8"), ASSET);
      if (!want) throw new Error(`SHA256SUMS has no line for ${ASSET}`);
      const bytes = await download(inst.browser_download_url);
      if (sha256(bytes) !== want) throw new Error(`${ASSET} failed its checksum; not run`);
      const dir = fs.mkdtempSync(path.join(tmpdir, "mosaic-update-"));
      const file = path.join(dir, ASSET);
      fs.writeFileSync(file, bytes);
      // Never silently execute an unsigned Windows installer without valid Authenticode signature
      // (unless explicit opt-in MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE=1; fixes Round 4 M4 & Round 5 H1).
      const sigOk = await Promise.resolve(verifySignatureImpl(file));
      if (!sigOk) {
        try { fs.rmSync(dir, { recursive: true, force: true }); } catch {}
        unsignedSkipTag = tag;
        set({ status: "available", message: `${tag} verified by SHA-256 but installer is unsigned; install manually from GitHub Releases` });
        return "unsigned";
      }
      // Close TOCTOU race: re-check isBusy() right BEFORE spawning installer + quitting so an analysis
      // started during download/verification is NEVER killed mid-run (Round 7 H6).
      if (isBusy()) {
        try { fs.rmSync(dir, { recursive: true, force: true }); } catch {}
        set({ status: "waiting", message: `v${parseVer(tag).join(".")} will install when the running analysis finishes` });
        return "busy";
      }
      set({ status: "installing", message: `installing ${tag}; MOSAIC-AML will restart` });
      // NSIS: /S = silent; --updated keeps the install location; --force-run starts the app again afterwards
      const child = spawnImpl(file, ["/S", "--updated", "--force-run"], { detached: true, stdio: "ignore", windowsHide: true });
      child.unref && child.unref();
      setTimeout(quit, 800);
      return "installing";
    } catch (e) {
      set({ status: "error", message: String(e.message || e) });
      return "none";
    } finally {
      running = false;
    }
  }

  return {
    checkOnce,
    state: () => state,
    start() {
      if (process.env.MOSAIC_NO_AUTOUPDATE) { set({ status: "off" }); return; }
      initTimer = setTimeout(checkOnce, 5000);
      timer = setInterval(checkOnce, CHECK_EVERY_MS);
    },
    stop() {
      if (initTimer) { clearTimeout(initTimer); initTimer = null; }
      if (timer) { clearInterval(timer); timer = null; }
    },
  };
}

module.exports = { createUpdater, newer, parseVer, expectedSum, sha256, ASSET };
