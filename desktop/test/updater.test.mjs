import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { EventEmitter } from "node:events";
import { spawn } from "node:child_process";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { createUpdater, newer, expectedSum, sha256, ASSET, resolveConfig, signatureRequired, defaultVerifySignature,
        ATTEMPTS_FILE, TMP_PREFIX } = require("../electron/updater.js");

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const TEMP = [];                                                     // everything the tests create in the system temp folder
const mkTemp = (prefix) => { const d = fs.mkdtempSync(path.join(os.tmpdir(), prefix)); TEMP.push(d); return d; };
after(() => { for (const d of TEMP) fs.rmSync(d, { recursive: true, force: true }); });
async function until(cond, ms = 2000) {
  const t0 = Date.now();
  while (!cond()) { if (Date.now() - t0 > ms) throw new Error("timed out waiting"); await sleep(5); }
}

test("version comparison", () => {
  assert.equal(newer("v0.1.1", "0.1.0"), true);
  assert.equal(newer("0.2.0", "0.1.9"), true);
  assert.equal(newer("v0.1.0", "0.1.0"), false);
  assert.equal(newer("0.0.9", "0.1.0"), false);
  assert.equal(newer("garbage", "0.1.0"), false);
});

test("expectedSum reads sha256sum lines", () => {
  const h = "a".repeat(64);
  assert.equal(expectedSum(`${h}  ${ASSET}\n${"b".repeat(64)} *other.exe`, ASSET), h);
  assert.equal(expectedSum(`${"b".repeat(64)} *other.exe`, ASSET), null);
});

// ---- test doubles built from the real interfaces --------------------------------------------------------------

function fakeGitHub(release, files, { onDownload } = {}) {
  const calls = [];
  const fetchImpl = async (url, opts) => {
    calls.push(url);
    if (url.includes("/releases/latest")) {
      if (!release) return { status: 404, ok: false, headers: { get: () => null } };
      return { status: 200, ok: true, headers: { get: () => '"etag1"' }, json: async () => release };
    }
    if (onDownload) onDownload(url);
    const body = files[url];
    return body ? { status: 200, ok: true, arrayBuffer: async () => body } : { status: 404, ok: false };
  };
  return { fetchImpl, calls };
}

function rel(tag) {
  return { tag_name: tag, assets: [{ name: ASSET, browser_download_url: "u/inst" }, { name: "SHA256SUMS", browser_download_url: "u/sums" }] };
}

// a real child process (node doing nothing): its 'spawn' event really fires, like the installer's does
function realSpawn(record = []) {
  return (file, args, opts) => {
    record.push({ file, args, opts, fileThere: fs.existsSync(file), content: fs.existsSync(file) ? fs.readFileSync(file, "utf8") : null });
    return spawn(process.execPath, ["-e", ""], { stdio: "ignore", windowsHide: true });
  };
}
// the real spawn() of a program that does not exist: it reports ENOENT as an 'error' event, never as 'spawn'
const missingSpawn = (record = []) => (file, args, opts) => {
  record.push({ file, args });
  return spawn(path.join(path.dirname(file), "no-such-installer.exe"), args, { stdio: "ignore", windowsHide: true });
};

const BIN = Buffer.from("installer bytes");
const GOOD = Buffer.from(`${sha256(BIN)}  ${ASSET}\n`);
const BAD = Buffer.from(`${"0".repeat(64)}  ${ASSET}\n`);

function setup(over = {}) {
  const tmp = mkTemp("mu-tmp-");
  const stateDir = over.stateDir || mkTemp("mu-state-");
  const gh = fakeGitHub(over.release === undefined ? rel("v0.2.0") : over.release, over.files || { "u/inst": BIN, "u/sums": GOOD }, { onDownload: over.onDownload });
  const log = { quit: 0, spawned: [], states: [] };
  const mk = (extra = {}) => createUpdater({
    currentVersion: "0.1.0", isPackaged: true, isBusy: over.isBusy || (() => false), quit: () => { log.quit++; },
    notify: (s) => log.states.push(s), fetchImpl: gh.fetchImpl, tmpdir: tmp, stateDir, quitDelayMs: 0,
    spawnImpl: over.spawnImpl || realSpawn(log.spawned),
    verifySignatureImpl: () => { throw new Error("the signature must not be checked unless strict mode is on"); },
    env: {}, ...extra,
  });
  return { tmp, stateDir, gh, log, mk, installerDownloads: () => gh.calls.filter((u) => u === "u/inst").length };
}
const attemptsOf = (stateDir) => JSON.parse(fs.readFileSync(path.join(stateDir, ATTEMPTS_FILE), "utf8")).attempts;

// ---- B1: unsigned installers, verified by SHA256SUMS ----------------------------------------------------------

test("B1: installs a newer release when its SHA-256 matches, with no signature check, and quits only after the installer has started", async () => {
  const child = new EventEmitter(); child.unref = () => {};
  const spawned = [];
  const s = setup({ spawnImpl: (file, args, opts) => { spawned.push({ file, args, content: fs.readFileSync(file, "utf8") }); return child; } });
  const up = s.mk({ spawnTimeoutMs: 3000 });
  const p = up.checkOnce();
  await until(() => spawned.length === 1);
  await sleep(40);
  assert.equal(s.log.quit, 0, "must not quit before the installer reports that it started");
  child.emit("spawn");
  assert.equal(await p, "installing");
  await until(() => s.log.quit === 1);
  assert.deepEqual(spawned[0].args, ["/S", "--updated", "--force-run"]);
  assert.equal(spawned[0].content, "installer bytes");
  assert.equal(up.state().status, "installing");
  const rec = attemptsOf(s.stateDir);
  assert.equal(rec.length, 1);
  assert.equal(rec[0].tag, "v0.2.0");
  assert.equal(rec[0].outcome, "installer-started");
  assert.ok(Number.isFinite(Date.parse(rec[0].startedAt)));
  assert.deepEqual(fs.readdirSync(s.stateDir), [ATTEMPTS_FILE], "atomic write leaves no temp file behind");
});

test("B1: a download that fails its checksum is never run and is not downloaded again", async () => {
  const s = setup({ files: { "u/inst": BIN, "u/sums": BAD } });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "none");
  assert.equal(up.state().status, "error");
  assert.match(up.state().message, /checksum/);
  assert.equal(s.log.spawned.length, 0);
  assert.equal(s.log.quit, 0);
  assert.equal(fs.readdirSync(s.tmp).length, 0, "nothing left in the temp folder");
  assert.equal(s.installerDownloads(), 1);
  // the next scheduled check (10 minutes later) must not fetch 190 MB again
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1);
  assert.equal(up.state().status, "failed");
  // a relaunch inside the 24 h window does not either
  assert.equal(await s.mk().checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1);
  // but the person asking does download it again
  assert.equal(await up.checkOnce({ force: true }), "none");
  assert.equal(s.installerDownloads(), 2);
});

test("B1/B7: the strict-mode check is skipped by default and applied when MOSAIC_REQUIRE_SIGNED_AUTOUPDATE=1", async () => {
  // default: an installer with no signature at all is installed (verifySignatureImpl throws if it is consulted)
  const a = setup();
  assert.equal(await a.mk().checkOnce(), "installing");

  for (const [sigOk, expect] of [[true, "installing"], [false, "unsigned"]]) {
    const s = setup();
    const up = s.mk({ env: { MOSAIC_REQUIRE_SIGNED_AUTOUPDATE: "1" }, verifySignatureImpl: () => sigOk });
    assert.equal(await up.checkOnce(), expect);
    if (expect === "unsigned") {
      assert.equal(s.log.spawned.length, 0);
      assert.equal(s.log.quit, 0);
      assert.match(up.state().message, /not validly signed/);
      assert.equal(fs.readdirSync(s.tmp).length, 0, "the unsigned installer is deleted");
      assert.equal(attemptsOf(s.stateDir)[0].outcome, "signature-rejected");
      assert.equal(await up.checkOnce(), "failed");
      assert.equal(s.installerDownloads(), 1, "a rejected installer is not downloaded every 10 minutes");
    } else {
      assert.equal(s.log.spawned.length, 1);
    }
  }
});

test("B11: strict mode comes from MOSAIC_REQUIRE_SIGNED_AUTOUPDATE or a thumbprint, and nothing in the environment turns it off", async () => {
  assert.equal(signatureRequired({}), false);
  assert.equal(signatureRequired({ MOSAIC_REQUIRE_SIGNED_AUTOUPDATE: "1" }), true);
  assert.equal(signatureRequired({ MOSAIC_UPDATE_CERT_THUMBPRINT: "AB12" }), true);
  assert.equal(signatureRequired({ MOSAIC_UPDATE_CERT_THUMBPRINT: "  " }), false);
  assert.equal(signatureRequired({ MOSAIC_REQUIRE_SIGNED_AUTOUPDATE: "1", MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE: "1" }), true);

  const run = (stdout, env, platform = "win32", err = null) => defaultVerifySignature("C:\\x\\a.exe",
    { env, platform, execFileImpl: (cmd, args, o, cb) => { assert.equal(cmd, "powershell.exe"); cb(err, stdout); } });
  assert.equal(await run("Valid|ABCD\r\n", {}), true);
  assert.equal(await run("NotSigned|\r\n", {}), false);
  assert.equal(await run("Valid|ABCD", { MOSAIC_UPDATE_CERT_THUMBPRINT: "abcd" }), true);
  assert.equal(await run("Valid|ABCD", { MOSAIC_UPDATE_CERT_THUMBPRINT: "FFFF" }), false);
  assert.equal(await run("Valid|ABCD", {}, "win32", new Error("powershell failed")), false);
  assert.equal(await run("Valid|ABCD", {}, "linux"), false);
  // the old escape hatch no longer exists: this env var does not let an unsigned file through
  assert.equal(await run("NotSigned|", { MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE: "1" }), false);
  assert.equal(await run("HashMismatch|ABCD", { MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE: "1" }), false);
});

// ---- B11: test hooks are ignored in packaged builds -------------------------------------------------------------

test("B11: a packaged app ignores MOSAIC_UPDATE_API/REPO unless MOSAIC_TEST_MODE=1", async () => {
  const evil = { MOSAIC_UPDATE_API: "http://127.0.0.1:9/fake", MOSAIC_UPDATE_REPO: "evil/repo", MOSAIC_ALLOW_UNSIGNED_AUTOUPDATE: "1" };
  assert.deepEqual(resolveConfig({ isPackaged: true, env: evil }), { repo: "SalomonisLab/MOSAIC-AML", api: "https://api.github.com" });
  assert.deepEqual(resolveConfig({ isPackaged: true, env: { ...evil, MOSAIC_TEST_MODE: "1" } }), { repo: "evil/repo", api: "http://127.0.0.1:9/fake" });
  assert.deepEqual(resolveConfig({ isPackaged: false, env: evil }), { repo: "evil/repo", api: "http://127.0.0.1:9/fake" });
  assert.equal(resolveConfig({ isPackaged: false, env: { MOSAIC_UPDATE_REPO: "not a repo" } }).repo, "SalomonisLab/MOSAIC-AML");

  for (const [env, packaged, wantPrefix] of [
    [evil, true, "https://api.github.com/repos/SalomonisLab/MOSAIC-AML/"],
    [{ ...evil, MOSAIC_TEST_MODE: "1" }, true, "http://127.0.0.1:9/fake/repos/evil/repo/"],
    [evil, false, "http://127.0.0.1:9/fake/repos/evil/repo/"],
  ]) {
    const s = setup({ release: null });
    const up = s.mk({ env, isPackaged: packaged });
    await up.checkOnce();
    assert.ok(s.gh.calls[0].startsWith(wantPrefix), s.gh.calls[0]);
  }
});

// ---- B7: attempts, errors, repeats --------------------------------------------------------------------------------

test("B7: a spawn error is reported, the app does not quit, the temp folder goes, and the attempt is recorded", async () => {
  const s = setup({ spawnImpl: missingSpawn() });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "failed");
  await sleep(30);
  assert.equal(s.log.quit, 0, "the app must stay open when the installer could not start");
  assert.equal(up.state().status, "failed");
  assert.equal(up.state().retry, true);
  assert.match(up.state().message, /could not start the installer/);
  assert.match(up.state().message, /tap to retry/);
  assert.equal(fs.readdirSync(s.tmp).length, 0);
  assert.equal(attemptsOf(s.stateDir)[0].outcome, "spawn-error");
});

test("B7: an installer that never reports starting times out instead of hanging", async () => {
  const hung = new EventEmitter(); hung.unref = () => {};
  const s = setup({ spawnImpl: () => hung });
  const up = s.mk({ spawnTimeoutMs: 60 });
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(s.log.quit, 0);
  assert.match(up.state().message, /did not start in time/);
  assert.equal(fs.readdirSync(s.tmp).length, 0);
});

test("B7: after an installer ran and the app is still old, a relaunch inside 24 h does not download or quit again", async () => {
  const s = setup();
  assert.equal(await s.mk().checkOnce(), "installing");
  assert.equal(s.installerDownloads(), 1);
  await until(() => s.log.quit === 1);
  // the app relaunches (same state folder, still version 0.1.0)
  const again = s.mk();
  assert.equal(await again.checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1, "no second download");
  assert.equal(s.log.quit, 1, "no second quit");
  assert.equal(s.log.spawned.length, 1);
  assert.equal(again.state().status, "failed");
  assert.equal(again.state().retry, true);
  assert.match(again.state().message, /v0\.2\.0/);
  assert.match(again.state().message, /tap to retry/);
  // the check button forces a retry
  assert.equal(await again.checkOnce({ force: true }), "installing");
  assert.equal(s.installerDownloads(), 2);
  assert.equal(s.log.spawned.length, 2);
});

test("B7: 24 hours later the tag is tried again by itself, and an attempt dated in the future is not trusted", async () => {
  const s = setup();
  let clock = Date.parse("2026-12-19T10:00:00Z");
  assert.equal(await s.mk({ now: () => clock }).checkOnce(), "installing");
  clock += 23 * 3600 * 1000;
  assert.equal(await s.mk({ now: () => clock }).checkOnce(), "failed");
  clock += 2 * 3600 * 1000;                                              // 25 h after the attempt
  assert.equal(await s.mk({ now: () => clock }).checkOnce(), "installing");
  assert.equal(s.installerDownloads(), 2);
  // the clock was wrong when the record was written: the record must not block updates forever
  const future = [{ tag: "v0.2.0", startedAt: "2099-01-01T00:00:00.000Z", outcome: "installer-started" }];
  const s2 = setup();
  fs.writeFileSync(path.join(s2.stateDir, ATTEMPTS_FILE), JSON.stringify({ attempts: future }));
  assert.equal(await s2.mk().checkOnce(), "installing");
});

test("B7: a damaged attempts file reads as empty, and an attempt for another tag does not block this one", async () => {
  const s = setup();
  fs.writeFileSync(path.join(s.stateDir, ATTEMPTS_FILE), "{not json");
  assert.equal(await s.mk().checkOnce(), "installing");
  const s2 = setup();
  fs.writeFileSync(path.join(s2.stateDir, ATTEMPTS_FILE),
    JSON.stringify({ attempts: [{ tag: "v0.1.5", startedAt: new Date().toISOString(), outcome: "installer-started" }] }));
  assert.equal(await s2.mk().checkOnce(), "installing");
});

test("B7: when the attempt cannot be recorded the installer is not run (an unrecorded failure would loop)", async () => {
  const blocker = path.join(os.tmpdir(), `mu-blocker-${process.pid}-${Date.now()}`);
  fs.writeFileSync(blocker, "a file where the state folder should be"); TEMP.push(blocker);
  const s = setup({ stateDir: path.join(blocker, "state") });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "none");
  assert.equal(up.state().status, "error");
  assert.equal(s.log.spawned.length, 0);
  assert.equal(s.log.quit, 0);
  assert.equal(fs.readdirSync(s.tmp).length, 0);
});

test("B7: one launch downloads the installer once, even for repeated checks", async () => {
  const s = setup({ spawnImpl: missingSpawn() });
  const up = s.mk({ stateDir: null });                                   // no state folder: only the in-memory guard
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1);
});

test("Round 9: an unwritable temp folder or a cut download is remembered, so later checks do not fetch the installer again; the button still retries", async () => {
  // temp folder that cannot be created: the download finishes, mkdtemp throws
  const s = setup();
  const up = s.mk({ tmpdir: path.join(s.tmp, "no", "such", "folder") });
  assert.equal(await up.checkOnce(), "none");                           // the error state
  assert.equal(up.state().status, "error");
  assert.equal(await up.checkOnce(), "failed");                         // not downloaded again
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1);
  assert.equal(attemptsOf(s.stateDir).some((a) => a.tag === "v0.2.0" && a.outcome === "download-failed"), true);
  assert.equal(await up.checkOnce({ force: true }), "none");            // the check button still tries
  assert.equal(s.installerDownloads(), 2);

  // a connection cut part-way through the installer
  let cut = true;
  const s2 = setup({ onDownload: (url) => { if (cut && url === "u/inst") throw new Error("socket hang up"); } });
  const up2 = s2.mk();
  assert.equal(await up2.checkOnce(), "none");
  assert.equal(await up2.checkOnce(), "failed");
  assert.equal(s2.installerDownloads(), 1);
});

// ---- busy / race / dev builds ------------------------------------------------------------------------------------

test("waits while an analysis is running, and never installs in development builds", async () => {
  const { fetchImpl, calls } = fakeGitHub(rel("v0.2.0"), {});
  const busy = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => true, quit() {}, fetchImpl, env: {} });
  assert.equal(await busy.checkOnce(), "busy");
  assert.equal(busy.state().status, "waiting");
  const dev = createUpdater({ currentVersion: "0.1.0", isPackaged: false, isBusy: () => false, quit() {}, fetchImpl, env: {} });
  assert.equal(await dev.checkOnce(), "dev");
  assert.ok(!calls.some((u) => u.startsWith("u/")), "nothing downloaded");
});

test("no release yet, the same version, or an older release: nothing happens", async () => {
  for (const r of [null, rel("v0.1.0"), rel("v0.0.9")]) {
    const { fetchImpl } = fakeGitHub(r, {});
    const up = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => false, quit() { throw new Error("quit"); }, fetchImpl, env: {} });
    assert.equal(await up.checkOnce(), "none");
    assert.equal(up.state().status, "current");
  }
});

test("Round 7 H6 (strict mode): re-checks isBusy() AFTER download and signature check to close the TOCTOU race", async () => {
  let busyNow = false;
  const s = setup({ isBusy: () => busyNow });
  const up = s.mk({ env: { MOSAIC_REQUIRE_SIGNED_AUTOUPDATE: "1" },
    verifySignatureImpl: async () => { busyNow = true; return true; } });     // an analysis starts while the update is being checked
  assert.equal(await up.checkOnce(), "busy");
  assert.equal(s.log.spawned.length, 0);
  assert.equal(s.log.quit, 0);
  assert.equal(up.state().status, "waiting");
  assert.ok(!fs.existsSync(path.join(s.stateDir, ATTEMPTS_FILE)), "nothing was attempted");
});

test("B7: an analysis that starts during the download is not cut off, and the verified installer is reused, not downloaded again", async () => {
  let busyNow = false;
  const s = setup({ isBusy: () => busyNow, onDownload: (u) => { if (u === "u/inst") busyNow = true; } });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "busy");
  assert.equal(s.log.spawned.length, 0);
  assert.equal(s.log.quit, 0);
  assert.equal(up.state().status, "waiting");
  assert.equal(fs.readdirSync(s.tmp).length, 1, "the verified installer waits in the temp folder");
  assert.ok(!fs.existsSync(path.join(s.stateDir, ATTEMPTS_FILE)) || attemptsOf(s.stateDir).length === 0, "waiting is not an attempt");
  busyNow = false;                                                      // the analysis finishes; main.js asks again
  assert.equal(await up.checkOnce(), "installing");
  assert.equal(s.installerDownloads(), 1, "one download in total");
  assert.equal(s.log.spawned[0].content, "installer bytes");
});

test("B7: stop() removes a verified installer that was waiting for a quiet moment", async () => {
  let busyNow = false;
  const s = setup({ isBusy: () => busyNow, onDownload: (u) => { if (u === "u/inst") busyNow = true; } });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "busy");
  assert.equal(fs.readdirSync(s.tmp).length, 1);
  up.stop();
  assert.equal(fs.readdirSync(s.tmp).length, 0);
});

test("B7: update folders left by an earlier launch are removed, other folders and fresh ones are not", () => {
  const s = setup();
  const old = path.join(s.tmp, `${TMP_PREFIX}old`), fresh = path.join(s.tmp, `${TMP_PREFIX}fresh`), other = path.join(s.tmp, "somebody-else");
  for (const d of [old, fresh, other]) { fs.mkdirSync(d); fs.writeFileSync(path.join(d, "x"), "x"); }
  const hourAgo = new Date(Date.now() - 3600 * 1000);
  fs.utimesSync(old, hourAgo, hourAgo); fs.utimesSync(other, hourAgo, hourAgo);
  assert.equal(s.mk().cleanStale(), 1);
  assert.ok(!fs.existsSync(old));
  assert.ok(fs.existsSync(fresh));
  assert.ok(fs.existsSync(other));
});
