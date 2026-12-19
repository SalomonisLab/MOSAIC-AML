import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { EventEmitter } from "node:events";
import { spawn } from "node:child_process";
import http from "node:http";
import crypto from "node:crypto";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { createUpdater, newer, expectedSum, sha256, ASSET, resolveConfig, signatureRequired, defaultVerifySignature,
        ATTEMPTS_FILE, TMP_PREFIX, CHECK_EVERY_MS, API_TIMEOUT_MS, DOWNLOAD_FIRST_BYTE_MS, DOWNLOAD_STALL_MS, DOWNLOAD_TOTAL_MS } = require("../electron/updater.js");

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
  // the next scheduled check (an hour later) must not fetch 190 MB again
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
      assert.equal(s.installerDownloads(), 1, "a rejected installer is not downloaded every hour");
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

// ==== M5 (hardening round): tests that must fail when the line they protect is broken =========================================

// ---- M5a: the installer is hashed again, on disk, right before it is started ---------------------------------------------

test("M5a: an installer that changes on disk while it waits for a quiet moment is not run, is deleted, and the tag is not tried again by itself", async () => {
  let busyNow = false;
  const s = setup({ isBusy: () => busyNow, onDownload: (u) => { if (u === "u/inst") busyNow = true; } });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "busy");                           // downloaded and checked in memory, then an analysis started
  const [dir] = fs.readdirSync(s.tmp);
  const file = path.join(s.tmp, dir, ASSET);
  assert.equal(fs.readFileSync(file, "utf8"), "installer bytes", "it waits in the temp folder exactly as it was checked");
  fs.writeFileSync(file, "installer bytes that are not the bytes that were checked");   // an antivirus, a disk fault, another program
  busyNow = false;                                                       // the analysis finishes; main.js asks again
  assert.equal(await up.checkOnce(), "none");
  assert.equal(s.log.spawned.length, 0, "the changed installer must not be started");
  assert.equal(s.log.quit, 0);
  assert.equal(fs.readdirSync(s.tmp).length, 0, "the changed installer is deleted");
  assert.equal(up.state().status, "error");
  assert.match(up.state().message, /changed on disk after it was verified; not run/);
  assert.equal(attemptsOf(s.stateDir)[0].outcome, "checksum-mismatch");
  assert.equal(await up.checkOnce(), "failed", "and it is not fetched or run again by itself");
  assert.equal(s.installerDownloads(), 1);
  assert.equal(s.log.spawned.length, 0);
});

test("M5a: an installer swapped after the signature check and before the launch is not run either (strict mode)", async () => {
  const s = setup();
  const up = s.mk({ env: { MOSAIC_REQUIRE_SIGNED_AUTOUPDATE: "1" },
    verifySignatureImpl: async (file) => { fs.writeFileSync(file, "swapped after the checksum, before the launch"); return true; } });
  assert.equal(await up.checkOnce(), "none");
  assert.equal(s.log.spawned.length, 0, "the swapped installer must not be started");
  assert.equal(s.log.quit, 0);
  assert.equal(fs.readdirSync(s.tmp).length, 0);
  assert.match(up.state().message, /changed on disk after it was verified; not run/);
  assert.equal(attemptsOf(s.stateDir)[0].outcome, "checksum-mismatch");
});

// ---- M5b: the checksum line, in every form sha256sum writes it ------------------------------------------------------------

const HEX = "0123456789abcdef".repeat(4);                               // 64 hex digits

test("M5b: expectedSum reads sha256sum's binary mode (a star before the name), text mode, CRLF, upper case, a BOM, duplicates and blank lines", () => {
  const forms = {
    "binary mode: hash, space, star, name": `${HEX} *${ASSET}`,
    "text mode: hash, two spaces, name": `${HEX}  ${ASSET}`,
    "hash, one space, name": `${HEX} ${ASSET}`,
    "hash, tab, name": `${HEX}\t${ASSET}`,
    "blanks around the line": `   ${HEX}  ${ASSET}   `,
    "upper-case hex, text mode": `${HEX.toUpperCase()}  ${ASSET}`,
    "upper-case hex, binary mode": `${HEX.toUpperCase()} *${ASSET}`,
    "mixed-case hex": `${HEX.slice(0, 30).toUpperCase()}${HEX.slice(30)}  ${ASSET}`,
  };
  for (const [label, line] of Object.entries(forms)) {
    assert.equal(expectedSum(line, ASSET), HEX, `${label} (no final newline)`);
    assert.equal(expectedSum(`${line}\n`, ASSET), HEX, `${label} (LF)`);
    assert.equal(expectedSum(`${line}\r\n`, ASSET), HEX, `${label} (CRLF)`);
  }
  assert.equal(expectedSum(`${HEX.toUpperCase()}  ${ASSET}`, ASSET), HEX, "the answer is lower case: it is compared with a lower-case digest");
  assert.equal(expectedSum(`\uFEFF${HEX} *${ASSET}\r\n`, ASSET), HEX, "a byte order mark in front (Windows PowerShell writes one)");
  const other = "f".repeat(64);
  assert.equal(expectedSum(`${other} *a.exe\r\n${HEX} *${ASSET}\r\n${other}  z.exe\r\n`, ASSET), HEX, "found among other files");
  assert.equal(expectedSum(`${HEX} *${ASSET}\n${HEX} *${ASSET}\n`, ASSET), HEX, "the same line twice");
  assert.equal(expectedSum(`\n\r\n   \n${HEX}  ${ASSET}\n\n\n`, ASSET), HEX, "blank lines before, between and after");
  assert.equal(expectedSum(`${"0".repeat(10)} *${ASSET}\n${HEX} *${ASSET}\n`, ASSET), HEX, "a garbled line for the same file does not hide a good one after it");
});

test("M5b: expectedSum refuses what is not exactly the installer's own line with a whole SHA-256", () => {
  const refused = {
    "nothing at all": "",
    "only blank lines": "\n\r\n   \n",
    "a line for another file only": `${HEX} *other.exe\n`,
    "a name that merely ends with the installer's": `${HEX}  old-${ASSET}\n`,
    "a name that merely starts with the installer's": `${HEX}  ${ASSET}.blockmap\n${HEX} *${ASSET}.sig\n`,
    "a 63-digit hash": `${HEX.slice(1)}  ${ASSET}\n`,
    "a 65-digit hash": `${HEX}a  ${ASSET}\n`,
    "a 40-digit (SHA-1) hash": `${HEX.slice(0, 40)}  ${ASSET}\n`,
    "a short hash": `abc123  ${ASSET}\n`,
    "a non-hex digit": `${HEX.slice(0, 63)}g  ${ASSET}\n`,
    "text around the hash": `${HEX}zz  ${ASSET}\n0x${HEX.slice(2)}  ${ASSET}\n`,
    "hash and name stuck together": `${HEX}${ASSET}\n`,
    "a name without a hash": `${ASSET}\n`,
    "a hash without a name": `${HEX}\n`,
    "a commented-out line": `# ${HEX} *${ASSET}\n`,
  };
  for (const [label, text] of Object.entries(refused)) assert.equal(expectedSum(text, ASSET), null, label);
});

// ---- M4: how the updater talks to the network ----------------------------------------------------------------------------

const clockText = (ms) => new Date(ms).toLocaleTimeString([], { hour: "numeric", minute: "2-digit" });
const MINUTE = 60 * 1000;

// What the updater reads from a response: status, ok, headers.get(name), json(), text(), arrayBuffer() and maybe a body stream.
function reply(status, { headers = {}, json, text = "", bytes, body } = {}) {
  const h = Object.fromEntries(Object.entries(headers).map(([k, v]) => [k.toLowerCase(), String(v)]));
  return {
    status, ok: status >= 200 && status < 300, body,
    headers: { get: (k) => (String(k).toLowerCase() in h ? h[String(k).toLowerCase()] : null) },
    json: async () => json, text: async () => text, arrayBuffer: async () => bytes,
  };
}
const releaseReply = (tag = "v0.2.0") => reply(200, { headers: { etag: '"e1"' }, json: rel(tag) });

// a fetch whose answers a test scripts; every call is recorded
function scripted(handle) {
  const calls = [];
  const fetchImpl = async (url, opts) => { calls.push({ url, opts }); return handle(url, opts, calls.length); };
  return { fetchImpl, calls };
}

// A download body made of real web streams: `chunks` arrive `gapMs` apart; then it ends, or goes silent, or keeps trickling.
// onCancel is called when whoever reads the stream gives up on it (reader.cancel()).
function streamOf(chunks, { gapMs = 0, then = "end", onCancel } = {}) {
  let i = 0;
  return new ReadableStream({
    async pull(controller) {
      if (i < chunks.length) { if (gapMs) await sleep(gapMs); try { controller.enqueue(new Uint8Array(chunks[i++])); } catch {} return; }
      if (then === "end") { controller.close(); return; }
      if (then === "silence") return new Promise(() => {});
      await sleep(gapMs || 5);
      try { controller.enqueue(new Uint8Array([120])); } catch {}
    },
    cancel() { if (onCancel) onCancel(); },
  });
}

// GitHub as a download test needs it: the release, SHA256SUMS, and an installer body made by `installer(opts)`
function githubWith(installer, tag = "v0.2.0") {
  return scripted((url, opts) => {
    if (url.includes("/releases/latest")) return releaseReply(tag);
    if (url === "u/sums") return reply(200, { bytes: GOOD });
    return installer(opts);
  });
}

test("M4: requests go through the injected fetch with an abort signal, no cache, no cookies and the same headers as before", async () => {
  const gh = githubWith(() => reply(200, { body: streamOf([BIN]) }));
  const s = setup();
  assert.equal(await s.mk({ fetchImpl: gh.fetchImpl }).checkOnce(), "installing");
  assert.equal(gh.calls.length, 3);
  for (const c of gh.calls) {
    assert.ok(c.opts.signal instanceof AbortSignal, "a signal, so that a timeout can really cancel the request");
    assert.equal(c.opts.signal.aborted, false, "a finished request is not aborted afterwards");
    assert.equal(c.opts.cache, "no-store", "Chromium must not keep a 190 MB installer in its disk cache, or answer from it");
    assert.equal(c.opts.credentials, "omit", "no cookies");
    assert.equal(c.opts.headers["User-Agent"], "MOSAIC-AML-desktop");
  }
  assert.equal(gh.calls[0].opts.headers.Accept, "application/vnd.github+json");
  assert.equal(gh.calls[1].opts.headers.Accept, "application/octet-stream");
  assert.equal(gh.calls[2].opts.headers.Accept, "application/octet-stream");
  assert.equal(s.log.spawned[0].content, "installer bytes");
});

test("M4: without a fetchImpl the updater uses the global fetch (plain Node: unit tests and development builds)", async () => {
  const real = globalThis.fetch, urls = [];
  globalThis.fetch = async (url) => { urls.push(url); return reply(404); };
  try {
    const up = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => false, quit() {}, env: {} });
    assert.equal(await up.checkOnce(), "none");
  } finally { globalThis.fetch = real; }
  assert.deepEqual(urls, ["https://api.github.com/repos/SalomonisLab/MOSAIC-AML/releases/latest"]);
});

test("M4: a 304 answers the second check from memory (If-None-Match), without reading a body", async () => {
  const gh = scripted((url, opts) => (opts.headers["If-None-Match"] === '"e1"' ? reply(304, { headers: { etag: '"e1"' } }) : releaseReply("v0.1.0")));
  const up = setup().mk({ fetchImpl: gh.fetchImpl });
  assert.equal(await up.checkOnce(), "none");
  assert.equal(up.state().status, "current");
  assert.equal(gh.calls[0].opts.headers["If-None-Match"], undefined);
  assert.equal(await up.checkOnce(), "none");
  assert.equal(gh.calls[1].opts.headers["If-None-Match"], '"e1"');
  assert.equal(up.state().status, "current");
  assert.equal(up.state().latest, "v0.1.0");
});

test("M4: a streamed download is put together from its chunks, checked, and run", { timeout: 10000 }, async () => {
  const gh = githubWith(() => reply(200, { body: streamOf([Buffer.from("install"), Buffer.from("er "), Buffer.from("bytes")], { gapMs: 3 }) }));
  const s = setup();
  assert.equal(await s.mk({ fetchImpl: gh.fetchImpl }).checkOnce(), "installing");
  assert.equal(s.log.spawned[0].content, "installer bytes");
});

test("M4: a release check that gets no answer ends after the time limit with a plain message, and the next check can run", { timeout: 10000 }, async () => {
  for (const honoursSignal of [false, true]) {                            // a fetch that obeys the abort signal, and one that ignores it
    let seen = null;
    const fetchImpl = (url, opts) => new Promise((resolve, reject) => {
      seen = opts.signal;
      if (honoursSignal) opts.signal.addEventListener("abort", () => reject(opts.signal.reason));
    });
    const s = setup();
    const up = s.mk({ fetchImpl, apiTimeoutMs: 50 });
    const p = up.checkOnce();
    assert.equal(up.state().status, "checking");
    assert.equal(await p, "none", `honoursSignal=${honoursSignal}`);
    assert.equal(up.state().status, "error", "no longer 'checking'");
    assert.equal(up.state().message, "GitHub did not answer within 1 second, so the update check was stopped (slow connection, a firewall or a proxy?). Will try again later.");
    assert.equal(up.state().retry, false);
    assert.equal(seen.aborted, true, "the request itself was cancelled");
    assert.notEqual(await up.checkOnce(), "busy", "the busy flag was released");
  }
});

test("M4: an answer whose body never arrives is cut off by the same time limit", { timeout: 10000 }, async () => {
  const fetchImpl = async () => ({ status: 200, ok: true, headers: { get: () => '"e"' }, json: () => new Promise(() => {}) });
  const up = setup().mk({ fetchImpl, apiTimeoutMs: 50 });
  assert.equal(await up.checkOnce(), "none");
  assert.match(up.state().message, /^GitHub did not answer within 1 second/);
});

test("M4: a download that stops delivering bytes is cancelled after the stall time, with a plain message, and is not retried by itself", { timeout: 10000 }, async () => {
  let installerSignal = null, cancelled = 0;
  const gh = githubWith((opts) => { installerSignal = opts.signal; return reply(200, { body: streamOf([Buffer.from("installer ")], { then: "silence", onCancel: () => { cancelled++; } }) }); });
  const s = setup();
  const up = s.mk({ fetchImpl: gh.fetchImpl, downloadStallMs: 60, downloadTotalMs: 20000 });
  const t0 = Date.now();
  assert.equal(await up.checkOnce(), "none");
  assert.ok(Date.now() - t0 < 5000, "ended by the stall timer, not by the total cap");
  assert.equal(up.state().status, "error");
  assert.equal(up.state().message, "The update download stopped (no data for 1 second) and was cancelled; tap to retry.");
  assert.equal(up.state().retry, true);
  assert.equal(installerSignal.aborted, true, "the request was aborted, so its connection is closed");
  assert.equal(cancelled, 1, "and the body stream was cancelled too: a fetch that ignores the signal does not keep a dead download open");
  assert.equal(s.log.spawned.length, 0);
  assert.equal(fs.readdirSync(s.tmp).length, 0);
  assert.equal(attemptsOf(s.stateDir)[0].outcome, "download-failed");
  assert.equal(await up.checkOnce(), "failed", "the next hourly check does not fetch 190 MB again");
  assert.equal(gh.calls.filter((c) => c.url !== "u/sums" && !c.url.includes("/releases/")).length, 1);
});

test("M4: a download that keeps trickling is not a stall, but the total cap still ends it", { timeout: 10000 }, async () => {
  const gh = githubWith(() => reply(200, { body: streamOf([], { then: "trickle", gapMs: 10 }) }));
  const up = setup().mk({ fetchImpl: gh.fetchImpl, downloadStallMs: 100, downloadTotalMs: 300 });
  assert.equal(await up.checkOnce(), "none");
  assert.equal(up.state().message, "The update download was cancelled after 1 second because the connection is too slow; tap to retry.");
  assert.equal(up.state().retry, true);
});

test("M4: a download body that arrives in one piece (no stream) is under the same limits", { timeout: 10000 }, async () => {
  const gh = githubWith(() => ({ status: 200, ok: true, headers: { get: () => null }, arrayBuffer: () => new Promise(() => {}) }));
  const up = setup().mk({ fetchImpl: gh.fetchImpl, downloadStallMs: 50, downloadFirstByteMs: 50 });      // one piece: its wait is the first-byte wait
  assert.equal(await up.checkOnce(), "none");
  assert.match(up.state().message, /^The update download stopped \(no data for 1 second\)/);
});

test("M4: with no overrides the limits are 20 s for the release check, 10 min for a download's first byte, 60 s without a byte after that and 60 min in all", { timeout: 20000 }, async (t) => {
  t.mock.timers.enable({ apis: ["setTimeout"] });
  const flush = () => new Promise((r) => setImmediate(r));
  assert.equal(API_TIMEOUT_MS, 20000); assert.equal(DOWNLOAD_FIRST_BYTE_MS, 600000); assert.equal(DOWNLOAD_STALL_MS, 60000); assert.equal(DOWNLOAD_TOTAL_MS, 3600000);
  {                                                                       // nothing at all arrives (a proxy that scans the whole file first, or a dead line): 10 minutes, not 60 seconds
    const slowStart = { getReader: () => ({ read: () => new Promise(() => {}), cancel: async () => {} }) };
    const gh = githubWith(() => ({ status: 200, ok: true, headers: { get: () => null }, body: slowStart }));
    const up = setup().mk({ fetchImpl: gh.fetchImpl });
    const p = up.checkOnce(); await flush();
    t.mock.timers.tick(DOWNLOAD_STALL_MS * 5); await flush();
    assert.equal(up.state().status, "downloading", "five minutes of silence before the first byte are allowed");
    t.mock.timers.tick(DOWNLOAD_FIRST_BYTE_MS - DOWNLOAD_STALL_MS * 5 - 1); await flush();
    assert.equal(up.state().status, "downloading", "not before 10 minutes");
    t.mock.timers.tick(1);
    assert.equal(await p, "none");
    assert.match(up.state().message, /^The update download stopped \(no data for 10 minutes\)/);
  }
  {                                                                       // the first byte arrives late (4 minutes), and from then on the 60 s limit counts from that byte
    let first; const arrives = new Promise((res) => { first = res; });
    let n = 0;
    const body = { getReader: () => ({ read: () => (n++ === 0 ? arrives : new Promise(() => {})), cancel: async () => {} }) };
    const gh = githubWith(() => ({ status: 200, ok: true, headers: { get: () => null }, body }));
    const up = setup().mk({ fetchImpl: gh.fetchImpl });
    const p = up.checkOnce(); await flush();
    t.mock.timers.tick(4 * 60 * 1000); await flush();
    first({ done: false, value: new Uint8Array(1) }); await flush();
    t.mock.timers.tick(DOWNLOAD_STALL_MS - 1); await flush();
    assert.equal(up.state().status, "downloading", "60 s after the first byte, less a millisecond");
    t.mock.timers.tick(1);
    assert.equal(await p, "none");
    assert.match(up.state().message, /^The update download stopped \(no data for 60 seconds\)/, "after the first byte the short limit applies, counted from it");
  }
  {                                                                       // the release check
    const up = setup().mk({ fetchImpl: () => new Promise(() => {}) });
    const p = up.checkOnce(); await flush();
    t.mock.timers.tick(19999); await flush();
    assert.equal(up.state().status, "checking", "not before 20 s");
    t.mock.timers.tick(1);
    assert.equal(await p, "none");
    assert.match(up.state().message, /^GitHub did not answer within 20 seconds/);
  }
  {                                                                       // a download that goes silent
    const gh = githubWith(() => reply(200, { body: streamOf([Buffer.from("x")], { then: "silence" }) }));
    const up = setup().mk({ fetchImpl: gh.fetchImpl });
    const p = up.checkOnce(); await flush();
    assert.equal(up.state().status, "downloading");
    t.mock.timers.tick(59999); await flush();
    assert.equal(up.state().status, "downloading", "not before 60 s without a byte");
    t.mock.timers.tick(1);
    assert.equal(await p, "none");
    assert.match(up.state().message, /^The update download stopped \(no data for 60 seconds\)/);
  }
  {                                                                       // a download that delivers a byte every 30 s: no stall, 60 minutes in all
    const slow = { getReader: () => ({ read: () => new Promise((res) => setTimeout(() => res({ done: false, value: new Uint8Array(1) }), 30000)), cancel: async () => {} }) };
    const gh = githubWith(() => ({ status: 200, ok: true, headers: { get: () => null }, body: slow }));
    const up = setup().mk({ fetchImpl: gh.fetchImpl });
    const p = up.checkOnce(); await flush();
    for (let i = 0; i < 119; i++) { t.mock.timers.tick(30000); await flush(); }      // 59.5 minutes
    t.mock.timers.tick(29999); await flush();
    assert.equal(up.state().status, "downloading", "not before 60 minutes");
    t.mock.timers.tick(1);
    assert.equal(await p, "none");
    assert.match(up.state().message, /^The update download was cancelled after 60 minutes because the connection is too slow/);
  }
});

test("M4: when GitHub cannot be reached the message says so plainly, whatever the network error looks like, and the next check really tries again", async () => {
  const errors = [new TypeError("fetch failed"), new Error("net::ERR_CONNECTION_REFUSED"), new Error("net::ERR_NAME_NOT_RESOLVED"),
                  Object.assign(new Error("connect ETIMEDOUT 140.82.112.5:443"), { code: "ETIMEDOUT" }), "a thrown string"];
  for (const err of errors) {
    const gh = scripted(() => { throw err; });
    const s = setup();
    const up = s.mk({ fetchImpl: gh.fetchImpl });
    assert.equal(await up.checkOnce(), "none");
    assert.equal(up.state().status, "error");
    assert.equal(up.state().message, "Could not reach GitHub to check for updates (no internet connection, a firewall or a proxy?). Will try again later.");
    assert.equal(up.state().retry, false);
    assert.equal(await up.checkOnce(), "none");
    assert.equal(gh.calls.length, 2, "'will try again later' is true: the next check asks again");
    assert.ok(!fs.existsSync(path.join(s.stateDir, ATTEMPTS_FILE)), "an unreachable GitHub is not an update attempt");
  }
});

test("M4: a connection that is cut during the download says so, and is remembered so that 190 MB is not fetched every hour", async () => {
  const s = setup({ onDownload: (url) => { if (url === "u/inst") throw new Error("net::ERR_CONNECTION_RESET"); } });
  const up = s.mk();
  assert.equal(await up.checkOnce(), "none");
  assert.equal(up.state().message, "Could not download the update from GitHub: the connection failed or was cut (no internet connection, a firewall or a proxy?); tap to retry.");
  assert.equal(up.state().retry, true);
  assert.equal(attemptsOf(s.stateDir)[0].outcome, "download-failed");
  assert.equal(await up.checkOnce(), "failed");
  assert.equal(s.installerDownloads(), 1);
});

test("M4: a connection that breaks in the middle of the installer's body says so, is remembered, and the next check does not fetch 190 MB again", { timeout: 10000 }, async () => {
  const bodies = {
    "a stream that fails after its first bytes": () => ({ body: new ReadableStream({
      start(c) { c.enqueue(new Uint8Array([105, 110])); },
      pull(c) { c.error(new TypeError("terminated")); } }) }),
    "a body read in one piece that fails": () => ({ arrayBuffer: async () => { throw new Error("net::ERR_CONNECTION_RESET"); } }),
  };
  for (const [label, make] of Object.entries(bodies)) {
    const gh = githubWith(() => ({ ...reply(200), ...make() }));
    const s = setup();
    const up = s.mk({ fetchImpl: gh.fetchImpl });
    assert.equal(await up.checkOnce(), "none", label);
    assert.equal(up.state().message, "Could not download the update from GitHub: the connection failed or was cut (no internet connection, a firewall or a proxy?); tap to retry.", label);
    assert.equal(up.state().retry, true, label);
    assert.equal(attemptsOf(s.stateDir)[0].outcome, "download-failed", label);
    assert.equal(s.log.spawned.length, 0, label);
    assert.equal(fs.readdirSync(s.tmp).length, 0, label);
    assert.equal(await up.checkOnce(), "failed", label);
    assert.equal(gh.calls.filter((c) => c.url !== "u/sums" && !c.url.includes("/releases/")).length, 1, `${label}: the installer is not fetched again`);
  }
});

test("M4: an answer that is not what GitHub says (a sign-in page, a 503, a proxy's 403) also gets a plain message", async () => {
  const cases = [
    ["a sign-in page where the JSON should be", { ...reply(200), json: async () => { throw new SyntaxError("Unexpected token '<'"); } },
     "GitHub's answer could not be read (a sign-in page or a proxy in the way?). Will try again later."],
    ["a 503", reply(503), "GitHub answered 503 when checking for updates. Will try again later."],
    ["a 403 that is not a rate limit", reply(403, { text: "Access denied by policy" }),
     "GitHub answered 403 when checking for updates (is a firewall or a proxy blocking github.com?). Will try again later."],
  ];
  for (const [label, response, message] of cases) {
    const gh = scripted(() => response);
    const up = setup().mk({ fetchImpl: gh.fetchImpl });
    assert.equal(await up.checkOnce(), "none", label);
    assert.equal(up.state().status, "error", label);
    assert.equal(up.state().message, message, label);
    assert.equal(await up.checkOnce(), "none", label);
    assert.equal(gh.calls.length, 2, `${label}: not a rate limit, so the next check asks again`);
  }
});

test("M4: one check at launch (after 5 s) and then one an hour, not one every ten minutes", async (t) => {
  t.mock.timers.enable({ apis: ["setTimeout", "setInterval"] });
  const flush = () => new Promise((r) => setImmediate(r));
  assert.equal(CHECK_EVERY_MS, 60 * 60 * 1000);
  const gh = scripted(() => reply(404));
  const up = setup().mk({ fetchImpl: gh.fetchImpl });
  up.start();
  t.mock.timers.tick(4999); await flush();
  assert.equal(gh.calls.length, 0, "nothing before the launch check");
  t.mock.timers.tick(1); await flush();
  assert.equal(gh.calls.length, 1, "the launch check");
  t.mock.timers.tick(60 * 60 * 1000 - 5000 - 1); await flush();
  assert.equal(gh.calls.length, 1, "nothing until an hour after the start");
  t.mock.timers.tick(1); await flush();
  assert.equal(gh.calls.length, 2, "the hourly check");
  t.mock.timers.tick(60 * 60 * 1000); await flush();
  assert.equal(gh.calls.length, 3);
  up.stop();
  t.mock.timers.tick(5 * 60 * 60 * 1000); await flush();
  assert.equal(gh.calls.length, 3, "stop() ends the checks");
});

test("M4: GitHub's 'too many requests' (403, x-ratelimit-remaining 0): no request until its reset time, said in plain words, and the check button does not override it", async () => {
  let clock = Date.parse("2026-12-19T10:00:00Z");
  const reset = clock / 1000 + 30 * 60;
  let limited = true;
  const gh = scripted(() => (limited
    ? reply(403, { headers: { "x-ratelimit-limit": 60, "x-ratelimit-remaining": 0, "x-ratelimit-reset": reset }, json: { message: "API rate limit exceeded for 203.0.113.7." } })
    : reply(404)));
  const s = setup();
  const up = s.mk({ fetchImpl: gh.fetchImpl, now: () => clock });
  assert.equal(await up.checkOnce(), "limited");
  assert.equal(gh.calls.length, 1);
  assert.equal(up.state().status, "error");
  assert.equal(up.state().message,
    `GitHub is limiting update checks from this network (too many requests). MOSAIC-AML will check again after ${clockText(clock + 30 * MINUTE)}.`);
  assert.equal(up.state().retry, false);
  assert.ok(!fs.existsSync(path.join(s.stateDir, ATTEMPTS_FILE)), "not an update attempt");

  clock += 20 * MINUTE;                                                   // the hourly tick and the button, inside the wait
  const shown = s.log.states.length;
  assert.equal(await up.checkOnce(), "limited");
  assert.equal(s.log.states.length, shown, "the hourly tick is silent");
  assert.equal(await up.checkOnce({ force: true }), "limited");
  assert.equal(s.log.states.length, shown + 1, "the button gets an answer: the same sentence again");
  assert.equal(gh.calls.length, 1, "no request, whoever asks");

  clock += 9 * MINUTE;                                                    // 29 minutes: still inside
  assert.equal(await up.checkOnce({ force: true }), "limited");
  assert.equal(gh.calls.length, 1);

  clock += 2 * MINUTE;                                                    // 31 minutes: GitHub said 30
  limited = false;
  assert.equal(await up.checkOnce(), "none");
  assert.equal(gh.calls.length, 2);
  assert.equal(up.state().status, "current", "the limit is over and the state says so");
});

test("M4: how long to stay away: Retry-After (seconds or a date), the reset time, a bare 429, GitHub's secondary-limit text; never under a minute, never over two hours", async () => {
  const T0 = Date.parse("2026-12-19T10:00:00Z");
  const cases = [
    ["Retry-After: 120", reply(403, { headers: { "retry-after": 120 } }), 2 * MINUTE],
    ["Retry-After: 5 is raised to a minute", reply(429, { headers: { "retry-after": 5 } }), 1 * MINUTE],
    ["Retry-After as an HTTP date", reply(403, { headers: { "retry-after": new Date(T0 + 10 * MINUTE).toUTCString() } }), 10 * MINUTE],
    ["Retry-After wins over the reset time", reply(403, { headers: { "retry-after": 300, "x-ratelimit-remaining": 0, "x-ratelimit-reset": (T0 + 45 * MINUTE) / 1000 } }), 5 * MINUTE],
    ["the reset time", reply(403, { headers: { "x-ratelimit-remaining": 0, "x-ratelimit-reset": (T0 + 25 * MINUTE) / 1000 } }), 25 * MINUTE],
    ["a reset time that has passed is raised to a minute", reply(403, { headers: { "x-ratelimit-remaining": 0, "x-ratelimit-reset": (T0 - 5 * MINUTE) / 1000 } }), 1 * MINUTE],
    ["a reset time days away (a wrong clock) is cut to two hours", reply(403, { headers: { "x-ratelimit-remaining": 0, "x-ratelimit-reset": (T0 + 3 * 24 * 60 * MINUTE) / 1000 } }), 120 * MINUTE],
    ["Retry-After of a day is cut to two hours", reply(429, { headers: { "retry-after": 86400 } }), 120 * MINUTE],
    ["429 with no hint", reply(429), 1 * MINUTE],
    ["remaining 0 but no reset time", reply(403, { headers: { "x-ratelimit-remaining": 0 } }), 1 * MINUTE],
    ["GitHub's secondary limit, said only in the text", reply(403, { text: "You have exceeded a secondary rate limit. Please wait a few minutes before you try again." }), 1 * MINUTE],
  ];
  for (const [label, response, wantMs] of cases) {
    const gh = scripted(() => response);
    const up = setup().mk({ fetchImpl: gh.fetchImpl, now: () => T0 });
    assert.equal(await up.checkOnce(), "limited", label);
    assert.equal(up.state().message,
      `GitHub is limiting update checks from this network (too many requests). MOSAIC-AML will check again after ${clockText(T0 + wantMs)}.`, label);
  }
  // not rate limits: a firewall's 403 page, and a 403 that still has calls remaining
  for (const [label, response] of [["a proxy's 403 page", reply(403, { text: "Access denied by policy" })],
                                   ["a 403 with calls remaining", reply(403, { headers: { "x-ratelimit-remaining": 12 }, text: "Forbidden" })]]) {
    const gh = scripted(() => response);
    const up = setup().mk({ fetchImpl: gh.fetchImpl, now: () => T0 });
    assert.equal(await up.checkOnce(), "none", label);
    assert.equal(await up.checkOnce(), "none", label);
    assert.equal(gh.calls.length, 2, `${label}: no back-off`);
  }
});

test("M4: when an exchange ends nothing is left running: no watchdog timer outlives it (a leftover 10-minute timer would keep the app, and this test run, alive)", { timeout: 10000 }, async () => {
  const live = new Set(), realSet = globalThis.setTimeout, realClear = globalThis.clearTimeout;      // every timer that has been set and not yet fired or cleared
  globalThis.setTimeout = (fn, ms, ...args) => { const h = realSet((...a) => { live.delete(h); return fn(...a); }, ms, ...args); live.add(h); return h; };
  globalThis.clearTimeout = (h) => { live.delete(h); return realClear(h); };
  try {
    const none = scripted(() => reply(404));
    const up = setup().mk({ fetchImpl: none.fetchImpl });
    for (let i = 0; i < 3; i++) assert.equal(await up.checkOnce(), "none");
    assert.equal(live.size, 0, "after release checks that were answered");
    const broken = scripted(() => { throw new TypeError("fetch failed"); });
    assert.equal(await setup().mk({ fetchImpl: broken.fetchImpl }).checkOnce(), "none");
    assert.equal(live.size, 0, "after a release check that failed");
    const silent = scripted(() => new Promise(() => {}));
    assert.equal(await setup().mk({ fetchImpl: silent.fetchImpl, apiTimeoutMs: 20 }).checkOnce(), "none");
    assert.equal(live.size, 0, "after a release check that timed out");
    const child = () => { const c = new EventEmitter(); c.unref = () => {}; process.nextTick(() => c.emit("spawn")); return c; };
    const dl = githubWith(() => reply(200, { body: streamOf([BIN]) }));
    const s = setup({ spawnImpl: () => child() });
    assert.equal(await s.mk({ fetchImpl: dl.fetchImpl }).checkOnce(), "installing");
    await until(() => s.log.quit === 1);
    assert.equal(live.size, 0, "after a whole download: the release, SHA256SUMS and the installer");
    const stalled = githubWith(() => reply(200, { body: streamOf([Buffer.from("x")], { then: "silence" }) }));
    assert.equal(await setup().mk({ fetchImpl: stalled.fetchImpl, downloadStallMs: 20 }).checkOnce(), "none");
    assert.equal(live.size, 0, "after a download that stalled");
  } finally { globalThis.setTimeout = realSet; globalThis.clearTimeout = realClear; }
});

// ---- M4 over real sockets: plain fetch against local servers ---------------------------------------------------------------

const listen = (handler) => new Promise((resolve) => { const srv = http.createServer(handler); srv.listen(0, "127.0.0.1", () => resolve(srv)); });
const shut = (srv) => new Promise((resolve) => { if (srv.closeAllConnections) srv.closeAllConnections(); srv.close(() => resolve()); });

test("M4 (real sockets, plain fetch): a redirect to another host, a binary body, a 304, a rate limit, and a stalled download whose request really closes", { timeout: 30000 }, async () => {
  const INSTALLER = crypto.randomBytes(3 * 1024 * 1024 + 123);
  const SUMS = Buffer.from(`${sha256(INSTALLER).toUpperCase()} *${ASSET}\r\n`);              // what Git Bash's sha256sum writes, shouted
  const seen = [];
  let stallClosed = false, stallClosedEarly = null, mode = "ok", tag = "v0.2.0", installerPath = "/dl/inst";
  const cdn = await listen((req, res) => {                                                     // stands in for objects.githubusercontent.com
    seen.push(`cdn ${req.url}`);
    if (req.url === "/blob/inst") { res.writeHead(200, { "content-type": "application/octet-stream", "content-length": INSTALLER.length }); res.end(INSTALLER); }
    else if (req.url === "/blob/stall") {                                                  // 1 KB of a 1 MB body, then silence
      res.writeHead(200, { "content-length": 1000000 }); res.write(Buffer.alloc(1000));
      res.on("close", () => { stallClosed = true; });                                      // this response never finishes: a close is a dropped connection
      setTimeout(() => { stallClosedEarly = stallClosed; }, 100);
    }
    else { res.writeHead(404); res.end(); }
  });
  const cdnBase = `http://127.0.0.1:${cdn.address().port}`;
  const api = await listen((req, res) => {                                                     // stands in for api.github.com and github.com
    seen.push(`api ${req.url}${req.headers["if-none-match"] ? ` inm=${req.headers["if-none-match"]}` : ""}`);
    if (req.url === "/repos/SalomonisLab/MOSAIC-AML/releases/latest") {
      if (mode === "limited") { res.writeHead(429, { "retry-after": "300" }); return res.end("slow down"); }
      if (req.headers["if-none-match"] === '"r1"') { res.writeHead(304); return res.end(); }
      res.writeHead(200, { "content-type": "application/json", etag: '"r1"' });
      return res.end(JSON.stringify({ tag_name: tag, assets: [{ name: ASSET, browser_download_url: `${apiBase}${installerPath}` },
                                                              { name: "SHA256SUMS", browser_download_url: `${apiBase}/dl/sums` }] }));
    }
    if (req.url === "/dl/sums") { res.writeHead(200); return res.end(SUMS); }
    if (req.url === "/dl/inst") { res.writeHead(302, { location: `${cdnBase}/blob/inst` }); return res.end(); }
    if (req.url === "/dl/stall") { res.writeHead(302, { location: `${cdnBase}/blob/stall` }); return res.end(); }
    res.writeHead(404); res.end();
  });
  const apiBase = `http://127.0.0.1:${api.address().port}`;
  const hooks = { MOSAIC_TEST_MODE: "1", MOSAIC_UPDATE_API: apiBase };
  try {
    // the same version: the second question is answered 304 and costs nothing
    const same = setup().mk({ fetchImpl: undefined, env: hooks, currentVersion: "0.2.0" });
    assert.equal(await same.checkOnce(), "none");
    assert.equal(await same.checkOnce(), "none");
    assert.equal(same.state().status, "current");
    assert.deepEqual(seen.filter((x) => x.startsWith("api /repos")), ["api /repos/SalomonisLab/MOSAIC-AML/releases/latest", "api /repos/SalomonisLab/MOSAIC-AML/releases/latest inm=\"r1\""]);

    // a newer release: SHA256SUMS, then the installer through a redirect to the other host; the bytes arrive whole
    const got = [];
    const child = () => { const c = new EventEmitter(); c.unref = () => {}; process.nextTick(() => c.emit("spawn")); return c; };
    const s = setup({ spawnImpl: (file) => { got.push(sha256(fs.readFileSync(file))); return child(); } });
    const up = s.mk({ fetchImpl: undefined, env: hooks });
    assert.equal(await up.checkOnce(), "installing");
    assert.deepEqual(got, [sha256(INSTALLER)], "the installer that was started is byte for byte the one the server sent");
    assert.ok(seen.includes("cdn /blob/inst"), "the redirect was followed");

    // GitHub says "too many requests" (429 + Retry-After): one request, then silence
    mode = "limited";
    const lim = setup().mk({ fetchImpl: undefined, env: hooks });
    const before = seen.length;
    assert.equal(await lim.checkOnce(), "limited");
    assert.equal(await lim.checkOnce({ force: true }), "limited");
    assert.equal(seen.length, before + 1, "a single request, whatever the button does");
    mode = "ok";

    // a download that goes silent: the stall limit cancels it and the request really closes
    tag = "v0.3.0"; installerPath = "/dl/stall";
    const st = setup().mk({ fetchImpl: undefined, env: hooks, downloadStallMs: 300 });
    assert.equal(await st.checkOnce(), "none");
    assert.equal(st.state().message, "The update download stopped (no data for 1 second) and was cancelled; tap to retry.");
    assert.equal(stallClosedEarly, false, "the server did not close it: only the updater's abort can");
    await until(() => stallClosed, 5000);
  } finally {
    await shut(api); await shut(cdn);
  }
});

test("M4 (real sockets, plain fetch): an installer that starts to arrive late is not a stall, because the stall limit counts from the first byte", { timeout: 30000 }, async () => {
  const INSTALLER = crypto.randomBytes(200 * 1024);
  const SUMS = Buffer.from(`${sha256(INSTALLER)}  ${ASSET}\n`);
  const srv = await listen((req, res) => {
    if (req.url === "/repos/SalomonisLab/MOSAIC-AML/releases/latest") {
      res.writeHead(200, { "content-type": "application/json" });
      return res.end(JSON.stringify({ tag_name: "v0.2.0", assets: [{ name: ASSET, browser_download_url: `${base}/dl/inst` },
                                                                  { name: "SHA256SUMS", browser_download_url: `${base}/dl/sums` }] }));
    }
    if (req.url === "/dl/sums") { res.writeHead(200); return res.end(SUMS); }
    if (req.url === "/dl/inst") {                                                           // a proxy that scans the whole file before it lets any of it through: nothing at all for 700 ms
      return void setTimeout(() => { res.writeHead(200, { "content-length": INSTALLER.length }); res.end(INSTALLER); }, 700);
    }
    res.writeHead(404); res.end();
  });
  const base = `http://127.0.0.1:${srv.address().port}`;
  const hooks = { MOSAIC_TEST_MODE: "1", MOSAIC_UPDATE_API: base };
  try {
    const got = [];
    const child = () => { const c = new EventEmitter(); c.unref = () => {}; process.nextTick(() => c.emit("spawn")); return c; };
    const s = setup({ spawnImpl: (file) => { got.push(sha256(fs.readFileSync(file))); return child(); } });
    const patient = s.mk({ fetchImpl: undefined, env: hooks, downloadStallMs: 200, downloadFirstByteMs: 20000 });
    assert.equal(await patient.checkOnce(), "installing");
    assert.deepEqual(got, [sha256(INSTALLER)], "the installer that arrived after the silence is checked and started");

    // the same server with a first-byte allowance as short as the stall limit (what the stall timer used to do from the start of the request)
    const strict = setup().mk({ fetchImpl: undefined, env: hooks, downloadStallMs: 200, downloadFirstByteMs: 200 });
    assert.equal(await strict.checkOnce(), "none");
    assert.match(strict.state().message, /^The update download stopped \(no data for 1 second\)/);
  } finally {
    await shut(srv);
  }
});
