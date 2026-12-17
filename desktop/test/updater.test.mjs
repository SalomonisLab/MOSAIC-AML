import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { createRequire } from "node:module";
const require = createRequire(import.meta.url);
const { createUpdater, newer, expectedSum, sha256, ASSET } = require("../electron/updater.js");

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

function fakeGitHub(release, files) {
  const calls = [];
  const fetchImpl = async (url, opts) => {
    calls.push(url);
    if (url.includes("/releases/latest")) {
      if (!release) return { status: 404, ok: false, headers: { get: () => null } };
      return { status: 200, ok: true, headers: { get: () => '"etag1"' }, json: async () => release };
    }
    const body = files[url];
    return body ? { status: 200, ok: true, arrayBuffer: async () => body } : { status: 404, ok: false };
  };
  return { fetchImpl, calls };
}

function rel(tag, installer, sums) {
  return { tag_name: tag, assets: [{ name: ASSET, browser_download_url: "u/inst" }, { name: "SHA256SUMS", browser_download_url: "u/sums" }] };
}

test("installs a newer release only when its checksum AND signature match", async () => {
  const bin = Buffer.from("installer bytes");
  const good = Buffer.from(`${sha256(bin)}  ${ASSET}\n`);
  for (const [sums, sigOk, expect] of [
    [good, true, "installing"],
    [good, false, "unsigned"],
    [Buffer.from(`${"0".repeat(64)}  ${ASSET}\n`), true, "none"],
  ]) {
    const { fetchImpl, calls } = fakeGitHub(rel("v0.2.0"), { "u/inst": bin, "u/sums": sums });
    let spawned = null, quit = false, last = null;
    const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "mu-"));
    const up = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => false, quit: () => { quit = true; },
      notify: (s) => { last = s; }, fetchImpl, tmpdir: tmp,
      spawnImpl: (file, args) => { spawned = { file, args }; return { unref() {} }; },
      verifySignatureImpl: () => sigOk });
    assert.equal(await up.checkOnce(), expect);
    if (expect === "installing") {
      assert.deepEqual(spawned.args, ["/S", "--updated", "--force-run"]);
      assert.equal(fs.readFileSync(spawned.file, "utf8"), "installer bytes");
    } else if (expect === "unsigned") {
      assert.equal(spawned, null);
      assert.equal(last.status, "available");
      assert.match(last.message, /unsigned/i);
      // Round 5 H1: temp directory cleaned up AND second checkOnce MUST NOT re-download the installer!
      assert.equal(fs.readdirSync(tmp).length, 0);
      const nCallsBefore = calls.filter((u) => u === "u/inst").length;
      assert.equal(await up.checkOnce(), "unsigned");
      assert.equal(calls.filter((u) => u === "u/inst").length, nCallsBefore);
    } else {
      assert.equal(spawned, null); assert.match(last.message, /checksum/);
    }
  }
});

test("waits while an analysis is running, and never installs in development builds", async () => {
  const { fetchImpl, calls } = fakeGitHub(rel("v0.2.0"), {});
  const busy = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => true, quit() {}, fetchImpl });
  assert.equal(await busy.checkOnce(), "busy");
  assert.equal(busy.state().status, "waiting");
  const dev = createUpdater({ currentVersion: "0.1.0", isPackaged: false, isBusy: () => false, quit() {}, fetchImpl });
  assert.equal(await dev.checkOnce(), "dev");
  assert.ok(!calls.some((u) => u.startsWith("u/")), "nothing downloaded");
});

test("no release yet or same version: nothing happens", async () => {
  for (const r of [null, rel("v0.1.0")]) {
    const { fetchImpl } = fakeGitHub(r, {});
    const up = createUpdater({ currentVersion: "0.1.0", isPackaged: true, isBusy: () => false, quit() { throw new Error("quit"); }, fetchImpl });
    assert.equal(await up.checkOnce(), "none");
    assert.equal(up.state().status, "current");
  }
});

test("Round 7 H6: re-checks isBusy() AFTER download/signature to close TOCTOU race", async () => {
  const bin = Buffer.from("installer bytes");
  const good = Buffer.from(`${sha256(bin)}  ${ASSET}\n`);
  let busyNow = false;
  const { fetchImpl } = fakeGitHub(rel("v0.2.0"), { "u/inst": bin, "u/sums": good });
  let spawned = false, quitCalled = false;
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "mu-toctou-"));
  const up = createUpdater({
    currentVersion: "0.1.0",
    isPackaged: true,
    isBusy: () => busyNow,
    quit: () => { quitCalled = true; },
    fetchImpl,
    tmpdir: tmp,
    spawnImpl: () => { spawned = true; return { unref() {} }; },
    verifySignatureImpl: async () => {
      // Simulate user starting a patient analysis while update was downloading/verifying
      busyNow = true;
      return true;
    },
  });
  assert.equal(await up.checkOnce(), "busy");
  assert.equal(spawned, false);
  assert.equal(quitCalled, false);
  assert.equal(up.state().status, "waiting");
  assert.equal(fs.readdirSync(tmp).length, 0);
});
