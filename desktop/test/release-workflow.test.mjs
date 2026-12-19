// Runs the REAL "Work out the version" step of .github/workflows/desktop-release.yml (its `run:` text, extracted from
// the YAML) under bash, in a throwaway git repository with a stand-in for `gh`, and checks what it decides:
//   - a push to main releases only when the push changed desktop/, pipeline/, labels/ or the workflow itself
//   - a manual run from any other ref never releases
// Set WORKFLOW_FILE to test another copy of the workflow (used to show the old one fails these).
import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const WORKFLOW = process.env.WORKFLOW_FILE || path.join(HERE, "..", "..", ".github", "workflows", "desktop-release.yml");

function findBash() {
  const cands = [process.env.MOSAIC_TEST_BASH,
    ...(process.platform === "win32" ? ["C:\\Program Files\\Git\\bin\\bash.exe", "C:\\Program Files (x86)\\Git\\bin\\bash.exe"] : ["/bin/bash", "/usr/bin/bash"])]
    .filter(Boolean);
  return cands.find((c) => fs.existsSync(c)) || null;
}
const BASH = findBash();
const GIT_OK = spawnSync("git", ["--version"]).status === 0;
const SKIP = (!BASH || !GIT_OK) && !process.env.CI ? "needs git and a POSIX bash (Git Bash on Windows)" : false;

function versionScript(yamlText) {
  const lines = yamlText.replace(/\r\n/g, "\n").split("\n");
  const i = lines.findIndex((l) => /^\s*- id: v\s*$/.test(l));
  assert.ok(i >= 0, "the workflow has no step with id: v");
  const r = lines.findIndex((l, k) => k > i && /^\s*run: \|\s*$/.test(l));
  assert.ok(r > i, "the version step has no run: block");
  const base = lines[r].match(/^\s*/)[0].length;
  const body = [];
  for (let k = r + 1; k < lines.length; k++) {
    if (lines[k].trim() === "") { body.push(""); continue; }
    if (lines[k].match(/^\s*/)[0].length <= base) break;
    body.push(lines[k]);
  }
  const indent = body.find((l) => l.trim()).match(/^\s*/)[0].length;
  return body.map((l) => l.slice(indent)).join("\n").trimEnd() + "\n";
}

const SCRIPT = versionScript(fs.readFileSync(WORKFLOW, "utf8"));

test("the version step uses its env, not inline ${{ }} expressions (no script injection through inputs)", () => {
  assert.ok(!SCRIPT.includes("${{"), "a ${{ }} expression inside the script text");
});

function git(cwd, ...args) {
  const r = spawnSync("git", ["-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "core.autocrlf=false", ...args], { cwd, encoding: "utf8" });
  assert.equal(r.status, 0, `git ${args.join(" ")}: ${r.stderr}`);
  return r.stdout.trim();
}

function makeRepo() {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), "rw-repo-"));
  git(dir, "init", "-q", "-b", "main");
  const put = (f, text) => { fs.mkdirSync(path.dirname(path.join(dir, f)), { recursive: true }); fs.writeFileSync(path.join(dir, f), text); };
  const commits = {};
  const commit = (name, files) => {
    for (const [f, t] of Object.entries(files)) put(f, t);
    git(dir, "add", "-A"); git(dir, "commit", "-q", "-m", name);
    commits[name] = git(dir, "rev-parse", "HEAD");
  };
  commit("root", { "desktop/package.json": '{"name":"x","version":"0.2.0"}\n', "README.md": "r\n", "docs/a.md": "a\n", "pipeline/x.py": "x\n",
                   "deliverables/d.json": "{}\n", "labels/l.tsv": "l\n", ".github/workflows/desktop-release.yml": "w\n", ".github/workflows/other.yml": "o\n" });
  commit("docs", { "docs/a.md": "a2\n" });
  commit("deliverables", { "deliverables/d.json": '{"a":1}\n' });
  commit("other-workflow", { ".github/workflows/other.yml": "o2\n" });
  commit("desktop", { "desktop/src/app.js": "1\n" });
  commit("pipeline", { "pipeline/x.py": "x2\n" });
  commit("labels", { "labels/l.tsv": "l2\n" });
  commit("workflow", { ".github/workflows/desktop-release.yml": "w2\n" });
  commit("docs2", { "docs/a.md": "a3\n", "README.md": "r2\n" });
  commit("deliverables2", { "deliverables/d.json": '{"a":2}\n' });
  return { dir, commits };
}

const stubDir = fs.mkdtempSync(path.join(os.tmpdir(), "rw-bin-"));
fs.writeFileSync(path.join(stubDir, "gh"), `#!/bin/sh
# stand-in for the GitHub CLI: FAKE_LATEST is the latest release (none if empty), FAKE_EXISTING lists other existing tags
case "$*" in
  *"--json tagName"*) [ -n "$FAKE_LATEST" ] && echo "v$FAKE_LATEST" && exit 0; exit 1 ;;
  *) for t in $FAKE_EXISTING $FAKE_LATEST; do [ "$3" = "v$t" ] && exit 0; done; exit 1 ;;
esac
`, { mode: 0o755 });

const REPO = SKIP ? null : makeRepo();
after(() => { fs.rmSync(stubDir, { recursive: true, force: true }); if (REPO) fs.rmSync(REPO.dir, { recursive: true, force: true }); });

function decide({ event = "push", ref = "refs/heads/main", before, sha, input = "", latest = "", existing = "" }) {
  const out = path.join(REPO.dir, `out-${Math.random().toString(36).slice(2)}`);
  fs.writeFileSync(out, "");
  const scriptFile = path.join(os.tmpdir(), `rw-script-${process.pid}-${Math.random().toString(36).slice(2)}.sh`);
  fs.writeFileSync(scriptFile, SCRIPT);
  const sep = process.platform === "win32" ? ";" : ":";
  const r = spawnSync(BASH, ["-e", scriptFile], { cwd: REPO.dir, encoding: "utf8", env: {
    ...process.env, PATH: `${stubDir}${sep}${process.env.PATH}`, GITHUB_OUTPUT: out, GITHUB_EVENT_NAME: event, GITHUB_REF: ref,
    GITHUB_SHA: sha || REPO.commits.deliverables2, GITHUB_REPOSITORY: "o/r", GH_TOKEN: "x", INPUT: input, BEFORE: before ?? "",
    FAKE_LATEST: latest, FAKE_EXISTING: existing } });
  const outputs = Object.fromEntries(fs.readFileSync(out, "utf8").split(/\r?\n/).filter(Boolean).map((l) => l.split(/=(.*)/s).slice(0, 2)));
  fs.rmSync(scriptFile, { force: true });
  return { status: r.status, outputs, log: `${r.stdout}\n${r.stderr}` };
}

const c = REPO ? REPO.commits : {};
const ZERO = "0".repeat(40);
const opts = { skip: SKIP };

test("a push to main that only changed docs does not release", opts, () => {
  const r = decide({ before: c.root, sha: c.docs, latest: "0.2.0" });
  assert.equal(r.status, 0, r.log);
  assert.equal(r.outputs.release, "false", r.log);
});

test("a push to main that only changed deliverables/ builds but does not release", opts, () => {
  const r = decide({ before: c.docs, sha: c.deliverables, latest: "0.2.0" });
  assert.equal(r.status, 0, r.log);
  assert.equal(r.outputs.release, "false", r.log);
  assert.match(r.log, /building and testing, not releasing/);
});

test("a push that only changed another workflow file does not release", opts, () => {
  const r = decide({ before: c.deliverables, sha: c["other-workflow"], latest: "0.2.0" });
  assert.equal(r.outputs.release, "false", r.log);
});

test("a push to main that changed desktop/, pipeline/, labels/ or the workflow itself releases the next patch", opts, () => {
  for (const [before, name] of [["other-workflow", "desktop"], ["desktop", "pipeline"], ["pipeline", "labels"], ["labels", "workflow"]]) {
    const r = decide({ before: c[before], sha: c[name], latest: "0.2.0" });
    assert.equal(r.status, 0, `${name}: ${r.log}`);
    assert.equal(r.outputs.release, "true", `${name}: ${r.log}`);
    assert.equal(r.outputs.version, "0.2.1", name);
  }
});

test("package.json newer than the latest release is released as it is; no release yet releases package.json's version", opts, () => {
  assert.equal(decide({ before: c["other-workflow"], sha: c.desktop, latest: "0.1.9" }).outputs.version, "0.2.0");
  assert.equal(decide({ before: c["other-workflow"], sha: c.desktop, latest: "" }).outputs.version, "0.2.0");
});

test("a push of several commits releases if ANY of them changed the app, even when the last one is docs-only", opts, () => {
  const r = decide({ before: c["other-workflow"], sha: c.deliverables2, latest: "0.2.0" });   // desktop, pipeline, labels, workflow, docs, deliverables
  assert.equal(r.outputs.release, "true", r.log);
  const docsOnly = decide({ before: c.workflow, sha: c.deliverables2, latest: "0.2.0" });      // docs2 + deliverables2 only
  assert.equal(docsOnly.outputs.release, "false", docsOnly.log);
});

test("a new branch (all-zero previous tip) is judged by the pushed commit alone", opts, () => {
  assert.equal(decide({ before: ZERO, sha: c.docs, latest: "0.2.0" }).outputs.release, "false");
  assert.equal(decide({ before: ZERO, sha: c.desktop, latest: "0.2.0" }).outputs.release, "true");
  const first = decide({ before: ZERO, sha: c.root, latest: "" });                              // the very first push: every file is new
  assert.equal(first.status, 0, first.log);
  assert.equal(first.outputs.release, "true");
  assert.equal(first.outputs.version, "0.2.0");
});

test("a previous tip that is not in the history (force push) does not crash and is judged by the pushed commit", opts, () => {
  const r = decide({ before: "1234567890abcdef1234567890abcdef12345678", sha: c.docs, latest: "0.2.0" });
  assert.equal(r.status, 0, r.log);
  assert.equal(r.outputs.release, "false");
  assert.equal(decide({ before: "1234567890abcdef1234567890abcdef12345678", sha: c.pipeline, latest: "0.2.0" }).outputs.release, "true");
});

test("a manual run with a version releases from main, and is checked against the latest release", opts, () => {
  const ok = decide({ event: "workflow_dispatch", before: "", input: "0.3.0", latest: "0.2.0" });
  assert.equal(ok.status, 0, ok.log);
  assert.equal(ok.outputs.release, "true");
  assert.equal(ok.outputs.version, "0.3.0");
  assert.notEqual(decide({ event: "workflow_dispatch", input: "0.1.0", latest: "0.2.0" }).status, 0, "an older version is refused");
  assert.notEqual(decide({ event: "workflow_dispatch", input: "0.2.0", latest: "0.2.0" }).status, 0, "an existing release is refused");
  assert.notEqual(decide({ event: "workflow_dispatch", input: "banana" }).status, 0);
});

test("a manual run with a version from any other ref only builds: it never releases", opts, () => {
  for (const ref of ["refs/heads/feature/x", "refs/heads/exp/nn-foundation-bakeoff", "refs/tags/v9.9.9", "refs/pull/14/merge"]) {
    const r = decide({ event: "workflow_dispatch", ref, input: "9.9.9", latest: "0.2.0" });
    assert.equal(r.status, 0, `${ref}: ${r.log}`);
    assert.equal(r.outputs.release, "false", `${ref}: ${r.log}`);
    assert.equal(r.outputs.version, "0.2.0", "builds the package.json version");
    assert.match(r.log, /::warning::.*no release/);
  }
});

test("a manual run without a version, a pull request, and a push to another branch never release", opts, () => {
  assert.equal(decide({ event: "workflow_dispatch", latest: "0.2.0" }).outputs.release, "false");
  assert.equal(decide({ event: "pull_request", ref: "refs/pull/14/merge", sha: c.desktop, before: "", latest: "0.2.0" }).outputs.release, "false");
  assert.equal(decide({ event: "push", ref: "refs/heads/exp/x", before: c["other-workflow"], sha: c.desktop, latest: "0.2.0" }).outputs.release, "false");
});

test("the release job itself also refuses anything that is not main", () => {
  const text = fs.readFileSync(WORKFLOW, "utf8").replace(/\r\n/g, "\n");
  const release = text.slice(text.indexOf("\n  release:"));
  assert.match(release, /if: needs\.version\.outputs\.release == 'true' && github\.ref == 'refs\/heads\/main'/);
});
