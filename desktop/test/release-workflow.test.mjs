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
    assert.equal(r.outputs.version, "0.2.1", "builds the version a release made now would carry");
    assert.match(r.log, /::warning::.*no release/);
  }
});

// The upgrade test's updated app is started by the installer, does not get the test's MOSAIC_NO_AUTOUPDATE, and checks for an update five
// seconds after it starts: a build older than the latest release would download that release and install it over itself mid-test.
test("a build that is not released carries a version newer than the latest release (so the updated app has nothing to update to)", opts, () => {
  const builds = [{ event: "pull_request", ref: "refs/pull/18/merge", sha: c.desktop, before: "" },
                  { event: "push", ref: "refs/heads/feat/x", before: c["other-workflow"], sha: c.desktop },
                  { event: "workflow_dispatch", ref: "refs/heads/feat/x" },
                  { event: "push", ref: "refs/heads/main", before: c.root, sha: c.docs }];               // main, but nothing that ships changed
  for (const b of builds) {
    const r = decide({ ...b, latest: "0.2.3" });
    assert.equal(r.status, 0, r.log);
    assert.equal(r.outputs.release, "false", JSON.stringify(b));
    assert.equal(r.outputs.version, "0.2.4", `${JSON.stringify(b)}: the next patch over the latest release (package.json says 0.2.0)`);
  }
  assert.equal(decide({ event: "pull_request", ref: "refs/pull/2/merge", sha: c.desktop, before: "", latest: "0.1.9" }).outputs.version, "0.2.0", "package.json when it is newer");
  assert.equal(decide({ event: "pull_request", ref: "refs/pull/2/merge", sha: c.desktop, before: "", latest: "" }).outputs.version, "0.2.0", "package.json when there is no release");
  // and it is the very version a release of the same commit would carry
  assert.equal(decide({ before: c["other-workflow"], sha: c.desktop, latest: "0.2.3" }).outputs.version, "0.2.4");
});

test("the upgrade test refuses a build older than the latest release, and says why", () => {
  const ps = fs.readFileSync(path.join(HERE, "..", "scripts", "smoke-upgrade.ps1"), "utf8").replace(/\r\n/g, "\n");
  assert.match(ps, /\$olderThanLatest = \(\[version\]\$Version\) -lt \(\[version\]/);
  assert.match(ps, /if \(\$olderThanLatest\) \{ throw "this build is version \$Version, older than the latest release/);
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

// ---- the YAML itself is the release gate: these checks keep it from being weakened without a test noticing ------------------
const TEXT = fs.readFileSync(WORKFLOW, "utf8").replace(/\r\n/g, "\n");

function jobBlocks(text) {
  const start = text.indexOf("\njobs:\n");
  assert.ok(start >= 0, "the workflow has no jobs: block");
  const parts = text.slice(start + "\njobs:\n".length).split(/\n(?=  [A-Za-z0-9_-]+:\n)/);   // a job starts at two-space indent
  return Object.fromEntries(parts.map((p) => [p.match(/^\s*([A-Za-z0-9_-]+):/)[1], p]));
}

function stepsOf(jobText) {
  const groups = [];
  for (const l of jobText.split("\n")) {
    if (/^      - /.test(l)) groups.push([l]); else if (groups.length) groups[groups.length - 1].push(l);
  }
  return groups.map((g) => {
    const t = g.join("\n");
    const name = (t.match(/^\s*(?:- )?name:\s*(.+)$/m) || [])[1];
    const uses = (t.match(/^\s*(?:- )?uses:\s*(\S+)/m) || [])[1];
    return { text: t, name: name ? name.trim() : null, uses: uses || null };
  });
}

const JOBS = jobBlocks(TEXT);

test("the workflow is read-only except for the release job, and no step may fail silently", () => {
  assert.match(TEXT, /^permissions:\n  contents: read\n/m, "the top-level permissions must be contents: read");
  const releaseAt = TEXT.indexOf("\n  release:\n");
  assert.ok(releaseAt > 0, "no release job");
  const writes = [...TEXT.matchAll(/contents:\s*write/g)].map((m) => m.index);
  assert.ok(writes.length >= 1 && writes.every((i) => i > releaseAt), "contents: write is allowed in the release job only");
  assert.ok(!/^    permissions:/m.test(JOBS.version) && !/^    permissions:/m.test(JOBS.build), "the version and build jobs take no permissions of their own");
  assert.ok(!/continue-on-error/.test(TEXT), "continue-on-error would let a failed check pass");
});

test("every action is pinned to a full commit SHA", () => {
  const uses = [...TEXT.matchAll(/^\s*(?:- )?uses:\s*(\S+)/gm)].map((m) => m[1]);
  assert.ok(uses.length >= 5, "expected the checkout, python, node, upload and download actions");
  for (const u of uses) assert.match(u, /^[\w.-]+\/[\w.-]+@[0-9a-f]{40}$/, `${u} is not pinned to a 40-character commit SHA`);
});

test("the build job tests, installs, smoke-tests, uninstalls and upgrade-tests before it makes the checksum file and the artifact", () => {
  const steps = stepsOf(JOBS.build);
  const want = [
    ["the tests", (s) => s.name && s.name.startsWith("Tests")],
    ["the installer build", (s) => s.name && s.name.startsWith("Build the installer")],
    ["the win-unpacked smoke test", (s) => s.name && s.name.startsWith("Smoke-test the packaged app")],
    ["the silent install", (s) => s.name && s.name.startsWith("Install the installer silently")],
    ["the installed-app smoke test", (s) => s.name && s.name.startsWith("Smoke-test the INSTALLED app")],
    ["the uninstall", (s) => s.name === "Uninstall"],
    ["the upgrade test", (s) => s.name && s.name.startsWith("Upgrade test")],
    ["the upgraded-app smoke test", (s) => s.name && s.name.startsWith("Smoke-test the UPGRADED app")],
    ["the uninstall of the upgraded app", (s) => s.name && s.name.startsWith("Uninstall the upgraded app")],
    ["the checksum file", (s) => s.name === "SHA256SUMS"],
    ["the artifact upload", (s) => s.uses && s.uses.startsWith("actions/upload-artifact@")],
  ];
  let last = -1;
  for (const [label, match] of want) {
    const i = steps.findIndex(match);
    assert.ok(i >= 0, `the build job has no step for ${label}`);
    assert.ok(i > last, `${label} must come after the step before it`);
    last = i;
  }
});

test("the upgrade test runs the script on THIS build's installer, and the smoke test of the upgraded app follows it", () => {
  const steps = stepsOf(JOBS.build);
  const up = steps.find((s) => s.name && s.name.startsWith("Upgrade test"));
  assert.match(up.text, /id: upgrade\b/);
  assert.match(up.text, /shell: pwsh/);
  assert.match(up.text, /\.\/scripts\/smoke-upgrade\.ps1 -NewInstaller release\/MOSAIC-AML-Setup-x64\.exe -Version \$env:APP_VERSION -Repo \$env:GITHUB_REPOSITORY/);
  assert.match(up.text, /APP_VERSION: \$\{\{ needs\.version\.outputs\.version \}\}/);
  assert.ok(!/\bif:/.test(up.text), "the upgrade test itself is never skipped by the workflow; the script skips itself when there is no earlier release");
  const smoke = steps.find((s) => s.name && s.name.startsWith("Smoke-test the UPGRADED app"));
  assert.match(smoke.text, /if: steps\.upgrade\.outputs\.tested == 'true'/);
  assert.match(smoke.text, /smoke-packaged\.sh" "\$UPGRADED_DIR"/);
  const un = steps.find((s) => s.name && s.name.startsWith("Uninstall the upgraded app"));
  assert.match(un.text, /steps\.upgrade\.outputs\.tested == 'true'/);
  assert.ok(fs.existsSync(path.join(HERE, "..", "scripts", "smoke-upgrade.ps1")), "desktop/scripts/smoke-upgrade.ps1 is missing");
});

test("the checksum file is made from the installer that was tested, and the release job verifies it before it publishes the two fixed assets", () => {
  const sums = stepsOf(JOBS.build).find((s) => s.name === "SHA256SUMS");
  assert.match(sums.text, /working-directory: desktop\/release/);
  assert.match(sums.text, /sha256sum MOSAIC-AML-Setup-x64\.exe > SHA256SUMS/);
  const rel = JOBS.release;
  assert.match(rel, /needs: \[version, build\]/);
  const check = rel.indexOf("sha256sum -c SHA256SUMS");
  const create = rel.indexOf("gh release create");
  assert.ok(check >= 0 && create > check, "the release job must check the checksum before it creates the release");
  assert.match(rel, /gh release create "v\$V" MOSAIC-AML-Setup-x64\.exe SHA256SUMS /);
  assert.match(rel, /name: installer\b/, "the release job must download the artifact the build job uploaded");
});

// ---- smoke-upgrade.ps1: it installs into the real per-user folders, so it may only run on a CI runner ------------------------
const UPGRADE_SCRIPT = process.env.UPGRADE_SCRIPT_FILE || path.join(HERE, "..", "scripts", "smoke-upgrade.ps1");   // UPGRADE_SCRIPT_FILE: test another copy

function findPowerShell() {
  for (const exe of process.platform === "win32" ? ["pwsh", "powershell"] : ["pwsh"]) {
    const r = spawnSync(exe, ["-NoProfile", "-NonInteractive", "-Command", "$PSVersionTable.PSVersion.Major"], { encoding: "utf8" });
    if (r.status === 0) return exe;
  }
  return null;
}
const PS = findPowerShell();
const PS_SKIP = !PS && !process.env.CI ? "needs PowerShell (powershell.exe on Windows, or pwsh)" : false;

test("smoke-upgrade.ps1 checks that it is on a CI runner before it does anything else", () => {
  const text = fs.readFileSync(UPGRADE_SCRIPT, "utf8");
  const guard = text.indexOf('if ($env:GITHUB_ACTIONS -ne "true")');
  assert.ok(guard > 0, "the GITHUB_ACTIONS guard is missing");
  for (const side of ['Invoke-Native "gh"', "Start-Process", "$env:LOCALAPPDATA", "$env:APPDATA", "Stop-Process", "New-Item"]) {
    const at = text.indexOf(side);
    assert.ok(at < 0 || at > guard || /^function /m.test(text.slice(text.lastIndexOf("\n", at) + 1, at + 9)),
      `${side} appears before the CI-runner guard`);
  }
});

test("smoke-upgrade.ps1 parses, and refuses to run outside GitHub Actions", { skip: PS_SKIP }, () => {
  assert.ok(PS, "PowerShell is required to test the upgrade script in CI");
  const quoted = UPGRADE_SCRIPT.replace(/'/g, "''");
  const parse = spawnSync(PS, ["-NoProfile", "-NonInteractive", "-Command",
    `$e = $null; $t = $null; [void][System.Management.Automation.Language.Parser]::ParseFile('${quoted}', [ref]$t, [ref]$e); if ($e.Count) { $e | ForEach-Object { $_.Message }; exit 1 }`],
  { encoding: "utf8" });
  assert.equal(parse.status, 0, `parse errors: ${parse.stdout}${parse.stderr}`);

  // If the guard were ever lost, the script must still find nothing to install: its folders are redirected into a temp
  // folder and the only `gh` it can find fails. The test never touches the real install folder or the real %APPDATA%.
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "rw-ps-"));
  try {
    const bin = path.join(root, "bin");
    fs.mkdirSync(bin);
    fs.writeFileSync(path.join(bin, "gh"), "#!/bin/sh\necho 'fake gh: not available in this test' >&2\nexit 1\n", { mode: 0o755 });
    fs.writeFileSync(path.join(bin, "gh.cmd"), "@echo fake gh: not available in this test 1>&2\r\n@exit /b 1\r\n");
    const env = {};
    for (const [k, v] of Object.entries(process.env)) if (!/^(path|github_actions|github_output|localappdata|appdata)$/i.test(k)) env[k] = v;
    env.PATH = `${bin}${process.platform === "win32" ? ";" : ":"}${process.env.PATH || process.env.Path || ""}`;
    env.LOCALAPPDATA = path.join(root, "local");
    env.APPDATA = path.join(root, "roaming");
    const r = spawnSync(PS, ["-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-File", UPGRADE_SCRIPT,
      "-NewInstaller", path.join(root, "none.exe"), "-Version", "0.0.0", "-Repo", "o/r", "-Work", path.join(root, "work")],
    { encoding: "utf8", env });
    assert.notEqual(r.status, 0, "the script must fail when it is not on a CI runner");
    // PowerShell 7 draws an error in colour and wraps it at the console width with a "|" gutter: read the plain words
    const plain = `${r.stdout}${r.stderr}`.replace(/\x1B\[[0-9;]*[A-Za-z]/g, "").replace(/\|/g, " ").replace(/\s+/g, " ");
    assert.match(plain, /only runs on a CI runner/);
    // (PowerShell itself makes folders under %LOCALAPPDATA%/%APPDATA% for its own caches; the script's are Programs\\MOSAIC-AML, MOSAIC-AML and the work folder)
    assert.ok(!fs.existsSync(path.join(root, "local", "Programs")) && !fs.existsSync(path.join(root, "roaming", "MOSAIC-AML")) && !fs.existsSync(path.join(root, "work")),
      "the script created its folders before it refused");
  } finally { fs.rmSync(root, { recursive: true, force: true }); }
});

// ---- the names and checks that installed apps and the release depend on: lines that no other test would miss -----------------
const DESKTOP_DIR = path.join(HERE, "..");
const UPDATER_JS = fs.readFileSync(path.join(DESKTOP_DIR, "electron", "updater.js"), "utf8");
const PACKAGE_JSON = JSON.parse(fs.readFileSync(path.join(DESKTOP_DIR, "package.json"), "utf8"));
const UPGRADE_TEXT = fs.readFileSync(UPGRADE_SCRIPT, "utf8").replace(/\r\n/g, "\n");

test("the installer's file name is one name in the updater, the build configuration, the workflow and the upgrade script, and it is the name installed apps already ask for", () => {
  const NAME = "MOSAIC-AML-Setup-x64.exe";          // v0.1.x apps ask GitHub for exactly this asset: a rename strands every installed copy
  assert.equal((UPDATER_JS.match(/^const ASSET = "([^"]+)";/m) || [])[1], NAME, "electron/updater.js ASSET");
  const artifactName = PACKAGE_JSON.build && PACKAGE_JSON.build.artifactName;
  assert.ok(artifactName, "package.json has no build.artifactName");
  assert.equal(String(artifactName).replace("${ext}", "exe"), NAME, "package.json build.artifactName");
  const inWorkflow = [...TEXT.matchAll(/MOSAIC-AML-Setup-\S*/g)].map((m) => m[0]);
  assert.ok(inWorkflow.length >= 5, `expected the install, upgrade, checksum, artifact and release steps to name the installer, found ${inWorkflow.length}`);
  for (const s of inWorkflow) assert.match(s, /^MOSAIC-AML-Setup-x64\.exe/, `the workflow names the installer ${s}`);
  const inScript = [...UPGRADE_TEXT.matchAll(/MOSAIC-AML-Setup-\S*/g)].map((m) => m[0]);
  assert.ok(inScript.length >= 4, `expected smoke-upgrade.ps1 to name the installer at least four times, found ${inScript.length}`);
  for (const s of inScript) assert.match(s, /^MOSAIC-AML-Setup-x64\\?\.exe/, `smoke-upgrade.ps1 names the installer ${s}`);
});

test("a release is public by default: a draft only when the manual run asks for one", () => {
  assert.match(TEXT, /workflow_dispatch:[\s\S]*?draft:\n\s+description:[^\n]*\n\s+type: boolean\n\s+default: false\n/, "the draft input must be a boolean that defaults to false");
  assert.match(JOBS.release, /DRAFT: \$\{\{ inputs\.draft && '--draft' \|\| '' \}\}/, "DRAFT must be --draft only when inputs.draft is true");
  const create = JOBS.release.slice(JOBS.release.indexOf("gh release create"));
  assert.match(create.split("\n--notes")[0].split("--notes")[0], /\$DRAFT\b/, "gh release create must pass $DRAFT, and nothing else may make a release a draft");
  assert.ok(!/--draft/.test(create.replace(/DRAFT: [^\n]*/, "")), "gh release create must not hard-code --draft");
});

// The upgrade script is the only thing that proves an installed copy can update in place. Its checks are plain text in a script
// that only runs on a CI runner, so each of them is pinned here: delete one and a broken update could pass.
test("smoke-upgrade.ps1 keeps every check that makes it a gate", () => {
  const must = [
    ["it runs THIS build's installer exactly as the updater does", /\$newInstaller -ArgumentList @\("\/S", "--updated", "--force-run"\)/],
    ["the previous release is installed silently, into a folder it names", /\$oldInstaller -ArgumentList @\("\/S", "\/D=\$installDir"\)/],
    ["the previous release must carry both assets", /if \(\$assets -notcontains \$need\) \{ throw "the latest release \$\(\$prev\.tagName\) has no \$need/],
    ["an outage or a bad token is an error, not 'no earlier release'", /throw "could not read the latest release of \$\{Repo\}/],
    ["only 'no release' skips the test", /\$gh\.Text -match "release not found\|no releases found\|HTTP 404"/],
    ["the previous installer must match its own SHA256SUMS", /throw "the \$\(\$prev\.tagName\) installer does not match its own SHA256SUMS"/],
    ["the new installer must exit 0", /if \(\$inst\.ExitCode -ne 0\) \{ throw "the new installer exited with code/],
    ["the installed version must be the version this build carries", /if \(-not \(Test-IsVersion \$newVersion \$Version\)\) \{ throw "after the update the app is version/],
    ["the bundled Python and the engine must be on disk", /resources\\python\\python\.exe", "resources\\mosaic\\pipeline\\ingest_patient\.py"/],
    ["the user's data must be byte for byte unchanged", /if \(\$dataBefore -ne \(Get-TreeFingerprint \$canary\)\) \{ throw "the update changed the user's data/],
    ["the installer must start the app again", /if \(\$running\.Count -eq 0\) \{ throw "the app did not start again after the update \(--force-run\)" \}/],
    ["and the app must stay up", /if \(\$running\.Count -eq 0\) \{ throw "the app that started after the update exited again within 6 seconds" \}/],
    ["the app must stop so the smoke test and the uninstall can follow", /throw "the app would not stop/],
    ["the apps under test do not run their own updater", /\$env:MOSAIC_NO_AUTOUPDATE = "1"/],
  ];
  for (const [what, re] of must) assert.match(UPGRADE_TEXT, re, `smoke-upgrade.ps1 lost this check: ${what}`);
  // the order that gives them their meaning: the data is fingerprinted before the update, the update runs, then it is compared
  const at = (s) => { const i = UPGRADE_TEXT.indexOf(s); assert.ok(i >= 0, `smoke-upgrade.ps1 has no ${s}`); return i; };
  assert.ok(at("$dataBefore = Get-TreeFingerprint $canary") < at("$oldApp = Start-Process") &&
            at("$oldApp = Start-Process") < at("$inst = Start-Process -FilePath $newInstaller") &&
            at("$inst = Start-Process -FilePath $newInstaller") < at("$newVersion = Get-AppVersion $exe") &&
            at("$newVersion = Get-AppVersion $exe") < at("if ($dataBefore -ne (Get-TreeFingerprint $canary))"),
  "the upgrade script must fingerprint the data, start the old app, run the new installer, then read the version and compare the data");
});
