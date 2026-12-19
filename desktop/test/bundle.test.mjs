// What scripts/bundle-python.mjs puts in the installer, checked on the repository itself (no copying, no Electron):
// the module list it computes, and the "no API key, no private path, no institutional host" guard
// (scripts/private-paths.mjs), which is RUN here on planted canaries and on the real shipped set. The full proof (build the
// bundle, then run it with its own Python and PATH limited to System32) is the build script's final check and the CI smoke test.
import { test, after } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import zlib from "node:zlib";
import { spawnSync } from "node:child_process";
import { fileURLToPath, pathToFileURL } from "node:url";
import {
  ALLOWED_PRIVATE_PATHS, findPrivatePathHits, scanPrivatePaths, findKeyLikeStrings, stageLlmSource, sanitizeStagedTree,
  validateAllowList, zipMembers, SCAN_CHUNK,
} from "../scripts/private-paths.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DESKTOP = path.join(HERE, "..");
const REPO = path.join(DESKTOP, "..");
const SRC = fs.readFileSync(path.join(DESKTOP, "scripts", "bundle-python.mjs"), "utf8").replace(/\r\n/g, "\n");
const manifest = JSON.parse(fs.readFileSync(path.join(DESKTOP, "engine", "trace_manifest.json"), "utf8"));

function findPython() {
  for (const [cmd, args] of [[process.env.MOSAIC_TEST_PYTHON, []], ["python", []], ["py", ["-3"]], ["python3", []]]) {
    if (!cmd) continue;
    const r = spawnSync(cmd, [...args, "-c", "import ast, pickle, json"], { encoding: "utf8" });
    if (r.status === 0) return [cmd, args];
  }
  return null;
}
const PY = findPython();
const SKIP = !PY && !process.env.CI ? "needs a Python 3 on PATH" : false;
// CI always has a Python: when it does not, the tests that need one fail with this message instead of being skipped.
const runPython = (args, opts) => {
  assert.ok(PY, "no Python 3 found (MOSAIC_TEST_PYTHON, python, py -3, python3): CI must have one");
  return spawnSync(PY[0], [...PY[1], ...args], opts);
};

function closure() {
  const m = /const CLOSURE = String\.raw`([\s\S]*?)`;\n/.exec(SRC);
  assert.ok(m, "bundle-python.mjs has no CLOSURE script");
  const pkls = manifest.files.filter((r) => /^pipeline[\\/][^\\/]+\.pkl$/i.test(r)).map((r) => path.join(REPO, r));
  const r = runPython(["-I", "-c", m[1], path.join(REPO, "pipeline"), JSON.stringify(["ingest_patient"]), JSON.stringify(pkls)],
    { encoding: "utf8", maxBuffer: 64 << 20 });
  assert.equal(r.status, 0, r.stderr);
  return JSON.parse(r.stdout);
}

// The files the installer carries, as the build copies them (the import closure under pipeline/, the traced data files, the
// engine and its calibration), with llm.py passed through the rewrite the build applies to its staged copy.
function shippedEntries() {
  const { files } = closure();
  const rels = [...new Set([...files.map((f) => `pipeline/${f}`), ...manifest.files, "desktop/engine/mosaic_engine.py", "desktop/engine/calibration.json"])]
    .map((r) => r.split(path.sep).join("/"));
  return rels.map((rel) => rel === "pipeline/amlmm/llm.py"
    ? { file: rel, data: stageLlmSource(fs.readFileSync(path.join(REPO, rel), "utf8")) }
    : { file: rel, path: path.join(REPO, rel) });
}

// ------------------------------------------------------------------------------------------- planting files

const TMP = [];
const tmpDir = () => { const d = fs.mkdtempSync(path.join(os.tmpdir(), "mosaic-guard-")); TMP.push(d); return d; };
after(() => { for (const d of TMP) fs.rmSync(d, { recursive: true, force: true, maxRetries: 5, retryDelay: 100 }); });
function plant(dir, rel, data) {
  const p = path.join(dir, ...rel.split("/"));
  fs.mkdirSync(path.dirname(p), { recursive: true });
  fs.writeFileSync(p, data);
  return p;
}

const PAD = Buffer.from([0x00, 0xff, 0xfe, 0x01, 0x80]);               // bytes that are not text, around the string
const u64 = (n) => { const b = Buffer.alloc(8); b.writeBigUInt64LE(BigInt(n)); return b; };
function pickleOf(text) {                                               // a protocol-4 pickle of one str, laid out as Python writes it
  const s = Buffer.from(text, "utf8");
  const op = s.length < 256 ? Buffer.from([0x8c, s.length]) : Buffer.concat([Buffer.from([0x8d]), u64(s.length)]);   // SHORT_BINUNICODE / BINUNICODE8
  const body = Buffer.concat([op, s, Buffer.from([0x94, 0x2e])]);                                                      // MEMOIZE, STOP
  return Buffer.concat([Buffer.from([0x80, 0x04, 0x95]), u64(body.length), body]);                                    // PROTO 4, FRAME
}
const utf32le = (s) => Buffer.concat([...s].map((ch) => { const b = Buffer.alloc(4); b.writeUInt32LE(ch.codePointAt(0)); return b; }));
function crc32(buf) {
  let crc = 0xffffffff;
  for (const b of buf) { crc ^= b; for (let k = 0; k < 8; k++) crc = crc & 1 ? (crc >>> 1) ^ 0xedb88320 : crc >>> 1; }
  return (crc ^ 0xffffffff) >>> 0;
}
// members: {name: Buffer}. zip64: sizes and offsets of the central directory live in zip64 extra fields and a zip64 end record.
// method / flags: written into the headers as they are, the data stays as given (to plant a member with a method or a password the guard cannot open).
function zipOf(members, { deflate = true, zip64 = false, method: forced, flags = 0 } = {}) {
  const parts = [], central = [];
  let offset = 0;
  for (const [name, data] of Object.entries(members)) {
    const packed = deflate && forced === undefined, comp = packed ? zlib.deflateRawSync(data) : data, nm = Buffer.from(name), method = forced ?? (deflate ? 8 : 0);
    const lh = Buffer.alloc(30);
    lh.writeUInt32LE(0x04034b50, 0); lh.writeUInt16LE(20, 4); lh.writeUInt16LE(flags, 6); lh.writeUInt16LE(method, 8);
    lh.writeUInt32LE(crc32(data), 14); lh.writeUInt32LE(comp.length, 18); lh.writeUInt32LE(data.length, 22); lh.writeUInt16LE(nm.length, 26);
    const extra = zip64 ? Buffer.concat([Buffer.from([0x01, 0x00, 24, 0x00]), u64(data.length), u64(comp.length), u64(offset)]) : Buffer.alloc(0);
    const ch = Buffer.alloc(46);
    ch.writeUInt32LE(0x02014b50, 0); ch.writeUInt16LE(45, 4); ch.writeUInt16LE(45, 6); ch.writeUInt16LE(flags, 8); ch.writeUInt16LE(method, 10);
    ch.writeUInt32LE(crc32(data), 16); ch.writeUInt16LE(nm.length, 28); ch.writeUInt16LE(extra.length, 30);
    ch.writeUInt32LE(zip64 ? 0xffffffff : comp.length, 20); ch.writeUInt32LE(zip64 ? 0xffffffff : data.length, 24); ch.writeUInt32LE(zip64 ? 0xffffffff : offset, 42);
    parts.push(lh, nm, comp); central.push(ch, nm, extra);
    offset += 30 + nm.length + comp.length;
  }
  const n = Object.keys(members).length, cd = Buffer.concat(central), end = Buffer.alloc(22);
  let z64 = Buffer.alloc(0);
  if (zip64) {
    const rec = Buffer.alloc(56), loc = Buffer.alloc(20);
    rec.writeUInt32LE(0x06064b50, 0); rec.writeBigUInt64LE(44n, 4); rec.writeUInt16LE(45, 12); rec.writeUInt16LE(45, 14);
    rec.writeBigUInt64LE(BigInt(n), 24); rec.writeBigUInt64LE(BigInt(n), 32); rec.writeBigUInt64LE(BigInt(cd.length), 40); rec.writeBigUInt64LE(BigInt(offset), 48);
    loc.writeUInt32LE(0x07064b50, 0); loc.writeBigUInt64LE(BigInt(offset + cd.length), 8); loc.writeUInt32LE(1, 16);
    z64 = Buffer.concat([rec, loc]);
  }
  end.writeUInt32LE(0x06054b50, 0);
  end.writeUInt16LE(zip64 ? 0xffff : n, 8); end.writeUInt16LE(zip64 ? 0xffff : n, 10);
  end.writeUInt32LE(zip64 ? 0xffffffff : cd.length, 12); end.writeUInt32LE(zip64 ? 0xffffffff : offset, 16);
  return Buffer.concat([...parts, cd, z64, end]);
}

// One canary per rule (several for the rules with several shapes): the text to plant and the string the guard must report.
const CANARIES = [
  { rule: "windows-profile", text: String.raw`C:\Users\alice\Documents\cohort.tsv`, match: String.raw`C:\Users\alice` },
  { rule: "windows-profile", text: "D:/Users/bob.smith/data/x.csv", match: "D:/Users/bob.smith" },       // forward slashes, another drive, a dot in the name
  { rule: "windows-profile", text: String.raw`c:\users\Zed\AppData\x`, match: String.raw`c:\users\Zed` },    // any case
  { rule: "posix-home", text: "/home/carol/mosaic/labels.tsv", match: "/home/carol" },
  { rule: "macos-users", text: "/Users/dave/Desktop/run.log", match: "/Users/dave" },
  { rule: "cluster-scratch", text: "/scratch/erin/mosaic_run", match: "/scratch/erin" },
  { rule: "lab-data-mount", text: "/data/other-archive/LabFiles/x.h5ad", match: "/data/other-archive" },
  { rule: "lab-data-mount", text: "/data/salomonis2/LabFiles/x.h5ad", match: "/data/salomonis2" },
  { rule: "institutional-host", text: "http://gateway01.chmcres.cchmc.org:4000/v1", match: "gateway01.chmcres.cchmc.org" },
  { rule: "institutional-host", text: "https://intranet.cchmc.org/x", match: "intranet.cchmc.org" },
  { rule: "institutional-host", text: "mail someone@cchmc.org", match: "cchmc.org" },
  { rule: "institutional-host", text: "the chmcres cluster", match: "chmcres" },
  { rule: "known-profile", text: String.raw`C:\Users\krog5w\Downloads\x.xlsx`, match: String.raw`C:\Users\krog5w` },
  { rule: "known-archive", text: "/data/salomonis-archive/LabFiles/x", match: "/data/salomonis-archive" },
  { rule: "developer-account", text: "owner=krog5w", match: "krog5w" },
];
const jsonEscaped = (s) => JSON.stringify(s).slice(1, -1);              // a path inside a .json file has its backslashes doubled

// ------------------------------------------------------------------------------------- unchanged build checks

test("the installer carries the modules an analysis imports, including those only a model pickle needs", { skip: SKIP }, () => {
  const { files, from_pickles } = closure();
  for (const need of ["ingest_patient.py", "predict_drugs.py", "survival_layer.py", "control_gate.py", "bulk_fusion_gate_layer.py", "sc_mil_gate.py",
                      "clinical_response_layer.py", "amlmm/modalities/vcf_fusion_ingest.py", "amlmm/scrna.py", "amlmm/context.py", "amlmm/dataio.py",
                      "amlmm/__init__.py", "amlmm/modalities/__init__.py"]) {
    assert.ok(files.includes(need), `${need} is imported at run time but would not be bundled`);
  }
  // no import statement names these; the model pickles do, and unpickling fails without them
  for (const need of ["amlmm/survival/coxph.py", "amlmm/survival/model.py", "amlmm/drug/features.py", "amlmm/drug/twotower_numpy.py", "amlmm/bulk_predictor.py"]) {
    assert.ok(files.includes(need), `${need} is needed to load a shipped model`);
  }
  assert.ok(Object.values(from_pickles).flat().includes("amlmm.survival.coxph"));
});

test("research, training, benchmark and shell scripts are not bundled", { skip: SKIP }, () => {
  const { files } = closure();
  const bad = files.filter((f) => /(^|\/)(_|train_|bench_|eval_|debug_|build_|nn_bakeoff\/|runs\/|scratchpad\/)/.test(f.replace(/^amlmm\//, "")) && !/__init__\.py$/.test(f)
    || /\.(sh|ps1)$/i.test(f));
  assert.deepEqual(bad, []);
  const all = fs.readdirSync(path.join(REPO, "pipeline"), { recursive: true }).filter((f) => /\.py$/.test(f) && !/__pycache__/.test(f)).length;
  assert.ok(files.length > 40 && files.length < all / 2, `${files.length} of ${all} modules`);
  assert.ok(!manifest.files.some((f) => /\.(sh|ps1)$/i.test(f)));
  assert.match(SRC, /const noCache = .*\\\.\(ps1\|sh\)/, "shell and PowerShell files are filtered out of every copy");
});

// ------------------------------------------------------------------- the private-path guard, executed on canaries

test("guard: every rule finds its planted path in a .py, .json, .tsv, binary blob and pickle, also when a pickle's length byte is a letter or digit", () => {
  const dir = tmpDir();
  const kinds = {
    py: [".py", (t) => Buffer.from(`# a script\nPATH = r"${t}"\nprint(PATH)\n`)],
    json: [".json", (t) => Buffer.from(JSON.stringify({ path: t }))],
    tsv: [".tsv", (t) => Buffer.from(`sample\tfile\nS1\t${t}\n`)],
    bin: [".bin", (t) => Buffer.concat([PAD, Buffer.from(t, "latin1"), PAD])],
    pickle: [".pkl", (t) => pickleOf(t)],
  };
  const planted = [];
  const add = (c, kind, bytes, ext, shape = (m) => m) => {
    const file = `${String(planted.length).padStart(3, "0")}-${kind}${ext}`;
    fs.writeFileSync(path.join(dir, file), bytes);
    planted.push({ file, rule: c.rule, match: shape(c.match) });
  };
  for (const c of CANARIES) {
    for (const [kind, [ext, make]] of Object.entries(kinds)) add(c, kind, make(c.text), ext, kind === "json" ? jsonEscaped : undefined);
    // a pickle puts the string right after its length byte; when that byte is '-', '.', a digit, '_', or a letter the string must still be seen
    for (const len of [0x2d, 0x2e, 0x30, 0x41, 0x5f, 0x61, 0x7e]) add(c, `pickle-len-${len.toString(16)}`, pickleOf(c.text.padEnd(len)), ".pkl");
  }
  const hits = findPrivatePathHits(dir);
  const wrong = [];
  for (const p of planted) {
    const got = hits.filter((h) => h.file === p.file);
    if (got.length !== 1 || got[0].rule !== p.rule || got[0].match !== p.match) wrong.push(`${p.file}: wanted ${p.rule} ${JSON.stringify(p.match)}, got ${JSON.stringify(got)}`);
  }
  assert.deepEqual(wrong, [], `${wrong.length} of ${planted.length} planted files were not reported exactly once, as the right rule:\n${wrong.join("\n")}`);
  assert.equal(hits.length, planted.length);
  assert.deepEqual(Object.keys(hits[0]).sort(), ["file", "match", "rule"]);
  assert.equal(new Set(CANARIES.map((c) => c.rule)).size, 9, "a canary for every rule");
});

test("guard: a planted pickle is a real pickle (Python loads it and gets the string back)", { skip: SKIP }, () => {
  for (const text of ["/home/carol/mosaic/labels.tsv", `/home/carol/${"deep/".repeat(60)}x`]) {   // short and long string opcodes
    const r = runPython(["-I", "-c", "import pickle, sys; sys.stdout.write(pickle.loads(sys.stdin.buffer.read()))"], { input: pickleOf(text), encoding: "utf8" });
    assert.equal(r.status, 0, r.stderr);
    assert.equal(r.stdout, text);
  }
});

test("guard: UTF-16 text and zip, gzip and zlib containers are read too, and the zip reader opens the real .npz", () => {
  const dir = tmpDir();
  const secret = "/home/frank/mosaic/x";
  const wrapped = {
    "utf16le.txt": Buffer.from(`\ufefffile: ${secret}\n`, "utf16le"),
    "utf16be.txt": Buffer.from(`file: ${secret}\n`, "utf16le").swap16(),
    "strings.npy": Buffer.concat([Buffer.from("\x93NUMPY\x01\x00v\x00{'descr': '<U20'}", "latin1"), utf32le(secret), PAD]),   // numpy <U arrays are UTF-32
    "deflated.npz": zipOf({ "genes.npy": Buffer.from("\x93NUMPY plain numbers"), "meta.json": Buffer.from(`{"p": "${secret}"}`) }),
    "stored.zip": zipOf({ "meta.json": Buffer.from(`{"p": "${secret}"}`) }, { deflate: false }),
    "log.gz": zlib.gzipSync(Buffer.from(`log: ${secret}\n`)),
    "model.pkl.z": zlib.deflateSync(pickleOf(secret)),
    "nested.gz": zlib.gzipSync(zipOf({ "inner.zip": zipOf({ "meta.json": Buffer.from(secret) }) })),
  };
  for (const [name, bytes] of Object.entries(wrapped)) fs.writeFileSync(path.join(dir, name), bytes);
  const hits = findPrivatePathHits(dir);
  assert.deepEqual(hits.map((h) => [h.file, h.rule, h.match]).sort(), Object.keys(wrapped).map((n) => [n, "posix-home", "/home/frank"]).sort());
  // the same containers hide a key from a raw read, so the key scan opens them as well
  const key = "sk-" + "x".repeat(20);
  fs.writeFileSync(path.join(dir, "deflated.npz"), zipOf({ "a.json": Buffer.from(`{"k": "${key}"}`) }));
  assert.ok(findKeyLikeStrings(path.join(dir, "deflated.npz")).length === 1);
  // the real .npz the installer ships is a numpy zip64 archive: its members must be found, or nothing inside it is ever checked
  const members = zipMembers(fs.readFileSync(path.join(REPO, "pipeline", "sc_multiplatform_mil_weights.npz")));
  assert.ok(members.length > 50, `${members.length} members read from the real .npz`);
  assert.ok(members.every((m) => m.subarray(0, 6).toString("latin1") === "\x93NUMPY"), "every member is a .npy array");
});

test("guard: a zip64 archive (sizes and offsets in zip64 fields) is opened too", () => {
  const dir = tmpDir();
  const secret = "/home/frank/mosaic/x";
  const members = { "a.npy": Buffer.from("\x93NUMPY zeros"), "b.json": Buffer.from(`{"p": "${secret}"}`) };
  for (const deflate of [true, false]) {
    const archive = zipOf(members, { zip64: true, deflate });
    assert.deepEqual(zipMembers(archive).map(String), Object.values(members).map(String));
    fs.writeFileSync(path.join(dir, `zip64-${deflate}.npz`), archive);
  }
  assert.deepEqual(findPrivatePathHits(dir).map((h) => `${h.file} ${h.match}`), ["zip64-false.npz /home/frank", "zip64-true.npz /home/frank"]);
});

test("guard: a file longer than one read chunk is read in overlapping pieces, so a match across the boundary is found, once", () => {
  const dir = tmpDir();
  const big = Buffer.alloc(SCAN_CHUNK + 4096, 0x20);
  big.write("/home/carol/mosaic/x", SCAN_CHUNK - 5, "latin1");           // "/home" ends the first piece, "/carol" starts the second
  fs.writeFileSync(path.join(dir, "big.txt"), big);
  assert.deepEqual(findPrivatePathHits(dir).map((h) => h.match), ["/home/carol"]);
});

test("guard: the input can be a folder, one file, a list of paths (against a root), {file, path} or {file, data}; reports use forward slashes", () => {
  const dir = tmpDir();
  plant(dir, "sub/deeper/a.py", 'X = "/home/carol/x"\n');
  plant(dir, "b.py", "clean\n");
  const want = [{ file: "sub/deeper/a.py", rule: "posix-home", match: "/home/carol" }];
  assert.deepEqual(findPrivatePathHits(dir), want);
  assert.deepEqual(findPrivatePathHits(["sub/deeper/a.py", "b.py"], { root: dir }), want);
  assert.deepEqual(findPrivatePathHits([{ file: "sub/deeper/a.py", path: path.join(dir, "sub", "deeper", "a.py") }, { file: "b.py", path: path.join(dir, "b.py") }]), want);
  assert.deepEqual(findPrivatePathHits([{ file: "sub\\deeper\\a.py", data: 'X = "/home/carol/x"\n' }, { file: "b.py", data: Buffer.from("clean\n") }]), want);
  assert.deepEqual(findPrivatePathHits(path.join(dir, "sub", "deeper", "a.py")), [{ file: "a.py", rule: "posix-home", match: "/home/carol" }]);
  assert.throws(() => findPrivatePathHits(path.join(dir, "no-such-folder")), /ENOENT/);
  assert.deepEqual(findPrivatePathHits([]), []);
});

test("guard: a symbolic link or junction in the scanned folder is an error, not something to skip or follow", (t) => {
  const dir = tmpDir();
  plant(dir, "real/a.py", 'X = "/home/carol/x"\n');
  const link = path.join(dir, "link");
  try { fs.symlinkSync(path.join(dir, "real"), link, "junction"); } catch (e) { t.skip(`cannot create a link here (${e.code})`); return; }
  try {
    assert.throws(() => findPrivatePathHits(dir), /link is a symbolic link or junction/);
    assert.throws(() => findKeyLikeStrings(dir), /link is a symbolic link or junction/);
  } finally { fs.unlinkSync(link); }
  assert.equal(findPrivatePathHits(dir).length, 1, "without the link the folder scans normally");
});

test("guard: a file that only looks like a container, or a damaged one (bad gzip, fake zlib header, truncated or damaged zip), is still read, and a damaged zip member does not hide the others", () => {
  const dir = tmpDir();
  const secret = "/home/zed/x";
  const files = {
    "fake.gz": Buffer.concat([Buffer.from([0x1f, 0x8b, 0x08, 0, 0, 0, 0, 0, 0, 0xff]), Buffer.from(`not deflate data ${secret} `.repeat(3))]),
    "fake-zlib.txt": Buffer.from(`x  a text file that starts like a zlib stream: ${secret}\n`),
    "truncated.zip": zipOf({ "m.json": Buffer.from(`{"p": "${secret}"}`) }, { deflate: false }).subarray(0, -10),
    "empty.zip": zipOf({}),
    "tiny.gz": Buffer.from([0x1f, 0x8b]),
    "badcd.zip": zipOf({ "m.json": Buffer.from(`{"p": "${secret}"}`) }, { deflate: false }),
  };
  const cd = files["badcd.zip"].indexOf(Buffer.from([0x50, 0x4b, 0x01, 0x02]));
  files["badcd.zip"].writeUInt16LE(0x7fff, cd + 30);                        // the central directory's extra-field length runs past the end of the file
  const badLho = zipOf({ "a.json": Buffer.from("{}"), "b.json": Buffer.from(`{"p": "${secret}"}`) });   // deflated: only unpacking shows the path in b
  badLho.writeUInt32LE(0x7ffffff0, badLho.indexOf(Buffer.from([0x50, 0x4b, 0x01, 0x02])) + 42);           // the first member's local header offset points nowhere
  files["badlho.zip"] = badLho;
  for (const [name, bytes] of Object.entries(files)) fs.writeFileSync(path.join(dir, name), bytes);
  assert.deepEqual(findPrivatePathHits(dir).map((h) => `${h.file} ${h.match}`), ["badcd.zip /home/zed", "badlho.zip /home/zed", "fake-zlib.txt /home/zed", "fake.gz /home/zed", "truncated.zip /home/zed"]);
});

test("guard: a packed file it cannot open is an error, never a pass (bzip2, xz, zstd, 7z, rar, a zip member with another method or a password, packing 4 levels deep)", () => {
  const secret = "/home/frank/mosaic/x", text = Buffer.from(`{"p": "${secret}"}`);
  const dirOf = (name, bytes) => { const d = tmpDir(); fs.writeFileSync(path.join(d, name), bytes); return d; };
  const cannot = {
    bzip2: Buffer.concat([Buffer.from("BZh91AY&SY", "latin1"), PAD, text]),
    xz: Buffer.concat([Buffer.from([0xfd, 0x37, 0x7a, 0x58, 0x5a, 0x00]), PAD, text]),
    zstd: Buffer.concat([Buffer.from([0x28, 0xb5, 0x2f, 0xfd]), PAD, text]),
    "7z": Buffer.concat([Buffer.from([0x37, 0x7a, 0xbc, 0xaf, 0x27, 0x1c]), PAD, text]),
    rar: Buffer.concat([Buffer.from("Rar!\x1a\x07\x00", "latin1"), PAD, text]),
  };
  for (const [name, bytes] of Object.entries(cannot)) {
    const d = dirOf(`data.${name}`, bytes);
    for (const scan of [findPrivatePathHits, findKeyLikeStrings]) assert.throws(() => scan(d), { message: new RegExp(`^data\\.${name} is a ${name} archive\\. The guard opens gzip, zlib and zip`) });
  }
  // inside another container it is just as unreadable
  assert.throws(() => findPrivatePathHits(dirOf("in.gz", zlib.gzipSync(cannot.bzip2))), { message: /^in\.gz is a bzip2 archive/ });
  assert.throws(() => findKeyLikeStrings(dirOf("in.npz", zipOf({ "m.bz2": cannot.zstd }))), { message: /^in\.npz is a zstd archive/ });
  // a zip member packed with another method (lzma = 14), or with a password, cannot be read either; stored and deflated can
  assert.throws(() => findPrivatePathHits(dirOf("lzma.zip", zipOf({ "m.json": text }, { method: 14 }))), { message: /^lzma\.zip has a zip member packed with method 14/ });
  assert.throws(() => findKeyLikeStrings(dirOf("pw.zip", zipOf({ "m.json": text }, { flags: 1 }))), { message: /^pw\.zip has a password-protected zip member/ });
  // text that only starts like one of them, or holds the bytes further in, is plain data and is read as such
  const fine = tmpDir();
  plant(fine, "BZh.txt", Buffer.concat([Buffer.from("BZh91AY&S then plain text "), text]));
  plant(fine, "rar.txt", Buffer.concat([Buffer.from("Rar! is a name "), text]));
  plant(fine, "inside.bin", Buffer.concat([PAD, cannot.zstd, PAD, cannot.bzip2]));
  assert.deepEqual(findPrivatePathHits(fine).map((h) => `${h.file} ${h.match}`), ["BZh.txt /home/frank", "inside.bin /home/frank", "rar.txt /home/frank"]);
  // packing that is deeper than the guard follows is refused as well; three levels, the deepest it follows, are read
  const pack = (b) => zlib.gzipSync(b);
  assert.throws(() => findPrivatePathHits(dirOf("deep.gz", pack(pack(pack(pack(text)))))), { message: /^deep\.gz is packed more than 3 levels deep/ });
  assert.deepEqual(findPrivatePathHits(dirOf("ok.gz", pack(pack(pack(text))))).map((h) => h.match), ["/home/frank"]);
  // the build's call fails on it too
  const mo = tmpDir();
  plant(mo, "labels/model.bz2", cannot.bzip2);
  assert.throws(() => sanitizeStagedTree(mo), { message: /^labels\/model\.bz2 is a bzip2 archive/ });
});

test("guard: a file that unpacks past the limits is an error, never a pass", () => {
  const dirOf = (name, bytes) => { const d = tmpDir(); fs.writeFileSync(path.join(d, name), bytes); return d; };
  const MiB = 1 << 20, zeros = Buffer.alloc(2 * MiB);
  const tooBig = { message: /unpacks to more than the limits \(1 MiB in one piece, 1024 MiB in all\)/ };
  for (const [name, bytes] of [["zeros.gz", zlib.gzipSync(zeros)], ["zeros.z", zlib.deflateSync(zeros)], ["zeros.npz", zipOf({ "a.npy": zeros })]]) {
    const d = dirOf(name, bytes);
    assert.deepEqual(findPrivatePathHits(d), [], `${name} is fine within the default limits`);
    assert.throws(() => findPrivatePathHits(d, { limits: { member: MiB } }), tooBig, name);
    assert.throws(() => findKeyLikeStrings(d, { limits: { member: MiB } }), tooBig, name);
  }
  // a stored member is not unpacked, so it costs nothing
  assert.deepEqual(findPrivatePathHits(dirOf("stored.zip", zipOf({ "a.npy": zeros }, { deflate: false })), { limits: { member: MiB } }), []);
  // the total over all members of one file: three 1 MiB members fit in 4 MiB and not in 2 MiB
  const three = dirOf("three.npz", zipOf({ a: Buffer.alloc(MiB, 0), b: Buffer.alloc(MiB, 1), c: Buffer.alloc(MiB, 2) }));
  assert.deepEqual(findPrivatePathHits(three, { limits: { member: 2 * MiB, total: 4 * MiB } }), []);
  assert.throws(() => findPrivatePathHits(three, { limits: { member: 2 * MiB, total: 2 * MiB } }), { message: /^three\.npz unpacks to more than the limits \(2 MiB in one piece, 2 MiB in all\)/ });
  // the limit is per shipped file: the same three members in three files are fine
  const apart = tmpDir();
  for (const n of ["a", "b", "c"]) fs.writeFileSync(path.join(apart, `${n}.gz`), zlib.gzipSync(Buffer.alloc(MiB)));
  assert.deepEqual(findPrivatePathHits(apart, { limits: { member: 2 * MiB, total: 2 * MiB } }), []);
});

test("guard: a backslash written as \\u005c or \\x5c is still a path separator (a protocol-0 pickle stores C:\\Users that way)", () => {
  const dir = tmpDir();
  const win = String.raw`C:\Users\alice\Documents\cohort.tsv`;
  plant(dir, "u.json", `{"path": "${win.replace(/\\/g, "\\u005c")}"}`);
  plant(dir, "x.py", `PATH = "${win.replace(/\\/g, "\\x5c")}"\n`);
  plant(dir, "k.json", `{"path": "${String.raw`C:\Users\krog5w\x`.replace(/\\/g, "\\u005c")}"}`);
  assert.deepEqual(findPrivatePathHits(dir).map((h) => [h.file, h.rule]), [["k.json", "known-profile"], ["u.json", "windows-profile"], ["x.py", "windows-profile"]]);
  plant(dir, "ok.json", `{"path": "${String.raw`C:\Users\Public\x`.replace(/\\/g, "\\u005c")}"}`);
  assert.equal(findPrivatePathHits(dir).filter((h) => h.file === "ok.json").length, 0, "a placeholder stays a placeholder when escaped");
});

test("guard: real pickles of every protocol (0 to 5) hold the string where the guard can see it", { skip: SKIP }, () => {
  const dir = tmpDir();
  const texts = CANARIES.filter((c) => ["windows-profile", "posix-home", "institutional-host", "lab-data-mount"].includes(c.rule)).map((c) => c.text);
  const code = "import json, pickle, sys\nfor proto in range(6):\n    for i, t in enumerate(json.loads(sys.argv[2])):\n"
    + "        open(sys.argv[1] + '/p%d-%d.pkl' % (proto, i), 'wb').write(pickle.dumps({'k': t, 'n': [1.5, 2]}, protocol=proto))\n";
  const r = runPython(["-I", "-c", code, dir, JSON.stringify(texts)], { encoding: "utf8" });
  assert.equal(r.status, 0, r.stderr);
  const hits = findPrivatePathHits(dir);
  const missed = [];
  for (let proto = 0; proto < 6; proto++) texts.forEach((t, i) => { if (!hits.some((h) => h.file === `p${proto}-${i}.pkl`)) missed.push(`protocol ${proto}: ${t}`); });
  assert.deepEqual(missed, []);
  assert.equal(hits.length, 6 * texts.length, "one hit per pickle");
});

test("private-paths.mjs does nothing when it is imported: no output and no file written", () => {
  const dir = tmpDir();
  const url = pathToFileURL(path.join(DESKTOP, "scripts", "private-paths.mjs")).href;
  const r = spawnSync(process.execPath, ["--input-type=module", "-e", `const m = await import(${JSON.stringify(url)}); process.stdout.write(Object.keys(m).join(","));`], { cwd: dir, encoding: "utf8" });
  assert.equal(r.status, 0, r.stderr);
  assert.equal(r.stderr, "");
  for (const name of ["findPrivatePathHits", "findKeyLikeStrings", "sanitizeStagedTree", "stageLlmSource", "ALLOWED_PRIVATE_PATHS"]) assert.ok(r.stdout.split(",").includes(name), name);
  assert.deepEqual(fs.readdirSync(dir), []);
});

test("guard: placeholders and the Public/Default profiles are not private paths, but near-misses are", () => {
  const fine = [
    String.raw`C:\Users\Public\Documents`, String.raw`c:\users\default\NTUSER.DAT`, String.raw`C:\Users\Default User\x`, String.raw`C:\Users\All Users\Microsoft`,
    String.raw`C:\Users\<user>\x`, String.raw`C:\Users\%USERNAME%\AppData`, String.raw`C:\Users\{user}\x`, String.raw`C:\Users\USERNAME\x`,
    String.raw`C:\Users\YOU\x`, String.raw`C:\Users\name\x`, String.raw`C:\\Users\\Public\\x`, "C:/Users/Public/x", "C:/Users/All Users/Microsoft",
    String.raw`C:\Users\[^\\]+\x`, String.raw`C:\Users\*\AppData`, "/home/user/x", "/home/<user>/x", "/home/you/x", "/home/$USER/x", "/home/${USER}/x", "/home/%s/x",
    "/home/username", "/Users/Shared/x", "/Users/<name>/x", "/Users/{user}/x", "/scratch/<user>/x", "/scratch/%USER%/x",
    "https://example.com/home/page", "http://localhost:3000/Users/list", "see /home/ and /Users/ and C:\\Users\\ in the docs", "/data/archive/x", "/data/ and /scratch/",
    "CCHMC::0018_Af_N1c", "Meta-CCHMC.xlsx", "cchmc is a hospital", "the research cluster",
  ];
  const near = [
    String.raw`C:\Users\Publico\x`, String.raw`C:\Users\Default2\x`, String.raw`C:\Users\username2\x`, String.raw`C:\Users\xavier\x`, "/home/youssef/x",
    "/Users/Shared2/x", "/home/usernameX/x", "/scratch/tmp/x",
  ];
  const dir = tmpDir();
  fs.writeFileSync(path.join(dir, "fine.py"), fine.map((t) => `X = r"${t}"`).join("\n"));
  assert.deepEqual(findPrivatePathHits(dir), []);
  near.forEach((t, i) => fs.writeFileSync(path.join(dir, `near-${i}.py`), `X = r"${t}"\n`));
  const got = findPrivatePathHits(dir);
  assert.equal(got.length, near.length, JSON.stringify(got));
  assert.ok(got.every((h) => h.file.startsWith("near-")));
});

test("allow-list: an exact (file, string) pair passes; the same string in another file, another string in that file, a prefix, a pattern or another case do not", () => {
  const dir = tmpDir();
  plant(dir, "pipeline/a.py", 'ROOT = "/data/salomonis-archive/x"\n');
  plant(dir, "pipeline/b.py", 'ROOT = "/data/salomonis-archive/x"\n');
  plant(dir, "pipeline/c.py", 'ROOT = "/data/other-archive/x"\n');
  const entry = (match) => ({ file: "pipeline/a.py", match, reason: "test fixture" });
  const where = (allow) => findPrivatePathHits(dir, { allow }).map((h) => `${h.file} ${h.match}`);
  assert.deepEqual(where([]), ["pipeline/a.py /data/salomonis-archive", "pipeline/b.py /data/salomonis-archive", "pipeline/c.py /data/other-archive"]);
  assert.deepEqual(where([entry("/data/salomonis-archive")]), ["pipeline/b.py /data/salomonis-archive", "pipeline/c.py /data/other-archive"]);
  for (const notExact of ["/data/salomonis", "/data/salomonis-archive/x", "/data/*", "/data/salomonis-archive*", "/DATA/SALOMONIS-ARCHIVE", " /data/salomonis-archive"]) {
    assert.ok(where([entry(notExact)]).includes("pipeline/a.py /data/salomonis-archive"), `an entry for ${JSON.stringify(notExact)} must not allow the string`);
  }
  plant(dir, "pipeline/a.py", 'ROOT = "/data/salomonis-archive/x"\nHOME = "/home/frank/x"\n');
  assert.deepEqual(where([entry("/data/salomonis-archive")]), ["pipeline/a.py /home/frank", "pipeline/b.py /data/salomonis-archive", "pipeline/c.py /data/other-archive"]);
  // scanPrivatePaths says which entry covered a hit; a hit nothing covers has null
  const all = scanPrivatePaths(dir, { allow: [entry("/data/salomonis-archive")] });
  assert.equal(all.find((h) => h.file === "pipeline/a.py" && h.match === "/data/salomonis-archive").allowed.reason, "test fixture");
  assert.equal(all.find((h) => h.file === "pipeline/c.py").allowed, null);
  // an entry that is a folder, a pattern, has no reason, has extra keys or repeats another never allows anything: it is an error
  const ok = { file: "pipeline/a.py", match: "/data/salomonis-archive", reason: "r" };
  for (const bad of [
    { ...ok, file: "pipeline/" }, { ...ok, file: "pipeline" + "\\a.py" }, { ...ok, file: "pipeline/*.py" }, { ...ok, file: "**/a.py" }, { ...ok, file: "/pipeline/a.py" },
    { ...ok, file: "../pipeline/a.py" }, { ...ok, file: "" }, { ...ok, match: "" }, { ...ok, reason: "" }, { ...ok, reason: "two\nlines" },
    { file: ok.file, match: ok.match }, { ...ok, pattern: "/data/.*" }, { ...ok, dir: "pipeline" }, { ...ok, regex: true }, "pipeline/a.py", null,
  ]) {
    assert.throws(() => findPrivatePathHits(dir, { allow: [bad] }), TypeError, JSON.stringify(bad));
  }
  assert.throws(() => validateAllowList([ok, { ...ok }]), /listed twice/);
  assert.throws(() => validateAllowList("pipeline/a.py"), TypeError);
  validateAllowList([ok, { ...ok, match: "/data/other-archive" }]);
});

test("allow-list: the real one is exactly the documented fallback in scrna.py, as one (file, string) pair with its reason", () => {
  validateAllowList(ALLOWED_PRIVATE_PATHS);
  assert.deepEqual(ALLOWED_PRIVATE_PATHS.map((e) => [e.file, e.match]), [["pipeline/amlmm/scrna.py", "/data/salomonis-archive"]]);
  assert.match(ALLOWED_PRIVATE_PATHS[0].reason, /last-resort fallback.*lab cluster/);
  assert.ok(Object.isFrozen(ALLOWED_PRIVATE_PATHS) && ALLOWED_PRIVATE_PATHS.every(Object.isFrozen), "the list cannot be edited at run time");
});

test("the real shipped set carries no key, no private path and no institutional host, except the one allow-listed pair, which it really needs", { skip: SKIP }, () => {
  const entries = shippedEntries();
  assert.ok(entries.length > 60, `${entries.length} shipped files`);
  assert.ok(entries.some((e) => e.file === "pipeline/amlmm/llm.py") && entries.some((e) => e.file.endsWith(".pkl")) && entries.some((e) => e.file.endsWith(".npz")));
  assert.deepEqual(findKeyLikeStrings(entries), []);
  assert.deepEqual(findPrivatePathHits(entries, { allow: ALLOWED_PRIVATE_PATHS }), []);
  // with no allow-list the hits are exactly the allow-list's pairs: nothing is hidden by it, and no entry is left over
  assert.deepEqual(scanPrivatePaths(entries).map((h) => [h.file, h.match]), ALLOWED_PRIVATE_PATHS.map((e) => [e.file, e.match]));
});

test("llm.py: the repository copy names the internal gateway host, so the staged copy must not; staging touches only the key and host lines", () => {
  const FAKE_KEY = "sk-" + "x".repeat(24);
  const raw = [
    '"""client"""', "import os", "",
    'DEFAULT_BASE_URL = "http://gw01.chmcres.cchmc.org:4000/v1"', `DEFAULT_API_KEY = "${FAKE_KEY}"`, 'DEFAULT_MODEL = "m"', "",
    "class C:", "    def __init__(self):", '        self.url = os.environ.get("X", DEFAULT_BASE_URL)', "",
  ];
  for (const eol of ["\n", "\r\n"]) {
    const text = raw.join(eol), staged = stageLlmSource(text);
    assert.notDeepEqual(findPrivatePathHits([{ file: "llm.py", data: text }]), [], "the unstaged file carries the host");
    assert.equal(findKeyLikeStrings([{ file: "llm.py", data: text }]).length, 1, "the unstaged file carries the key");
    assert.deepEqual(findPrivatePathHits([{ file: "llm.py", data: staged }]), []);
    assert.deepEqual(findKeyLikeStrings([{ file: "llm.py", data: staged }]), []);
    const a = text.split(eol), b = staged.split(eol);
    assert.equal(a.length, b.length);
    assert.deepEqual(a.map((l, i) => (l === b[i] ? null : i)).filter((i) => i !== null), [3, 4], "only the two lines differ");
    assert.match(b[3], /^DEFAULT_BASE_URL = ""  #/);
    assert.match(b[4], /^DEFAULT_API_KEY = ""  #/);
    assert.equal(stageLlmSource(staged), staged, "staging twice changes nothing more");
  }
  assert.match(stageLlmSource('DEFAULT_API_KEY: str = "sk-' + "y".repeat(24) + '"\n'), /^DEFAULT_API_KEY = ""/, "an annotated assignment is blanked as well");
  // the real file: whatever it defines is blanked, and the result is clean
  const real = fs.readFileSync(path.join(REPO, "pipeline", "amlmm", "llm.py"), "utf8");
  const staged = stageLlmSource(real);
  for (const name of ["DEFAULT_BASE_URL", "DEFAULT_API_KEY"]) if (new RegExp(`^${name}\\b`, "m").test(real)) assert.match(staged, new RegExp(`^${name} = ""`, "m"));
  assert.deepEqual(findPrivatePathHits([{ file: "pipeline/amlmm/llm.py", data: staged }]), []);
  assert.deepEqual(findKeyLikeStrings([{ file: "pipeline/amlmm/llm.py", data: staged }]), []);
});

test("llm.py: the staged copy still imports with an empty host and key, and a client built from it cannot reach any host", { skip: SKIP }, () => {
  const dir = tmpDir();
  const file = plant(dir, "llm_staged.py", stageLlmSource(fs.readFileSync(path.join(REPO, "pipeline", "amlmm", "llm.py"), "utf8")));
  const code = String.raw`
import importlib.util, socket, sys
import http.client, ssl, urllib.request          # loaded first: ssl subclasses socket.socket

def refuse(*a, **k):
    raise AssertionError("the staged llm.py tried to reach the network")
socket.socket = refuse
socket.create_connection = refuse
socket.getaddrinfo = refuse

spec = importlib.util.spec_from_file_location("llm_staged", sys.argv[1])
llm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(llm)
assert llm.DEFAULT_BASE_URL == "" and llm.DEFAULT_API_KEY == "", "the staged copy still has a default host or key"
client = llm.LLMClient()
assert client.base_url == "" and not client.api_key
try:
    client.chat("hello")
except llm.LLMError as e:
    print("no key:", e)
else:
    raise SystemExit("a client without a key answered")
keyed = llm.LLMClient(api_key="a-key-from-somewhere")      # a key but still no host: the request cannot even be built
try:
    keyed.chat("hello")
except Exception as e:
    print("no host:", type(e).__name__)
else:
    raise SystemExit("a client without a host answered")
print("staged llm.py ok")
`;
  const env = Object.fromEntries(Object.entries(process.env).filter(([k]) => !/^AMLMM_/i.test(k)));
  const r = runPython(["-I", "-c", code, file], { encoding: "utf8", env });
  assert.equal(r.status, 0, r.stderr + r.stdout);
  assert.match(r.stdout, /no key: no gateway key/);
  assert.match(r.stdout, /no host: ValueError/);
  assert.match(r.stdout, /staged llm\.py ok/);
});

// ---------------------------------------------------------------------------------- the key scan, executed

test("key scan: planted fake keys are found in every extension, in binary files and in containers, and a report never repeats the key", () => {
  const dir = tmpDir();
  const fake = {
    "sk-key": "sk-" + "x".repeat(20), "google-key": "AIza" + "x".repeat(24), "github-token": "gh" + "p_" + "x".repeat(24),
    "github-fine-grained-token": "github_pat_" + "x".repeat(24), "slack-token": "xox" + "b-" + "x".repeat(14),
    "aws-access-key-id": "AKIA" + "X".repeat(16), "private-key-block": "-----BEGIN " + "RSA PRIVATE KEY-----",
  };
  const exts = [".py", ".json", ".txt", ".tsv", ".md", ".cfg", ".ini", ".env", ".csv", ".yaml", ".yml", ".js", ".html", ".log", ".toml", ".pkl", ".npz", ".bin", ".h5ad", ".TXT", ".PY", ".bak", ""];
  const planted = [];
  for (const [rule, key] of Object.entries(fake)) {
    exts.forEach((ext, i) => {
      const file = `${rule}-${i}${ext}`;
      fs.writeFileSync(path.join(dir, file), ext === ".bin" || ext === ".pkl" ? Buffer.concat([PAD, Buffer.from(`k=${key};`), PAD]) : `token = "${key}"\n`);
      planted.push({ file, rule, key });
    });
    for (const [name, bytes] of [[`${rule}-zip.npz`, zipOf({ "a.json": Buffer.from(key) })], [`${rule}.gz`, zlib.gzipSync(Buffer.from(key))], [`${rule}-utf16.txt`, Buffer.from(key, "utf16le")]]) {
      fs.writeFileSync(path.join(dir, name), bytes);
      planted.push({ file: name, rule, key });
    }
  }
  const hits = findKeyLikeStrings(dir);
  const wrong = planted.filter((p) => !hits.some((h) => h.file === p.file && h.rule === p.rule)).map((p) => p.file);
  assert.deepEqual(wrong, [], "key-like strings the scan missed");
  assert.equal(hits.length, planted.length, "one finding per planted file");
  for (const h of hits) {
    const key = fake[h.rule];
    assert.ok(!JSON.stringify(h).includes(key.slice(0, key.length - 4)), `the report for ${h.file} repeats the key`);
    assert.ok(h.match.length < key.length + 25 && h.match.startsWith(key.slice(0, 3)), h.match);
  }
  // look-alikes are not keys
  const quiet = tmpDir();
  fs.writeFileSync(path.join(quiet, "a.py"), ["task-" + "x".repeat(20), "sk-short", "ask-" + "x".repeat(20), "AKIA" + "x".repeat(16), "AIza-short", "github_pat_short", "xoxb-1"].join("\n"));
  assert.deepEqual(findKeyLikeStrings(quiet), []);
});

// ---------------------------------------------------------------- the function the build calls, and its wiring

test("sanitizeStagedTree, the call the build makes, blanks llm.py's host and key, passes the allow-listed fallback, and fails on a planted key or private path", () => {
  const FAKE_KEY = "sk-" + "x".repeat(24);
  const mo = tmpDir();
  const real = fs.readFileSync(path.join(REPO, "pipeline", "amlmm", "llm.py"), "utf8");
  const llm = plant(mo, "pipeline/amlmm/llm.py", real);
  plant(mo, "pipeline/amlmm/scrna.py", 'CANDIDATES = ["/data/salomonis-archive/LabFiles/x"]\n');
  plant(mo, "labels/table.tsv", "a\tb\n1\t2\n");
  const notes = sanitizeStagedTree(mo);
  assert.equal(notes.length, 1);
  assert.match(notes[0], /pipeline\/amlmm\/scrna\.py.*"\/data\/salomonis-archive".*last-resort fallback/);
  assert.deepEqual(findPrivatePathHits(mo, { allow: ALLOWED_PRIVATE_PATHS }), []);
  assert.equal(fs.readFileSync(llm, "utf8"), stageLlmSource(real), "the staged llm.py is the real one passed through stageLlmSource");

  // a key and a host in the staged llm.py are blanked by the function itself (not by the caller): the build then passes
  const dirty = tmpDir();
  const dirtyLlm = plant(dirty, "pipeline/amlmm/llm.py", `DEFAULT_BASE_URL = "http://planted.chmcres.cchmc.org:4000/v1"\nDEFAULT_API_KEY = "${FAKE_KEY}"\nX = 1\n`);
  assert.deepEqual(sanitizeStagedTree(dirty), []);
  assert.equal(fs.readFileSync(dirtyLlm, "utf8"), 'DEFAULT_BASE_URL = ""  # desktop runs offline (--no-llm): no gateway host is shipped\nDEFAULT_API_KEY = ""  # desktop runs offline (--no-llm)\nX = 1\n');

  // a private path in a new file, a key in a binary file with no extension, and the same string in an allow-listed file are three different outcomes
  const extra = plant(mo, "pipeline/new_module.py", 'LOG = "/home/grace/run.log"\n');
  assert.throws(() => sanitizeStagedTree(mo), (e) => e.message.includes("pipeline/new_module.py") && e.message.includes("/home/grace") && /private-paths\.mjs/.test(e.message));
  fs.rmSync(extra);
  const keyed = plant(mo, "labels/blob", Buffer.concat([PAD, Buffer.from(FAKE_KEY), PAD]));
  assert.throws(() => sanitizeStagedTree(mo), (e) => /key-like string found in labels\/blob/.test(e.message) && !e.message.includes(FAKE_KEY.slice(0, 12)), "the error names the file and never repeats the key");
  fs.rmSync(keyed);
  plant(mo, "pipeline/other.py", 'ROOT = "/data/salomonis-archive/x"\n');
  assert.throws(() => sanitizeStagedTree(mo), /pipeline\/other\.py/, "the allow-list is for scrna.py only");
  fs.rmSync(path.join(mo, "pipeline", "other.py"));
  assert.equal(sanitizeStagedTree(mo).length, 1, "clean again");

  // it rewrites files: it must never be pointed at the sources
  for (const marker of [".git", "desktop/package.json"]) {
    const src = tmpDir();
    plant(src, "pipeline/amlmm/llm.py", real);
    plant(src, marker, "x");
    assert.throws(() => sanitizeStagedTree(src), /refusing to rewrite/);
    assert.equal(fs.readFileSync(path.join(src, "pipeline", "amlmm", "llm.py"), "utf8"), real, "nothing was rewritten");
  }
});

test("wiring: bundle-python.mjs calls the guard on the staged copy, before it checks the bundle, and no longer carries its own rules", () => {
  assert.match(SRC, /^import \{ sanitizeStagedTree \} from "\.\/private-paths\.mjs";$/m);
  const call = /^for \(const note of sanitizeStagedTree\(mo\)\) console\.log\(note\);$/m.exec(SRC);
  assert.ok(call, "a top-level statement that runs sanitizeStagedTree(mo) with the real allow-list and prints its notes");
  assert.ok(call.index > SRC.indexOf('"calibration.json"'), "after the last file is copied into mo");
  assert.ok(call.index < SRC.indexOf("if (VERIFY) {"), "before the bundle is checked");
  for (const old of ["KEYLIKE", "PRIVATE_PATHS", "KNOWN_PATH_CARRIERS"]) assert.ok(!SRC.includes(old), `${old} moved to scripts/private-paths.mjs`);
});

// --------------------------------------------------------------------------------------- unchanged build checks

test("labels/AML_clinical_metadata_CLEAN.tsv stays in the installer: the single-cell path reads it", () => {
  assert.ok(manifest.files.includes("labels/AML_clinical_metadata_CLEAN.tsv"));
  const dataio = fs.readFileSync(path.join(REPO, "pipeline", "amlmm", "dataio.py"), "utf8");
  assert.match(dataio, /"metadata":\s+"labels\/AML_clinical_metadata_CLEAN\.tsv"/);
  assert.match(dataio, /meta = _read_table\(p\["metadata"\]\)/, "load_into reads it unconditionally");
  const ingest = fs.readFileSync(path.join(REPO, "pipeline", "ingest_patient.py"), "utf8");
  assert.match(ingest, /ctx = build_context\(cfg\)/, "every single-cell run builds that context");
});

test("the build checks its own output with the bundled Python and refuses to empty a source folder", () => {
  assert.match(SRC, /"-I", "-c", code/);
  assert.match(SRC, /env: \{ PATH: path\.join\(sysRoot, "System32"\)/);
  assert.match(SRC, /pickle\.load\(f\)/);
  assert.match(SRC, /refusing to empty/);
});
