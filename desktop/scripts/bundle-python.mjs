// Assemble resources/ for the installer from files already on this computer (nothing is downloaded):
//   resources/python   the local Python 3.12 (interpreter, DLLs, standard library) plus only the site-packages a
//                      traced analysis imports (engine/trace_manifest.json) and the packages they depend on
//   resources/mosaic   the pipeline modules an analysis can import (found by reading the imports from
//                      pipeline/ingest_patient.py, plus the modules the shipped model pickles need to load), the
//                      desktop engine, and the data files the traced runs opened. Research, training and benchmark
//                      scripts, shell/PowerShell files and everything else in pipeline/ stay out of the installer.
// After assembling, the bundle is checked with its own Python (PATH limited to System32): every model file is
// unpickled and the engine's modules are imported. Any file that carries a developer's private path is a build error
// unless it is listed in KNOWN_PATH_CARRIERS.
// Usage: node scripts/bundle-python.mjs [--python C:\path\to\Python312] [--out DIR] [--no-verify]
import fs from "node:fs";
import path from "node:path";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const DESKTOP = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const REPO = path.resolve(DESKTOP, "..");
const argOf = (flag) => { const i = process.argv.indexOf(flag); return i > 0 ? process.argv[i + 1] : null; };
const OUT = argOf("--out") ? path.resolve(argOf("--out")) : path.join(DESKTOP, "resources");
const PY = argOf("--python")
  || execFileSync("py", ["-3.12", "-c", "import sys;print(sys.base_prefix)"], { encoding: "utf8" }).trim();
const VERIFY = !process.argv.includes("--no-verify");
const manifest = JSON.parse(fs.readFileSync(path.join(DESKTOP, "engine", "trace_manifest.json"), "utf8"));

const SKIP_STDLIB = new Set(["test", "idlelib", "tkinter", "turtledemo", "ensurepip", "lib2to3", "site-packages", "__pycache__", "venv", "pydoc_data"]);
const copy = (src, dst, filter = () => true) => fs.cpSync(src, dst, { recursive: true, dereference: true, filter });
const noCache = (p) => !p.includes(`${path.sep}__pycache__`) && !p.endsWith(".pyc") && !/\.(ps1|sh)$/i.test(p);

if (OUT === DESKTOP || OUT === REPO || DESKTOP.startsWith(OUT + path.sep)) throw new Error(`refusing to empty ${OUT}: it holds the sources`);
fs.rmSync(OUT, { recursive: true, force: true });
const pyOut = path.join(OUT, "python");
fs.mkdirSync(pyOut, { recursive: true });

// interpreter and runtime DLLs
for (const f of fs.readdirSync(PY)) {
  if (/\.(exe|dll)$/i.test(f) && !/^pythonw?_?d/i.test(f)) fs.copyFileSync(path.join(PY, f), path.join(pyOut, f));
}
copy(path.join(PY, "DLLs"), path.join(pyOut, "DLLs"), (p) => !/tcl|tk8|_tkinter/i.test(path.basename(p)));
copy(path.join(PY, "Lib"), path.join(pyOut, "Lib"), (p) => {
  const rel = path.relative(path.join(PY, "Lib"), p).split(path.sep);
  return !SKIP_STDLIB.has(rel[0]) && noCache(p);
});

// site-packages: traced modules + their declared dependencies, resolved by the local Python itself
const resolver = `
import json, sys, importlib.metadata as md
mods = json.loads(sys.argv[1]); top = md.packages_distributions()
want, seen = set(), set()
for m in mods:
    for d in top.get(m, []): want.add(d)
def req(d):
    try: rs = md.requires(d) or []
    except md.PackageNotFoundError: return []
    out = []
    for r in rs:
        if "extra ==" in r: continue
        name = r.split(";")[0].strip().split(" ")[0]
        for ch in "<>=!~[(": name = name.split(ch)[0]
        out.append(name.strip())
    return out
stack = list(want)
while stack:
    d = stack.pop()
    if d.lower() in seen: continue
    seen.add(d.lower()); stack += req(d)
files = set()
for d in seen:
    try: dist = md.distribution(d)
    except md.PackageNotFoundError: continue
    for f in dist.files or []:
        parts = str(f).replace("\\\\", "/").split("/")
        if parts[0] in ("..",) : continue
        files.add(parts[0])
print(json.dumps(sorted(files)))
`;
const tops = JSON.parse(execFileSync(path.join(PY, "python.exe"), ["-c", resolver, JSON.stringify(manifest.modules)], { encoding: "utf8" }));
const site = path.join(PY, "Lib", "site-packages");
const siteOut = path.join(pyOut, "Lib", "site-packages");
fs.mkdirSync(siteOut, { recursive: true });
for (const t of tops) {
  const src = path.join(site, t);
  if (fs.existsSync(src)) copy(src, path.join(siteOut, t), (p) => noCache(p) && !/[\\/]tests?[\\/]/.test(path.relative(site, p)));
}

// Which pipeline modules can an analysis import? Start at ingest_patient.py and follow every import statement
// (including those inside functions) to modules that live in pipeline/. The shipped model pickles name classes too
// (amlmm.survival.coxph, amlmm.drug.features, ...) that no import statement mentions, and they must be importable
// when the pickle is loaded, so every module a pickle refers to is a starting point as well. Read with the local
// Python's own parser and unpickler (the pickles are only scanned: no class is built, nothing is run).
const CLOSURE = String.raw`
import ast, json, os, pickle, sys

pipe = os.path.abspath(sys.argv[1])
roots = json.loads(sys.argv[2])
pickles = json.loads(sys.argv[3])


def modfile(name):
    p = os.path.join(pipe, *name.split("."))
    if os.path.isfile(p + ".py"):
        return p + ".py"
    if os.path.isfile(os.path.join(p, "__init__.py")):
        return os.path.join(p, "__init__.py")
    return None


def with_parents(name):
    parts = name.split(".")
    for i in range(1, len(parts) + 1):
        f = modfile(".".join(parts[:i]))
        if f:
            yield ".".join(parts[:i]), f


def package_of(path):
    rel = os.path.relpath(os.path.dirname(path), pipe)
    return "" if rel == "." else rel.replace(os.sep, ".")


class _Stub:
    def __new__(cls, *a, **k): return object.__new__(cls)
    def __init__(self, *a, **k): pass
    def __setstate__(self, s): pass
    def __call__(self, *a, **k): return _Stub()


def pickled_modules(path):
    mods, cache = set(), {}
    class Rec(pickle.Unpickler):
        def find_class(self, module, name):
            mods.add(module)
            return cache.setdefault((module, name), type(name, (_Stub,), {}))
    with open(path, "rb") as f:
        Rec(f).load()
    return mods


seen, stack = {}, []


def add(name):
    for n, f in with_parents(name):
        if f not in seen:
            seen[f] = n
            stack.append(f)


from_pickles = {}
for p in pickles:
    mine = sorted(m for m in pickled_modules(p) if modfile(m))
    from_pickles[os.path.basename(p)] = mine
    roots += mine
for r in roots:
    add(r)
while stack:
    f = stack.pop()
    tree = ast.parse(open(f, encoding="utf-8").read(), filename=f)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                add(a.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = package_of(f).split(".") if package_of(f) else []
                base = base[: len(base) - (node.level - 1)] if node.level > 1 else base
                mod = ".".join(base + ([node.module] if node.module else []))
            else:
                mod = node.module or ""
            if mod:
                add(mod)
            for a in node.names:
                if a.name != "*":
                    add((mod + "." if mod else "") + a.name)
print(json.dumps({"files": sorted(os.path.relpath(f, pipe).replace(os.sep, "/") for f in seen), "from_pickles": from_pickles}))
`;
const asPosix = (p) => p.split(path.sep).join("/");
const isPickle = (rel) => /^pipeline[\\/][^\\/]+\.pkl$/i.test(rel);
const closure = JSON.parse(execFileSync(path.join(PY, "python.exe"), ["-I", "-c", CLOSURE, path.join(REPO, "pipeline"),
  JSON.stringify(["ingest_patient"]), JSON.stringify(manifest.files.filter(isPickle).map((r) => path.join(REPO, r)))],
  { encoding: "utf8", maxBuffer: 64 << 20 }));
const pipelineFiles = new Set(closure.files);
for (const rel of manifest.files) if (/^pipeline[\\/][^\\/]+\.py$/i.test(rel)) pipelineFiles.add(asPosix(rel).replace(/^pipeline\//, ""));

// MOSAIC code (only those modules) and the data files a real run opened
const mo = path.join(OUT, "mosaic");
for (const rel of [...pipelineFiles].sort()) {
  const src = path.join(REPO, "pipeline", rel), dst = path.join(mo, "pipeline", rel);
  if (!fs.existsSync(src)) throw new Error(`pipeline module missing from repository: pipeline/${rel}`);
  fs.mkdirSync(path.dirname(dst), { recursive: true }); fs.copyFileSync(src, dst);
}
fs.mkdirSync(path.join(mo, "desktop", "engine"), { recursive: true });
fs.copyFileSync(path.join(DESKTOP, "engine", "mosaic_engine.py"), path.join(mo, "desktop", "engine", "mosaic_engine.py"));
for (const rel of manifest.files) {
  if (/(^|[\\/])(runs|inbox)[\\/]/.test(rel) || /desktop[\\/]/.test(rel) && !/engine[\\/]calibration\.json$/.test(rel)) continue;
  const src = path.join(REPO, rel);
  if (!noCache(src)) continue;
  if (!fs.existsSync(src)) {
    throw new Error(`Required manifest file missing from repository: ${rel} (${src})`);
  }
  if (fs.statSync(src).isDirectory()) continue;
  const dst = path.join(mo, rel); fs.mkdirSync(path.dirname(dst), { recursive: true }); fs.copyFileSync(src, dst);
}
fs.copyFileSync(path.join(DESKTOP, "engine", "calibration.json"), path.join(mo, "desktop", "engine", "calibration.json"));

// Ensure the desktop build never ships any API key or secret token in bundled text files.
const llm = path.join(mo, "pipeline", "amlmm", "llm.py");
if (fs.existsSync(llm)) {
  fs.writeFileSync(llm, fs.readFileSync(llm, "utf8").replace(/^DEFAULT_API_KEY\s*=.*$/m, 'DEFAULT_API_KEY = ""  # desktop runs offline (--no-llm)'));
}
const KEYLIKE = /\b(sk-[A-Za-z0-9_-]{16,}|AIza[0-9A-Za-z_-]{20,}|ghp_[A-Za-z0-9]{20,}|xox[bp]-[A-Za-z0-9-]{10,})/;
const moFiles = fs.readdirSync(mo, { withFileTypes: true, recursive: true }).filter((e) => e.isFile())
  .map((e) => path.join(e.parentPath ?? e.path, e.name));
for (const f of moFiles) {
  if (!/\.(py|json|txt|tsv|md|cfg|ini|env)$/i.test(f)) continue;
  if (KEYLIKE.test(fs.readFileSync(f, "utf8"))) throw new Error(`key-like string found in ${path.relative(OUT, f)}; not bundling`);
}

// No file in the installer may carry a developer's private path (checked in every shipped file, binary ones too).
// A module that is imported at run time cannot simply be dropped, so the few that carry one are named here with the reason.
const PRIVATE_PATHS = [/C:[\\/]+Users[\\/]+krog5w/i, /\/data\/salomonis-archive/];
const KNOWN_PATH_CARRIERS = new Map([
  ["pipeline/amlmm/scrna.py", "last-resort fallback for the cellHarmony marrow reference on the lab cluster; the copy shipped under engine-code/ is found first"],
]);
const carriers = moFiles.map((f) => asPosix(path.relative(mo, f)))
  .filter((rel) => { const text = fs.readFileSync(path.join(mo, rel)).toString("latin1"); return PRIVATE_PATHS.some((re) => re.test(text)); });
const unexpected = carriers.filter((rel) => !KNOWN_PATH_CARRIERS.has(rel));
if (unexpected.length) throw new Error(`these shipped files carry a private path (C:\\Users\\krog5w... or /data/salomonis-archive...); remove them from the bundle or fix them: ${unexpected.join(", ")}`);
for (const rel of carriers) console.log(`note: ${rel} still carries a lab path: ${KNOWN_PATH_CARRIERS.get(rel)}`);

const size = (d) => fs.readdirSync(d, { withFileTypes: true, recursive: true }).filter((e) => e.isFile())
  .reduce((s, e) => s + fs.statSync(path.join(e.parentPath ?? e.path, e.name)).size, 0);
console.log(`python ${(size(pyOut) / 1e6).toFixed(0)} MB (${tops.length} site-packages entries), mosaic ${(size(mo) / 1e6).toFixed(0)} MB, `
  + `${pipelineFiles.size} pipeline modules (of ${fs.readdirSync(path.join(REPO, "pipeline"), { recursive: true }).filter((f) => /\.py$/i.test(f) && !/__pycache__/.test(f)).length} in the repository)`);
for (const [pkl, mods] of Object.entries(closure.from_pickles)) if (mods.length) console.log(`  ${pkl} needs ${mods.join(", ")}`);

// Prove the bundle works on its own: the bundled Python, with nothing on PATH but System32, unpickles every shipped
// model and imports the engine's modules (the first thing the CI smoke test does, here at build time).
if (VERIFY) {
  const sysRoot = process.env.SystemRoot || process.env.SYSTEMROOT || "C:\\Windows";
  const code = String.raw`
import pickle, sys
sys.path.insert(0, sys.argv[1])
for p in sys.argv[2:]:
    with open(p, "rb") as f:
        pickle.load(f)
import ingest_patient, predict_drugs, survival_layer, control_gate, bulk_fusion_gate_layer, sc_mil_gate, clinical_response_layer
from amlmm.modalities import vcf_fusion_ingest
print("bundle check ok: %d model files unpickled, engine modules imported" % (len(sys.argv) - 2))
`;
  const models = manifest.files.filter(isPickle).map((r) => path.join(mo, r));
  process.stdout.write(execFileSync(path.join(pyOut, "python.exe"), ["-I", "-c", code, path.join(mo, "pipeline"), ...models],
    { cwd: OUT, encoding: "utf8", env: { PATH: path.join(sysRoot, "System32"), SystemRoot: sysRoot }, maxBuffer: 16 << 20 }));
}
