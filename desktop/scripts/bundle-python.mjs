// Assemble resources/ for the installer from files already on this computer (nothing is downloaded):
//   resources/python   the local Python 3.12 (interpreter, DLLs, standard library) plus only the site-packages a
//                      traced analysis imports (engine/trace_manifest.json) and the packages they depend on
//   resources/mosaic   pipeline code, the desktop engine, and the data files the traced runs opened
// Usage: node scripts/bundle-python.mjs [--python C:\path\to\Python312]
import fs from "node:fs";
import path from "node:path";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const DESKTOP = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const REPO = path.resolve(DESKTOP, "..");
const OUT = path.join(DESKTOP, "resources");
const arg = process.argv.indexOf("--python");
const PY = arg > 0 ? process.argv[arg + 1]
  : execFileSync("py", ["-3.12", "-c", "import sys;print(sys.base_prefix)"], { encoding: "utf8" }).trim();
const manifest = JSON.parse(fs.readFileSync(path.join(DESKTOP, "engine", "trace_manifest.json"), "utf8"));

const SKIP_STDLIB = new Set(["test", "idlelib", "tkinter", "turtledemo", "ensurepip", "lib2to3", "site-packages", "__pycache__", "venv", "pydoc_data"]);
const copy = (src, dst, filter = () => true) => fs.cpSync(src, dst, { recursive: true, dereference: true, filter });
const noCache = (p) => !p.includes(`${path.sep}__pycache__`) && !p.endsWith(".pyc");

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

// MOSAIC code and the data files a real run opened (exclude offline training/bakeoff scripts)
const mo = path.join(OUT, "mosaic");
copy(path.join(REPO, "pipeline"), path.join(mo, "pipeline"), (p) => noCache(p)
  && !/[\\/](runs|scratchpad|nn_bakeoff)[\\/]/.test(p)
  && !/(^|[\\/])(train_|bench_|eval_|debug_)/i.test(path.basename(p))
  && !/\.(pkl|npz|gz|joblib|json|tsv|txt|csv)$/i.test(p));          // code only; data files come from the manifest
copy(path.join(DESKTOP, "engine"), path.join(mo, "desktop", "engine"), (p) => noCache(p) && !/test_|trace_|fit_/.test(path.basename(p)));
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
fs.writeFileSync(llm, fs.readFileSync(llm, "utf8").replace(/^DEFAULT_API_KEY\s*=.*$/m, 'DEFAULT_API_KEY = ""  # desktop runs offline (--no-llm)'));
const KEYLIKE = /\b(sk-[A-Za-z0-9_-]{16,}|AIza[0-9A-Za-z_-]{20,}|ghp_[A-Za-z0-9]{20,}|xox[bp]-[A-Za-z0-9-]{10,})/;
for (const e of fs.readdirSync(mo, { withFileTypes: true, recursive: true })) {
  if (!e.isFile() || !/\.(py|json|txt|tsv|md|cfg|ini|env)$/i.test(e.name)) continue;
  const f = path.join(e.parentPath ?? e.path, e.name);
  if (KEYLIKE.test(fs.readFileSync(f, "utf8"))) throw new Error(`key-like string found in ${path.relative(OUT, f)}; not bundling`);
}

const size = (d) => fs.readdirSync(d, { withFileTypes: true, recursive: true }).filter((e) => e.isFile())
  .reduce((s, e) => s + fs.statSync(path.join(e.parentPath ?? e.path, e.name)).size, 0);
console.log(`python ${(size(pyOut) / 1e6).toFixed(0)} MB (${tops.length} site-packages entries), mosaic ${(size(mo) / 1e6).toFixed(0)} MB`);
