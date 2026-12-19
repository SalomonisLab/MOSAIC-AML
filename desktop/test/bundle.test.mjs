// What scripts/bundle-python.mjs puts in the installer, checked on the repository itself (no copying, no Electron):
// the module list it computes, and the "no private path" rule. The full proof (build the bundle, then run it with its
// own Python and PATH limited to System32) is the build script's final check and the CI smoke test.
import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";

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

function closure() {
  const m = /const CLOSURE = String\.raw`([\s\S]*?)`;\n/.exec(SRC);
  assert.ok(m, "bundle-python.mjs has no CLOSURE script");
  const pkls = manifest.files.filter((r) => /^pipeline[\\/][^\\/]+\.pkl$/i.test(r)).map((r) => path.join(REPO, r));
  const r = spawnSync(PY[0], [...PY[1], "-I", "-c", m[1], path.join(REPO, "pipeline"), JSON.stringify(["ingest_patient"]), JSON.stringify(pkls)],
    { encoding: "utf8", maxBuffer: 64 << 20 });
  assert.equal(r.status, 0, r.stderr);
  return JSON.parse(r.stdout);
}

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

test("the only shipped file that carries a developer path is the documented fallback in scrna.py", { skip: SKIP }, () => {
  const { files } = closure();
  const shipped = [...files.map((f) => path.join("pipeline", f)), ...manifest.files, "desktop/engine/mosaic_engine.py", "desktop/engine/calibration.json"];
  const carriers = shipped.filter((rel) => {
    const text = fs.readFileSync(path.join(REPO, rel)).toString("latin1");
    return /C:[\\/]+Users[\\/]+krog5w/i.test(text) || /\/data\/salomonis-archive/.test(text);
  }).map((r) => r.split(path.sep).join("/"));
  assert.deepEqual(carriers, ["pipeline/amlmm/scrna.py"]);
  assert.match(SRC, /KNOWN_PATH_CARRIERS = new Map\(\[\s*\["pipeline\/amlmm\/scrna\.py",/);
  assert.equal((SRC.match(/\["pipeline\//g) || []).length, 1, "no other file may be allowed to carry a private path");
  assert.match(SRC, /throw new Error\(`these shipped files carry a private path/);
});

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
