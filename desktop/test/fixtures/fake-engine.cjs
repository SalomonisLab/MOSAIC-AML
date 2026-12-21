// A stand-in for desktop/engine/mosaic_engine.py, run by node instead of Python: it takes the same arguments
// (python.args + engine + "ingest" + --flag=value ...) and prints JSON-line events on stdout, like the real one.
// The mode comes from --name=<mode> (anything else behaves like "ok").
const fs = require("fs");
const path = require("path");
const { spawn } = require("child_process");

const arg = (k) => { const a = process.argv.find((x) => x.startsWith(`--${k}=`)); return a ? a.slice(k.length + 3) : null; };
const emit = (o) => process.stdout.write(JSON.stringify(o) + "\n");
const mode = arg("name");
const outRoot = arg("out-root");
const pidFile = (n) => path.join(outRoot, n);

if (mode === "crash") {
  process.stderr.write("Traceback (most recent call last):\n  File \"x.py\", line 1\nValueError: boom\n");
  process.exit(3);
} else if (mode === "engine-error") {
  emit({ event: "progress", stage: "starting", message: "starting analysis", pct: 2 });
  emit({ event: "error", message: "input not found: x.tsv" });
  process.exit(1);
} else if (mode === "silent-exit") {
  process.exit(0);
} else if (/^flaky-\d+$/.test(String(mode))) {
  // "flaky-N": the first N starts stop the way an unfinished install makes them stop (Python's standard library not copied yet),
  // the next one works. The number of starts is kept in attempts.txt next to the run.
  const f = pidFile("attempts.txt");
  const n = (fs.existsSync(f) ? Number(fs.readFileSync(f, "utf8")) : 0) + 1;
  fs.writeFileSync(f, String(n));
  if (n <= Number(mode.slice(6))) {
    process.stderr.write("Traceback (most recent call last):\n  File \"mosaic_engine.py\", line 3, in <module>\nModuleNotFoundError: No module named 'urllib'\n");
    process.exit(1);
  }
  emit({ event: "progress", stage: "starting", message: "starting analysis", pct: 2 });
  emit({ event: "done", run_dir: path.join(outRoot || "", "run") });
} else if (mode === "hang" || mode === "hang-tree") {
  fs.writeFileSync(pidFile("pid.txt"), String(process.pid));
  if (mode === "hang-tree") {
    spawn(process.execPath, ["-e", `require("fs").writeFileSync(${JSON.stringify(pidFile("grandchild.txt"))}, String(process.pid)); setInterval(() => {}, 1000);`],
          { stdio: "ignore", windowsHide: true });
  }
  emit({ event: "progress", stage: "composition", message: "assigning cells", pct: 25 });
  setInterval(() => {}, 1000);                         // never prints again, never exits
} else if (mode === "chatty") {
  fs.writeFileSync(pidFile("pid.txt"), String(process.pid));
  let n = 0;
  setInterval(() => emit({ event: "progress", stage: "survival", message: `tick ${++n}`, pct: 50 }), 80);
} else {
  emit({ event: "progress", stage: "args", message: JSON.stringify(process.argv.slice(2)), pct: 1 });
  emit({ event: "progress", stage: "env", message: JSON.stringify({ MOSAIC_PIPELINE: process.env.MOSAIC_PIPELINE || null,
    PYTHONIOENCODING: process.env.PYTHONIOENCODING || null, PYTHONNOUSERSITE: process.env.PYTHONNOUSERSITE || null,
    PYTHONPATH: process.env.PYTHONPATH || null }), pct: 2 });
  process.stdout.write("a stray print() from some library\n");   // not JSON: must be ignored
  process.stdout.write("{not json either\n");
  emit({ event: "progress", stage: "drug_layer", message: "scoring drugs", pct: 70 });
  emit({ event: "done", run_dir: path.join(outRoot || "", "run") });
}
