"""Record what a real analysis needs, for packaging: every file opened under the repo and every top-level module
imported from site-packages. Runs pipeline/ingest_patient.py in-process with an audit hook.
  py -3.12 trace_run.py <manifest.json> -- <ingest_patient.py arguments>
Several runs can write to the same manifest; their contents are merged.
"""
import json, os, sys, runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
PIPE = REPO / "pipeline"


def main():
    out = Path(sys.argv[1]).resolve(); args = sys.argv[sys.argv.index("--") + 1:]
    opened = set()
    repo = str(REPO).lower()

    def hook(event, a):
        if event == "open" and a and isinstance(a[0], (str, bytes, os.PathLike)):
            p = os.path.abspath(os.fsdecode(a[0]))
            if p.lower().startswith(repo):
                opened.add(p)
    sys.addaudithook(hook)
    sys.path.insert(0, str(PIPE)); os.chdir(PIPE)
    sys.argv = [str(PIPE / "ingest_patient.py")] + args
    code = 0
    try:
        runpy.run_path(str(PIPE / "ingest_patient.py"), run_name="__main__")
    except SystemExit as e:
        code = e.code or 0
    site = [p for p in sys.path if p.endswith("site-packages")]
    mods = set()
    for name, m in list(sys.modules.items()):
        f = getattr(m, "__file__", None) or ""
        if any(f.startswith(s) for s in site):
            mods.add(name.split(".")[0])
    old = json.loads(out.read_text()) if out.exists() else {"files": [], "modules": []}
    rel = sorted(set(old["files"]) | {os.path.relpath(p, REPO) for p in opened})
    json.dump({"files": rel, "modules": sorted(set(old["modules"]) | mods)}, open(out, "w"), indent=1)
    print("traced: %d files, %d modules, exit %s" % (len(rel), len(mods), code))


if __name__ == "__main__":
    main()
