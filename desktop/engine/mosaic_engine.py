"""MOSAIC-AML desktop engine: runs one patient through pipeline/ingest_patient.py on this computer and streams
progress to the app as JSON lines on stdout.

  python mosaic_engine.py ingest --kind bulk|sc --input PATH --name NAME --out-root DIR [--run-id ID]
                                 [--mutations CSV] [--age YEARS] [--eln LABEL]

Events: {"event":"progress","stage","message","pct"} ... then {"event":"done","run_dir"} or {"event":"error","message"}.
AI narration is always off (--no-llm): nothing about the patient leaves the machine.
After the pipeline finishes, each mutation call gets a calibrated probability (calibration.json, see fit_calibration.py).
"""
import argparse, json, math, os, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIPELINE = Path(os.environ.get("MOSAIC_PIPELINE", HERE.parent.parent / "pipeline"))
ADAPTER = PIPELINE / "cohort_adapters" / "32266596_custom.json.gz"
STAGES = {"starting": 3, "loading_bulk": 8, "loading_cohort": 10, "control_gate": 18, "composition": 25, "genetic": 35, "mutation_calling": 45,
          "arbiter": 60, "drug_layer": 70, "survival": 85, "done": 100}


def emit(**kw):
    sys.stdout.write(json.dumps(kw) + "\n"); sys.stdout.flush()


def _ncdf(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _nppf(p):
    lo, hi = -10.0, 10.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if _ncdf(mid) < p else (lo, mid)
    return (lo + hi) / 2


def binormal_probability(q, auc, pi):
    """Chance of carrying the mutation for a patient at percentile q of a model's held-out scores, when only that
    model's held-out AUROC and carrier rate are stored. Carriers' and non-carriers' scores are taken as unit-variance
    normals d = sqrt(2) * Phi^-1(AUROC) apart (the binormal model). On the 929-patient comparison
    (32266596_experiments, ps_*) this kept its 90% promise: 91.4% right (pooled CV) and 90.8% (unseen cohort), versus
    93.3% / 92.1% for Platt fitted on labelled held-out scores."""
    auc = min(max(float(auc), 0.501), 0.999); pi = min(max(float(pi), 1e-4), 1 - 1e-4)
    q = min(max(float(q), 1e-4), 1 - 1e-4)
    d = math.sqrt(2.0) * _nppf(auc)
    F = lambda s: (1 - pi) * _ncdf(s) + pi * _ncdf(s - d)
    lo, hi = -12.0, 12.0 + d
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if F(mid) < q else (lo, mid)
    s = (lo + hi) / 2
    a, b = pi * math.exp(-0.5 * (s - d) ** 2), (1 - pi) * math.exp(-0.5 * s * s)
    return a / (a + b)


def _adapter_units():
    try:
        import gzip
        d = json.load(gzip.open(ADAPTER, "rt", encoding="utf-8"))
    except Exception:
        return {}, {}
    by_name, by_cat = {}, {}
    for u in d.get("units", []):
        by_name[u["name"]] = u
        for c in (u.get("replaces") or []) + (u.get("direct_categories") or []):
            by_cat.setdefault(c, u)
    return by_name, by_cat


def calibrate_report(report, cal, units=None):
    """Add `calibrated_probability` to each mutation call using the shared granularity-safe helper.
    When `ingest_patient.py` already calibrated inside the pipeline (before therapy/drug/survival ran),
    return idempotently so displayed probabilities never diverge from downstream layers (Round 4 C2 fix)."""
    if report.get("calibration_applied_in_pipeline"):
        return report
    if str(PIPELINE) not in sys.path:
        sys.path.insert(0, str(PIPELINE))
    from amlmm import calibration_utils as _calu
    preds = report.get("mutation_predictions") or []
    _, cal_meta = _calu.calibrate_predictions(preds, cal, units=units)
    report["calibration"] = cal_meta
    return report


def _name_only(path):
    """The last path component, whichever separator the report was written with (Windows or POSIX)."""
    return str(path).replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]


def stamp_report(report):
    """Final touches on every report the app stores (both input kinds):
      * schema_version (report_schema.SCHEMA_VERSION), so an old report is never read as a current one;
      * the input is named by FILE NAME only: ingest.source and provenance.source used to carry the absolute
        path, which prints in the PDF and can hold a user name or a patient identifier (Round 8 B5);
      * input_qc is always present: a pipeline that did not produce one is recorded as an unchecked input."""
    if str(PIPELINE) not in sys.path:
        sys.path.insert(0, str(PIPELINE))
    from amlmm import report_schema, input_qc
    report["schema_version"] = report_schema.SCHEMA_VERSION
    app_version = os.environ.get("MOSAIC_APP_VERSION", "").strip()
    if app_version:                       # which desktop build made this report (a viewer may be a newer build)
        report["app_version"] = app_version[:32]
    for key in ("ingest", "provenance"):
        blk = report.get(key)
        if isinstance(blk, dict) and blk.get("source"):
            blk["source"] = _name_only(blk["source"])
    if not isinstance(report.get("input_qc"), dict):
        report["input_qc"] = input_qc.unavailable("the pipeline did not produce an input quality check")
    return report


def check_report_schema(report):
    """Run report_schema.validate_patient_report on the finished report, just before it is written (Round 10). The
    validator used to run only in the tests, so a report that contradicted itself (a lower-case-symbol table passing
    the healthy-marrow gate while the input check said 'unusable') reached the user unnoticed. It NEVER raises and
    NEVER blocks the write: a problem is recorded in the new field `schema_errors` (the list of problems) and as one
    plain warning in `warnings`. A report that passes is left exactly as it is."""
    try:
        if str(PIPELINE) not in sys.path:
            sys.path.insert(0, str(PIPELINE))
        from amlmm import report_schema
        errs = [str(e) for e in report_schema.validate_patient_report(report)]
        if errs:
            report["schema_errors"] = errs
            warn = ("This report failed the engine's own consistency check (%d problem%s; the list is in "
                    "schema_errors). Treat its results with caution." % (len(errs), "" if len(errs) == 1 else "s"))
            if not isinstance(report.get("warnings"), list):
                report["warnings"] = []
            report["warnings"].append(warn)
    except Exception as e:                              # the check itself must never cost a finished run
        print("WARN report schema check skipped: %s" % e, file=sys.stderr)
    return report


def _write_in_place(path, text):
    """Overwrite `path` with `text` directly (not atomic: a reader that opens it mid-write could see a short file)."""
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())


def write_report_atomic(path, report):
    """Write patient_report.json so a reader (or a crash) never sees half a file: serialise first (a report with a
    NaN must fail before the old file is touched), write a temp file in the SAME directory, flush it to disk, then
    os.replace() it over the target (Round 8 B21).
    Windows refuses to replace a file another program holds open without delete sharing (a PDF viewer, an indexer, a
    virus scanner), even though that program would let us write to it. After five tries (about 1.5 s) the report
    that is already serialised is written to the target directly rather than abandoning a finished run; only if
    that also fails does the call fail, with the target untouched (a refused open leaves it as it was)."""
    import tempfile
    path = Path(path)
    text = json.dumps(report, allow_nan=False, default=str)
    fd, tmp = tempfile.mkstemp(prefix=path.name + ".", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        for attempt in range(5):                  # Windows: a virus scanner or a reader can hold the target briefly
            try:
                os.replace(tmp, path)
                break
            except PermissionError:
                if attempt == 4:
                    _write_in_place(path, text)   # still locked: overwrite in place; raises if that is refused too
                    try:
                        os.unlink(tmp)            # the temp copy is surplus now; failing to delete it must not fail the run
                    except OSError:
                        pass
                    break
                time.sleep(0.1 * (attempt + 1))
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def _opt(flag, val):
    s = str(val)
    return [f"{flag}={s}"] if s.startswith("-") else [flag, s]


def ingest_cmd(a, python):
    cmd = [python, str(PIPELINE / "ingest_patient.py"), *_opt("--name", a.name),
           *_opt("--out-root", a.out_root), *_opt("--run-id", a.run_id),
           "--no-llm", "--dataset", "desktop"]
    cmd += _opt("--bulk", a.input) if a.kind == "bulk" else _opt("--sample", a.input)
    if getattr(a, "bulk_column", None) and a.kind == "bulk":
        cmd += _opt("--bulk-column", a.bulk_column)
    if a.mutations:
        cmd += _opt("--mutations", a.mutations)
    if getattr(a, "vcf", None):
        cmd += _opt("--vcf", a.vcf)
    if getattr(a, "maf", None):
        cmd += _opt("--maf", a.maf)
    if getattr(a, "fusions", None):
        cmd += _opt("--fusions", a.fusions)
    if getattr(a, "bam", None):
        cmd += _opt("--bam", a.bam)
    if getattr(a, "read_evidence", None):
        cmd += _opt("--read-evidence", a.read_evidence)
    if a.eln:
        cmd += _opt("--eln", a.eln)
    if a.age is not None:
        cmd += _opt("--age", a.age)
    if getattr(a, "sex", None):
        cmd += _opt("--sex", a.sex)
    if getattr(a, "wbc", None) is not None:
        cmd += _opt("--wbc", a.wbc)
    if getattr(a, "blasts_bm", None) is not None:
        cmd += _opt("--blasts-bm", a.blasts_bm)
    if getattr(a, "blasts_pb", None) is not None:
        cmd += _opt("--blasts-pb", a.blasts_pb)
    if getattr(a, "induction", None):
        cmd += _opt("--induction", a.induction)
    if getattr(a, "disease_stage", None):
        cmd += _opt("--disease-stage", a.disease_stage)
    if getattr(a, "force_aml", False):
        cmd += ["--force-aml"]
    if getattr(a, "cohort_adapter", None):
        cmd += _opt("--cohort-adapter", a.cohort_adapter)
    return cmd


def ingest(a):
    import signal
    if not os.path.exists(a.input):
        emit(event="error", message="input not found: %s" % a.input); return 1
    run_dir = Path(a.out_root) / a.run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    status = run_dir / "status.json"
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    proc = None
    def _terminate_child(*_args):
        if proc is not None and proc.poll() is None:
            try:
                proc.terminate()
                proc.wait(timeout=3)
            except Exception:
                try:
                    proc.kill()
                except Exception:
                    pass
        sys.exit(143)
    prev_term = signal.signal(signal.SIGTERM, _terminate_child)
    prev_int = signal.signal(signal.SIGINT, _terminate_child)
    with open(run_dir / "engine.log", "w", encoding="utf-8") as log:
        try:
            proc = subprocess.Popen(ingest_cmd(a, sys.executable), cwd=str(PIPELINE), stdout=log, stderr=subprocess.STDOUT, env=env)
            emit(event="progress", stage="starting", message="starting analysis", pct=2)
            last = None
            while proc.poll() is None:
                time.sleep(0.4)
                try:
                    s = json.loads(status.read_text(encoding="utf-8"))
                except Exception:
                    continue
                key = (s.get("step"), s.get("message"))
                if key != last and s.get("state") == "running":
                    last = key; emit(event="progress", stage=s.get("step"), message=s.get("message", ""), pct=STAGES.get(s.get("step"), 50))
        finally:
            signal.signal(signal.SIGTERM, prev_term)
            signal.signal(signal.SIGINT, prev_int)
            if proc is not None and proc.poll() is None:
                try:
                    proc.terminate()
                    proc.wait(timeout=3)
                except Exception:
                    try:
                        proc.kill()
                    except Exception:
                        pass
    rep = run_dir / "patient_report.json"
    if proc.returncode != 0 or not rep.exists():
        msg = None
        try:
            s = json.loads(status.read_text(encoding="utf-8"))
            msg = s.get("message") if s.get("state") == "error" else None
        except Exception:
            pass
        tail = (run_dir / "engine.log").read_text(encoding="utf-8", errors="replace").strip().splitlines()[-1:] or ["no output"]
        emit(event="error", message=msg or tail[0]); return 1
    try:
        cal = json.loads((HERE / "calibration.json").read_text(encoding="utf-8"))
    except Exception:
        cal = None
    report = calibrate_report(json.loads(rep.read_text(encoding="utf-8")), cal)
    report.setdefault("clinical_supplied", {
        "age": a.age, "eln": a.eln, "sex": getattr(a, "sex", None), "wbc": getattr(a, "wbc", None),
        "blasts_bm": getattr(a, "blasts_bm", None), "blasts_pb": getattr(a, "blasts_pb", None),
        "induction": getattr(a, "induction", None), "disease_stage": getattr(a, "disease_stage", None),
        "force_aml": bool(getattr(a, "force_aml", False)),
    })
    write_report_atomic(rep, check_report_schema(stamp_report(report)))
    emit(event="progress", stage="done", message="finished", pct=100)
    emit(event="done", run_dir=str(run_dir)); return 0


def main(argv=None):
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("ingest")
    g.add_argument("--kind", choices=["bulk", "sc"], required=True); g.add_argument("--input", required=True)
    g.add_argument("--name", required=True); g.add_argument("--out-root", required=True); g.add_argument("--run-id", default="run")
    g.add_argument("--bulk-column", default=None)
    g.add_argument("--mutations", default=""); g.add_argument("--age", type=float, default=None); g.add_argument("--eln", default=None)
    g.add_argument("--vcf", default=None); g.add_argument("--maf", default=None); g.add_argument("--fusions", default=None)
    g.add_argument("--bam", default=None); g.add_argument("--read-evidence", default=None)
    g.add_argument("--sex", default=None); g.add_argument("--wbc", type=float, default=None)
    g.add_argument("--blasts-bm", type=float, default=None); g.add_argument("--blasts-pb", type=float, default=None)
    g.add_argument("--induction", default=None)
    g.add_argument("--disease-stage", default=None, choices=["denovo", "relapse", "secondary"])
    g.add_argument("--force-aml", action="store_true")
    g.add_argument("--cohort-adapter", default=None)
    a = ap.parse_args(argv)
    return ingest(a)


if __name__ == "__main__":
    sys.exit(main())
