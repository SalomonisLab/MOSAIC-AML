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
    """Add `calibrated_probability` (chance the gene is mutated) to each mutation call.
    Shipped-caller calls: Platt map fitted on external labelled patients (calibration.json).
    Cohort-adapter calls: binormal map from the adapter model's own held-out AUROC and carrier rate.
    Anything else gets None with the reason."""
    cats = (cal or {}).get("categories", {})
    by_name, by_cat = units if units is not None else _adapter_units()
    used_oof_platt = False
    used_external_cal = False
    for r in report.get("mutation_predictions") or []:
        src, p = str(r.get("source", "")), r.get("probability")
        conf = str(r.get("confidence", ""))
        ca = r.get("cohort_adapter") or {}
        shipped = src.startswith("bulk_rna (BeatAML-trained") and "re-referenced" not in src
        c = cats.get(r.get("mutation"))
        # Attach true external AUROC whenever measured in calibration.json (honest separation from BeatAML CV AUROC!)
        if c and isinstance(c.get("auroc"), (int, float)):
            r["external_auroc"] = round(float(c["auroc"]), 3)
            r["external_n"] = c.get("n")
            r["external_carriers"] = c.get("carriers")
        # Never overwrite abstained low-accuracy categories with an external calibration curve
        if conf.startswith("abstain"):
            r["calibrated_probability"] = None
            r["calibration_scope"] = "abstained"
            r["calibration_basis"] = r.get("calibration_basis") or "abstained: model CV accuracy below reliability floor"
            continue
        # Prefer monotone external calibration (TCGA + 32266596) when available and positive-slope (a > 0, AUROC >= 0.60);
        # otherwise fall back to BeatAML internal OOF Platt explicitly tagged as internal-only!
        if shipped and c and float(c.get("a", 0.0)) > 0 and float(c.get("auroc", 1.0)) >= 0.60 and isinstance(p, (int, float)):
            q = min(max(float(p), 0.001), 0.999)
            r["calibrated_probability"] = round(1.0 / (1.0 + math.exp(-(c["a"] * math.log(q / (1 - q)) + c["b"]))), 4)
            r["calibration_scope"] = "external"
            r["calibration_basis"] = "chance %s is mutated; fitted on %d external patients (%d carriers, ext AUROC %.2f)" % (
                c["gene"], c["n"], c["carriers"], float(c.get("auroc", 0.0)))
            used_external_cal = True
            continue
        if shipped and isinstance(r.get("calibrated_probability"), (int, float)):
            r["calibration_scope"] = "internal_beataml_only"
            used_oof_platt = True
            continue
        r["calibrated_probability"] = None
        if not isinstance(p, (int, float)):
            r["calibration_basis"] = "no score"
            continue
        if src.startswith("cohort adapter") or "re-referenced" in src:
            u = by_name.get(ca.get("unit")) or by_cat.get(r.get("mutation"))
            auc = None if u is None else (u.get("cv_auroc") if src.startswith("cohort adapter") else u.get("shipped_auroc"))
            if u and auc and u.get("n"):
                r["calibrated_probability"] = round(binormal_probability(p, auc, u["n_pos"] / u["n"]), 4)
                r["calibration_scope"] = "cohort_adapter_binormal"
                r["calibration_basis"] = ("chance %s is present; from the cohort model's held-out AUROC %.2f and carrier rate "
                                          "%d/%d (binormal)" % (u["name"], auc, u["n_pos"], u["n"]))
            else:
                r["calibration_basis"] = "cohort-adapter call without a stored held-out accuracy"
            continue
        r["calibration_scope"] = "uncalibrated"
        r["calibration_basis"] = "too few carriers in the external cohorts to calibrate"
    if used_external_cal and used_oof_platt:
        report["calibration"] = {
            "method": "hybrid_external_plus_oof_platt",
            "basis": "External Platt (TCGA-LAML + 32266596) where validated; BeatAML internal OOF Platt (marked internal-only) for the remaining categories.",
            "external_validation": (cal or {}).get("meta"),
        }
    elif used_oof_platt and not used_external_cal:
        report["calibration"] = {
            "method": "oof_platt",
            "basis": "BeatAML2 internal out-of-fold Platt (monotone a > 0, cohort-standardized score)",
            "external_validation": (cal or {}).get("meta"),
        }
    else:
        report["calibration"] = (cal or {}).get("meta")
    return report


def ingest_cmd(a, python):
    cmd = [python, str(PIPELINE / "ingest_patient.py"), "--name", a.name, "--out-root", a.out_root, "--run-id", a.run_id,
           "--no-llm", "--dataset", "desktop"]
    cmd += ["--bulk", a.input] if a.kind == "bulk" else ["--sample", a.input]
    if getattr(a, "bulk_column", None) and a.kind == "bulk":
        cmd += ["--bulk-column", a.bulk_column]
    if a.mutations:
        cmd += ["--mutations", a.mutations]
    if getattr(a, "vcf", None):
        cmd += ["--vcf", a.vcf]
    if getattr(a, "maf", None):
        cmd += ["--maf", a.maf]
    if getattr(a, "fusions", None):
        cmd += ["--fusions", a.fusions]
    if a.eln:
        cmd += ["--eln", a.eln]
    if a.age is not None:
        cmd += ["--age", str(a.age)]
    if getattr(a, "sex", None):
        cmd += ["--sex", a.sex]
    if getattr(a, "wbc", None) is not None:
        cmd += ["--wbc", str(a.wbc)]
    if getattr(a, "blasts_bm", None) is not None:
        cmd += ["--blasts-bm", str(a.blasts_bm)]
    if getattr(a, "blasts_pb", None) is not None:
        cmd += ["--blasts-pb", str(a.blasts_pb)]
    if getattr(a, "induction", None):
        cmd += ["--induction", a.induction]
    if getattr(a, "force_aml", False):
        cmd += ["--force-aml"]
    if getattr(a, "cohort_adapter", None):
        cmd += ["--cohort-adapter", a.cohort_adapter]
    return cmd


def ingest(a):
    if not os.path.exists(a.input):
        emit(event="error", message="input not found: %s" % a.input); return 1
    run_dir = Path(a.out_root) / a.run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    status = run_dir / "status.json"; log = open(run_dir / "engine.log", "w", encoding="utf-8")
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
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
    log.close()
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
        "induction": getattr(a, "induction", None), "force_aml": bool(getattr(a, "force_aml", False)),
    })
    rep.write_text(json.dumps(report, allow_nan=False, default=str), encoding="utf-8")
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
    g.add_argument("--sex", default=None); g.add_argument("--wbc", type=float, default=None)
    g.add_argument("--blasts-bm", type=float, default=None); g.add_argument("--blasts-pb", type=float, default=None)
    g.add_argument("--induction", default=None)
    g.add_argument("--force-aml", action="store_true")
    a = ap.parse_args(argv)
    return ingest(a)


if __name__ == "__main__":
    sys.exit(main())
