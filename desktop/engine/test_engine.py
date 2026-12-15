import json, math, subprocess, sys
from pathlib import Path
import mosaic_engine as M

HERE = Path(__file__).resolve().parent


def test_calibrate_report_adds_probability():
    cal = {"meta": {"method": "x"}, "categories": {"NPM1_exon12_frameshift": {"gene": "NPM1", "a": 1.5, "b": -2.0, "n": 300, "carriers": 80}}}
    rep = {"mutation_predictions": [
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.9, "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.9, "source": "cohort adapter 32266596 (custom)"},
        {"mutation": "SMC3", "probability": 0.5, "source": "bulk_rna (BeatAML-trained, variant-level)"}]}
    rep["mutation_predictions"][1]["cohort_adapter"] = {"applied": True, "unit": "NPM1"}
    units = ({"NPM1": {"name": "NPM1", "cv_auroc": 0.98, "n_pos": 46, "n": 180}}, {})
    out = M.calibrate_report(rep, cal, units)["mutation_predictions"]
    expect = 1 / (1 + math.exp(-(1.5 * math.log(0.9 / 0.1) - 2.0)))
    assert abs(out[0]["calibrated_probability"] - expect) < 1e-4
    assert abs(out[1]["calibrated_probability"] - M.binormal_probability(0.9, 0.98, 46 / 180)) < 1e-4
    assert "binormal" in out[1]["calibration_basis"]
    assert out[2]["calibrated_probability"] is None


def test_binormal_matches_scipy_reference():
    from scipy import stats, optimize
    for q, auc, pi in ((0.9, 0.98, 0.25), (0.5, 0.75, 0.1), (0.99, 0.85, 0.05), (0.2, 0.9, 0.3)):
        d = 2 ** 0.5 * stats.norm.ppf(auc)
        s = optimize.brentq(lambda t: (1 - pi) * stats.norm.cdf(t) + pi * stats.norm.cdf(t - d) - q, -12, 12 + d)
        ref = pi * stats.norm.pdf(s - d) / (pi * stats.norm.pdf(s - d) + (1 - pi) * stats.norm.pdf(s))
        assert abs(M.binormal_probability(q, auc, pi) - ref) < 1e-6, (q, auc, pi)


def test_calibrate_report_clips_extreme_percentiles():
    cal = {"categories": {"A": {"gene": "A", "a": 1.0, "b": 0.0, "n": 10, "carriers": 9}}}
    out = M.calibrate_report({"mutation_predictions": [{"mutation": "A", "probability": 1.0, "source": "bulk_rna (BeatAML-trained)"}]}, cal)
    assert 0.99 < out["mutation_predictions"][0]["calibrated_probability"] < 1.0


def test_ingest_bad_input_emits_error(tmp_path):
    p = subprocess.run([sys.executable, str(HERE / "mosaic_engine.py"), "ingest", "--kind", "bulk", "--input", str(tmp_path / "nope.tsv"),
                        "--name", "x", "--out-root", str(tmp_path)], capture_output=True, text=True)
    last = json.loads(p.stdout.strip().splitlines()[-1])
    assert p.returncode == 1 and last["event"] == "error" and "not found" in last["message"]


def test_ingest_unreadable_table_reports_pipeline_error(tmp_path):
    bad = tmp_path / "bad.tsv"; bad.write_text("this is not\nan expression table\n", encoding="utf-8")
    p = subprocess.run([sys.executable, str(HERE / "mosaic_engine.py"), "ingest", "--kind", "bulk", "--input", str(bad),
                        "--name", "x", "--out-root", str(tmp_path)], capture_output=True, text=True, timeout=600)
    last = json.loads(p.stdout.strip().splitlines()[-1])
    assert p.returncode == 1 and last["event"] == "error" and last["message"]


if __name__ == "__main__":       # no pytest on this machine: a minimal runner with the same test functions
    import inspect, tempfile, traceback
    failed = 0
    for n, f in [(n, f) for n, f in dict(globals()).items() if n.startswith("test_") and callable(f)]:
        try:
            if "tmp_path" in inspect.signature(f).parameters:
                with tempfile.TemporaryDirectory() as d:
                    f(Path(d))
            else:
                f()
            print("PASS", n)
        except Exception:
            failed += 1; print("FAIL", n); traceback.print_exc()
    sys.exit(1 if failed else 0)
