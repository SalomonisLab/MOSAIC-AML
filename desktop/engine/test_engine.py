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


def test_ingest_cmd_passes_extra_clinical_and_bulk_column():
    import types
    a = types.SimpleNamespace(
        kind="bulk", input="x.tsv", name="P1", out_root="out", run_id="run",
        bulk_column="SampleB", mutations="NPM1", eln="Intermediate", age=62,
        sex="Female", wbc=45.0, blasts_bm=70.0, blasts_pb=30.0, induction="non_intensive",
    )
    cmd = M.ingest_cmd(a, "python")
    for flag, val in [("--bulk-column", "SampleB"), ("--sex", "Female"), ("--wbc", "45.0"),
                      ("--blasts-bm", "70.0"), ("--blasts-pb", "30.0"), ("--induction", "non_intensive")]:
        i = cmd.index(flag)
        assert cmd[i + 1] == val


def test_pipeline_inputs_mtx_v2h5_ensembl_and_multisample(tmp_path):
    import gzip, h5py, numpy as np, scipy.sparse as sp, scipy.io as sio, anndata as ad
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP

    # 1. 10x MTX folder without .h5 (with Antibody Capture row filtered out)
    mtx_dir = tmp_path / "tenx_mtx"
    mtx_dir.mkdir()
    mat = sp.csc_matrix(np.array([[1, 0], [0, 2], [5, 5]], dtype=np.float32))  # 3 features x 2 cells
    sio.mmwrite(str(mtx_dir / "matrix.mtx"), mat)
    (mtx_dir / "barcodes.tsv").write_text("BC1\nBC2\n", encoding="utf-8")
    (mtx_dir / "features.tsv").write_text(
        "ENSG1\tNPM1\tGene Expression\nENSG2\tFLT3\tGene Expression\nAB1\tCD34\tAntibody Capture\n",
        encoding="utf-8",
    )
    a_mtx, kind = IP.load_query(str(mtx_dir))
    assert kind == "10x_mtx" and a_mtx.shape == (2, 2) and list(a_mtx.var_names) == ["NPM1", "FLT3"]

    # 2. CellRanger v2 .h5
    v2_h5 = tmp_path / "v2.h5"
    with h5py.File(v2_h5, "w") as h:
        g = h.create_group("GRCh38")
        g.create_dataset("data", data=mat[:2, :].data)
        g.create_dataset("indices", data=mat[:2, :].indices)
        g.create_dataset("indptr", data=mat[:2, :].indptr)
        g.create_dataset("shape", data=np.array([2, 2]))
        g.create_dataset("barcodes", data=np.array([b"BC1", b"BC2"]))
        g.create_dataset("gene_names", data=np.array([b"NPM1", b"FLT3"]))
    a_v2, kind_v2 = IP.load_query(str(v2_h5))
    assert kind_v2 == "10x_h5" and a_v2.shape == (2, 2) and list(a_v2.var_names) == ["NPM1", "FLT3"]

    # 3. Ensembl-keyed .h5ad with gene_symbols column
    h5ad_p = tmp_path / "ens.h5ad"
    ad_in = ad.AnnData(X=np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32))
    ad_in.obs_names = ["C1", "C2"]
    ad_in.var_names = ["ENSG00000181163.10", "ENSG00000122025.8"]
    ad_in.var["gene_symbols"] = ["NPM1", "FLT3"]
    ad_in.write_h5ad(h5ad_p)
    a_ens, kind_ens = IP.load_query(str(h5ad_p))
    assert kind_ens == "h5ad" and list(a_ens.var_names) == ["NPM1", "FLT3"]

    # 4. Multi-sample bulk table with explicit column selection
    bulk_p = tmp_path / "multi.tsv"
    bulk_p.write_text("gene\tS1\tS2\nNPM1\t10\t50\nFLT3\t20\t60\n", encoding="utf-8")
    ser, col, _scale, cols = IP.parse_bulk_expression(str(bulk_p), column="S2", return_columns=True)
    assert col == "S2" and cols == ["S1", "S2"] and float(ser["NPM1"]) == 50.0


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
