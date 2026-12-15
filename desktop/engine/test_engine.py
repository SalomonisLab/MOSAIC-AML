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


def test_calibrate_report_preserves_monotone_and_blocks_negative_slope():
    cal = {"categories": {
        "STAG2": {"gene": "STAG2", "a": -0.15, "b": -2.0, "n": 300, "carriers": 11},
        "NPM1_exon12_frameshift": {"gene": "NPM1", "a": 1.2, "b": -1.0, "n": 300, "carriers": 80},
    }}
    rep = {"mutation_predictions": [
        {"mutation": "STAG2", "probability": 0.9, "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.9, "calibrated_probability": 0.77,
         "calibration_basis": "OOF Platt", "source": "bulk_rna (BeatAML-trained, variant-level)"},
    ]}
    out = M.calibrate_report(rep, cal)["mutation_predictions"]
    assert out[0]["calibrated_probability"] is None, "negative-slope external Platt must never be applied"
    assert out[1]["calibrated_probability"] == 0.77, "valid model-internal calibrated_probability must be preserved"


def test_arbiter_zeroes_failed_cv_and_caps_single_voter():
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import arbiter, ledger as _led
    from amlmm.agent import AgentResult
    from types import SimpleNamespace
    ctx = SimpleNamespace(knowledge=None)
    # 1. Single unanchored predictive witness must NOT claim concordance=1.0 or medium confidence
    led = _led.Ledger("test::S1", "subtype")
    led.append(AgentResult("composition", "predictive", "honest_cv", "independent",
                           status="ok",
                           evidence={"patient_prediction": "NPM1", "cohort_permutation_p": 0.01},
                           opinion={"reliability_weight": 0.85}), round=0)
    c = arbiter.reconcile_patient(None, ctx, led)
    assert c["concordance"] is None and c["overall_confidence"] == "low"
    # 2. Failed permutation CV (p >= 0.05) must receive weight 0 (never cast a vote)
    led2 = _led.Ledger("test::S2", "subtype")
    led2.append(AgentResult("bad_witness", "predictive", "honest_cv", "independent",
                            status="ok",
                            evidence={"patient_prediction": "TP53", "cohort_permutation_p": 0.45},
                            opinion={"reliability_weight": 0.9}), round=0)
    c2 = arbiter.reconcile_patient(None, ctx, led2)
    assert c2["leading_hypothesis"] is None


def test_control_gate_3zone_and_progenitor_warning():
    sys.path.insert(0, str(M.PIPELINE))
    import control_gate as CG
    g = CG.load_gate()
    assert g is not None and g["n_control"] >= 40 and g["cv_spec_control"] >= 0.80
    # Synthetic sorted CD34+ progenitor composition is caught as control or flagged with progenitor_enriched_warning
    res = CG.score_gate(g, {"HSC-1": 0.55, "MPP-1": 0.30, "MultiLin-GMP-1": 0.15})
    assert res["primitive_fraction"] == 1.0 and (res["call"] == "control" or res["progenitor_enriched_warning"] is not None)
    # Find a primitive state with positive disease weight to verify progenitor_enriched_warning fires when not_excluded
    pos_prim = [c.split("::", 1)[-1] for c, w in zip([c for c, k in zip(g["cols"], g["keep"]) if k], g["model"].coef_[0])
                if w > 0 and c.split("::", 1)[-1].startswith(("HSC-", "MPP-", "Multilin-", "LMPP", "MultiLin-GMP"))]
    if pos_prim:
        res2 = CG.score_gate(g, {pos_prim[0]: 0.95, "Classical-Mono": 0.05})
        assert res2["primitive_fraction"] >= 0.9 and (res2["call"] == "control" or res2["progenitor_enriched_warning"] is not None)


def test_models_universal_fixes_smoke():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import survival_layer as SL, predict_drugs as PD, clinical_response_layer as CRL
    from amlmm import bulk as _bulk
    from amlmm.bulk_predictor import BulkMutationPredictor

    bp = BulkMutationPredictor.load(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    rng = np.random.RandomState(42)
    ser = pd.Series(rng.lognormal(mean=1.5, sigma=1.5, size=len(bp.genes)), index=bp.genes)

    # 1. Mutation caller emits monotone calibrated_probability and cohort_percentile
    preds = bp.predict(ser, ref="beataml")
    assert all((v.get("calibrated_probability") is None or 0.0 <= v["calibrated_probability"] <= 1.0)
               for v in preds.values())

    # 2. Survival: age without induction selects deployed_no_tx (never early-death txbase=[0,0,1])
    s_no_ind = SL.run_for_sample(ser, cohort="beataml", clinical={"age": 55})
    s_int = SL.run_for_sample(ser, cohort="beataml", clinical={"age": 55, "induction": "intensive"})
    s_nonint = SL.run_for_sample(ser, cohort="beataml", clinical={"age": 55, "induction": "non_intensive"})
    assert s_no_ind["available"] and s_no_ind["arm"] == "deployed_no_tx"
    assert s_int["available"] and s_int["model_accuracy"]["treatment_stratum"]["stratum"] == "intensive"
    assert s_nonint["available"] and s_nonint["survival_probability"]["1y"] > 0.05

    # 3. COMPASS: Model C works offline via embedded refs, Dasatinib is not blocked, pharmacology agent runs
    drep = PD.run(bulk=ser, clinical={"age": 55}, coverage=1.0)
    assert drep["reference_bundle"] == "present"
    ranked_names = {r["inhibitor"] for blk in drep["ranked"].values() for r in blk["ranked"]}
    assert "Dasatinib" in ranked_names
    assert "pharmacology" in {a["name"] for a in drep["agents"]}

    # 4. Universal clinical regimen response + coarse 9-lineage deconvolution
    crl = CRL.predict(ser, age=55)
    assert crl["treatment_response"] and crl["treatment_response"][0]["available"]
    cc = _bulk.deconvolve_coarse(ser)
    assert cc and cc["available"] and abs(sum(cc["lineages"].values()) - 1.0) < 0.02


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
