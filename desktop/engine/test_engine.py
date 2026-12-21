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
        "STAG2": {"gene": "STAG2", "a": -0.15, "b": -2.0, "n": 300, "carriers": 11, "auroc": 0.45},
        "NPM1_exon12_frameshift": {"gene": "NPM1", "a": 1.2, "b": -1.0, "n": 300, "carriers": 80, "auroc": 0.95},
    }}
    rep = {"mutation_predictions": [
        {"mutation": "STAG2", "probability": 0.9, "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.9, "calibrated_probability": 0.77,
         "calibration_basis": "OOF Platt", "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "KMT2A_fusion", "probability": 0.92, "calibrated_probability": 0.77,
         "calibration_basis": "OOF Platt", "source": "bulk_rna (BeatAML-trained, variant-level)"},
    ]}
    out = M.calibrate_report(rep, cal)["mutation_predictions"]
    assert out[0]["calibrated_probability"] is None, "negative-slope external Platt must never be applied"
    assert out[1]["calibration_scope"] == "external" and out[1]["external_auroc"] == 0.95
    assert out[2]["calibrated_probability"] == 0.77 and out[2]["calibration_scope"] == "internal_beataml_only"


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
    # Synthetic FACS-sorted CD34+ BM (multi-lineage HSPC: HSC/MPP + early erythroid/Pro-B, near-zero mature T/NK/B)
    res = CG.score_gate(g, {"HSC-1": 0.40, "MPP-1": 0.25, "ERP-1": 0.15, "Pro-B-1": 0.15, "MultiLin-GMP-1": 0.05})
    assert res["primitive_fraction"] >= 0.65 and (res["call"] == "control" or res["progenitor_enriched_warning"] is not None)
    # Clonal high-blast AML without balanced multi-lineage ERP/Pro-B co-occurrence must NOT falsely trigger sorted-CD34 warning
    res_aml = CG.score_gate(g, {"MultiLin-GMP-1": 0.85, "Classical-Mono": 0.10, "CD4 Naive": 0.05})
    assert res_aml["progenitor_enriched_warning"] is None


def test_red_team_regressions_fixed():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import survival_layer as SL, predict_drugs as PD
    from amlmm.bulk_predictor import BulkMutationPredictor
    from amlmm.drug import mechanism as MC

    bp = BulkMutationPredictor.load(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    assert bp.norm_mode == "rank_z"
    assert "leucegene" not in bp.refs and "tcga" in bp.refs

    # 1. Legacy v1 clog cohort adapter is refused on v2 rank_z predictor, and ingest_cmd never auto-attaches it
    v1_adapter = M.PIPELINE / "cohort_adapters" / "32266596_custom.json.gz"
    if v1_adapter.exists():
        res_ad = bp.use_cohort_adapter(str(v1_adapter))
        assert res_ad is not None and res_ad.get("applied") is False and bp.cohort_adapter is None
    import types
    a = types.SimpleNamespace(kind="bulk", input="x.tsv", name="P1", out_root="out", run_id="run",
                              mutations="", eln=None, age=None)
    assert "--cohort-adapter" not in M.ingest_cmd(a, "python")

    # 2. Weak categories (cv_auroc < 0.65) never emit call="present", and calibrate_report never overwrites abstained rows
    rng = np.random.RandomState(7)
    ser = pd.Series(rng.lognormal(mean=1.5, sigma=1.5, size=len(bp.genes)), index=bp.genes)
    preds = bp.predict(ser, ref="beataml")
    for cat, v in preds.items():
        if str(v.get("confidence", "")).startswith("abstain"):
            assert v["call"] == "absent" and v["calibrated_probability"] is None, (cat, v)
    cal = {"meta": {"method": "ext"}, "categories": {"CBL": {"gene": "CBL", "a": 1.0, "b": 0.0, "n": 100, "carriers": 5}}}
    rep = {"mutation_predictions": [
        {"mutation": "CBL", "probability": 0.99, "confidence": "abstain: weak (CV AUROC 0.33)",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
    ]}
    out = M.calibrate_report(rep, cal)["mutation_predictions"][0]
    assert out["calibrated_probability"] is None

    # 3. scRNA survival with age=25 vs 55 vs 80 is strictly monotonic and NOT clamped to pct=0/1
    s25 = SL.run_for_sample(ser, cohort="sc", clinical={"age": 25})
    s55 = SL.run_for_sample(ser, cohort="sc", clinical={"age": 55})
    s80 = SL.run_for_sample(ser, cohort="sc", clinical={"age": 80})
    assert s25["risk_score"] < s55["risk_score"] < s80["risk_score"]
    assert 0.01 < s25["risk_percentile"] < 0.99 and 0.01 < s80["risk_percentile"] < 0.99

    # 4. TP53 is NOT in GENETIC_ACTIVATION for apoptosis/cell_cycle; monocytic resistance is measurable=True
    assert "TP53" not in MC.GENETIC_ACTIVATION.get("apoptosis", [])
    assert "TP53" not in MC.GENETIC_ACTIVATION.get("cell_cycle", [])
    drep = PD.run(bulk=ser, mutations={"TP53": 1.0, "__observed__": ["TP53"]}, clinical={"age": 60}, coverage=1.0)
    ven_mech = (drep["per_drug"].get("Venetoclax") or {}).get("mechanism")
    if ven_mech:
        assert not ven_mech["genetic_activation"], "TP53 must never positively activate Venetoclax"
        mono_r = [r for r in ven_mech["resistance"] if r["mechanism"] == "monocytic differentiation"]
        assert mono_r and mono_r[0]["measurable"] is True

    # 5. drug_model_card.json has zero invalid JSON NaN/Infinity tokens
    def _reject_nan(tok):
        raise ValueError("Invalid JSON constant: " + tok)
    card_p = M.PIPELINE.parent / "deliverables" / "drug_model_card.json"
    json.loads(card_p.read_text(encoding="utf-8"), parse_constant=_reject_nan)


def test_phase1_clinical_safety_and_input_hardening(tmp_path):
    import numpy as np, pandas as pd, anndata as ad
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP, predict_drugs as PD, survival_layer as SL
    from amlmm import therapy, scrna
    from amlmm.drug import mechanism as MC, targets as TG, utility as U, statemodel as SM
    from amlmm.bulk_predictor import BulkMutationPredictor

    # 1. Model C decoupled from numeric utility ranking (weight == 0.0)
    assert U.WEIGHTS["mechanistic"] == 0.0
    # 2. Midostaurin is type-I (not type-II), Lenalidomide is immunomodulatory (not epigenetic)
    assert "type-I" in TG.get("Midostaurin")["mechanism"] and "FLT3 TKD D835" not in TG.get("Midostaurin")["resistance"]
    assert TG.get("Lenalidomide")["family_group"] == "immunomodulatory"
    # 3. Model C clinical safety: Vemurafenib+NRAS contraindicated (never activated); Quizartinib+FLT3_TKD contraindicated
    assert "NRAS" not in MC.DRUG_GENETIC_ACTIVATION.get("Vemurafenib (PLX-4032)", [])
    assert "FLT3_TKD" not in MC.DRUG_GENETIC_ACTIVATION.get("Quizartinib (AC220)", [])
    assert "NRAS" not in MC.GENETIC_ACTIVATION.get("RTK", [])
    assert "LMPP_CLP" not in SM.LSC_GROUPS

    bp = BulkMutationPredictor.load(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    rng = np.random.RandomState(11)
    ser = pd.Series(rng.lognormal(mean=1.5, sigma=1.5, size=len(bp.genes)), index=bp.genes)
    d_nras = PD.run(bulk=ser, mutations={"NRAS_G12": 1.0, "__observed__": ["NRAS_G12"]}, coverage=1.0)
    vem_ev = (d_nras["per_drug"].get("Vemurafenib (PLX-4032)") or {}).get("mechanism")
    if vem_ev:
        assert not vem_ev["genetic_activation"]
        assert any("paradoxical" in c.lower() for c in vem_ev.get("contraindications", []))
    d_tkd = PD.run(bulk=ser, mutations={"FLT3_TKD_D835/I836": 1.0, "__observed__": ["FLT3_TKD_D835/I836"]}, coverage=1.0)
    quiz_ev = (d_tkd["per_drug"].get("Quizartinib (AC220)") or {}).get("mechanism")
    if quiz_ev:
        assert not quiz_ev["genetic_activation"]
        assert any("tkd" in c.lower() for c in quiz_ev.get("contraindications", []))

    # 4. Sequenced FLT3-ITD & IDH1 are NEVER dropped from treatment_panel even when RNA calls them absent
    empty_preds = [{"mutation": "FLT3_ITD", "call": "absent", "probability": 0.1, "confidence": "ok", "cv_auroc": 0.85}]
    seq_all = IP._preserve_sequenced_variants(["FLT3-ITD", "IDH1"], ["FLT3", "IDH1"])
    panels = therapy.build_panels(empty_preds, seq_all)
    drivers = {t["driver"] for t in panels["treatments"]}
    assert "FLT3_ITD" in drivers and "IDH1" in drivers
    # Discontinued H3B-8800 is removed from splicing panel
    assert not any("H3B-8800" in d["drug"] for d in therapy.BY_CATEGORY["SRSF2"]["drugs"])

    # 5. Mutually exclusive allele broadcast prevented: bare "IDH2" sets ONLY IDH2_R140, not IDH2_R172
    mf = PD._mut_frame({"IDH2": 1.0}, ["IDH2_R140", "IDH2_R172"])
    assert float(mf["IDH2_R140"].iloc[0]) == 1.0 and float(mf["IDH2_R172"].iloc[0]) == 0.0

    # 6. Input hardening: log2(TPM+1), z-scored, headerless 2-col TSV, and pre-logged .h5ad
    f_l2 = tmp_path / "xena_log2p1.tsv"
    f_l2.write_text("gene\tS1\nNPM1\t15.2\nFLT3\t0.0\nTP53\t12.0\n", encoding="utf-8")
    s_l2, _, sc_l2 = IP.parse_bulk_expression(str(f_l2))
    assert sc_l2 == "log2p1" and abs(float(s_l2["NPM1"]) - (2.0 ** 15.2 - 1.0)) < 1.0

    f_hdrless = tmp_path / "noheader.tsv"
    f_hdrless.write_text("NPM1\t120.0\nFLT3\t50.0\n", encoding="utf-8")
    s_hl, _, _ = IP.parse_bulk_expression(str(f_hdrless))
    assert "NPM1" in s_hl.index and float(s_hl["NPM1"]) == 120.0

    f_z = tmp_path / "zscore.tsv"
    f_z.write_text("gene\tS1\nG1\t-2.1\nG2\t-0.8\nG3\t0.1\nG4\t1.0\nG5\t1.9\n", encoding="utf-8")
    s_z, _, sc_z = IP.parse_bulk_expression(str(f_z))
    assert sc_z == "z_scored" and float(s_z["G5"]) > float(s_z["G1"])

    X_prelog = np.array([[0.0, 2.31, 4.12], [1.15, 0.0, 3.45]], dtype=np.float32)
    assert scrna.is_pre_log_normalized(X_prelog) is True
    assert scrna.is_pre_log_normalized(np.array([[0, 5, 12], [1, 0, 8]], dtype=np.float32)) is False

    # 7. Survival active arm is leak-free deployed_no_tx; drug_model_validation.json matches drug_model_card.json
    s_pool = SL.run_for_sample(ser, cohort="beataml", clinical={"age": 60})
    assert s_pool["available"] and s_pool["arm"] == "deployed_no_tx"
    val_d = json.loads((M.PIPELINE.parent / "deliverables" / "drug_model_validation.json").read_text(encoding="utf-8"))
    card_d = json.loads((M.PIPELINE.parent / "deliverables" / "drug_model_card.json").read_text(encoding="utf-8"))
    bms_val = next(r for r in val_d["per_drug"]["table"] if r["inhibitor"] == "BMS-345541")
    assert bms_val["oof_spearman"] == card_d["per_drug"]["BMS-345541"]["oof"]["spearman"]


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


def test_round2_peer_review_regressions():
    """Verify Round 2 Hostile Peer Review fixes: C1, C2, C3, H3, H4 (zero sklearn warning), M1, M3."""
    import pickle, warnings
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import predict_drugs as PD, drug_layer as DL
    from amlmm import therapy
    from amlmm.drug import utility as U, targets as TG
    from amlmm.bulk_predictor import BulkMutationPredictor

    # 1. C1: Symmetric uncertainty — 95th percentile sensitive drug (p=0.50) must have LOWER uncertainty
    #    than a 50th percentile ambiguous drug (p=0.18)!
    u_sens = U.uncertainty(0.50, oof_auroc=0.85, n_train=400, percentile=0.95)
    u_ambig = U.uncertainty(0.18, oof_auroc=0.85, n_train=400, percentile=0.50)
    assert u_sens < u_ambig - 0.20, f"C1 inverted uncertainty: sens={u_sens}, ambig={u_ambig}"

    # 2. C2: Model C percentiles must NOT saturate to 1.00 (full-transcriptome CP10k before slicing)
    bp = BulkMutationPredictor.load(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    rng = np.random.RandomState(7)
    ser = pd.Series(rng.lognormal(mean=1.5, sigma=1.5, size=len(bp.genes)), index=bp.genes)
    drep = PD.run(bulk=ser, clinical={"age": 55}, coverage=0.50)
    pcts = [v["mechanism"]["target_expression_pct"] for v in drep["per_drug"].values()
            if (v.get("mechanism") or {}).get("target_expression_pct") is not None]
    assert pcts and float(np.mean(pcts)) < 0.90, f"C2 Model C percentiles saturated: mean={np.mean(pcts)}"

    # 3. M1: Skeptic challenges in drug_layer._summary must contain real strings (never None)
    summ = DL._summary(drep)
    for rows in summ["top_by_tier"].values():
        for r in rows:
            for ch in r.get("challenges") or []:
                assert isinstance(ch, str) and len(ch) > 0, f"M1 empty/None challenge string: {ch!r}"

    # 4. C3: therapy.build_panels must NOT treat explicit heldout_auc=None as AUROC n/a when cv_auroc exists
    preds_c3 = [
        {"mutation": "NPM1_exon12_frameshift", "call": "present", "probability": 0.95,
         "confidence": "ok", "heldout_auc": None, "cv_auroc": 0.96},
        {"mutation": "KIT_D816", "call": "present", "probability": 0.90,
         "confidence": "ok", "heldout_auc": None, "cv_auroc": 0.68},
    ]
    pan_c3 = therapy.build_panels(preds_c3, [])
    t_drvs = {t["driver"] for t in pan_c3["treatments"]}
    assert "NPM1_exon12_frameshift" in t_drvs, "Strong CV AUROC 0.96 driver must surface"
    assert "KIT_D816" not in t_drvs, "Weak CV AUROC 0.68 driver must be routed to tests_panel, not treatments"
    npm1_t = next(t for t in pan_c3["treatments"] if t["driver"] == "NPM1_exon12_frameshift")
    assert npm1_t["reliability_auc"] == 0.96 and npm1_t["evidence"] == "strong"
    assert not any("AUROC n/a" in x.get("reason", "") for x in pan_c3["tests"])

    # 5. M3: Nilotinib has KIT D816V resistance annotation
    assert "KIT D816V" in TG.get("Nilotinib")["resistance"]

    # 6. H4: Loading drug_response_model.pkl emits ZERO scikit-learn InconsistentVersionWarning
    #    and strips dead drug_chem_tower weights from TwoTowerEnsembleNumpy
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with open(M.PIPELINE / "drug_response_model.pkl", "rb") as f:
            mod = pickle.load(f)
    sk_warns = [w for w in caught if "InconsistentVersionWarning" in type(w.message).__name__]
    assert not sk_warns, f"H4 sklearn version mismatch warnings on load: {[str(w.message) for w in sk_warns]}"
    tt = getattr(mod, "twotower", None)
    if tt is not None:
        assert not hasattr(tt, "X_drug"), "H4 dead X_drug should be stripped in __getstate__"
        assert not any(k.startswith("drug_chem_tower.") for k in tt.seeds[0]), "H4 dead drug_chem_tower weights should be stripped"


def test_improvements_bulk_gate_fusions_nonint_abstain_and_sc_mil():
    import numpy as np, pandas as pd, anndata as ad
    sys.path.insert(0, str(M.PIPELINE))
    import bulk_fusion_gate_layer as BFG
    import clinical_response_layer as CRL
    import sc_mil_gate as SMIL

    # 1. Bulk biological control gate & fusion caller (v2 eCNV) load cleanly with zero DL deps
    assert Path(BFG.FUSION_PKL).exists() and Path(BFG.GATE_PKL).exists()
    with open(BFG.GATE_PKL, "rb") as _f:
        gate_pkg = __import__("pickle").load(_f)
    bio_sigs = gate_pkg["bio_sigs"]
    genes_all = sorted({g for gs in bio_sigs.values() for g in gs})
    vals = {g: 5.0 for g in genes_all}
    for k in ("mature_neut", "sec_granule", "mature_eryth", "mature_t_nk", "mature_b"):
        for g in bio_sigs[k]:
            vals[g] = 5000.0
    for k in ("blast_prim", "lsc17_core", "myeloblast", "hox_leuk", "prolif"):
        for g in bio_sigs[k]:
            vals[g] = 0.1
    for i in range(400):
        vals[f"BG_{i}"] = 50.0 + i * 0.1
    g_res = BFG.score_bulk_control_gate(pd.Series(vals))
    assert g_res["available"] and g_res["call"] == "control", f"Expected healthy control call, got {g_res}"
    # C3 schema consistency: cv_auc & interpretation must be present alongside cv_auroc & note
    assert g_res.get("cv_auc") is not None and g_res.get("interpretation"), f"C3 schema keys missing: {g_res}"
    assert (g_res.get("external_rnaseq") or {}).get("n_healthy") == 83 and g_res["external_rnaseq"]["healthy_control"] == 0, f"the RNA-seq marrow check is not carried: {g_res}"
    assert g_res.get("progenitor_enriched_warning") is None or isinstance(g_res["progenitor_enriched_warning"], str)

    # 2. Non-intensive CR must cleanly abstain when multi-cohort LOCO < 0.60
    crl_pkg = CRL._load()
    ser_cr = pd.Series(np.linspace(1.0, 1000.0, len(crl_pkg["genes"])), index=crl_pkg["genes"])
    cr_out = CRL.predict(ser_cr, age=68)
    ni_rec = [r for r in cr_out["treatment_response"] if r.get("name") == "non_intensive_cr"]
    assert ni_rec and ni_rec[0]["available"] is False and ni_rec[0].get("abstained") is True

    # 3. H5 survival non-intensive stratum fallback must NEVER lie 'no induction type supplied'
    import survival_layer as SL
    sb = SL._load()
    ser_surv = pd.Series(np.linspace(1.0, 500.0, len(sb["feature_space"].genes)), index=sb["feature_space"].genes)
    s_ni = SL.run_for_sample(ser_surv, cohort="beataml", clinical={"age": 74, "induction": "non_intensive"}, specimen_class="not_excluded")
    assert s_ni["available"]
    assert "no induction type supplied" not in str(s_ni["model_accuracy"].get("stratum_note", "")).lower()
    assert "quality gate" in str(s_ni["model_accuracy"].get("stratum_note", "")).lower()

    # 4. C1/H1/H2 COMPASS provenance, Panobinostat cross-assay quarantine & _tier_accuracy exclusion
    import predict_drugs as PD
    from amlmm.drug import model as DM
    assert DM.DrugResponseModel.VERSION.startswith("2.5")
    assert "Panobinostat" in PD.CROSS_ASSAY_DISCORDANT

    # 5. C5/C6 Multi-platform pure-NumPy single-cell MIL gate: real healthy vs AML separation + pre-log1p/log2!
    assert SMIL.available()
    mil_pkg = SMIL._load()
    panel = mil_pkg["genes"]
    g2i = {g: i for i, g in enumerate(panel)}
    mods = mil_pkg["mod_dict"]
    rng = np.random.default_rng(7)
    # Build synthetic healthy marrow (mature neutrophils + T/NK/B + erythroid, rare HSPCs)
    X_h = rng.poisson(0.1, size=(120, len(panel))).astype(np.float32)
    for row_i in range(120):
        bucket = ("mature_neut" if row_i < 40 else ("t_cell" if row_i < 75 else ("b_cell" if row_i < 95 else "erythroid")))
        for g in mods.get(bucket, []):
            if g in g2i:
                X_h[row_i, g2i[g]] = rng.poisson(18.0)
    # Build synthetic overt AML marrow (80% LSC/myeloblast/prolif + 20% T cells)
    X_a = rng.poisson(0.1, size=(120, len(panel))).astype(np.float32)
    for row_i in range(120):
        if row_i < 96:
            for mkey in ("lsc_leuk", "myeloblast", "prolif"):
                for g in mods.get(mkey, []):
                    if g in g2i:
                        X_a[row_i, g2i[g]] = rng.poisson(18.0)
        else:
            for g in mods.get("t_cell", []):
                if g in g2i:
                    X_a[row_i, g2i[g]] = rng.poisson(18.0)
    ad_h = ad.AnnData(X=X_h); ad_h.var_names = panel
    ad_a = ad.AnnData(X=X_a); ad_a.var_names = panel
    mh = SMIL.score_scrna_mil(ad_h)
    ma = SMIL.score_scrna_mil(ad_a)
    assert mh["available"] and ma["available"]
    assert ma["p_diseased"] > mh["p_diseased"] + 0.15, f"MIL failed healthy-vs-AML separation: healthy={mh['p_diseased']}, aml={ma['p_diseased']}"
    # Verify pre-log2(CP10k+1) matrix (max > 12.5!) linearizes cleanly and preserves separation
    X_a_log2 = np.log2(X_a / np.maximum(X_a.sum(1, keepdims=True), 1.0) * 1e4 + 1.0).astype(np.float32)
    ad_a2 = ad.AnnData(X=X_a_log2); ad_a2.var_names = panel
    ma2 = SMIL.score_scrna_mil(ad_a2)
    assert ma2["available"] and abs(ma2["p_diseased"] - ma["p_diseased"]) < 0.15, f"log2 linearization drift: {ma2['p_diseased']} vs {ma['p_diseased']}"
    # Verify mosaic_engine STAGES includes control_gate and --force-aml flag parses
    assert "control_gate" in M.STAGES
    cmd_fa = M.ingest_cmd(type("A", (), {"kind": "bulk", "input": "x.tsv", "name": "P", "out_root": ".", "run_id": "r",
                                         "mutations": "", "age": None, "eln": None, "force_aml": True})(), "python")
    assert "--force-aml" in cmd_fa


def test_round4_hostile_review_fixes(tmp_path):
    """Regression suite covering Round 4 Critical/High/Medium fixes (C1-C7, H1-H8, M3, M5)."""
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP, bulk_fusion_gate_layer as BFG, clinical_response_layer as CRL
    import survival_layer as SL, predict_drugs as PD
    from amlmm import calibration_utils as CALU, therapy
    from amlmm.drug import utility as U, features as DF

    # C2: Gene-level external Platt MUST NOT overwrite variant-specific sub-categories (IDH2_R172, NRAS_G13)
    cal = CALU.load_calibration_json()
    assert cal is not None
    preds = [
        {"mutation": "IDH2_R172", "probability": 0.90, "calibrated_probability": 0.18, "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "FLT3_ITD", "probability": 0.90, "calibrated_probability": 0.50, "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "ASXL1", "probability": 0.90, "calibrated_probability": 0.50, "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
    ]
    CALU.calibrate_predictions(preds, cal)
    assert preds[0]["calibrated_probability"] == 0.18, "gene-level external fit must NOT inflate rare IDH2_R172"
    assert preds[0]["calibration_scope"] == "internal_beataml_variant_oof"
    assert preds[0]["external_gene_probability"] is not None
    assert preds[1]["calibration_scope"] == "external" and preds[2]["calibration_scope"] == "external"
    # Idempotence: mosaic_engine.calibrate_report must be a no-op when calibration_applied_in_pipeline=True
    rep_in = {"calibration_applied_in_pipeline": True, "mutation_predictions": [dict(preds[0])]}
    rep_out = M.calibrate_report(rep_in, cal)
    assert rep_out["mutation_predictions"][0]["calibrated_probability"] == 0.18

    # C3: bulk_control_gate is invariant to adding 40,000 zero-count GENCODE lncRNA/pseudogene rows!
    with open(BFG.GATE_PKL, "rb") as f:
        import pickle
        gpkg = pickle.load(f)
    u_sym = gpkg["universe_sym"]
    rng = np.random.default_rng(12)
    base_vals = rng.lognormal(2.0, 1.5, size=len(u_sym))
    ser_14k = pd.Series(base_vals, index=u_sym)
    extra_zeros = pd.Series(np.zeros(40000), index=[f"LINC_FAKE_{i}" for i in range(40000)])
    ser_54k = pd.concat([ser_14k, extra_zeros])
    g14 = BFG.score_bulk_control_gate(ser_14k)
    g54 = BFG.score_bulk_control_gate(ser_54k)
    assert g14["available"] and g54["available"]
    assert abs(g14["p_diseased"] - g54["p_diseased"]) < 1e-6, f"universe shift: {g14['p_diseased']} vs {g54['p_diseased']}"

    # C5: CHIP-only variants (DNMT3A, TET2, sub-10% TP53) must NOT bypass healthy control gate
    has_chip, warn_chip = IP._has_aml_defining_lesion(["DNMT3A", "TET2"], {"variants": [{"gene": "DNMT3A", "vaf": 0.03}], "fusions": []})
    assert has_chip is False and warn_chip is not None
    has_aml, _ = IP._has_aml_defining_lesion(["NPM1"], {"variants": [{"gene": "NPM1", "vaf": 0.35}], "fusions": []})
    assert has_aml is True

    # C6: clinical_response_layer NEVER fabricates 0.7339 FIMM intensive CR metric
    cr_res = CRL.predict(ser_14k, age=72)
    int_cr = [x for x in cr_res["treatment_response"] if x["name"] == "intensive_cr"][0]
    assert "external_fimm_zero_refit" not in (int_cr.get("held_out") or {})
    ni_cr = [x for x in cr_res["treatment_response"] if x["name"] == "non_intensive_cr"][0]
    assert ni_cr["abstained"] is True and ni_cr["held_out"]["verified_3cohort_pooled_oof_auroc"] == 0.3841

    # C7 & H3: TCGA external validation exposes p_one_sided and true_n1_zero_refit_c_index
    ext_v = SL._external_validation("deployed_no_tx")
    assert ext_v is not None and ext_v.get("gain_over_age_cytogenetics_p_one_sided") is not None
    assert ext_v.get("true_n1_zero_refit_c_index") is not None

    # H1: therapy.py never prints BeatAML CV as 'held-out AUROC' and demotes low-calibrated-prob hits to tests
    pan = therapy.build_panels([
        {"mutation": "KIT_D816", "probability": 0.90, "calibrated_probability": 0.22,
         "cv_auroc": 0.85, "call": "present", "confidence": "ok"},
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.95, "calibrated_probability": 0.82,
         "cv_auroc": 0.96, "call": "present", "confidence": "ok"},
    ], supplied=[])
    assert not any(t["driver"] == "KIT_D816" for t in pan["treatments"]), "22% calibrated prob must become a test, not drug"
    npm_row = [t for t in pan["treatments"] if t["driver"] == "NPM1_exon12_frameshift"][0]
    assert "BeatAML CV AUROC" in npm_row["status"] and "held-out AUROC" not in npm_row["status"]

    # H2 & M3: within-tier coverage abstention retains approved_AML drugs; clinical weight == 0.0
    assert U.WEIGHTS["clinical"] == 0.0 and U.WEIGHTS["mechanistic"] == 0.0
    fake_scored = {
        "Venetoclax": {"_confidence": 0.05, "utility": 0.4},
        "Gilteritinib": {"_confidence": 0.04, "utility": 0.3},
        "Trametinib (GSK1120212)": {"_confidence": 0.90, "utility": 0.8},
        "Dasatinib": {"_confidence": 0.85, "utility": 0.7},
    }
    kept, _ = PD._apply_coverage(fake_scored, 0.50)
    assert "Venetoclax" in kept and "Gilteritinib" in kept, "approved_AML must not be evicted by other tiers"

    # H4: '--sex M' maps to Male (1.0) in COMPASS FeatureSpace (never Female 0.0!)
    fs = DF.FeatureSpace(["ENSG00000181163"], n_pc=1, var_genes=1)
    C_m, cn = fs._clin_block(pd.DataFrame([{"consensus_sex": "M"}]), 1)
    assert C_m[0, cn.index("consensus_sex=Male")] == 1.0

    # H5: log2(TPM+1) with max=10.5 and RMA microarray [3.0, 11.0] must use log2p1 (NOT exp(x)-1!)
    p_log2 = tmp_path / "log2_10.tsv"
    p_log2.write_text("gene\ts1\nG1\t0.0\nG2\t5.0\nG3\t10.5\n", encoding="utf-8")
    s_l2, _, sc_l2 = IP.parse_bulk_expression(str(p_log2))
    assert sc_l2 == "log2p1" and abs(float(s_l2["G3"]) - (2.0 ** 10.5 - 1.0)) < 1e-3
    p_rma = tmp_path / "rma.tsv"
    p_rma.write_text("gene\ts1\nG1\t3.2\nG2\t6.5\nG3\t9.1\n", encoding="utf-8")
    _, _, sc_rma = IP.parse_bulk_expression(str(p_rma))
    assert sc_rma == "log2p1"
    p_dup = tmp_path / "dup.tsv"
    p_dup.write_text("gene\ts1\nNPM1\t100\nNPM1\t250\nFLT3\t50\n", encoding="utf-8")
    s_dup, _, sc_dup = IP.parse_bulk_expression(str(p_dup))
    assert sc_dup == "linear" and float(s_dup["NPM1"]) == 350.0

    # C1: Model B explicitly abstains per-state coverage when sc_state reference is absent (never silently mixes sc_sample!)
    from amlmm.drug import statemodel as SM
    import pickle as _pk
    with open(str(M.PIPELINE / "drug_response_model.pkl"), "rb") as _f:
        dmod = _pk.load(_f)
    sm = SM.StateResponse(dmod)
    st_df = pd.DataFrame(
        np.vstack([base_vals, base_vals * 1.5]),
        index=["HSC-1", "MultiLin-GMP-1"],
        columns=u_sym,
    )
    mb_out = sm.predict(st_df, pd.Series({"HSC-1": 100, "MultiLin-GMP-1": 200}), drugs=["Venetoclax"])
    assert mb_out["state_ref_calibrated"] is False
    assert mb_out["state_ref_warning"] is not None
    assert mb_out["per_drug"]["Venetoclax"]["coverage_blast"] is None
    assert mb_out["per_drug"]["Venetoclax"]["state_probabilities"] is None

    # Round 5 C3: NPM1_exon12_frameshift & IDH1_R132 retain external calibration; KRAS_G13 / IDH2_R172
    # stay weak/test-only via external_gene_auroc cap (never upgraded to 'strong' by overfit BeatAML CV!)
    preds_r5 = [
        {"mutation": "NPM1_exon12_frameshift", "probability": 0.90, "calibrated_probability": 0.50, "cv_auroc": 0.96, "call": "present", "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "KRAS_G13", "probability": 0.95, "calibrated_probability": 0.55, "cv_auroc": 0.912, "call": "present", "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "IDH2_R172", "probability": 0.95, "calibrated_probability": 0.55, "cv_auroc": 0.970, "call": "present", "confidence": "ok",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
        {"mutation": "CBL", "probability": 0.95, "calibrated_probability": None, "cv_auroc": 0.33, "call": "absent", "confidence": "abstain: weak",
         "source": "bulk_rna (BeatAML-trained, variant-level)"},
    ]
    CALU.calibrate_predictions(preds_r5, cal)
    assert preds_r5[0]["calibration_scope"] == "external" and preds_r5[0]["external_auroc"] >= 0.94
    assert preds_r5[1]["external_gene_auroc"] < 0.65 and preds_r5[2]["external_gene_auroc"] < 0.75
    assert preds_r5[3].get("external_auroc") is None and preds_r5[3].get("external_gene_auroc") is None  # L1
    pan_r5 = therapy.build_panels(preds_r5, supplied=[])
    assert not any(t["driver"] in ("KRAS_G13", "IDH2_R172") for t in pan_r5["treatments"]), "weak external_gene_auroc must NOT be upgraded by overfit CV!"

    # Round 5 C5: Sequenced SRSF2_P95 propagates cleanly to therapy, survival_layer, and COMPASS _mut_frame!
    pan_srsf = therapy.build_panels([], supplied=["SRSF2_P95"])
    assert any("SRSF2" in t["driver"] for t in pan_srsf["treatments"]), "SRSF2_P95 must NOT be dropped by therapy.py"
    mf_srsf = PD._mut_frame({"SRSF2_P95": 1.0}, ["SRSF2", "FLT3_ITD"])
    assert float(mf_srsf["SRSF2"].iloc[0]) == 1.0, "SRSF2_P95 must populate COMPASS SRSF2 column"


# ----------------------------------------------------------------------------------------------------------------
# Round 8 (input quality control, caller coverage floor, engine report fields). Each test below FAILS on the
# 07679c3 code and passes on the fix.
# ----------------------------------------------------------------------------------------------------------------
def _load_bp():
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm.bulk_predictor import BulkMutationPredictor
    return BulkMutationPredictor.load(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))


def test_r8_m8_input_qc_passes_marrow_like_and_fails_noise_shuffle_and_zero():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import input_qc as Q
    bp = Q.load_predictor(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    mu = np.asarray(bp.refs["beataml"][0], float)               # the reference cohort's mean profile
    rng = np.random.RandomState(3)
    real_like = pd.Series(np.exp(2.0 * mu + rng.normal(0, 0.5, len(mu))) * 100.0, index=bp.genes)
    ok = Q.assess(real_like, bp, ref="beataml")
    assert ok["status"] == "ok" and ok["profile_correlation"] > 0.9 and ok["gene_overlap"] == 1.0 and ok["notes"] == []
    negatives = {
        "uniform random": pd.Series(rng.uniform(0, 1000, len(mu)), index=bp.genes),
        "gene-label shuffled": pd.Series(real_like.values, index=rng.permutation(real_like.index.values)),
        "gene column shifted one row": pd.Series(real_like.values, index=np.roll(real_like.index.values, 1)),
        "all zero": pd.Series(np.zeros(len(mu)), index=bp.genes),
        "constant": pd.Series(np.full(len(mu), 3.0), index=bp.genes),
        "no known gene ids": pd.Series(real_like.values, index=["X%d" % i for i in range(len(mu))]),
        "half of the genes": real_like.sample(frac=0.5, random_state=0),
    }
    for name, ser in negatives.items():
        r = Q.assess(ser, bp, ref="beataml")
        assert r["status"] == "fail" and r["notes"], (name, r)
    assert Q.assess(negatives["all zero"], bp)["degenerate"] is True
    assert Q.assess(real_like, bp)["degenerate"] is False
    # 96% of the genes: still scored, flagged low coverage
    r96 = Q.assess(real_like.sample(frac=0.96, random_state=4), bp)
    assert r96["status"] == "warn" and any("Low coverage" in n for n in r96["notes"]), r96
    # the correlation bands (calibrated on 1,050 real specimens, see input_qc.py): 0.707 was the lowest real value
    T = Q.THRESHOLDS
    assert T["correlation_fail"] < 0.707 - 0.15 and 0.707 - 0.15 < T["correlation_warn"] < 0.707
    for rho, want in ((0.90, "ok"), (0.70, "ok"), (0.60, "warn"), (0.45, "fail")):
        assert Q.classify(1.0, rho, 14000, 13000, None, 14237, "beataml")[0] == want, rho


def test_r8_m17_bulk_parser_keeps_dotted_symbols_and_strips_only_ensembl_versions(tmp_path):
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP
    p = tmp_path / "dots.tsv"
    p.write_text("gene\tS1\nAC09.1\t10\nAC09\t200\nAL.1.2\t7\nENSG00000000003.15\t300\nENST00000000233.10\t40\n"
                 "ENSG00000002586.20_PAR_Y\t0\nENSG00000002586.20\t90\nHLA-A\t500\n", encoding="utf-8")
    ser, _, scale = IP.parse_bulk_expression(str(p))
    assert scale == "linear"
    # symbols with a dot are different genes: no collision with AC09, no truncation of AL.1.2
    assert float(ser["AC09.1"]) == 10.0 and float(ser["AC09"]) == 200.0 and float(ser["AL.1.2"]) == 7.0
    # Ensembl versions are stripped (and the GDC Y-copy of a pseudo-autosomal gene still merges into its X copy)
    assert float(ser["ENSG00000000003"]) == 300.0 and float(ser["ENST00000000233"]) == 40.0
    assert float(ser["ENSG00000002586"]) == 90.0 and "ENSG00000002586.20_PAR_Y" not in ser.index
    assert float(ser["HLA-A"]) == 500.0


def test_r8_m16_non_intensive_cr_abstains_when_loco_auroc_is_missing_or_zero():
    import copy, numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import clinical_response_layer as CRL
    orig = CRL._load()
    ser = pd.Series(np.linspace(1.0, 1000.0, len(orig["genes"])), index=orig["genes"])
    saved = CRL._CACHE
    try:
        for loco, want_missing in ((None, True), (0.0, False)):
            b = copy.deepcopy(orig)
            b["non_intensive_cr"]["mean_loco_auroc_expr"] = loco   # cv_auroc stays 0.6374, above the 0.60 floor
            CRL._CACHE = b
            ni = [r for r in CRL.predict(ser, age=68)["treatment_response"] if r.get("name") == "non_intensive_cr"][0]
            assert ni["available"] is False and ni["abstained"] is True, (loco, ni)
            assert ("missing" in ni["reason"]) == want_missing, ni["reason"]
            assert ni["held_out"]["auroc"] == loco                   # never a made-up stand-in value
    finally:
        CRL._CACHE = saved


def test_r8_m15_secondary_disease_stage_uses_a_real_training_level_and_says_so():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import predict_drugs as PD
    from amlmm.drug import features as DF
    levels = set(DF._CLIN_CAT["diseaseStageAtSpecimenCollection"])
    assert levels == {"Initial Diagnosis", "Relapse", "Residual"}
    base = {"is_denovo": False, "is_relapse": False, "is_transformed": False, "prior_mds": False}
    app_values = {"denovo": dict(base, is_denovo=True),
                  "relapse": dict(base, is_relapse=True),
                  "secondary": dict(base, is_transformed=True, prior_mds=True)}
    fs = DF.FeatureSpace(["ENSG00000181163"], n_pc=1, var_genes=1)
    for name, clin in app_values.items():
        stage = PD._clinical_frame(clin)["diseaseStageAtSpecimenCollection"].iloc[0]
        assert stage in levels, (name, stage)                  # 'Transformed' (old) is not a level: all-zero dummies
        C, cn = fs._clin_block(PD._clinical_frame(clin), 1)
        assert sum(C[0, cn.index("diseaseStageAtSpecimenCollection=%s" % lv)] for lv in levels) == 1.0, name
    assert PD._clinical_frame(app_values["relapse"])["diseaseStageAtSpecimenCollection"].iloc[0] == "Relapse"
    assert PD._clinical_frame(app_values["denovo"])["diseaseStageAtSpecimenCollection"].iloc[0] == "Initial Diagnosis"
    # the secondary mapping is announced, the others are not
    notes = PD._clinical_encoding_notes(app_values["secondary"])
    assert len(notes) == 1 and "secondary" in notes[0] and "no level of its own" in notes[0]
    assert PD._clinical_encoding_notes(app_values["denovo"]) == [] and PD._clinical_encoding_notes(app_values["relapse"]) == []
    bp = _load_bp()
    ser = pd.Series(np.random.RandomState(9).lognormal(1.5, 1.5, len(bp.genes)), index=bp.genes)
    rep = PD.run(bulk=ser, clinical=dict(app_values["secondary"], age=61), coverage=1.0)
    assert rep["patient"]["clinical_encoding_notes"] == notes
    assert "clinical_encoding_notes" not in PD.run(bulk=ser, clinical={"age": 61}, coverage=1.0)["patient"]


def test_r8_m9_all_zero_table_is_unavailable_in_the_fusion_caller_and_deconvolution():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import bulk_fusion_gate_layer as BFG
    from amlmm import bulk as _bulk
    bp = _load_bp()
    zeros = pd.Series(np.zeros(len(bp.genes)), index=bp.genes)
    fus = BFG.predict_bulk_fusions(zeros)
    assert fus["available"] is False and "zero variance" in fus["reason"] and not fus.get("predictions")
    coarse = _bulk.deconvolve_coarse(zeros)
    assert coarse["available"] is False and "zero variance" in coarse["reason"]
    # a real-looking vector still works (guard is not a blanket refusal)
    ok = pd.Series(np.random.RandomState(2).lognormal(1.5, 1.5, len(bp.genes)), index=bp.genes)
    assert _bulk.deconvolve_coarse(ok)["available"] is True


def test_r8_b5_b21_stamp_report_and_atomic_write(tmp_path):
    import os
    rep = {"ingest": {"source": "C:\\Users\\Jane Doe\\Desktop\\patient 7\\sample.tsv", "name": "P"},
           "provenance": {"source": "/home/jane/data/sample.h5ad"}}
    out = M.stamp_report(rep)
    assert out["schema_version"] == 2
    assert out["ingest"]["source"] == "sample.tsv" and out["provenance"]["source"] == "sample.h5ad"
    assert out["input_qc"]["status"] in ("ok", "warn", "fail")             # never missing
    assert M.stamp_report({"ingest": {"source": "/data/10x_dir/"}})["ingest"]["source"] == "10x_dir"
    target = tmp_path / "patient_report.json"
    target.write_text('{"old": true}', encoding="utf-8")
    M.write_report_atomic(target, {"a": 1, "nested": {"b": [1, 2]}})
    assert json.loads(target.read_text(encoding="utf-8")) == {"a": 1, "nested": {"b": [1, 2]}}
    assert [p.name for p in tmp_path.iterdir()] == ["patient_report.json"]  # temp file replaced, none left behind
    # a report that cannot be serialised (NaN) leaves the previous file untouched and no temp file behind
    try:
        M.write_report_atomic(target, {"bad": float("nan")})
        raise AssertionError("NaN must be rejected")
    except ValueError:
        pass
    assert json.loads(target.read_text(encoding="utf-8")) == {"a": 1, "nested": {"b": [1, 2]}}
    assert [p.name for p in tmp_path.iterdir()] == ["patient_report.json"]
    # a failure while writing (read-only target directory entry replaced by a directory) also cleans up
    blocker = tmp_path / "blocked.json"
    blocker.mkdir()
    try:
        M.write_report_atomic(blocker, {"a": 1})
        raise AssertionError("replacing a directory must fail")
    except OSError:
        pass
    assert sorted(p.name for p in tmp_path.iterdir()) == ["blocked.json", "patient_report.json"]


def test_r8_b13_crashed_control_gate_has_a_plain_reason_and_keeps_the_error():
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP
    from amlmm import report_schema
    g = IP._gate_crashed(KeyError("signature 'blast_prim'"))
    assert g["available"] is False and "call" not in g
    assert g["error"] == "KeyError: \"signature 'blast_prim'\""
    assert "KeyError" not in g["reason"] and g["reason"].endswith(".") and len(g["reason"]) < 220
    # the schema accepts a plain reason and rejects a raw exception as the reason
    errs = report_schema.validate_patient_report({"control_gate": g})
    assert not any("control_gate" in e for e in errs), errs
    raw = {"available": False, "reason": "KeyError: 'x'"}
    assert any("plain-language reason" in e for e in report_schema.validate_patient_report({"control_gate": raw}))


def test_r8_report_schema_requires_version_and_input_qc():
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import report_schema as RS
    assert RS.SCHEMA_VERSION == 2
    errs = RS.validate_patient_report({"mode": "bulk_panel", "calibration_applied_in_pipeline": True})
    assert any("schema_version" in e for e in errs) and any("input_qc" in e for e in errs), errs
    base = {"mode": "bulk_panel", "calibration_applied_in_pipeline": True, "schema_version": 2,
            "ingest": {"source": "C:\\Users\\x\\f.tsv"}}
    assert any("file name only" in e for e in RS.validate_patient_report(base))
    bad_qc = dict(base, ingest={"source": "f.tsv"}, input_qc={"status": "meh", "notes": []})
    assert any("input_qc.status" in e for e in RS.validate_patient_report(bad_qc))
    silent = dict(base, ingest={"source": "f.tsv"}, input_qc={"status": "fail", "notes": []})
    assert any("at least one note" in e for e in RS.validate_patient_report(silent))
    degenerate = dict(base, ingest={"source": "f.tsv"}, specimen_class=None, bulk_fusion_predictions={"available": True},
                      input_qc={"status": "fail", "notes": ["all zero"], "degenerate": True})
    e2 = RS.validate_patient_report(degenerate)
    assert any("specimen_class 'unavailable'" in e for e in e2) and any("bulk_fusion_predictions.available" in e for e in e2)


# ----------------------------------------------------------------------------------------------------------------
# Round 9 follow-up. The tests below FAIL on the 5795d4a code and pass on the fix.
# ----------------------------------------------------------------------------------------------------------------
def test_r9_degenerate_input_leaves_no_expression_driven_layer_available():
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP
    from amlmm import input_qc as Q, report_schema as RS
    unavailable = {"available": False, "reason": "not computed: the expression table is unusable"}
    base = {"mode": "bulk_panel", "calibration_applied_in_pipeline": True, "schema_version": 2, "specimen_class": "unavailable",
            "ingest": {"source": "f.tsv"}, "input_qc": {"status": "fail", "notes": ["all zero"], "degenerate": True},
            "control_gate": unavailable, "bulk_fusion_predictions": unavailable, "coarse_composition": unavailable,
            "survival": unavailable, "drug_response": unavailable, "cohort_survival": unavailable,
            "treatment_response": [dict(unavailable, name="intensive_cr")], "mutation_caller": {"cohort_survival": unavailable},
            "mutation_predictions": [{"mutation": "NPM1_exon12_frameshift", "call": "absent", "confidence": "abstain: constant or all-zero expression input"}]}
    assert not [e for e in RS.validate_patient_report(base) if "degenerate" in e], RS.validate_patient_report(base)
    # the 5795d4a report of an all-zero table: survival 'high risk, 2-year 0.086' computed from nothing
    for key, bad in (("survival", {"available": True, "risk_group": "high", "survival_probability": {"2y": 0.086}}),
                     ("drug_response", {"available": True}), ("cohort_survival", {"available": True}),
                     ("coarse_composition", {"available": True})):
        errs = RS.validate_patient_report(dict(base, **{key: bad}))
        assert any(("%s.available" % key) in e and "degenerate" in e for e in errs), (key, errs)
    assert any("treatment_response[0]" in e for e in RS.validate_patient_report(dict(base, treatment_response=[dict(unavailable, name="intensive_cr", available=True)])))
    assert any("mutation_caller.cohort_survival" in e for e in RS.validate_patient_report(dict(base, mutation_caller={"cohort_survival": {"available": True}})))
    assert any("'present' mutation call" in e for e in RS.validate_patient_report(dict(base, mutation_predictions=[{"mutation": "FLT3_ITD", "call": "present"}])))
    assert any("gives no reason" in e for e in RS.validate_patient_report(dict(base, survival={"available": False})))
    # a usable table is not constrained by any of this
    assert not [e for e in RS.validate_patient_report(dict(base, input_qc={"status": "ok", "notes": [], "degenerate": False},
                specimen_class="not_excluded", survival={"available": True, "risk_group": "low"}, drug_response={"available": True}))
                if "degenerate" in e]
    # the block the engine writes in place of the layer, and the reason input_qc records
    bp = Q.load_predictor(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    qc = Q.assess(pd.Series(np.zeros(len(bp.genes)), index=bp.genes), bp)
    assert qc["degenerate"] is True and "all-zero" in qc["degenerate_reason"]
    for what in ("Survival", "Drug-response prediction"):
        blk = IP._unusable_input_block(what, qc)
        assert blk == {"available": False, "reason": blk["reason"]} and what in blk["reason"] and "all-zero" in blk["reason"]
        assert "Error" not in blk["reason"] and len(blk["reason"]) < 260
    assert "empty or constant" in IP._unusable_input_block("Survival", {})["reason"]
    ok = Q.assess(pd.Series(np.random.RandomState(3).lognormal(1.5, 1.5, len(bp.genes)), index=bp.genes), bp)
    assert ok["degenerate"] is False and ok["degenerate_reason"] is None


def _abstained(out):
    return bool(out) and all(str(v["confidence"]).startswith("abstain: ") and v["probability"] == 0.0 and v["call"] == "absent"
                             and v["calibrated_probability"] is None for v in out.values())


def test_r9_gene_coverage_is_judged_by_which_genes_are_missing_not_how_many():
    # The flat 95% overlap floor failed a table filtered to its detected genes (90% overlap, whose calls match the
    # complete table), passed one that lacks the well-expressed 2% silently, and answered at 95% with the
    # well-expressed 5% gone. The criterion is what the missing genes are worth, from the reference (missing_mass) and
    # from the mutation models (missing_model_weight), calibrated in BulkMutationPredictor.
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import input_qc as Q
    bp = Q.load_predictor(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    mu = np.asarray(bp.refs["beataml"][0], float)
    full = pd.Series(np.exp(2.0 * mu + np.random.RandomState(3).normal(0, 0.5, len(mu))) * 100.0, index=bp.genes)
    order, n = np.argsort(full.values), len(full)

    def without(idx):
        keep = np.ones(n, bool)
        keep[idx] = False
        return full[keep]

    def stats(tbl):
        return Q.statistics(tbl, bp, "beataml")["coverage"]

    lowest10 = without(order[: int(0.10 * n)])                 # a detection-filtered table: 90% of the genes
    highest2 = without(order[::-1][: int(0.02 * n)])           # 98% of the genes, the well-expressed ones missing
    highest5 = without(order[::-1][: int(0.05 * n)])           # 95% of the genes, the well-expressed ones missing
    rand4, rand10, rand50 = (full.sample(frac=f, random_state=s) for f, s in ((0.96, 2), (0.90, 1), (0.50, 0)))

    # (1) the filtered table: the caller answers (flat floor: abstained on all 50 categories) and QC warns, not fails
    out_lo = bp.predict(lowest10, ref="beataml")
    assert not _abstained(out_lo) and all((v.get("coverage_warning") or {}).get("flag") == "low gene coverage" for v in out_lo.values())
    qc_lo = Q.assess(lowest10, bp)
    assert qc_lo["gene_overlap"] < 0.91 and qc_lo["status"] == "warn" and qc_lo["notes"][0].startswith("Low coverage"), qc_lo

    # (2) 98% overlap but the well-expressed 2% missing: flagged (flat floor: silent, 98% >= 97%)
    assert Q.assess(highest2, bp)["status"] == "warn"
    assert all("coverage_warning" in v for v in bp.predict(highest2, ref="beataml").values())

    # (3) 95% overlap with the well-expressed 5% missing: abstains (flat floor: answered with a warning)
    assert _abstained(bp.predict(highest5, ref="beataml"))
    qc5 = Q.assess(highest5, bp)
    assert qc5["status"] == "fail" and "mutation caller abstains" in qc5["notes"][0], qc5
    # the same number of genes lost at random is worth several times more than the lowest-expressed ones
    assert stats(lowest10)["missing_mass"] < 0.5 * stats(rand10)["missing_mass"]
    assert stats(highest2)["level"] == "warn" and stats(highest5)["level"] == "abstain"

    # a complete table: no warning anywhere, nothing missing, and the report carries the new numbers
    out_full = bp.predict(full, ref="beataml")
    assert not any("coverage_warning" in v for v in out_full.values()) and not _abstained(out_full)
    qc_full = Q.assess(full, bp)
    assert qc_full["status"] == "ok" and qc_full["missing_mass"] == 0.0 and qc_full["missing_model_weight"] == 0.0
    assert "overlap_fail" not in qc_full["thresholds"] and qc_full["thresholds"]["coverage_abstain_mass"] == bp.COVERAGE_ABSTAIN_MASS

    # random removal: 4% is flagged and answered, 10% and 50% (and a 300-gene panel) abstain and fail the input check
    out4 = bp.predict(rand4, ref="beataml")
    assert not _abstained(out4) and all((v.get("coverage_warning") or {}).get("flag") == "low gene coverage" for v in out4.values())
    cw = out4[next(iter(out4))]["coverage_warning"]
    assert 0.95 <= cw["gene_overlap"] < 0.97 and bp.COVERAGE_WARN_MASS <= cw["missing_mass"] < bp.COVERAGE_ABSTAIN_MASS, cw
    assert "Spearman" in cw["detail"] and "lacks" in cw["detail"] and "97%" not in cw["detail"], cw["detail"]
    for name, tbl in (("random 10%", rand10), ("random 50%", rand50)):
        assert _abstained(bp.predict(tbl, ref="beataml")) and Q.assess(tbl, bp)["status"] == "fail", name
    panel = bp.predict(full.iloc[:300], ref="beataml")
    assert _abstained(panel) and all("insufficient genes matched" in v["confidence"] for v in panel.values())
    assert Q.assess(full.iloc[:300], bp)["status"] == "fail"


def test_r9_report_write_falls_back_to_in_place_when_replace_stays_refused(tmp_path):
    import os, types
    target = tmp_path / "patient_report.json"
    new = {"a": 1, "nested": {"b": [1, 2]}}
    calls = {"replace": 0}
    real_replace, real_time = os.replace, M.time

    def refused(*_a, **_k):
        calls["replace"] += 1
        raise PermissionError(13, "Access is denied")

    def names():
        return sorted(p.name for p in tmp_path.iterdir())

    M.time = types.SimpleNamespace(sleep=lambda _s: None)            # no waiting between the five tries
    try:
        # (a) replace is refused every time (a reader holds the report open): the serialised text is written in place
        target.write_text('{"old": true}', encoding="utf-8")
        os.replace = refused
        M.write_report_atomic(target, new)
        assert calls["replace"] == 5, calls
        assert json.loads(target.read_text(encoding="utf-8")) == new and names() == ["patient_report.json"]
        # (b) the direct write is refused as well: the run still fails, the old report is untouched, no temp file is left
        target.write_text('{"old": true}', encoding="utf-8")
        real_in_place = M._write_in_place

        def also_refused(*_a, **_k):
            raise PermissionError(13, "Permission denied")

        M._write_in_place = also_refused
        try:
            M.write_report_atomic(target, new)
            raise AssertionError("both writes refused must fail")
        except PermissionError:
            pass
        finally:
            M._write_in_place = real_in_place
        assert json.loads(target.read_text(encoding="utf-8")) == {"old": True} and names() == ["patient_report.json"]
        # (c) a report with a NaN is still rejected before either path touches the target
        try:
            M.write_report_atomic(target, {"bad": float("nan")})
            raise AssertionError("NaN must be rejected")
        except ValueError:
            pass
        assert json.loads(target.read_text(encoding="utf-8")) == {"old": True} and names() == ["patient_report.json"]
        # (d) the real thing: another program holds the report open (on Windows that makes os.replace fail)
        os.replace = real_replace
        with open(target, "rb"):
            M.write_report_atomic(target, new)
        assert json.loads(target.read_text(encoding="utf-8")) == new and names() == ["patient_report.json"]
    finally:
        os.replace, M.time = real_replace, real_time


# ----------------------------------------------------------------------------------------------------------------
# Round 10 (input-check and report-display fixes). Every test below FAILS on the 5a2ba7c code and passes on the fix.
# ----------------------------------------------------------------------------------------------------------------
def _r10_setup():
    """(input_qc module, predictor, a complete marrow-like table keyed by Ensembl id, the same table keyed by upper-case
    gene symbol, for the model genes that have one)."""
    import numpy as np, pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import input_qc as Q
    bp = Q.load_predictor(str(M.PIPELINE / "bulk_mutation_predictor.pkl"))
    mu = np.asarray(bp.refs["beataml"][0], float)
    full = pd.Series(np.exp(2.0 * mu + np.random.RandomState(3).normal(0, 0.5, len(mu))) * 100.0, index=bp.genes)
    sym = {}
    for s, e in bp.sym2ens.items():
        if s == s.upper() and any(c.isalpha() for c in s):
            sym.setdefault(e, s)
    keep = [i for i, g in enumerate(bp.genes) if g in sym]
    by_symbol = pd.Series(full.values[keep], index=[sym[bp.genes[i]] for i in keep])
    return Q, bp, full, by_symbol


def test_r10_the_input_check_says_why_it_failed():
    import numpy as np, pandas as pd
    Q, bp, full, _ = _r10_setup()
    rng = np.random.RandomState(5)

    def verdict(tbl):
        q = Q.assess(tbl, bp)
        return q["status"], q["fail_cause"]

    uniform = pd.Series(rng.uniform(0, 1000, len(full)), index=full.index)
    assert verdict(full) == ("ok", None)
    assert verdict(full.sample(frac=0.96, random_state=4)) == ("warn", None)                  # a warning is not a failure
    assert verdict(full.sample(frac=0.5, random_state=0)) == ("fail", "coverage")             # half the genes, a good profile
    assert verdict(uniform) == ("fail", "profile")                                            # every gene, a profile that is noise
    assert verdict(uniform.sample(frac=0.5, random_state=1)) == ("fail", "both")
    assert verdict(pd.Series(np.zeros(len(full)), index=full.index)) == ("fail", "degenerate")
    assert verdict(pd.Series(np.full(len(full), 3.0), index=full.index)) == ("fail", "degenerate")
    assert verdict(pd.Series(full.values, index=["X%d" % i for i in range(len(full))])) == ("fail", "unmatched")
    # classify keeps its (status, notes) return; the cause rides in the optional `detail`
    for args, want in (((1.0, 0.9, 14000, 13000, None, 14237, "beataml"), ("ok", None)),
                       ((1.0, 0.2, 14000, 13000, None, 14237, "beataml"), ("fail", "profile")),
                       ((1.0, 0.9, 14000, 100, None, 14237, "beataml"), ("fail", "profile")),        # an almost empty profile
                       ((1.0, 0.6, 14000, 13000, None, 14237, "beataml"), ("warn", None)),
                       ((0.0, None, 0, 0, "no gene matched", 14237, "beataml"), ("fail", "unmatched")),
                       ((1.0, None, 14000, 0, "all-zero expression", 14237, "beataml"), ("fail", "degenerate"))):
        detail = {}
        out = Q.classify(*args, detail=detail)
        assert len(out) == 2 and (out[0], detail["fail_cause"]) == want, (args, out, detail)
    assert len(Q.classify(1.0, 0.9, 14000, 13000, None, 14237, "beataml")) == 2
    # the report carries it, and an input check that could not run carries none
    assert Q.assess(full, bp)["fail_cause"] is None and Q.unavailable("x")["fail_cause"] is None


def test_r10_lower_case_gene_symbols_are_named_in_plain_words_and_the_matching_is_still_exact():
    import pandas as pd
    Q, bp, full, upper = _r10_setup()                  # also puts the pipeline folder on sys.path, which the import below needs
    import ingest_patient as IP
    lower = pd.Series(upper.values, index=[s.lower() for s in upper.index])
    title = pd.Series(upper.values, index=[s.title() for s in upper.index])
    n = len(bp.genes)
    # the predictor's matching is exact and stays so: a mouse Title-case table must never read as human
    assert int(bp._align_with_mask(upper)[1].sum()) > 0.95 * n
    assert int(bp._align_with_mask(lower)[1].sum()) == 0 and int(bp._align_with_mask(title)[1].sum()) < 0.05 * n
    # lower case: no gene matched, and the reason says why
    q = Q.assess(lower, bp)
    assert q["status"] == "fail" and q["degenerate"] is True and q["fail_cause"] == "unmatched", q
    hint = q["symbol_case_hint"] or {}
    assert hint.get("style") == "lower-case" and hint.get("extra_genes", 0) > 0.9 * n, q["symbol_case_hint"]
    assert q["degenerate_reason"].startswith("no gene of the table matched the model's gene identifiers"), q["degenerate_reason"]
    assert "the gene symbols look lower-case" in q["degenerate_reason"] and "upper-case human (HGNC) symbols such as NPM1" in q["degenerate_reason"]
    assert q["notes"][0].startswith("Input is unusable") and any("convert the symbols to upper case" in x for x in q["notes"]), q["notes"]
    # every layer that says "no result" quotes that reason
    blk = IP._unusable_input_block("Survival", q)
    assert blk["available"] is False and "lower-case" in blk["reason"] and "NPM1" in blk["reason"] and "Error" not in blk["reason"], blk
    assert "lower-case" in IP._unusable_input_reason("The healthy-marrow control gate", q)
    # Title case: a few symbols match, so it fails on coverage, and the note says the symbols are mixed-case
    qt = Q.assess(title, bp)
    assert qt["status"] == "fail" and qt["degenerate"] is False and qt["fail_cause"] == "coverage", qt
    assert (qt["symbol_case_hint"] or {}).get("style") == "mixed-case" and any("look mixed-case" in x for x in qt["notes"]), qt["notes"]
    # tables that are not a letter-case problem carry no hint
    for tbl in (full, upper, pd.Series(full.values, index=["X%d" % i for i in range(n)]), upper.sample(frac=0.5, random_state=0)):
        assert Q.assess(tbl, bp)["symbol_case_hint"] is None
    # ... and a complete table with a few lower-case symbols is still not flagged
    few = upper.copy()
    few.index = [s.lower() if i % 200 == 0 else s for i, s in enumerate(few.index)]
    assert Q.assess(few, bp)["symbol_case_hint"] is None


def test_r10_zero_filled_genes_warn_natural_zeros_do_not_and_the_coverage_limits_are_unchanged():
    # Counting supplied-as-zero genes toward missing_mass was measured on the 1,050 real specimens and rejected (it moves
    # 166 of them out of 'ok'). What is adopted is a note, from genes that are exactly 0 although they are normally
    # among the best expressed: real specimens have at most 4, a zero-filled table has hundreds.
    import numpy as np
    Q, bp, full, _ = _r10_setup()
    n, rng = len(full), np.random.RandomState(11)
    base = Q.assess(full, bp)
    assert base["status"] == "ok" and base["notes"] == [] and base["n_genes_zero_well_expressed"] == 0, base
    for frac in (0.05, 0.10, 0.15):
        tbl = full.copy()
        tbl.iloc[rng.choice(n, int(frac * n), replace=False)] = 0.0
        q = Q.assess(tbl, bp)
        assert q["status"] == "warn" and q["fail_cause"] is None, (frac, q)
        assert q["n_genes_zero_well_expressed"] >= 2 * Q.THRESHOLDS["zero_well_expressed_warn"], (frac, q["n_genes_zero_well_expressed"])
        assert any("exactly 0" in x and "zero-filled" in x and x.endswith("Mutation calls are made but are less reliable.") for x in q["notes"]), q["notes"]
        # the coverage numbers themselves are unchanged: a zero-filled gene is 'supplied'
        assert q["gene_overlap"] == 1.0 and q["missing_mass"] == 0.0 and Q.statistics(tbl, bp, "beataml")["coverage"]["level"] == "ok", q
    # natural zeros (the table's own lowest-expressed genes, kept in the table as 0) are not flagged
    order = np.argsort(full.values)
    for frac in (0.10, 0.30):
        tbl = full.copy()
        tbl.iloc[order[: int(frac * n)]] = 0.0
        q = Q.assess(tbl, bp)
        assert q["n_genes_zero"] >= int(frac * n) - 1 and q["n_genes_zero_well_expressed"] < Q.THRESHOLDS["zero_well_expressed_warn"], (frac, q)
        assert q["status"] == "ok" and not any("exactly 0" in x for x in q["notes"]), (frac, q)
    # a table that already fails for another reason keeps the diagnosis, but is not described as one whose calls are made
    failing = full.sample(frac=0.5, random_state=0).copy()
    failing.iloc[rng.choice(len(failing), int(0.10 * len(failing)), replace=False)] = 0.0
    qf = Q.assess(failing, bp)
    zero_notes = [x for x in qf["notes"] if "exactly 0" in x]
    assert qf["status"] == "fail" and len(zero_notes) == 1 and "Mutation calls are made" not in zero_notes[0], qf
    # NaN counts as zero, like the models read it
    nan_tbl = full.copy()
    nan_tbl.iloc[rng.choice(n, int(0.10 * n), replace=False)] = float("nan")
    assert Q.assess(nan_tbl, bp)["n_genes_zero_well_expressed"] >= 2 * Q.THRESHOLDS["zero_well_expressed_warn"]
    # the owner's coverage limits did not move, and a caller that passes no values gets the old statistics
    assert (bp.COVERAGE_ABSTAIN_MASS, bp.COVERAGE_ABSTAIN_WEIGHT, bp.COVERAGE_WARN_MASS, bp.COVERAGE_WARN_WEIGHT) == (0.0275, 0.40, 0.010, 0.30)
    vec, mask = bp._align_with_mask(full)
    old = bp.coverage_stats(mask, "beataml")
    assert old["level"] == "ok" and old["n_zero_well_expressed"] is None
    assert bp.coverage_stats(mask, "beataml", vec=vec)["n_zero_well_expressed"] == 0


def _r10_unavailable():
    return {"available": False, "reason": "not computed: the expression matrix is unusable"}


def test_r10_schema_requires_a_no_result_composition_and_consensus_for_a_degenerate_matrix():
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import report_schema as RS
    un = _r10_unavailable()
    comp_off = {"witness": "composition", "evidence": {"status": "unavailable", "patient_prediction": None, "reason": "Cell makeup was not computed"}}
    base = {"mode": "patient_panel", "calibration_applied_in_pipeline": True, "schema_version": 2, "sample_key": "k",
            "clinical_supplied": {}, "specimen_class": "unavailable", "ingest": {"source": "f.h5ad"},
            "input_qc": {"status": "fail", "notes": ["all zero"], "degenerate": True},
            "control_gate": un, "bulk_fusion_predictions": un, "coarse_composition": un, "survival": un, "drug_response": un,
            "cohort_survival": un, "treatment_response": [dict(un, name="intensive_cr")], "mutation_caller": {"cohort_survival": un},
            "mutation_predictions": [], "treatment_panel": [], "tests_panel": [], "panel": [comp_off],
            "consensus": {"leading_hypothesis": "no result: the expression matrix is unusable", "leading_confirmed_by_genetics": False}}
    assert RS.validate_patient_report(base) == [], RS.validate_patient_report(base)
    # the 5a2ba7c report of an all-zero 60-cell file: composition 'TET2 (39%)' and a TET2 consensus
    old = dict(base, panel=[{"witness": "composition", "evidence": {"status": "ok", "patient_prediction": "TET2"}}],
               consensus={"leading_hypothesis": "TET2", "leading_confirmed_by_genetics": False})
    errs = RS.validate_patient_report(old)
    assert any("composition prediction (panel[0])" in e for e in errs), errs
    assert any("leading hypothesis that genetics did not confirm" in e and "TET2" in e for e in errs), errs
    # a subtype the genetics confirmed does not depend on the matrix and stays valid; a usable matrix is not constrained
    assert not [e for e in RS.validate_patient_report(dict(base, consensus={"leading_hypothesis": "NPM1", "leading_confirmed_by_genetics": True})) if "degenerate" in e]
    assert not [e for e in RS.validate_patient_report(dict(old, input_qc={"status": "ok", "notes": [], "degenerate": False}, specimen_class="not_excluded",
                control_gate={"available": True}, survival={"available": True}, drug_response={"available": True})) if "degenerate" in e]


def test_r10_single_cell_with_an_empty_matrix_says_where_the_counts_may_be_and_gives_no_result():
    import anndata as ad, numpy as np
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP

    def adata(X, raw=None, layers=None):
        a = ad.AnnData(X=np.asarray(X, dtype=np.float32))
        a.obs_names = ["C%d" % i for i in range(a.n_obs)]
        a.var_names = ["G%d" % i for i in range(a.n_vars)]
        if raw is not None:
            a.raw = ad.AnnData(X=np.asarray(raw, dtype=np.float32), obs=a.obs, var=a.var)
        for k, v in (layers or {}).items():
            a.layers[k] = np.asarray(v, dtype=np.float32)
        return a

    zero = {"degenerate": True, "degenerate_reason": "all-zero expression (every matched gene is 0)"}
    const = {"degenerate": True, "degenerate_reason": "constant expression (zero variance across genes)"}
    ones = np.ones((5, 8))
    kept = adata(np.zeros((5, 8)), raw=ones, layers={"counts": ones})
    nothing = adata(np.zeros((5, 8)), raw=np.zeros((5, 8)))
    # the hint names what the file holds elsewhere, and says it was not used; with nothing there it says it may be elsewhere
    h = IP._empty_matrix_hint(kept, zero)
    assert "its raw copy" in h and "the layer 'counts'" in h and "reads only the main expression matrix" in h and "not used" in h, h
    h0 = IP._empty_matrix_hint(nothing, zero)
    assert "stored elsewhere" in h0 and "reads only the main expression matrix" in h0 and "raw copy and" not in h0, h0
    assert IP._empty_matrix_hint(kept, const) == "" and IP._empty_matrix_hint(kept, {}) == ""        # only an EMPTY matrix
    # the witness that replaces the cell-makeup answer carries no prediction, whatever the raw copy holds
    meta = {"n_cells": 5, "mean_cosine": 0.0}
    res = IP._unusable_composition(kept, zero, meta)
    ev = res.evidence
    assert ev["status"] == "unavailable" and ev["patient_prediction"] is None and ev["patient_probability"] is None and ev["n_cells"] == 5, ev
    assert ev["patient_top_cellstates"] == {} and res.opinion["reliability_weight"] == 0.0 and res.opinion["summary"].startswith("no result"), res
    assert ev["reason"].startswith("Cell makeup was not computed: the expression matrix is empty (every value is 0)") and h in ev["reason"], ev["reason"]
    assert meta["status"] == "unavailable" and meta["reason"] == ev["reason"] and meta["mean_cosine"] == 0.0, meta
    assert "constant" in IP._unusable_composition(kept, const, {"n_cells": 5}).evidence["reason"]
    # the consensus: no leading hypothesis unless the genetics confirmed one
    arb = {"leading_hypothesis": "TET2", "subtype_call": "TET2 (single-witness prediction; unconfirmed)", "overall_confidence": "low",
           "leading_confirmed_by_genetics": False, "concordance": None, "per_witness_consistency": {"composition": "agree"},
           "conflicts": "", "rationale": "Leading hypothesis: TET2.", "ranked_therapy_hypotheses": [{"drug": "x"}]}
    out = IP._no_result_consensus(arb, zero)
    assert out["leading_hypothesis"].startswith("no result") and "TET2" not in json.dumps(out) and out["subtype_call"] == "no result", out
    assert out["overall_confidence"].startswith("unverified") and out["per_witness_consistency"] == {} and out["concordance"] is None, out
    assert out["ranked_therapy_hypotheses"] == arb["ranked_therapy_hypotheses"] and arb["leading_hypothesis"] == "TET2"
    anchored = dict(arb, leading_hypothesis="NPM1", leading_confirmed_by_genetics=True)
    assert IP._no_result_consensus(anchored, zero) == anchored


def test_r10_the_engine_checks_its_own_report_against_the_schema_before_it_writes_it(tmp_path):
    import types
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import report_schema as RS
    un = _r10_unavailable()
    consistent = {"mode": "bulk_panel", "calibration_applied_in_pipeline": True, "schema_version": 2, "sample_key": "k",
                  "clinical_supplied": {}, "specimen_class": "unavailable", "ingest": {"source": "f.tsv"},
                  "input_qc": {"status": "fail", "notes": ["all zero"], "degenerate": True},
                  "control_gate": un, "bulk_fusion_predictions": un, "coarse_composition": un, "survival": un, "drug_response": un,
                  "cohort_survival": un, "treatment_response": [dict(un, name="intensive_cr")], "mutation_caller": {"cohort_survival": un},
                  "mutation_predictions": [], "treatment_panel": [], "tests_panel": [], "consensus": {"leading_hypothesis": "no result: x"}}
    assert RS.validate_patient_report(consistent) == []
    # a lower-case-symbol table whose gate still answered: the contradiction the validator exists to catch
    contradictory = dict(consistent, control_gate={"available": True, "call": "not_excluded"}, specimen_class="not_excluded")
    inp = tmp_path / "in.tsv"
    inp.write_text("gene\tv\nA\t1\n", encoding="utf-8")
    real_cmd = M.ingest_cmd

    def run(report, rid):
        a = types.SimpleNamespace(input=str(inp), out_root=str(tmp_path), run_id=rid, kind="bulk", name="n", age=None, eln=None)
        target = tmp_path / rid / "patient_report.json"
        M.ingest_cmd = lambda _a, py: [py, "-c", "import sys; open(sys.argv[1], 'w', encoding='utf-8').write(sys.argv[2])", str(target), json.dumps(report)]
        try:
            rc = M.ingest(a)
        finally:
            M.ingest_cmd = real_cmd
        return rc, json.loads(target.read_text(encoding="utf-8"))

    rc, ok = run(consistent, "ok")                                   # a consistent report is written exactly as it is
    assert rc == 0 and "schema_errors" not in ok and "warnings" not in ok and ok["control_gate"] == un
    rc, bad = run(contradictory, "bad")                              # an inconsistent one is still written, and says so
    assert rc == 0 and bad["control_gate"] == contradictory["control_gate"] and bad["consensus"] == contradictory["consensus"]
    assert isinstance(bad["schema_errors"], list) and bad["schema_errors"], bad
    assert any("specimen_class" in e for e in bad["schema_errors"]) and any("control_gate.available" in e for e in bad["schema_errors"]), bad["schema_errors"]
    assert len(bad["warnings"]) == 1 and "consistency check" in bad["warnings"][0] and "Traceback" not in bad["warnings"][0], bad["warnings"]
    rc, more = run(dict(contradictory, warnings=["an earlier warning"]), "more")     # existing warnings are kept
    assert more["warnings"][0] == "an earlier warning" and len(more["warnings"]) == 2 and more["schema_errors"]
    # the check itself never blocks the write: a validator that crashes leaves the report as it was
    real_validate = RS.validate_patient_report

    def boom(_r):
        raise RuntimeError("validator crashed")

    RS.validate_patient_report = boom
    try:
        rc, crashed = run(contradictory, "crash")
    finally:
        RS.validate_patient_report = real_validate
    assert rc == 0 and "schema_errors" not in crashed and "warnings" not in crashed and crashed["control_gate"] == contradictory["control_gate"]


def test_r10_the_smoke_script_builds_a_bulk_table_that_passes_the_input_check(tmp_path):
    """desktop/scripts/smoke-packaged.sh builds the packaged app's bulk smoke patient and later prints its PDF. A table that FAILS
    the input check folds the model sections out of the PDF (2 pages instead of 9), and CI would find that only after a 20-minute
    installer build. So run the script's own generator block here and require its table to pass the check."""
    import os, re
    import pandas as pd
    sys.path.insert(0, str(M.PIPELINE))
    from amlmm import input_qc as Q
    text = (HERE.parent / "scripts" / "smoke-packaged.sh").read_text(encoding="utf-8").replace("\r\n", "\n")
    blocks = re.findall(r"\"\$PY\" - <<'EOF'\n(.*?)\nEOF\n", text, flags=re.S)
    block = next((b for b in blocks if "smoke_bulk.tsv" in b), None)
    assert block, "the smoke script no longer has the heredoc block that writes smoke_bulk.tsv"
    env = dict(os.environ, PIPE_DIR=str(M.PIPELINE), WORK_DIR=str(tmp_path), PYTHONDONTWRITEBYTECODE="1")
    run = subprocess.run([sys.executable, "-X", "utf8", "-c", block], env=env, capture_output=True, text=True, timeout=300)
    assert run.returncode == 0, run.stderr
    table = pd.read_csv(tmp_path / "smoke_bulk.tsv", sep="\t", index_col=0)["counts"].astype(float)
    q = Q.assess(table, Q.load_predictor(str(M.PIPELINE / "bulk_mutation_predictor.pkl")))
    assert q["status"] == "ok" and q["fail_cause"] is None and q["profile_correlation"] > 0.9, q


def test_r17_a_fusion_call_the_rna_reads_support_says_so_and_still_asks_for_the_test():
    """v0.2.7: RNA reads that join the two genes of a called fusion are evidence from sequencing, but not a clinical confirmation. The sentence under the
    confirmatory test and the suspected-APL lead say where the call came from; a call with no read evidence reads exactly as it did."""
    sys.path.insert(0, str(M.PIPELINE))
    import ingest_patient as IP
    plain = {"fusion": "t15_17", "label": "PML::RARA (t(15;17) APL)", "call": "present", "calibrated_probability": 0.9765}
    reads = dict(plain, read_evidence={"status": "positive", "sentence": "98 RNA reads join RARA exon 2 to PML exon 4"})
    assert IP._fusion_test_why(plain) == ("Bulk RNA fusion-signature caller predicts PML::RARA (t(15;17) APL) (98% calibrated likelihood; "
                                          "predicted from expression, NOT sequenced \u2014 confirm by FISH/RT-PCR).")
    why = IP._fusion_test_why(reads)
    assert "98 RNA reads join RARA exon 2 to PML exon 4" in why and "not a clinical confirmation" in why, why
    assert "NOT sequenced" not in why and "confirm by FISH/RT-PCR" in why, why
    assert IP._apl_basis({"predictions": [plain]}) == "RNA signature"
    assert IP._apl_basis({"predictions": [reads]}) == "RNA signature and RNA reads"
    # reads that join another fusion's genes do not change what the APL call rests on; a no-finding record or a malformed value does not count
    assert IP._apl_basis({"predictions": [dict(reads, fusion="inv16")]}) == "RNA signature"
    for bad in ({"status": "none", "sentence": "no RNA read crosses a junction"}, "yes", None):
        assert IP._apl_basis({"predictions": [dict(plain, read_evidence=bad)]}) == "RNA signature"
    assert IP._apl_basis(None) == "RNA signature" and IP._apl_basis({"available": False}) == "RNA signature"


def test_v0211_amlcg_and_rnaseq_marrow_figures_come_from_the_record_and_are_absent_without_it(tmp_path):
    sys.path.insert(0, str(M.PIPELINE))
    import survival_layer as SL
    import bulk_fusion_gate_layer as BFG
    rec = json.loads(Path(SL._AMLCG).read_text(encoding="utf-8"))
    s = rec["survival"]
    # survival: every arm AMLCG measured is quoted as stored, beside the age + ELN arm of the same cohort
    for arm in ("deployed_no_tx", "molecular", "full", "clin"):
        a = SL._amlcg_validation(arm)
        assert a["cohort"] == "AMLCG" and a["n"] == s["n"] and a["deaths"] == s["deaths"], a
        assert a["c_index"] == s["arms"][arm]["c_index"] and a["c_index_ci95"] == s["arms"][arm]["ci95"], a
        assert a["age_eln_c_index"] == s["arms"]["age_eln"]["c_index"], a
        assert a["gain_over_age_eln"] == s["gain_over_age_eln"][arm]["delta_c"], a
    # an arm AMLCG did not measure has no figure, never a made-up one
    assert SL._amlcg_validation("deployed") is None and SL._amlcg_validation("no_such_arm") is None
    # it travels with the TCGA-LAML record the report already carries
    ext = SL._external_validation("deployed_no_tx")
    assert ext["amlcg"]["c_index"] == s["arms"]["deployed_no_tx"]["c_index"] and ext["c_index"] is not None, ext
    # a missing or damaged file gives none, and the TCGA-LAML record is unchanged
    keep = SL._AMLCG
    try:
        SL._AMLCG = str(tmp_path / "absent.json")
        assert SL._amlcg_validation("deployed_no_tx") is None
        gone = SL._external_validation("deployed_no_tx")
        assert gone["amlcg"] is None and gone["c_index"] == ext["c_index"]
        (tmp_path / "bad.json").write_text("{not json", encoding="utf-8")
        SL._AMLCG = str(tmp_path / "bad.json")
        assert SL._amlcg_validation("deployed_no_tx") is None
    finally:
        SL._AMLCG = keep
    # healthy-vs-AML check: the counts of the three healthy cohorts and of the AML marrows, as stored
    r = rec["healthy_vs_aml_check"]["rnaseq_marrow"]
    x = BFG._external_rnaseq()
    assert x["n_healthy"] == r["healthy_marrow"]["n"] == 83 and x["healthy_control"] == r["healthy_marrow"]["control"] == 0, x
    # the 8 CD34+ normal cell samples of GSE327386 are not whole marrow: kept apart, not counted as healthy
    assert r["cd34_normal_progenitors"]["n"] == 8 and "healthy" not in r["cohorts"]["GSE327386"], r["cohorts"]["GSE327386"]
    assert x["healthy_indeterminate"] + x["healthy_not_excluded"] == x["n_healthy"], x
    assert x["n_aml"] == r["aml_marrow"]["n"] and x["aml_not_excluded"] == r["aml_marrow"]["not_excluded"], x
    assert x["healthy_cohorts"] == ["GSE249547", "GSE264117"], x   # GSE327386's 8 normal controls are CD34+ cells, not whole marrow: not a healthy cohort
    assert x["n_cmml_mds"] == r["non_aml_disease_marrow"]["n"] and x["cmml_mds_control"] == r["non_aml_disease_marrow"]["control"], x
    keep_here = BFG.HERE
    try:
        BFG.HERE = str(tmp_path / "pipeline")                      # no deliverables folder beside it
        assert BFG._external_rnaseq() is None
    finally:
        BFG.HERE = keep_here
    assert BFG._external_rnaseq() == x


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
