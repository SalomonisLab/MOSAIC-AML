#!/usr/bin/env python3
"""Cross-layer End-to-End Clinical & Schema Invariant Suite (Python Engine -> report_schema -> JS report.js).

Runs real end-to-end `mosaic_engine.py ingest` scenarios and validates EVERY resulting
`patient_report.json` through BOTH:
  1. `pipeline/amlmm/report_schema.py` (typed Python schema + safety invariants)
  2. `desktop/src/lib/report.js` executed via Node.js (verifies exact frontend summary, remission,
     mutation, drug, and sequencing views match backend semantics with zero silent drop!).
"""
from __future__ import annotations

import json
import os
import pickle
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np

HERE = Path(__file__).resolve().parent
DESKTOP = HERE.parent
REPO = DESKTOP.parent
PIPELINE = REPO / "pipeline"
sys.path.insert(0, str(PIPELINE))

from amlmm import report_schema, scrna


def _eval_report_js(report_path: Path) -> dict:
    """Invoke the real desktop `src/lib/report.js` helpers via Node.js on `patient_report.json`."""
    node = shutil.which("node")
    if not node:
        raise RuntimeError("node binary not found in PATH")
    js_url = (DESKTOP / "src" / "lib" / "report.js").resolve().as_uri()
    script = (
        f"import fs from 'node:fs';"
        f"import * as R from {json.dumps(js_url)};"
        f"const rep = JSON.parse(fs.readFileSync({json.dumps(str(report_path))}, 'utf8'));"
        f"console.log(JSON.stringify({{"
        f"  findings: R.summaryFindings(rep),"
        f"  rem: R.remission(rep),"
        f"  drugs: R.drugsOf(rep),"
        f"  seq: R.sequencingOf(rep),"
        f"  bf: R.bulkFusionsOf(rep),"
        f"  muts: R.mutationRows(rep).slice(0, 8),"
        f"}}));"
    )
    res = subprocess.run([node, "--input-type=module", "-e", script], capture_output=True, text=True, check=True)
    return json.loads(res.stdout)


def _run_ingest(td: Path, run_id: str, extra_args: list[str], allow_skipped_layers: bool = False) -> tuple[dict, str, dict]:
    cmd = [
        sys.executable, str(HERE / "mosaic_engine.py"), "ingest",
        "--out-root", str(td), "--run-id", run_id, *extra_args,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, f"mosaic_engine failed ({run_id}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    rep_path = td / run_id / "patient_report.json"
    log_text = (td / run_id / "engine.log").read_text(encoding="utf-8", errors="replace")
    # a deliberately unusable input (all-zero table) makes layers refuse and say so; every other run must be silent
    skipped = r"" if allow_skipped_layers else r"WARN .* skipped:|"
    assert not re.search(skipped + r"InconsistentVersionWarning", log_text), (
        f"Unexpected warnings in {run_id}:\n{log_text}"
    )
    rep = json.loads(rep_path.read_text(encoding="utf-8"))
    schema_errs = report_schema.validate_patient_report(rep)
    assert not schema_errs, f"Schema invariant failures in {run_id}:\n" + "\n".join(schema_errs)
    js_out = _eval_report_js(rep_path)
    return rep, log_text, js_out


def _write_bulk_tsv(path: Path, genes: list[str], counts: np.ndarray, extra_zero_lnc: int = 0):
    with open(path, "w", encoding="utf-8") as f:
        f.write("gene\tcounts\n")
        for g, v in zip(genes, counts):
            f.write(f"{g}\t{int(v)}\n")
        for i in range(extra_zero_lnc):
            f.write(f"LINC_SYNTH_{i}\t0\n")


def main() -> int:
    with open(PIPELINE / "bulk_mutation_predictor.pkl", "rb") as f:
        bp = pickle.load(f)
    inv = {e: s for s, e in bp.sym2ens.items()}
    syms = [inv.get(g, g) for g in bp.genes]
    with open(PIPELINE / "bulk_control_gate.pkl", "rb") as f:
        gpkg = pickle.load(f)
    bio_sigs = gpkg["bio_sigs"]
    rng = np.random.default_rng(42)

    with tempfile.TemporaryDirectory() as td_s:
        td = Path(td_s)

        # Synthetic AML-like bulk profile (high primitive/blast, low mature neut/eryth)
        aml_cnt = rng.poisson(120, size=len(syms))
        blast_set = set(bio_sigs["blast_prim"] + bio_sigs["lsc17_core"] + bio_sigs["myeloblast"] + bio_sigs["hox_leuk"] + bio_sigs["prolif"])
        neut_set = set(bio_sigs["mature_neut"] + bio_sigs["sec_granule"] + bio_sigs["mature_eryth"])
        for i, s in enumerate(syms):
            if s in blast_set:
                aml_cnt[i] = 4000
            elif s in neut_set:
                aml_cnt[i] = 5
        p_aml = td / "aml.tsv"
        _write_bulk_tsv(p_aml, syms, aml_cnt)
        p_aml_60k = td / "aml_60k.tsv"
        _write_bulk_tsv(p_aml_60k, syms, aml_cnt, extra_zero_lnc=40000)

        # Synthetic healthy-like bulk profile (high ALL mature marrow lineages, low primitive/blast)
        blast_keys = {"blast_prim", "lsc17_core", "myeloblast", "hox_leuk", "prolif"}
        mature_all = {g for k, gs in bio_sigs.items() if k not in blast_keys for g in gs}
        hlth_cnt = rng.poisson(120, size=len(syms))
        for i, s in enumerate(syms):
            if s in mature_all:
                hlth_cnt[i] = 5000
            elif s in blast_set:
                hlth_cnt[i] = 0
        p_hlth = td / "healthy.tsv"
        _write_bulk_tsv(p_hlth, syms, hlth_cnt)

        # 1. Low-conf 1-read PML::RARA + SRSF2 p.P95H + relapsed elderly blank-induction
        f_low = td / "fus_low.tsv"
        f_low.write_text("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\nPML\tRARA\t1\t0\t0\tlow\n", encoding="utf-8")
        m_srsf = td / "srsf2.maf"
        m_srsf.write_text("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tt_alt_count\tt_depth\nSRSF2\tMissense_Mutation\tp.P95H\t40\t100\n", encoding="utf-8")
        rep1, _, js1 = _run_ingest(td, "r1_low_apl_srsf2", [
            "--kind", "bulk", "--input", str(p_aml), "--maf", str(m_srsf), "--fusions", str(f_low),
            "--name", "P_LowAPL_SRSF2", "--age", "78", "--sex", "M", "--disease-stage", "relapse",
        ])
        assert rep1["consensus"]["emergency_alert"] is None
        assert not (js1["seq"] and js1["seq"]["emergencyApl"])
        assert any("SRSF2" in t["driver"] for t in rep1["treatment_panel"])
        assert any("PML::RARA FISH" in t["test"] for t in rep1["tests_panel"])
        assert js1["rem"]["available"] is True and "78 years old" in (js1["rem"].get("age_caution") or "")
        print("PASS E2E 1: Low-conf PML::RARA + SRSF2 p.P95H + elderly blank-induction")

        # 2. High-conf PML::RARA emergency (verifies red banner in Python AND JS summaryFindings)
        f_hi = td / "fus_hi.tsv"
        f_hi.write_text("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\nPML\tRARA\t15\t12\t9\thigh\n", encoding="utf-8")
        rep2, _, js2 = _run_ingest(td, "r2_hi_apl", [
            "--kind", "bulk", "--input", str(p_aml), "--fusions", str(f_hi),
            "--name", "P_HiAPL", "--age", "45", "--induction", "non_intensive",
        ])
        assert rep2["sequencing_ingest"]["emergency_apl"] is True
        assert js2["seq"]["emergencyApl"] is True
        assert any("CLINICAL EMERGENCY" in s for s in js2["findings"])
        assert js2["rem"]["available"] is False and js2["rem"]["abstained"] is True
        print("PASS E2E 2: High-conf PML::RARA emergency + non-intensive CR abstention")

        # 3. Healthy-like marrow + isolated CHIP DNMT3A (3% VAF) -> control gate holds + JS shows chip_warning
        m_chip = td / "chip.maf"
        m_chip.write_text("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tt_alt_count\tt_depth\nDNMT3A\tMissense_Mutation\tp.R882H\t3\t100\n", encoding="utf-8")
        rep3, _, js3 = _run_ingest(td, "r3_chip_healthy", [
            "--kind", "bulk", "--input", str(p_hlth), "--maf", str(m_chip),
            "--name", "P_CHIP_Healthy", "--age", "72",
        ])
        assert rep3["control_gate"]["call"] == "control"
        assert rep3["mutation_caller"]["gated"] is True
        assert any("healthy marrow" in s.lower() for s in js3["findings"])
        assert any("CHIP-ambiguous" in s for s in js3["findings"])
        assert not any("No mutation was called" in s for s in js3["findings"])
        print("PASS E2E 3: Isolated CHIP DNMT3A does NOT bypass healthy control gate + JS chip_warning")

        # 4. 60k-gene GENCODE lncRNA invariance check
        rep4, _, _ = _run_ingest(td, "r4_60k_gencode", [
            "--kind", "bulk", "--input", str(p_aml_60k), "--name", "P_AML_60k", "--age", "60",
        ])
        assert abs(rep4["control_gate"]["p_diseased"] - rep1["control_gate"]["p_diseased"]) < 1e-5
        print("PASS E2E 4: 60k-gene GENCODE lncRNA table exact bulk_control_gate invariance")

        # 5. Single-cell .h5ad E2E (Model B honest abstention surfaced in JS + experimental scRNA fusion tag)
        ref = scrna.load_reference()
        sc_genes = list(dict.fromkeys(list(ref.index[:400]) + syms))
        a = ad.AnnData(X=rng.poisson(2, size=(60, len(sc_genes))).astype(np.float32))
        a.obs_names = [f"C{i}" for i in range(60)]
        a.var_names = sc_genes
        p_sc = td / "sc.h5ad"
        a.write_h5ad(p_sc)
        rep5, _, js5 = _run_ingest(td, "r5_scrna", [
            "--kind", "sc", "--input", str(p_sc), "--name", "P_SC",
            "--age", "64", "--eln", "Adverse", "--induction", "non_intensive",
        ])
        assert rep5["drug_response"]["model_b_calibrated"] is False
        assert js5["drugs"]["modelBCalibrated"] is False and js5["drugs"]["modelBWarning"]
        assert js5["bf"]["experimentalOnScRNA"] is True and js5["bf"]["suspectedApl"] is False
        print("PASS E2E 5: scRNA Model B warning surfaced to JS + experimental scRNA fusion screen")

        # 6. Round 6 C2 + C4: (a) --force-aml on healthy-gated specimen MUST run survival;
        #    (b) low-conf PML::RARA in healthy-gated hypocellular specimen MUST still emit urgent FISH test + JS alert!
        rep6a, _, js6a = _run_ingest(td, "r6a_force_aml", [
            "--kind", "bulk", "--input", str(p_hlth), "--name", "P_ForceAML",
            "--age", "68", "--eln", "Intermediate", "--force-aml",
        ])
        assert rep6a["control_gate"]["call"] == "control"
        assert rep6a["survival"]["available"] is True, f"R6-C2 survival stayed suppressed under --force-aml: {rep6a['survival']}"
        assert any("--force-aml" in s for s in js6a["findings"])

        rep6b, _, js6b = _run_ingest(td, "r6b_hypo_apl", [
            "--kind", "bulk", "--input", str(p_hlth), "--fusions", str(f_low),
            "--name", "P_HypoAPL", "--age", "55",
        ])
        assert rep6b["mutation_caller"]["gated"] is True
        assert any("PML::RARA" in str(t.get("test", "")) for t in (rep6b.get("tests_panel") or [])), "R6-C4 missing urgent PML::RARA test when gated"
        assert any("URGENT CONFIRMATION" in s and "PML::RARA" in s for s in js6b["findings"]), f"R6-C4 missing JS alert: {js6b['findings']}"
        print("PASS E2E 6: --force-aml runs Survival (R6-C2) + gated low-conf PML::RARA surfaces urgent FISH test & JS alert (R6-C4)")

        # 7. Round 8 B5 / M8: every report (bulk AND single-cell) carries schema_version 2 and input_qc, and
        #    ingest.source is the file NAME, never the uploader's directory layout.
        for rep, name, src in ((rep1, "bulk", "aml.tsv"), (rep2, "bulk", "aml.tsv"), (rep3, "bulk", "healthy.tsv"),
                               (rep4, "bulk", "aml_60k.tsv"), (rep5, "sc", "sc.h5ad"), (rep6a, "bulk", "healthy.tsv")):
            assert rep["schema_version"] == report_schema.SCHEMA_VERSION == 2, (name, rep.get("schema_version"))
            assert rep["input_qc"]["status"] in ("ok", "warn", "fail"), rep["input_qc"]
            assert rep["ingest"]["source"] == src, rep["ingest"]["source"]
            assert rep["provenance"]["source"] == src, rep["provenance"]["source"]
        # these synthetic tables (a flat Poisson floor with a handful of signature genes) are not marrow-like
        # profiles: the QC says so, and the run still completes (keep computing, mark the report)
        assert rep1["input_qc"]["status"] == "fail" and rep1["input_qc"]["notes"], rep1["input_qc"]
        assert rep5["input_qc"]["status"] == "fail", rep5["input_qc"]        # 60 cells of Poisson(2) noise
        assert rep5["input_qc"]["reference"] == "sc" and rep1["input_qc"]["reference"] == "beataml"
        # Round 10: the report says WHY the check failed (the app words the banner from it): these tables have every gene
        # and a profile that does not resemble marrow, so the cause is the profile, never the coverage
        assert rep5["input_qc"]["fail_cause"] == "profile" and rep1["input_qc"]["fail_cause"] == "profile", (rep5["input_qc"], rep1["input_qc"])

        # a profile drawn from the stored BeatAML reference mean (Poisson noise, ~0.75M reads) passes; the
        # same values on shuffled gene labels, and plain uniform noise, fail
        bp_ref = np.asarray(bp.refs["beataml"][0], dtype=float)
        ref_cnt = rng.poisson(20.0 * np.exp(1.5 * bp_ref))
        p_ref = td / "refprofile.tsv"
        _write_bulk_tsv(p_ref, syms, ref_cnt)
        rep7a, _, _ = _run_ingest(td, "r7a_ref_profile", ["--kind", "bulk", "--input", str(p_ref), "--name", "P_RefProfile", "--age", "60"])
        iq = rep7a["input_qc"]
        assert iq["status"] == "ok" and iq["notes"] == [] and iq["gene_overlap"] == 1.0 and iq["profile_correlation"] > 0.9, iq

        p_shuf = td / "shuffled_labels.tsv"
        _write_bulk_tsv(p_shuf, list(rng.permutation(syms)), ref_cnt)
        rep7b, _, _ = _run_ingest(td, "r7b_shuffled", ["--kind", "bulk", "--input", str(p_shuf), "--name", "P_Shuffled", "--age", "60"])
        assert rep7b["input_qc"]["status"] == "fail" and abs(rep7b["input_qc"]["profile_correlation"]) < 0.1, rep7b["input_qc"]
        assert rep7b["input_qc"]["fail_cause"] == "profile", rep7b["input_qc"]
        assert rep7b["control_gate"] and rep7b["mutation_predictions"], "a failed QC must not stop the layers from running"

        p_unif = td / "uniform.tsv"
        _write_bulk_tsv(p_unif, syms, rng.integers(0, 1000, size=len(syms)))
        rep7c, _, _ = _run_ingest(td, "r7c_uniform", ["--kind", "bulk", "--input", str(p_unif), "--name", "P_Uniform", "--age", "60"])
        assert rep7c["input_qc"]["status"] == "fail" and rep7c["input_qc"]["notes"], rep7c["input_qc"]
        print("PASS E2E 7: schema_version 2 + input_qc on bulk and sc runs, basename source; marrow-like ok, shuffled/uniform/synthetic fail but still run")

        # 8. Round 8 M9: an all-zero table is unusable. The fusion caller and the deconvolution refuse, the gate
        #    is unavailable, and no text reads "no APL / no high-confidence drivers" as if the checks had run.
        p_zero = td / "allzero.tsv"
        _write_bulk_tsv(p_zero, syms, np.zeros(len(syms), dtype=int))
        rep8, log8, js8 = _run_ingest(td, "r8_all_zero", ["--kind", "bulk", "--input", str(p_zero), "--name", "P_AllZero", "--age", "60"],
                                      allow_skipped_layers=True)
        assert rep8["input_qc"]["status"] == "fail" and rep8["input_qc"]["degenerate"], rep8["input_qc"]
        assert rep8["specimen_class"] == "unavailable", rep8["specimen_class"]
        assert rep8["control_gate"]["available"] is False and rep8["control_gate"].get("reason"), rep8["control_gate"]
        assert rep8["bulk_fusion_predictions"]["available"] is False, rep8["bulk_fusion_predictions"]
        assert rep8["coarse_composition"]["available"] is False, rep8["coarse_composition"]
        # Round 9: the layers that kept running after that fix are unavailable too (survival used to answer 'high
        # risk, 2-year 0.086' from an empty table), each with a plain reason and no number computed from nothing
        for key in ("survival", "drug_response", "cohort_survival"):
            blk = rep8[key]
            assert blk["available"] is False and blk.get("reason"), (key, blk)
            assert "Error" not in blk["reason"] and "Traceback" not in blk["reason"], (key, blk)
        assert not {"risk_group", "survival_probability", "risk_score"} & set(rep8["survival"]), rep8["survival"]
        assert rep8["treatment_response"] and all(t.get("available") is False and t.get("reason") for t in rep8["treatment_response"]), rep8["treatment_response"]
        assert rep8["mutation_caller"]["n_confident_present"] == 0 and not any(p["call"] == "present" for p in rep8["mutation_predictions"])
        assert rep8["input_qc"]["degenerate_reason"] and "all-zero" in rep8["input_qc"]["degenerate_reason"], rep8["input_qc"]
        lead = json.dumps(rep8["consensus"]).lower()
        assert "no high-confidence drivers" not in lead and "apl absent" not in lead and "no apl" not in lead, rep8["consensus"]
        assert "could not run" in lead or "no result" in lead, rep8["consensus"]
        assert not any("healthy marrow" in s.lower() and "no mutation" in s.lower() for s in js8["findings"]), js8["findings"]
        print("PASS E2E 8: all-zero bulk table -> gate/fusion/deconvolution/survival/drug/clinical response unavailable, specimen_class unavailable, no 'nothing found' text")

        # 9. Round 8 B13: a control gate that CRASHES is reported as unavailable with a plain reason and the
        #    raw exception kept apart in `error`; the run itself still finishes (bulk and single-cell).
        sys.path.insert(0, str(PIPELINE))
        import ingest_patient as IP
        import bulk_fusion_gate_layer as BFG
        import control_gate as CG

        def _in_process(argv):
            old_argv, old_cwd = sys.argv, os.getcwd()
            os.chdir(PIPELINE)
            sys.argv = ["ingest_patient.py", *argv, "--no-llm", "--dataset", "desktop", "--out-root", str(td)]
            try:
                return IP.main()
            finally:
                sys.argv = old_argv
                os.chdir(old_cwd)

        orig_bulk_gate, orig_sc_gate = BFG.score_bulk_control_gate, CG.score_gate

        def _boom(*_a, **_k):
            raise ValueError("synthetic gate failure: shape (3,) vs (5,)")

        try:
            BFG.score_bulk_control_gate = _boom
            assert _in_process(["--bulk", str(p_ref), "--name", "P_CrashBulk", "--run-id", "r9a_gate_crash_bulk"]) == 0
            CG.score_gate = _boom
            assert _in_process(["--sample", str(p_sc), "--name", "P_CrashSc", "--run-id", "r9b_gate_crash_sc"]) == 0, \
                "a crashed single-cell control gate must not abort the whole ingest"
        finally:
            BFG.score_bulk_control_gate, CG.score_gate = orig_bulk_gate, orig_sc_gate
        for rid, what in (("r9a_gate_crash_bulk", "bulk"), ("r9b_gate_crash_sc", "sc")):
            rep9 = json.loads((td / rid / "patient_report.json").read_text(encoding="utf-8"))
            assert not report_schema.validate_patient_report(rep9), report_schema.validate_patient_report(rep9)
            cg = rep9["control_gate"]
            assert cg["available"] is False, (what, cg)
            assert "ValueError" not in cg["reason"] and "shape" not in cg["reason"] and "could not run" in cg["reason"], (what, cg)
            assert "synthetic gate failure" in cg["error"] and "ValueError" in cg["error"], (what, cg)
            assert rep9["specimen_class"] == "unavailable", (what, rep9["specimen_class"])
        print("PASS E2E 9: crashed control gate (bulk and single-cell) -> available=false, plain reason, exception in `error`, run completes")

        # 10. Round 10 (High 3): a single-cell matrix with nothing in it is "no result", not the subtype it happens to map
        #     to. An all-zero 60-cell file used to give 'closest subtype TET2 (39%)' and a TET2 consensus, a constant one
        #     NPM1. The counts of such a file are often kept in `.raw` or a layer: the report says so, and nothing is read
        #     from there (no silent fallback).
        def _sc_file(name, X, raw=None, layers=None):
            a_ = ad.AnnData(X=np.asarray(X, dtype=np.float32))
            a_.obs_names = [f"C{i}" for i in range(a_.n_obs)]
            a_.var_names = sc_genes
            if raw is not None:
                a_.raw = ad.AnnData(X=np.asarray(raw, dtype=np.float32), obs=a_.obs, var=a_.var)
            for k, v in (layers or {}).items():
                a_.layers[k] = np.asarray(v, dtype=np.float32)
            p_ = td / name
            a_.write_h5ad(p_)
            return p_

        sc_counts = rng.poisson(2, size=(60, len(sc_genes)))
        p_sc_zero = _sc_file("sc_all_zero.h5ad", np.zeros(sc_counts.shape), raw=sc_counts, layers={"counts": sc_counts})
        p_sc_const = _sc_file("sc_constant.h5ad", np.full(sc_counts.shape, 3.0))
        reps10 = {}
        for rid, path, word in (("r10a_sc_all_zero", p_sc_zero, "all-zero"), ("r10b_sc_constant", p_sc_const, "constant")):
            rep10, _, js10 = _run_ingest(td, rid, ["--kind", "sc", "--input", str(path), "--name", "P_" + rid, "--age", "60"],
                                         allow_skipped_layers=True)
            reps10[rid] = rep10
            iq10 = rep10["input_qc"]
            assert iq10["status"] == "fail" and iq10["degenerate"] and word in iq10["degenerate_reason"], iq10
            assert iq10["fail_cause"] == "degenerate", iq10
            comp10 = next(e for e in rep10["panel"] if e["witness"] == "composition")["evidence"]
            assert comp10["status"] == "unavailable" and comp10["patient_prediction"] is None, comp10
            assert comp10["patient_probability"] is None and not comp10["patient_top_cellstates"], comp10
            assert str(comp10["reason"] or "").startswith("Cell makeup was not computed") and "Error" not in str(comp10["reason"]), comp10
            cons10 = rep10["consensus"]
            assert not cons10["leading_confirmed_by_genetics"], cons10
            assert str(cons10["leading_hypothesis"] or "").startswith("no result") and cons10["subtype_call"] == "no result", cons10
            assert str(cons10["overall_confidence"] or "").startswith("unverified"), cons10
            assert not cons10["per_witness_consistency"] and not cons10["conflicts"] and cons10["concordance"] is None, cons10
            said = " ".join(str(cons10.get(k)) for k in ("leading_hypothesis", "subtype_call", "rationale")) + " " + comp10["reason"]
            assert not re.search(r"TET2|NPM1|HSC-1|MultiLin|single-witness", said), said   # what the old code answered with
            assert rep10["specimen_class"] == "unavailable" and rep10["control_gate"]["available"] is False, rep10["control_gate"]
            assert rep10["ingest"]["composition_quality"]["status"] == "unavailable", rep10["ingest"]["composition_quality"]
            # the Summary the app shows: no cell-makeup line, no leading hypothesis
            assert not any(re.search(r"Cell makeup most resembles|Leading hypothesis|TET2|NPM1", s) for s in js10["findings"]), js10["findings"]
        zero_notes = " ".join(reps10["r10a_sc_all_zero"]["input_qc"]["notes"])
        zero_why = next(e for e in reps10["r10a_sc_all_zero"]["panel"] if e["witness"] == "composition")["evidence"]["reason"]
        for txt in (zero_notes, zero_why):    # where the counts are, in plain words, and that this app did not read them
            assert "raw copy" in txt and "layer 'counts'" in txt and "reads only the main expression matrix" in txt, txt
        assert "the expression matrix is empty (every value is 0)" in zero_why, zero_why
        assert "reads only the main expression matrix" not in " ".join(reps10["r10b_sc_constant"]["input_qc"]["notes"]), "a constant matrix is not an empty one"
        print("PASS E2E 10: all-zero and constant single-cell files -> composition and consensus say 'no result' (no TET2 / NPM1), where the counts may be is named, nothing read from raw / layers")

        # 11. Round 10 (Medium 5): a table whose gene symbols are lower-case matches no model gene (matching stays exact: a
        #     mouse Title-case table must never read as human). The input check says so in plain words, and every layer
        #     agrees with it: the gate, fusion caller and consensus used to answer as if the table were usable (the gate
        #     and the fusion caller match symbols without regard to letter case).
        p_lower = td / "lowercase.tsv"
        _write_bulk_tsv(p_lower, [s.lower() for s in syms], ref_cnt)
        rep11, _, js11 = _run_ingest(td, "r11_lowercase", ["--kind", "bulk", "--input", str(p_lower), "--name", "P_Lower", "--age", "60"],
                                     allow_skipped_layers=True)          # _run_ingest also runs the schema validator
        iq11 = rep11["input_qc"]
        assert iq11["status"] == "fail" and iq11["degenerate"] and iq11["fail_cause"] == "unmatched" and iq11["gene_overlap"] == 0.0, iq11
        assert "lower-case" in iq11["degenerate_reason"] and "upper-case human (HGNC) symbols such as NPM1" in iq11["degenerate_reason"], iq11
        assert iq11["symbol_case_hint"]["style"] == "lower-case" and iq11["symbol_case_hint"]["extra_genes"] > 0.9 * iq11["n_model_genes"], iq11
        assert any("convert the symbols to upper case" in n for n in iq11["notes"]), iq11["notes"]
        assert rep11["specimen_class"] == "unavailable"
        for key in ("control_gate", "bulk_fusion_predictions", "coarse_composition", "survival", "drug_response"):
            blk11 = rep11[key]
            assert blk11["available"] is False and "lower-case" in blk11["reason"] and "Error" not in blk11["reason"], (key, blk11)
        lead11 = str(rep11["consensus"]["leading_hypothesis"] or "")
        assert lead11.startswith("no result") and "lower-case" in lead11 and "high-confidence drivers" not in lead11, rep11["consensus"]
        assert str(rep11["consensus"]["overall_confidence"] or "").startswith("unverified"), rep11["consensus"]
        assert not any(p["call"] == "present" for p in rep11["mutation_predictions"]), "nothing may be called from a table no gene of which matched"
        assert "schema_errors" not in rep11 and "warnings" not in rep11, "a consistent report passes the engine's own check untouched"
        assert not any(re.search(r"no mutation|No mutation", s) for s in js11["findings"]), js11["findings"]
        print("PASS E2E 11: lower-case gene symbols -> input check names the letter case; gate, fusion, deconvolution, survival, drug and consensus all say 'no result'; the report passes its own schema check")

    print("\nALL 11 CROSS-LAYER PYTHON->SCHEMA->JS E2E INVARIANT SCENARIOS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
