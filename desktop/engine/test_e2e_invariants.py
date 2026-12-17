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


def _run_ingest(td: Path, run_id: str, extra_args: list[str]) -> tuple[dict, str, dict]:
    cmd = [
        sys.executable, str(HERE / "mosaic_engine.py"), "ingest",
        "--out-root", str(td), "--run-id", run_id, *extra_args,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, f"mosaic_engine failed ({run_id}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    rep_path = td / run_id / "patient_report.json"
    log_text = (td / run_id / "engine.log").read_text(encoding="utf-8", errors="replace")
    assert not re.search(r"WARN .* skipped:|InconsistentVersionWarning", log_text), (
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

    print("\nALL 6 CROSS-LAYER PYTHON->SCHEMA->JS E2E INVARIANT SCENARIOS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
