"""Unit tests for Track 2D multimodal witness interfaces (VCF/MAF/fusions, BM morphology MIL, Flow FCS/DeepSets)."""
from __future__ import annotations

import os
import struct
import sys
import tempfile
import unittest
import numpy as np

PIPELINE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if PIPELINE not in sys.path:
    sys.path.insert(0, PIPELINE)

from amlmm.ledger import Ledger
from amlmm.modalities import (
    parse_vcf_variants,
    parse_maf_variants,
    parse_fusions_tsv,
    build_genetic_witness_result,
    GatedAttentionMILNumpy,
    run_morphology_witness,
    read_fcs_events,
    DeepSetsFlowNumpy,
    run_flow_witness,
)


def _write_synthetic_fcs(path: str, data: np.ndarray, channels: list[str]) -> None:
    """Write a compliant FCS 3.0 float32 list-mode file for testing `read_fcs_events`."""
    n_tot, n_par = data.shape
    kv = [
        "$BEGINANALYSIS", "0", "$ENDANALYSIS", "0",
        "$BEGINSTEXT", "0", "$ENDSTEXT", "0",
        "$BYTEORD", "1,2,3,4", "$DATATYPE", "F", "$MODE", "L",
        "$NEXTDATA", "0", "$PAR", str(n_par), "$TOT", str(n_tot),
    ]
    for i, ch in enumerate(channels, 1):
        kv.extend([f"$P{i}B", "32", f"$P{i}E", "0,0", f"$P{i}N", ch, f"$P{i}R", "262144", f"$P{i}S", ch])
    text_bytes = ("/" + "/".join(kv) + "/").encode("latin1")
    text_start = 256
    text_end = text_start + len(text_bytes) - 1
    data_start = text_end + 1
    payload = np.asarray(data, dtype="<f4").tobytes()
    data_end = data_start + len(payload) - 1
    header = (
        f"FCS3.0    "
        f"{text_start:8d}{text_end:8d}"
        f"{data_start:8d}{data_end:8d}"
        f"{0:8d}{0:8d}"
    ).encode("ascii")
    with open(path, "wb") as f:
        f.write(header)
        f.write(b" " * (text_start - len(header)))
        f.write(text_bytes)
        f.write(payload)


class TestModalitiesTrack2D(unittest.TestCase):
    def test_vcf_and_arriba_fusion_ingest_into_ledger(self):
        with tempfile.TemporaryDirectory() as td:
            vcf_p = os.path.join(td, "patient.vcf")
            with open(vcf_p, "w", encoding="utf-8") as f:
                f.write("##fileformat=VCFv4.2\n")
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
                # FLT3-ITD (dominant VAF 0.35), IDH1 R132H (subclonal VAF 0.12), low-VAF noise (filtered)
                f.write("chr13\t28034100\t.\tA\tAGCATGCATGCATGCATGC\t100\tPASS\tGENE=FLT3;HGVSP=p.Y591_V592insITD;DP=200\tGT:AD:AF\t0/1:130,70:0.35\n")
                f.write("chr2\t208248388\t.\tC\tT\t90\tPASS\tANN=T|missense_variant|MODERATE|IDH1|ENSG00000138413|t|t|c|1|c.395G>A|p.Arg132His\tGT:AD:DP\t0/1:88,12:100\n")
                f.write("chr17\t7675088\t.\tC\tT\t20\tPASS\tGENE=TP53;HGVSP=p.R175H\tGT:AF:DP\t0/1:0.005:200\n")

            fus_p = os.path.join(td, "fusions.tsv")
            with open(fus_p, "w", encoding="utf-8") as f:
                f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
                f.write("PML\tRARA\t18\t14\t9\thigh\n")
                f.write("CBFB\tMYH11\t1\t0\t0\tlow\n")

            variants = parse_vcf_variants(vcf_p)
            fusions = parse_fusions_tsv(fus_p)
            self.assertEqual([v["token"] for v in variants], ["FLT3_ITD", "IDH1_R132"])
            self.assertEqual(variants[0]["clonality"], "dominant")
            self.assertEqual(variants[1]["clonality"], "subclonal")
            self.assertAlmostEqual(variants[1]["vaf"], 0.12, places=3)

            self.assertEqual(len(fusions), 1)
            self.assertEqual(fusions[0]["cyto_flag"], "t15_17")
            self.assertTrue(fusions[0]["emergency"])

            res = build_genetic_witness_result(variants=variants, fusions=fusions)
            self.assertEqual(res.domain, "genetic")
            self.assertEqual(res.grounding, "deterministic_fact")
            self.assertTrue(res.evidence["eln_2022_hint"]["emergency"])

            led = Ledger("SYNTH_P1", "AML")
            led.append(res)
            self.assertEqual(len(led.current_entries()), 1)

    def test_maf_and_star_fusion(self):
        with tempfile.TemporaryDirectory() as td:
            maf_p = os.path.join(td, "patient.maf")
            with open(maf_p, "w", encoding="utf-8") as f:
                f.write("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tt_alt_count\tt_depth\n")
                f.write("NPM1\tFrame_Shift_Ins\tp.W288fs\t45\t100\n")
                f.write("KIT\tMissense_Mutation\tp.D816V\t20\t100\n")
                f.write("TP53\tSilent\tp.P72P\t50\t100\n")

            star_p = os.path.join(td, "star_fusion.tsv")
            with open(star_p, "w", encoding="utf-8") as f:
                f.write("#FusionName\tJunctionReadCount\tSpanningFragCount\n")
                f.write("CBFB--MYH11\t25\t12\n")

            vs = parse_maf_variants(maf_p)
            fs = parse_fusions_tsv(star_p)
            self.assertEqual([v["token"] for v in vs], ["NPM1_exon12_frameshift", "KIT_D816"])
            self.assertEqual(fs[0]["cyto_flag"], "inv16")
            res = build_genetic_witness_result(vs, fs)
            self.assertEqual(res.evidence["eln_2022_hint"]["eln_2022"], "Favorable")

    def test_morphology_mil_witness_and_npz_roundtrip(self):
        rng = np.random.RandomState(42)
        patches = rng.randn(128, 768).astype(np.float32)
        model = GatedAttentionMILNumpy.init_prototype(d_in=768, d_hid=64, d_attn=32, seed=7, encoder_name="Phikon-v2")
        with tempfile.TemporaryDirectory() as td:
            ckpt = os.path.join(td, "morph_mil.npz")
            model.save_npz(ckpt)
            reloaded = GatedAttentionMILNumpy.load_npz(ckpt, cv_permutation_p=0.002)
            res = run_morphology_witness(patches, model=reloaded, calibrated=True, slide_id="SLIDE_01")
            self.assertEqual(res.domain, "predictive")
            self.assertEqual(res.evidence["n_patches"], 128)
            self.assertAlmostEqual(sum(res.evidence["subtype_probabilities"].values()), 1.0, places=3)
            self.assertGreaterEqual(res.evidence["predicted_blast_pct"], 0.0)
            self.assertLessEqual(res.evidence["predicted_blast_pct"], 100.0)
            self.assertEqual(len(res.evidence["top_attended_patches"]), 8)

    def test_fcs_binary_reader_and_flow_witness_gating(self):
        rng = np.random.RandomState(11)
        channels = ["FSC-A", "SSC-A", "CD45", "CD34", "CD117", "CD33", "HLA-DR", "CD38", "CD7", "MPO"]
        n = 400
        raw = np.abs(rng.normal(20.0, 5.0, size=(n, len(channels)))).astype(np.float32)
        # Create 40% CD34-/HLA-DR-/CD117+/CD33+/MPO+ APL-like blasts + aberrant CD7+
        raw[:160, 4] = 2500.0  # CD117+
        raw[:160, 5] = 3000.0  # CD33+
        raw[:160, 8] = 1800.0  # CD7+ LAIP
        raw[:160, 9] = 2200.0  # MPO+
        raw[:160, 3] = 10.0    # CD34-
        raw[:160, 6] = 10.0    # HLA-DR-

        with tempfile.TemporaryDirectory() as td:
            fcs_p = os.path.join(td, "aml_panel.fcs")
            _write_synthetic_fcs(fcs_p, raw, channels)
            ev, chs = read_fcs_events(fcs_p, arcsinh_cofactor=150.0)
            self.assertEqual(ev.shape, (n, len(channels)))
            self.assertIn("HLA-DR", chs)

            res = run_flow_witness(ev, chs, calibrated=False)
            self.assertEqual(res.domain, "cell_state")
            g = res.evidence["gating"]
            self.assertAlmostEqual(g["blast_fraction"], 0.40, places=2)
            self.assertEqual(g["control_gate_flow"], "aml_blast_expanded")
            self.assertGreaterEqual(g["apl_like_fraction"], 0.35)
            self.assertIn("CD7+", g["aberrant_laip_markers"])

            led = Ledger("SYNTH_P1", "AML")
            led.append(res)
            self.assertEqual(len(led.current_entries()), 1)
            # M4: Uncalibrated prototype DeepSets must NOT emit a fake probability
            self.assertIsNone(res.evidence["deepsets"]["deepsets_aml_prob"])

    def test_round2_clinical_vcf_fusion_arbiter_and_flow_regressions(self):
        """Regression tests for Round 2 Hostile Peer Review findings (C4, M4)."""
        from amlmm import arbiter
        from amlmm.agent import AgentResult
        from types import SimpleNamespace

        with tempfile.TemporaryDirectory() as td:
            # 1. Paired NORMAL+TUMOR VCF with VEP CSQ (HGVSp at col 11), gnomAD INFO/AF, synonymous filter,
            #    multi-allelic ALT, and codon boundary (G120 != G12).
            vcf_p = os.path.join(td, "paired_vep.vcf")
            with open(vcf_p, "w", encoding="utf-8") as f:
                f.write("##fileformat=VCFv4.2\n")
                f.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp">\n')
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL_BM\tTUMOR_BM\n")
                # VEP CSQ with first transcript non-coding/synonymous, second transcript IDH2 R140Q (col 11!)
                # INFO/AF=0.0001 (gnomAD!) must NOT override FORMAT/AD (30/100 = 0.30) in TUMOR_BM (col 10)!
                f.write("chr15\t90088702\t.\tC\tT\t100\tPASS\tAF=0.0001;CSQ=T|synonymous_variant|LOW|IDH2|G|T|F|PC|4/11||c.1A>G|p.Lys1=,T|missense_variant|MODERATE|IDH2|G|T|F|PC|4/11||c.419G>A|p.Arg140Gln\tGT:AD:DP\t0/0:100,0:100\t0/1:70,30:100\n")
                # Synonymous TP53 variant MUST be rejected
                f.write("chr17\t7675088\t.\tC\tT\t99\tPASS\tCSQ=T|synonymous_variant|LOW|TP53|G|T|F|PC|4/11||c.215C>G|p.Pro72=\tGT:AD:DP\t0/0:100,0:100\t0/1:50,50:100\n")
                # NRAS G120V must NOT match NRAS_G12!
                f.write("chr1\t114713909\t.\tC\tA\t99\tPASS\tGENE=NRAS;HGVSP=p.G120V;CONSEQUENCE=missense_variant\tGT:AD:DP\t0/0:100,0:100\t0/1:60,40:100\n")
            vs = parse_vcf_variants(vcf_p)
            self.assertEqual([v["token"] for v in vs], ["IDH2_R140", "NRAS"])
            self.assertAlmostEqual(vs[0]["vaf"], 0.30, places=3)

            # 2. Non-MLLT3 KMT2A fusion (KMT2A::AFDN) -> Adverse (never Intermediate!), and overrides NPM1!
            #    Also: low-support PML::RARA (2 reads, low conf) is NEVER silently dropped!
            #    Also: NaN in discordant_mates does NOT crash!
            fus_k = os.path.join(td, "kmt2a_adv.tsv")
            with open(fus_k, "w", encoding="utf-8") as f:
                f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
                f.write("KMT2A\tAFDN\t8\t5\t\thigh\n")
            fk = parse_fusions_tsv(fus_k)
            self.assertEqual(len(fk), 1)
            self.assertEqual(fk[0]["eln_tier"], "Adverse")
            res_k = build_genetic_witness_result(
                variants=[{"gene": "NPM1", "token": "NPM1", "vaf": 0.4, "clonality": "dominant"}],
                fusions=fk,
            )
            self.assertEqual(res_k.evidence["eln_2022_hint"]["eln_2022"], "Adverse")
            # therapy_biomarkers must be empty so arbiter never misclassifies DNA mutations as surface_therapies
            self.assertEqual(res_k.evidence["therapy_biomarkers"], [])

            fus_apl = os.path.join(td, "apl_low.tsv")
            with open(fus_apl, "w", encoding="utf-8") as f:
                f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
                f.write("PML\tRARA\t2\t0\t0\tlow\n")
            fa = parse_fusions_tsv(fus_apl)
            self.assertEqual(len(fa), 1)
            # Round 4 M5 & Round 5 C1: low-conf 1-2 read artifact flags urgent FISH/RT-PCR confirmation
            # WITHOUT firing immediate ATRA emergency or injecting t15_17 into confirmed present_tokens!
            self.assertFalse(fa[0]["emergency"])
            self.assertTrue(fa[0]["low_confidence_urgent_confirm"])
            res_apl_lo = build_genetic_witness_result(variants=[], fusions=fa)
            self.assertNotIn("t15_17", res_apl_lo.evidence["present_tokens"])
            self.assertNotIn("t15_17", res_apl_lo.evidence["present"])
            self.assertFalse(res_apl_lo.evidence["eln_2022_hint"]["emergency"])
            self.assertEqual(len(res_apl_lo.evidence["low_confidence_fusions"]), 1)

            # Round 4 C5 & Round 5 H4: TP53 VAF < 10%, NPM1 without karyotype, FLT3-ITD without karyotype,
            # and NPM1 missense VUS (must NOT override MDS-related Adverse!)
            tp53_lo = build_genetic_witness_result(
                variants=[{"gene": "TP53", "token": "TP53", "vaf": 0.04, "clonality": "subclonal"}],
                fusions=[],
            )
            self.assertFalse(tp53_lo.evidence["eln_2022_hint"]["definite"])
            self.assertNotEqual(tp53_lo.evidence["eln_2022_hint"]["eln_2022"], "Adverse")

            npm1_only = build_genetic_witness_result(
                variants=[{"gene": "NPM1", "token": "NPM1_exon12_frameshift", "vaf": 0.42, "clonality": "dominant"}],
                fusions=[],
            )
            self.assertFalse(npm1_only.evidence["eln_2022_hint"]["definite"])
            self.assertIn("Provisional Favorable", npm1_only.evidence["eln_2022_hint"]["eln_2022"])

            flt3_only = build_genetic_witness_result(
                variants=[{"gene": "FLT3", "token": "FLT3_ITD", "vaf": 0.30, "clonality": "dominant"}],
                fusions=[],
            )
            self.assertFalse(flt3_only.evidence["eln_2022_hint"]["definite"])
            self.assertIn("Provisional Intermediate", flt3_only.evidence["eln_2022_hint"]["eln_2022"])

            npm1_vus_asxl1 = build_genetic_witness_result(
                variants=[
                    {"gene": "NPM1", "token": "NPM1", "consequence": "missense_variant", "hgvsp": "p.A50T", "vaf": 0.4},
                    {"gene": "ASXL1", "token": "ASXL1", "consequence": "frameshift_variant", "vaf": 0.35},
                ],
                fusions=[],
            )
            self.assertEqual(npm1_vus_asxl1.evidence["eln_2022_hint"]["eln_2022"], "Adverse")

            # 3. Empty VCF/fusion ELN hint must set definite=False (never fabricate Intermediate)
            empty_res = build_genetic_witness_result([], [])
            self.assertFalse(empty_res.evidence["eln_2022_hint"]["definite"])

            # 4. Arbiter merges multiple genetic witnesses without overwriting earlier --mutations
            led = Ledger("SYNTH_MERGE", "subtype")
            led.append(AgentResult("genetics", "genetic", "deterministic_fact", "independent", status="ok",
                                   evidence={"present": ["TP53"], "targetable": {"TP53": True}},
                                   opinion={"reliability_weight": 1.0}), round=0)
            led.append(empty_res, round=0)
            cons = arbiter.reconcile_patient(None, SimpleNamespace(knowledge=None), led)
            self.assertEqual(cons["leading_hypothesis"], "TP53")
            self.assertTrue(cons["leading_confirmed_by_genetics"])

            # 5. M4: CD34-/CD117- classic hypergranular APL still triggers APL immunophenotype screen!
            channels = ["CD34", "CD117", "CD33", "HLA-DR", "MPO"]
            ev = np.zeros((200, 5), dtype=np.float32)
            ev[:120, 2] = 3.5  # CD33+
            ev[:120, 4] = 3.5  # MPO+
            # CD34=0, CD117=0, HLA-DR=0 -> blast_mask (CD34+|CD117+) has 0 events, yet APL screen MUST fire!
            flow_res = run_flow_witness(ev, channels, calibrated=False)
            self.assertGreaterEqual(flow_res.evidence["gating"]["apl_like_fraction"], 0.55)
            self.assertIsNone(flow_res.evidence["deepsets"]["deepsets_aml_prob"])

    def test_round6_and_7_clinical_safety_regressions(self):
        """Regression tests for Round 6 & 7 clinical VCF/MAF/Fusion/Flow/ELN/Therapy/Gate findings."""
        from amlmm import therapy
        from amlmm.modalities.flow_witness import _norm_channel
        from amlmm.drug import agents as AG
        import ingest_patient as IP

        with tempfile.TemporaryDirectory() as td:
            # R6-C3 + R7-C2 + R7-C3 + R7-C5 + R7-M3:
            # VCF with GT=0/0 (must skip), NPM1 missense VUS (must be NPM1_other, not NPM1),
            # FLT3 N676K (must be FLT3_other_TKD_or_JM, never quizartinib), KMT2A SNV (KMT2A_SNV, never kmt2a),
            # VEP anchor-stripped multi-allelic indel (must select alt_idx=1 VAF 0.40, not alt_idx=0 VAF 0.01).
            vcf_p = os.path.join(td, "r7_safety.vcf")
            with open(vcf_p, "w", encoding="utf-8") as f:
                f.write("##fileformat=VCFv4.2\n")
                f.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp">\n')
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
                f.write("chr17\t7675088\t.\tC\tT\t100\tPASS\tGENE=TP53;HGVSP=p.R175H\tGT:AD:DP\t0/0:80,0:80\n")
                f.write("chr5\t171400000\t.\tG\tA\t90\tPASS\tGENE=NPM1;HGVSP=p.E121K;CONSEQUENCE=missense_variant\tGT:AD:DP\t0/1:60,40:100\n")
                f.write("chr13\t28034000\t.\tG\tT\t90\tPASS\tGENE=FLT3;HGVSP=p.N676K;CONSEQUENCE=missense_variant\tGT:AD:DP\t0/1:60,40:100\n")
                f.write("chr11\t118480000\t.\tC\tT\t90\tPASS\tGENE=KMT2A;HGVSP=p.P100L;CONSEQUENCE=missense_variant\tGT:AD:DP\t0/1:60,40:100\n")
                f.write("chr2\t208248388\t.\tCA\tC,CTCTG\t90\tPASS\tCSQ=TCTG|frameshift_variant|HIGH|NPM1|G|T|F|PC|12/12||c.860_863dup|p.Trp288CysfsTer12\tGT:AD:DP\t0/2:60,1,39:100\n")
            vs = parse_vcf_variants(vcf_p)
            toks = [v["token"] for v in vs]
            self.assertNotIn("TP53", toks)  # GT=0/0 skipped (R7-C5)
            self.assertIn("NPM1_other", toks)  # R6-C3
            self.assertIn("FLT3_other_TKD_or_JM", toks)  # R6-C3
            self.assertIn("KMT2A_SNV", toks)  # R7-C2
            self.assertIn("NPM1_exon12_frameshift", toks)  # R7-M3 stripped-anchor indel matched alt_idx=1
            npm1_fs = next(v for v in vs if v["token"] == "NPM1_exon12_frameshift")
            self.assertAlmostEqual(npm1_fs["vaf"], 0.39, places=2)

            # Therapy safety: NPM1_other, KMT2A_SNV, CEBPA_other must NEVER conjure revumenib/quizartinib/CEBPA_bZIP
            pan_vus = therapy.build_panels([], supplied=["NPM1_other", "KMT2A_SNV", "CEBPA_other", "IDH1_other"])
            self.assertEqual(pan_vus["treatments"], [])
            # FLT3_other_TKD_or_JM -> gilteritinib ONLY, never quizartinib
            pan_n676 = therapy.build_panels([], supplied=["FLT3_other_TKD_or_JM"])
            drugs_n676 = [d["drug"] for t in pan_n676["treatments"] for d in t["drugs"]]
            self.assertIn("gilteritinib", drugs_n676)
            self.assertNotIn("quizartinib", drugs_n676)

            # R6-H3: SRSF2_P95 sequenced must NOT be overwritten as PREDICTED when RNA calls SRSF2
            pan_srsf2 = therapy.build_panels(
                [{"mutation": "SRSF2", "call": "present", "confidence": "ok", "probability": 0.85,
                  "calibrated_probability": 0.72, "cv_auroc": 0.82}],
                supplied=["SRSF2_P95"],
            )
            srsf2_rows = [t for t in pan_srsf2["treatments"] if "SRSF2" in t["driver"]]
            self.assertTrue(srsf2_rows)
            self.assertEqual(srsf2_rows[0]["status"], "confirmed (sequenced)")
            self.assertFalse(srsf2_rows[0]["predicted"])

            # R7-M4: bare FLT3 supply must NOT bypass <40% filter on RNA FLT3_TKD or mark TKD test done
            pan_bare_flt3 = therapy.build_panels(
                [{"mutation": "FLT3_TKD_D835/I836", "call": "present", "confidence": "ok", "probability": 0.70,
                  "calibrated_probability": 0.20, "cv_auroc": 0.78}],
                supplied=["FLT3"],
            )
            self.assertFalse(any(t["driver"] == "FLT3_TKD_D835/I836" for t in pan_bare_flt3["treatments"]))
            tkd_tests = [t for t in pan_bare_flt3["tests"] if "TKD" in t["test"]]
            self.assertTrue(tkd_tests and tkd_tests[0]["priority"] == "confirm")

            # R7-C3 + R7-C5 + R7-M3 on MAF:
            # Frame_Shift_Del in CEBPA bZIP -> CEBPA_other (NOT CEBPA_bZIP!);
            # Reference_Allele="-" with 9-bp FLT3 insertion -> FLT3_ITD;
            # FILTER=germline_risk, Mutation_Status=Germline, t_depth=1 -> all rejected!
            maf_p = os.path.join(td, "r7_maf.maf")
            with open(maf_p, "w", encoding="utf-8") as f:
                f.write("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tReference_Allele\tTumor_Seq_Allele2\tFILTER\tMutation_Status\tt_alt_count\tt_depth\tTumor_Sample_Barcode\n")
                f.write("CEBPA\tFrame_Shift_Del\tp.K313fs\tAC\t-\tPASS\tSomatic\t35\t100\tPT01\n")
                f.write("FLT3\tIn_Frame_Ins\tp.Y591_V592ins\t-\tGCATGCATG\tPASS\tSomatic\t30\t100\tPT01\n")
                f.write("TP53\tMissense_Mutation\tp.R175H\tC\tT\tgermline_risk\tSomatic\t50\t100\tPT01\n")
                f.write("IDH1\tMissense_Mutation\tp.R132H\tC\tT\tPASS\tGermline\t50\t100\tPT01\n")
                f.write("RUNX1\tNonsense_Mutation\tp.Q100*\tC\tT\tPASS\tSomatic\t1\t1\tPT01\n")
            mvs = parse_maf_variants(maf_p)
            mtoks = [v["token"] for v in mvs]
            self.assertEqual(mtoks, ["CEBPA_other", "FLT3_ITD"])

            # Multi-sample cohort MAF raises ValueError instead of silently merging patients
            maf_multi = os.path.join(td, "multi.maf")
            with open(maf_multi, "w", encoding="utf-8") as f:
                f.write("Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tt_alt_count\tt_depth\tTumor_Sample_Barcode\n")
                f.write("TP53\tMissense_Mutation\tp.R175H\t40\t100\tPT01\n")
                f.write("IDH1\tMissense_Mutation\tp.R132H\t40\t100\tPT02\n")
            with self.assertRaises(ValueError):
                parse_maf_variants(maf_multi)
            self.assertEqual([v["token"] for v in parse_maf_variants(maf_multi, sample_id="PT02")], ["IDH1_R132"])

            # R7-C2: KMT2A::KMT2A self-fusion -> KMT2A_PTD (NOT kmt2a, NOT Adverse); NUP98::NUP98 ignored
            fus_self = os.path.join(td, "self_fus.tsv")
            with open(fus_self, "w", encoding="utf-8") as f:
                f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
                f.write("KMT2A\tKMT2A\t12\t8\t5\thigh\n")
                f.write("NUP98\tNUP98\t10\t5\t2\thigh\n")
            fself = parse_fusions_tsv(fus_self)
            self.assertEqual(len(fself), 1)
            self.assertEqual(fself[0]["cyto_flag"], "KMT2A_PTD")
            self.assertNotEqual(fself[0]["eln_tier"], "Adverse")

            # R6-H2: NPM1 + FLT3-ITD + ASXL1 -> ELN-2022 Adverse (definite=True)
            eln_triple = build_genetic_witness_result(
                variants=[
                    {"gene": "NPM1", "token": "NPM1_exon12_frameshift", "vaf": 0.4},
                    {"gene": "FLT3", "token": "FLT3_ITD", "vaf": 0.3},
                    {"gene": "ASXL1", "token": "ASXL1", "vaf": 0.35},
                ],
                fusions=[],
            ).evidence["eln_2022_hint"]
            self.assertEqual(eln_triple["eln_2022"], "Adverse")
            self.assertTrue(eln_triple["definite"])

            # R7-H2: CHIP/CCUS genes (JAK2, CBL, U2AF1, ZRSR2, BCOR, EZH2, STAG2, DDX41) and VUSs
            # must NOT bypass the healthy-marrow control gate!
            for g, tok in [("JAK2", "JAK2_V617F"), ("CBL", "CBL"), ("U2AF1", "U2AF1_S34"),
                           ("BCOR", "BCOR"), ("DDX41", "DDX41"), ("NPM1", "NPM1_other"), ("KMT2A", "KMT2A_SNV")]:
                has_aml, warn = IP._has_aml_defining_lesion(
                    [], {"variants": [{"gene": g, "token": tok, "vaf": 0.35}], "fusions": []}, manual_tokens=[]
                )
                self.assertFalse(has_aml, f"{tok} must NOT bypass healthy control gate")
                self.assertIsNotNone(warn)

            # R7-M1: Flow channel collisions (CD71/CD79a != CD7, CD138 != CD13, CD141 != CD14)
            self.assertNotEqual(_norm_channel("CD71-PE"), "CD7")
            self.assertNotEqual(_norm_channel("CD79a-APC"), "CD7")
            self.assertNotEqual(_norm_channel("CD138-BV421"), "CD13")
            self.assertNotEqual(_norm_channel("CD141-PE"), "CD14")
            self.assertEqual(_norm_channel("CD7-FITC"), "CD7")

            # R6-M1 + R7-H1: combination_agent withholds on uncalibrated Model B; skeptic flags contraindications
            comb_res = AG.combination_agent(
                {"per_state": {"DrugA": {"HSC": 0.5}}, "states": [], "state_ref_calibrated": False},
                scored={},
            )
            self.assertFalse(comb_res["evidence"]["available"])
            ch_contra = AG.skeptic_agent(
                type("M", (), {"oof_metrics": {}, "group_models": {}, "drug_group": {}})(),
                "Quizartinib",
                {"prob_sensitive": 0.8, "n_train": 300},
                {"mechanistic_score": 0.1, "contraindications": ["Type-II FLT3i inactive on FLT3-TKD"]},
                None, None, 0.2, "high",
            )
            self.assertTrue(any(c["challenge"] == "mechanistic_contraindication" for c in ch_contra))


_MAF_COLS = ["Hugo_Symbol", "Chromosome", "Start_Position", "Variant_Classification", "Variant_Type",
             "Reference_Allele", "Tumor_Seq_Allele2", "HGVSp_Short", "FILTER", "Mutation_Status", "t_depth", "t_alt_count"]


def _maf_row(gene, vc, hgvsp, vaf, ref="C", alt="T", vt="SNP", chrom="17", pos=7675088, depth=200):
    return {"Hugo_Symbol": gene, "Chromosome": chrom, "Start_Position": pos, "Variant_Classification": vc,
            "Variant_Type": vt, "Reference_Allele": ref, "Tumor_Seq_Allele2": alt, "HGVSp_Short": hgvsp,
            "FILTER": "PASS", "Mutation_Status": "Somatic", "t_depth": depth, "t_alt_count": int(round(vaf * depth))}


def _write_maf(path, rows):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(_MAF_COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in _MAF_COLS) + "\n")


def _write_paired_vcf(path, names, rows):
    """rows: (chrom, pos, ref, alt, filter, info, [one FORMAT-string per sample]); FORMAT is GT:AD:DP."""
    with open(path, "w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for chrom, pos, ref, alt, flt, info, samples in rows:
            f.write("\t".join([chrom, str(pos), ".", ref, alt, "100", flt, info, "GT:AD:DP"] + samples) + "\n")


# Somatic drivers (normal 0/0, tumor het) plus one germline het SNP seen in both samples.
_PAIRED_ROWS = [
    ("chr2", 208248388, "C", "T", "PASS", "GENE=IDH1;HGVSP=p.R132H;CONSEQUENCE=missense_variant", ["0/0:100,0:100", "0/1:60,40:100"]),
    ("chr5", 171410540, "C", "CTCTG", "PASS", "GENE=NPM1;HGVSP=p.W288Cfs*12;CONSEQUENCE=frameshift_variant", ["0/0:100,0:100", "0/1:65,35:100"]),
    ("chr1", 1000000, "A", "G", "PASS", "GENE=GENE1", ["0/1:50,50:100", "0/1:50,50:100"]),
]


class TestRound8ClinicalLogic(unittest.TestCase):
    """Round 8 regression tests (M2, M3, M5, M14, B3 engine side). Each one fails on the pre-Round-8 code."""

    def _maf_eln(self, td, rows, name="p.maf"):
        p = os.path.join(td, name)
        _write_maf(p, rows)
        vs = parse_maf_variants(p)
        res = build_genetic_witness_result(variants=vs, fusions=[])
        return vs, res.evidence

    def _bypass(self, vs):
        import ingest_patient as IP
        return IP._has_aml_defining_lesion([], {"variants": vs, "fusions": []}, manual_tokens=[])[0]

    # ---- M2: pathogenic-looking before ELN / "definite" / gate bypass -----------------------------------
    def test_m2_tp53_polymorphism_does_not_set_eln_or_bypass_gate(self):
        with tempfile.TemporaryDirectory() as td:
            for hgvsp in ("p.P72R", "p.P47S", "p.V217M"):
                vs, ev = self._maf_eln(td, [_maf_row("TP53", "Missense_Mutation", hgvsp, 0.50)])
                hint = ev["eln_2022_hint"]
                self.assertNotEqual(hint["eln_2022"], "Adverse", hgvsp)
                self.assertFalse(hint["definite"], hgvsp)
                self.assertFalse(self._bypass(vs), "%s must not bypass the healthy-marrow gate" % hgvsp)
                self.assertNotIn("TP53", ev["present_tokens"])
                self.assertNotIn("TP53", ev["present"])
                self.assertNotIn("TP53", ev["targetable"])
                self.assertEqual(ev["variants_of_uncertain_significance"], [])
                self.assertEqual(ev["benign_polymorphisms"][0]["gene"], "TP53")
                self.assertEqual(ev["benign_polymorphisms"][0]["change"], hgvsp)
                self.assertAlmostEqual(ev["benign_polymorphisms"][0]["vaf"], 0.50, places=2)

    def test_m2_tp53_pathogenic_variants_still_adverse_and_bypass(self):
        with tempfile.TemporaryDirectory() as td:
            cases = [("Missense_Mutation", "p.R175H", "C", "T"), ("Missense_Mutation", "p.R248Q", "C", "T"),
                     ("Nonsense_Mutation", "p.R196*", "C", "T"), ("Splice_Site", "p.X225_splice", "C", "T"),
                     ("Frame_Shift_Del", "p.L206Wfs*41", "AG", "-")]
            for vc, hgvsp, ref, alt in cases:
                vs, ev = self._maf_eln(td, [_maf_row("TP53", vc, hgvsp, 0.45, ref=ref, alt=alt)])
                hint = ev["eln_2022_hint"]
                self.assertEqual(hint["eln_2022"], "Adverse", hgvsp)
                self.assertTrue(hint["definite"], hgvsp)
                self.assertTrue(self._bypass(vs), hgvsp)
                self.assertIn("TP53", ev["present"])
            # ELN-2022 needs TP53 VAF >= 10%: pathogenic-looking at 4% stays provisional and does not bypass
            vs, ev = self._maf_eln(td, [_maf_row("TP53", "Missense_Mutation", "p.R175H", 0.04)])
            self.assertFalse(ev["eln_2022_hint"]["definite"])
            self.assertFalse(self._bypass(vs))

    def test_m2_mds_related_genes_need_truncating_variants(self):
        with tempfile.TemporaryDirectory() as td:
            # truncating ASXL1 (the recurrent G646Wfs*12 at 12%) still counts as ELN-2022 Adverse
            vs, ev = self._maf_eln(td, [_maf_row("ASXL1", "Frame_Shift_Ins", "p.G646Wfs*12", 0.12, ref="-", alt="G",
                                                 vt="INS", chrom="20", pos=32434638)])
            self.assertEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse")
            self.assertTrue(ev["eln_2022_hint"]["definite"])
            # ...but a missense in the same gene does not, and is listed as a variant of uncertain significance
            vs, ev = self._maf_eln(td, [_maf_row("ASXL1", "Missense_Mutation", "p.G646W", 0.12, ref="G", alt="T",
                                                 chrom="20", pos=32434638)])
            self.assertNotEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse")
            self.assertFalse(ev["eln_2022_hint"]["definite"])
            self.assertEqual([(r["gene"], r["change"], round(r["vaf"], 2)) for r in ev["variants_of_uncertain_significance"]],
                             [("ASXL1", "p.G646W", 0.12)])
            self.assertEqual(ev["present_tokens"], [])
            # BCOR / STAG2 / ZRSR2 / EZH2 missense: no category; the nonsense variant of each: Adverse
            for gene, hgvsp_mis, hgvsp_non in (("BCOR", "p.V89D", "p.Q1371*"), ("STAG2", "p.L268P", "p.R614*"),
                                               ("ZRSR2", "p.C181F", "p.R295*"), ("EZH2", "p.S538L", "p.R288*")):
                vs, ev = self._maf_eln(td, [_maf_row(gene, "Missense_Mutation", hgvsp_mis, 0.40, ref="G", alt="A", chrom="X")])
                self.assertFalse(ev["eln_2022_hint"]["definite"], gene)
                self.assertNotEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse", gene)
                vs, ev = self._maf_eln(td, [_maf_row(gene, "Nonsense_Mutation", hgvsp_non, 0.40, ref="C", alt="T", chrom="X")])
                self.assertEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse", gene)

    def test_m2_splicing_genes_keep_hotspots_and_runx1_runt_domain(self):
        with tempfile.TemporaryDirectory() as td:
            hot = [("SRSF2", "Missense_Mutation", "p.P95H"), ("SF3B1", "Missense_Mutation", "p.K700E"),
                   ("SF3B1", "Missense_Mutation", "p.K666N"), ("U2AF1", "Missense_Mutation", "p.S34F"),
                   ("U2AF1", "Missense_Mutation", "p.Q157P"), ("SRSF2", "In_Frame_Del", "p.P95_R102del"),
                   ("RUNX1", "Nonsense_Mutation", "p.R320*"), ("RUNX1", "Missense_Mutation", "p.R162K"),
                   ("RUNX1", "Missense_Mutation", "p.R201Q"), ("ZRSR2", "Frame_Shift_Del", "p.D242Efs*13")]
            for gene, vc, hgvsp in hot:
                vs, ev = self._maf_eln(td, [_maf_row(gene, vc, hgvsp, 0.35, ref="C", alt="T", chrom="1")])
                self.assertEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse", "%s %s" % (gene, hgvsp))
                self.assertTrue(ev["eln_2022_hint"]["definite"], "%s %s" % (gene, hgvsp))
            cold = [("SRSF2", "p.R15W"), ("SF3B1", "p.A100V"), ("U2AF1", "p.C154S"), ("RUNX1", "p.P400L")]
            for gene, hgvsp in cold:
                vs, ev = self._maf_eln(td, [_maf_row(gene, "Missense_Mutation", hgvsp, 0.35, ref="C", alt="T", chrom="1")])
                self.assertNotEqual(ev["eln_2022_hint"]["eln_2022"], "Adverse", "%s %s" % (gene, hgvsp))
                self.assertFalse(ev["eln_2022_hint"]["definite"], "%s %s" % (gene, hgvsp))

    def test_m2_gene_level_runx1_wt1_ptpn11_tokens_no_longer_bypass_gate(self):
        with tempfile.TemporaryDirectory() as td:
            # missense VUS in each gene: the old gene-level token ("RUNX1" / "WT1" / "PTPN11") bypassed the gate
            for gene, hgvsp in (("RUNX1", "p.P400L"), ("WT1", "p.R380G"), ("PTPN11", "p.I309V")):
                vs, ev = self._maf_eln(td, [_maf_row(gene, "Missense_Mutation", hgvsp, 0.40, ref="C", alt="T", chrom="1")])
                self.assertFalse(self._bypass(vs), "%s %s must not bypass the healthy-marrow gate" % (gene, hgvsp))
            # a variant that passes the rule still bypasses
            for gene, vc, hgvsp in (("RUNX1", "Nonsense_Mutation", "p.R320*"), ("WT1", "Nonsense_Mutation", "p.S381*"),
                                    ("PTPN11", "Missense_Mutation", "p.E76Q")):
                vs, ev = self._maf_eln(td, [_maf_row(gene, vc, hgvsp, 0.40, ref="C", alt="T", chrom="1")])
                self.assertTrue(self._bypass(vs), "%s %s should bypass" % (gene, hgvsp))

    def test_m2_vus_only_sample_report_lists_without_anchoring(self):
        import ingest_patient as IP
        with tempfile.TemporaryDirectory() as td:
            maf = os.path.join(td, "vus.maf")
            _write_maf(maf, [_maf_row("TP53", "Missense_Mutation", "p.P72R", 0.50),
                             _maf_row("BCOR", "Missense_Mutation", "p.V89D", 0.40, ref="G", alt="A", chrom="X")])
            from types import SimpleNamespace
            extra_tokens, eln_clean, wit, summary = IP._load_sequencing_files(
                SimpleNamespace(vcf=None, maf=maf, fusions=None))
            self.assertEqual(extra_tokens, [])
            self.assertIsNone(eln_clean)
            present, unknown = IP.normalize_mutations(extra_tokens)
            self.assertEqual((present, unknown), ([], []))
            self.assertEqual([(r["gene"], r["change"]) for r in summary["variants_of_uncertain_significance"]],
                             [("BCOR", "p.V89D")])
            self.assertEqual([(r["gene"], r["change"]) for r in summary["benign_polymorphisms"]], [("TP53", "p.P72R")])
            self.assertTrue(any("uncertain significance" in w for w in summary["warnings"]))
            self.assertFalse(summary["eln_2022_hint"]["definite"])

    def test_m2_protein_change_parsing_and_rule_table(self):
        from amlmm.modalities.vcf_fusion_ingest import classify_variant, _parse_protein_change
        # one-letter and three-letter HGVS give the same answer
        for one, three in (("p.R175H", "p.Arg175His"), ("p.G646Wfs*12", "p.Gly646TrpfsTer12"), ("p.R320*", "p.Arg320Ter")):
            a, b = _parse_protein_change(one), _parse_protein_change(three)
            self.assertEqual((a["kind"], a["pos"]), (b["kind"], b["pos"]))
        self.assertEqual(classify_variant("TP53", "p.Arg175His", "missense_variant")["category"], "pathogenic_like")
        self.assertEqual(classify_variant("TP53", "p.Pro72Arg", "missense_variant")["category"], "benign_polymorphism")
        self.assertEqual(classify_variant("TP53", "p.R213R", "")["category"], "benign_polymorphism")
        self.assertEqual(classify_variant("TP53", "p.X307_splice", "splice_acceptor_variant")["category"], "pathogenic_like")
        self.assertEqual(classify_variant("TP53", "p.R337C", "missense_variant")["category"], "pathogenic_like")  # tetramerization hotspot
        self.assertEqual(classify_variant("TP53", "p.L344P", "missense_variant")["category"], "pathogenic_like")
        self.assertEqual(classify_variant("TP53", "p.A347T", "missense_variant")["category"], "vus")   # outside DBD, not a hotspot
        self.assertEqual(classify_variant("TP53", "", "missense_variant")["category"], "vus")           # cannot be located
        self.assertEqual(classify_variant("ASXL1", "p.G646W", "missense_variant")["category"], "vus")
        self.assertEqual(classify_variant("ASXL1", "", "frameshift_variant")["category"], "pathogenic_like")
        self.assertEqual(classify_variant("TP53", "", "")["category"], "unannotated")   # nothing to judge: accepted as asserted
        self.assertEqual(classify_variant("DNMT3A", "p.R882H", "missense_variant", "DNMT3A_R882")["category"], "pathogenic_like")
        self.assertEqual(classify_variant("TET2", "p.I1873T", "missense_variant", "TET2")["category"], "not_assessed")
        self.assertEqual(classify_variant("NPM1", "p.E121K", "missense_variant", "NPM1_other")["category"], "vus")

    # ---- M14 -----------------------------------------------------------------------------------------------
    def test_m14_nup98_is_a_finding_not_an_eln_adverse_criterion(self):
        import ingest_patient as IP
        with tempfile.TemporaryDirectory() as td:
            fus = os.path.join(td, "nup98.tsv")
            with open(fus, "w", encoding="utf-8") as f:
                f.write("#gene1\tgene2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tconfidence\n")
                f.write("NUP98\tNSD1\t22\t15\t10\thigh\n")
            fs = parse_fusions_tsv(fus)
            self.assertEqual(fs[0]["cyto_flag"], "nup98_rearranged")
            self.assertNotEqual(fs[0]["eln_tier"], "Adverse")
            hint = build_genetic_witness_result(variants=[], fusions=fs).evidence["eln_2022_hint"]
            self.assertNotEqual(hint["eln_2022"], "Adverse")
            self.assertFalse(hint["definite"])
            self.assertEqual(hint["non_eln_findings"], ["NUP98::NSD1"])
            self.assertTrue(any("NUP98" in r and "ELN-2022" in r for r in hint["reasons"]))
            # NPM1 type A + NUP98r: NPM1 drives the (provisional) Favorable hint, NUP98r does not override it
            npm1 = [{"gene": "NPM1", "token": "NPM1_exon12_frameshift", "vaf": 0.4}]
            hint2 = build_genetic_witness_result(variants=npm1, fusions=fs).evidence["eln_2022_hint"]
            self.assertIn("Favorable", hint2["eln_2022"])
            # it remains an AML-defining finding for the healthy-marrow gate and a reported targetable finding
            self.assertTrue(IP._has_aml_defining_lesion([], {"variants": [], "fusions": fs}, manual_tokens=[])[0])
            self.assertIn("nup98_rearranged", build_genetic_witness_result(variants=[], fusions=fs).evidence["targetable"])

    # ---- M3 ---------------------------------------------------------------------------------------------
    def test_m3_paired_vcf_tumor_column_selection(self):
        import ingest_patient as IP
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as td:
            def run(names, rows=_PAIRED_ROWS):
                p = os.path.join(td, "_".join(n.replace("/", "") for n in names) + ".vcf")
                _write_paired_vcf(p, names, rows)
                warns = []
                vs = parse_vcf_variants(p, warnings=warns)
                return p, vs, warns

            # names decide: no warning needed
            for names in (["BA2730_N", "BA2730_T"], ["blood", "marrow"], ["NORMAL", "TUMOR"], ["PT01-N", "PT01-T"],
                          ["NORMAL_BM", "TUMOR_BM"]):
                _, vs, warns = run(names)
                self.assertEqual([v["token"] for v in vs], ["IDH1_R132", "NPM1_exon12_frameshift"], names)
                self.assertAlmostEqual(vs[0]["vaf"], 0.40, places=2)
                self.assertEqual(warns, [], names)
            # tumor listed first works too
            _, vs, warns = run(["TUMOR", "NORMAL"], [(c, p, r, a, f, i, list(reversed(s))) for c, p, r, a, f, i, s in _PAIRED_ROWS])
            self.assertEqual([v["token"] for v in vs], ["IDH1_R132", "NPM1_exon12_frameshift"])
            # names say nothing (S1,S2; normal first): the DATA decides and the warning names the column and why
            p, vs, warns = run(["S1", "S2"])
            self.assertEqual([v["token"] for v in vs], ["IDH1_R132", "NPM1_exon12_frameshift"])
            self.assertAlmostEqual(vs[0]["vaf"], 0.40, places=2)
            self.assertEqual(len(warns), 1)
            self.assertIn("column 2 'S2'", warns[0])
            self.assertIn("mean alt-allele fraction", warns[0])
            # and the warning reaches report.sequencing_ingest.warnings
            _, _, _, summary = IP._load_sequencing_files(SimpleNamespace(vcf=p, maf=None, fusions=None))
            self.assertTrue(any("column 2 'S2'" in w for w in summary["warnings"]))
            self.assertEqual([v["token"] for v in summary["variants"]], ["IDH1_R132", "NPM1_exon12_frameshift"])
            # single-sample VCF: nothing to choose, no warning
            _, vs, warns = run(["S1"], [(c, p, r, a, f, i, [s[1]]) for c, p, r, a, f, i, s in _PAIRED_ROWS])
            self.assertEqual(len(vs), 2)
            self.assertEqual(warns, [])
            # data cannot decide (both columns look alike): first column AND an explicit warning
            same = [(c, p, r, a, f, i, ["0/1:55,45:100", "0/1:52,48:100"]) for c, p, r, a, f, i, s in _PAIRED_ROWS]
            _, vs, warns = run(["S1", "S2"], same)
            self.assertEqual(len(warns), 1)
            self.assertIn("could not be identified", warns[0])
            self.assertIn("first column 'S1'", warns[0])
            # no allele information at all: same
            nogt = [(c, p, r, a, f, i, ["0/1", "0/1"]) for c, p, r, a, f, i, s in _PAIRED_ROWS]
            _, vs, warns = run(["S1", "S2"], nogt)
            self.assertIn("could not be identified", warns[0])
            # filtered rows do not count towards the data decision
            filt = [(c, p, r, a, "LowQual", i, s) for c, p, r, a, f, i, s in _PAIRED_ROWS]
            _, vs, warns = run(["S1", "S2"], filt)
            self.assertIn("could not be identified", warns[0])

    # ---- M5 ---------------------------------------------------------------------------------------------
    def test_m5_flt3_itd_vs_tkd_and_npm1_exon12(self):
        with tempfile.TemporaryDirectory() as td:
            flt3 = {"p.Y599dup": ("-", "TAC", "In_Frame_Ins", "FLT3_ITD"),               # 3-bp JM duplication
                    "p.D600_L601insFY": ("-", "TTCTAC", "In_Frame_Ins", "FLT3_ITD"),     # 6-bp JM insertion
                    "p.Y591_V592insDY": ("-", "GATTAT", "In_Frame_Ins", "FLT3_ITD"),
                    "p.D835Y": ("G", "T", "Missense_Mutation", "FLT3_TKD"),              # TKD point mutation
                    "p.I836del": ("ATC", "-", "In_Frame_Del", "FLT3_TKD"),
                    "p.N676K": ("T", "G", "Missense_Mutation", "FLT3_other_TKD_or_JM")}
            for hgvsp, (ref, alt, vc, want) in flt3.items():
                p = os.path.join(td, "flt3.maf")
                _write_maf(p, [_maf_row("FLT3", vc, hgvsp, 0.30, ref=ref, alt=alt, chrom="13", pos=28034105,
                                        vt=("SNP" if len(ref) == len(alt) == 1 else "INS" if ref == "-" else "DEL"))])
                self.assertEqual([v["token"] for v in parse_maf_variants(p)], [want], hgvsp)
            # NPM1 + short ITD -> ELN-2022 Intermediate (NPM1 with FLT3-ITD), not Provisional Favorable
            p = os.path.join(td, "npm1_itd.maf")
            _write_maf(p, [
                _maf_row("NPM1", "Frame_Shift_Ins", "p.W288Cfs*12", 0.40, ref="-", alt="TCTG", vt="INS", chrom="5", pos=171410540),
                _maf_row("FLT3", "In_Frame_Ins", "p.Y599dup", 0.30, ref="-", alt="TAC", vt="INS", chrom="13", pos=28034105)])
            vs = parse_maf_variants(p)
            self.assertEqual([v["token"] for v in vs], ["NPM1_exon12_frameshift", "FLT3_ITD"])
            hint = build_genetic_witness_result(variants=vs, fusions=[]).evidence["eln_2022_hint"]
            self.assertIn("Intermediate", hint["eln_2022"])
            self.assertNotIn("Favorable", hint["eln_2022"])
            # NPM1: type A frameshift still maps; the bare missense p.W288C (SNV) is a VUS and does not
            p = os.path.join(td, "npm1_a.maf")
            _write_maf(p, [_maf_row("NPM1", "Frame_Shift_Ins", "p.W288Cfs*12", 0.40, ref="-", alt="TCTG", vt="INS", chrom="5", pos=171410540)])
            self.assertEqual([v["token"] for v in parse_maf_variants(p)], ["NPM1_exon12_frameshift"])
            p = os.path.join(td, "npm1_w288c.maf")
            _write_maf(p, [_maf_row("NPM1", "Missense_Mutation", "p.W288C", 0.40, ref="G", alt="C", chrom="5", pos=171410541)])
            vs = parse_maf_variants(p)
            self.assertEqual([v["token"] for v in vs], ["NPM1_other"])
            ev = build_genetic_witness_result(variants=vs, fusions=[]).evidence
            self.assertNotIn("NPM1_exon12_frameshift", ev["present_tokens"])
            self.assertNotIn("Favorable", ev["eln_2022_hint"]["eln_2022"])
            self.assertEqual([(r["gene"], r["change"]) for r in ev["variants_of_uncertain_significance"]], [("NPM1", "p.W288C")])
            # NPM1 type A written as VCF 3-letter HGVS with a VEP annotation still maps
            vp = os.path.join(td, "npm1.vcf")
            _write_paired_vcf(vp, ["TUMOR"], [("chr5", 171410540, "C", "CTCTG", "PASS",
                                               "GENE=NPM1;HGVSP=p.Trp288CysfsTer12;CONSEQUENCE=frameshift_variant", ["0/1:65,35:100"])])
            self.assertEqual([v["token"] for v in parse_vcf_variants(vp)], ["NPM1_exon12_frameshift"])

    # ---- B3, engine side -----------------------------------------------------------------------------------
    def test_b3_unparseable_typed_tokens_are_reported_and_never_accepted(self):
        import ingest_patient as IP
        typed = ["NPM1", "FOO", "PTPN11", "KMT2A_PTD", "t(15;17)"]
        present, unknown = IP.normalize_mutations(typed)
        self.assertEqual(present, ["NPM1", "t15_17"])
        self.assertEqual(unknown, ["FOO", "PTPN11", "KMT2A_PTD"])
        # nothing unparseable leaks into the sequenced/accepted variant list either (this is what the engine feeds to
        # therapy / survival / COMPASS): the old code passed 'KMT2A_PTD' through the variant map while ALSO listing
        # it as unrecognized
        accepted = IP._accepted_typed_tokens(typed)
        self.assertEqual(accepted, ["NPM1", "t(15;17)"])
        self.assertEqual(IP._preserve_sequenced_variants(accepted, present), ["NPM1", "t15_17"])
        self.assertIn("KMT2A_PTD", IP._preserve_sequenced_variants(typed, present))     # i.e. the unfiltered list leaked
        # one source of truth: hyphenated variant aliases the variant map knows are accepted (IDH1-R132 used to be
        # BOTH 'unrecognized' and used for therapy); non-anchoring tokens such as JAK2_V617F are reported, not used
        present2, unknown2 = IP.normalize_mutations(["IDH1-R132", "KIT-D816V", "JAK2_V617F"])
        self.assertEqual((present2, unknown2), (["IDH1", "KIT"], ["JAK2_V617F"]))
        acc2 = IP._accepted_typed_tokens(["IDH1-R132", "KIT-D816V", "JAK2_V617F"])
        self.assertEqual(IP._preserve_sequenced_variants(acc2, present2), ["IDH1_R132", "KIT_D816"])
        # ...and a typed token the engine could not parse never bypasses the healthy-marrow gate
        for bad in ("PTPN11", "KMT2A_PTD", "FOO"):
            self.assertFalse(IP._has_aml_defining_lesion([], None, manual_tokens=[bad])[0], bad)
        self.assertFalse(IP._has_aml_defining_lesion([], None, manual_tokens=["RUNX1"])[0])   # gene-level RUNX1 is gone
        self.assertTrue(IP._has_aml_defining_lesion(["NPM1"], None, manual_tokens=["FOO", "NPM1"])[0])
        self.assertTrue(IP._has_aml_defining_lesion(["t15_17"], None, manual_tokens=["t15_17"])[0])


class TestRound9TypedMutationsAndInputGuards(unittest.TestCase):
    """Round 9 follow-up (P1): the typed `--mutations` grammar, VCF / MAF files that cannot be used, tumor-column name
    scoring and the TP53 no-protein-change warning. Tests marked (guard) also pass on the Round-8 code; the others fail on
    it."""

    # typed text -> (engine token, anchor flag, bypasses the healthy-marrow gate). A typed FLT3 variant never bypassed the
    # gate in the FLT3-ITD / FLT3-TKD spellings and still does not in 'FLT3 ITD' / 'FLT3 D835Y'.
    SPELLINGS = {
        "NPM1 W288Cfs*12": ("NPM1_exon12_frameshift", "NPM1", True),
        "NPM1 W288fs": ("NPM1_exon12_frameshift", "NPM1", True),
        "FLT3 ITD": ("FLT3_ITD", "FLT3", False),
        "FLT3 D835Y": ("FLT3_TKD", "FLT3", False),
        "TP53 R175H": ("TP53", "TP53", True),
        "IDH1 R132H": ("IDH1_R132", "IDH1", True),
        "IDH2 R140Q": ("IDH2_R140", "IDH2", True),
        "DNMT3A R882H": ("DNMT3A_R882", "DNMT3A", False),
        "KIT D816V": ("KIT_D816", "KIT", True),
        "NRAS G12D": ("NRAS_G12", "NRAS", True),
        "PML::RARA": ("t15_17", "t15_17", False),
        "PML-RARA": ("t15_17", "t15_17", False),
        "CBFB-MYH11": ("inv16", "inv16", False),
        "t(9;11)": ("kmt2a", "kmt2a", False),
    }
    # spellings accepted before Round 9 -> (anchors, accepted spelling, bypasses the gate): every one is unchanged
    LEGACY = {
        'NPM1': (['NPM1'], ['NPM1'], True),
        'NPM1c': (['NPM1'], ['NPM1c'], False),
        'FLT3-ITD': (['FLT3'], ['FLT3-ITD'], False),
        'FLT3_ITD': (['FLT3'], ['FLT3_ITD'], True),
        'FLT3ITD': (['FLT3'], ['FLT3ITD'], False),
        'FLT3-TKD': (['FLT3'], ['FLT3-TKD'], False),
        'TP53': (['TP53'], ['TP53'], True),
        't(15;17)': (['t15_17'], ['t(15;17)'], False),
        'inv(16)': (['inv16'], ['inv(16)'], False),
        't(8;21)': (['t8_21'], ['t(8;21)'], False),
        'MLL': (['kmt2a'], ['MLL'], False),
        '-7': (['del7'], ['-7'], False),
        'IDH1': (['IDH1'], ['IDH1'], True),
        'DNMT3A': (['DNMT3A'], ['DNMT3A'], False),
        'RUNX1': (['RUNX1'], ['RUNX1'], False),
        'WT1': (['WT1'], ['WT1'], False),
        'ASXL1': (['ASXL1'], ['ASXL1'], False),
        'FLT3': (['FLT3'], ['FLT3'], True),
        'FLT3_TKD': (['FLT3'], ['FLT3_TKD'], True),
        'IDH1-R132': (['IDH1'], ['IDH1-R132'], False),
        'KIT-D816V': (['KIT'], ['KIT-D816V'], False),
        'KMT2A': ([], [], False),
        'KMT2A_PTD': ([], [], False),
        'PTPN11': ([], [], False),
        'FOO': ([], [], False),
        'JAK2_V617F': ([], [], False),
    }
    # typed text that is NOT a finding (a negative / wild-type statement, a look-alike, two findings in one entry, junk)
    NOT_FINDINGS = [
        "FLT3-ITD-", "FLT3 ITD negative", "FLT3 wt", "NPM1 wild-type", "NPM1 wild type", "NPM1 not mutated", "NPM1-",
        "no FLT3 ITD", "TP53 normal", "PML-RARA negative", "PML::RARA absent", "t(15;17) negative", "inv(16) not detected",
        "normal karyotype", "KMT2A negative", "KMT2A mutated", "KMT2A positive", "NUP98 mutated", "MECOM mutation",
        "NPM1 WT1", "NPM1; FLT3", "ETV6::RUNX1", "ETV6::RUNX1T1", "RUNX1T1", "RUNX1T1.fs", "MYH11 mutated", "foo", "TP53 xyz",
    ]

    @staticmethod
    def _write_tsv(path, header, rows):
        with open(path, "w", encoding="utf-8") as f:
            f.write("\t".join(header) + "\n")
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")

    # ---- item 1: the typed-mutation grammar -------------------------------------------------------------------------
    def test_every_typed_spelling_reaches_its_engine_token(self):
        import ingest_patient as IP
        for typed, (token, flag, bypass) in self.SPELLINGS.items():
            self.assertEqual(IP.normalize_mutations([typed]), ([flag], []), typed)
            self.assertEqual(IP._accepted_typed_tokens([typed]), [token], typed)
            self.assertEqual(IP._has_aml_defining_lesion([], None, manual_tokens=[typed])[0], bypass, typed)
            fields = IP._typed_ingest_fields([typed])
            self.assertEqual(fields["unrecognized_mutation_reasons"], {}, typed)
            self.assertEqual(fields["recorded_not_used_mutations"], [], typed)
            (row,) = fields["typed_mutations"]
            self.assertEqual((row["token"], row["status"], row["engine_token"], row["anchor"]),
                             (typed, "accepted", token, flag), typed)
            self.assertTrue(row["reason"], typed)
        # PTPN11 has no model category: it stays unrecognized, with the reason
        self.assertEqual(IP.normalize_mutations(["PTPN11"]), ([], ["PTPN11"]))
        reason = IP._typed_ingest_fields(["PTPN11"])["unrecognized_mutation_reasons"]["PTPN11"]
        self.assertIn("PTPN11", reason)
        self.assertIn("no model category", reason)
        # the whole box at once
        present, unknown = IP.normalize_mutations(list(self.SPELLINGS) + ["PTPN11"])
        self.assertEqual(unknown, ["PTPN11"])
        self.assertEqual(present, ["NPM1", "FLT3", "TP53", "IDH1", "IDH2", "DNMT3A", "KIT", "NRAS", "t15_17", "inv16", "kmt2a"])

    def test_previously_accepted_typed_tokens_behave_exactly_as_before(self):   # (guard)
        import ingest_patient as IP
        for typed, (flags, accepted, bypass) in self.LEGACY.items():
            self.assertEqual(IP.normalize_mutations([typed]), (flags, [] if flags else [typed]), typed)
            self.assertEqual(IP._accepted_typed_tokens([typed]), accepted, typed)
            self.assertEqual(IP._has_aml_defining_lesion([], None, manual_tokens=[typed])[0], bypass, typed)

    def test_separators_case_and_amino_acid_spelling_do_not_matter(self):
        from amlmm.modalities.vcf_fusion_ingest import parse_typed_mutation as parse
        groups = {
            "NPM1_exon12_frameshift": ["NPM1 W288Cfs*12", "npm1 w288cfs*12", "NPM1-W288Cfs*12", "NPM1_W288Cfs*12",
                                       "NPM1:p.W288Cfs*12", "NPM1 p.Trp288CysfsTer12", "NPM1 Trp288fs", "NPM1 W288fs",
                                       "NPM1 type A", "NPM1 L287fs", "NPM1 W288_L289insCLQ"],
            "IDH1_R132": ["IDH1 R132H", "idh1 r132h", "IDH1-R132H", "IDH1_R132H", "IDH1 p.R132H", "IDH1 p.Arg132His",
                          "IDH1 Arg132His", "IDH1(R132H)", "IDH1 R132"],
            "FLT3_ITD": ["FLT3 ITD", "flt3 itd", "FLT3-ITD ", "FLT3  ITD", "FLT3_ITD", "FLT3:ITD", "FLT3/ITD", "FLT3 (ITD)",
                         "FLT3 Y599dup", "FLT3 D600_L601insFY"],
            "FLT3_TKD": ["FLT3 D835Y", "FLT3-D835Y", "FLT3 p.Asp835Tyr", "FLT3 I836del", "FLT3 TKD"],
            "TP53": ["TP53 R175H", "tp53-r175h", "TP53 p.R175H", "TP53 p.Arg175His", "TP53 (R175H)", "P53 R175H", "TP53 R196*",
                     "TP53 L206Wfs*41", "TP53 fs", "TP53 R248_G249del"],
            "t15_17": ["PML::RARA", "PML-RARA", "pml_rara", "PML/RARA", "PML RARA", "PML-RARA fusion", "PML::RARA positive",
                       "RARA::PML", "t(15;17)", "T(15:17)"],
            "KIT_D816": ["KIT D816V", "KIT-D816V", "c-KIT D816V", "KIT p.Asp816Val", "KIT D816Y"],
        }
        for token, spellings in groups.items():
            for s in spellings:
                r = parse(s)
                self.assertEqual((r["status"], r["token"]), ("accepted", token), s)

    def test_typed_variants_are_judged_by_the_same_rules_as_maf_rows(self):
        """One rule table: a typed 'GENE change' gets the same token and the same pathogenicity category the MAF parser
        gives the same change, and a VUS / polymorphism is 'recorded but not used', never a driver."""
        import ingest_patient as IP
        from amlmm.modalities.vcf_fusion_ingest import parse_typed_mutation as parse
        cases = [   # gene, protein change, MAF Variant_Classification
            ("TP53", "R175H", "Missense_Mutation"), ("TP53", "R196*", "Nonsense_Mutation"), ("TP53", "P72R", "Missense_Mutation"),
            ("TP53", "P47S", "Missense_Mutation"), ("TP53", "R337C", "Missense_Mutation"), ("TP53", "A347T", "Missense_Mutation"),
            ("IDH1", "R132H", "Missense_Mutation"), ("IDH1", "G97D", "Missense_Mutation"), ("IDH2", "R140Q", "Missense_Mutation"),
            ("IDH2", "R172K", "Missense_Mutation"), ("DNMT3A", "R882H", "Missense_Mutation"), ("KIT", "D816V", "Missense_Mutation"),
            ("KIT", "N822K", "Missense_Mutation"), ("NRAS", "G12D", "Missense_Mutation"), ("NRAS", "Q61K", "Missense_Mutation"),
            ("KRAS", "G13D", "Missense_Mutation"), ("FLT3", "D835Y", "Missense_Mutation"), ("FLT3", "N676K", "Missense_Mutation"),
            ("NPM1", "W288C", "Missense_Mutation"), ("NPM1", "W288Cfs*12", "Frame_Shift_Ins"),
            ("ASXL1", "G646W", "Missense_Mutation"), ("ASXL1", "G646Wfs*12", "Frame_Shift_Ins"),
            ("RUNX1", "R201Q", "Missense_Mutation"), ("RUNX1", "P400L", "Missense_Mutation"),
            ("SRSF2", "P95H", "Missense_Mutation"), ("SRSF2", "R15W", "Missense_Mutation"),
            ("SF3B1", "K700E", "Missense_Mutation"), ("SF3B1", "A100V", "Missense_Mutation"),
            ("U2AF1", "S34F", "Missense_Mutation"), ("WT1", "R394fs", "Frame_Shift_Del"), ("WT1", "R462W", "Missense_Mutation"),
        ]
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "same_rules.maf")
            _write_maf(p, [_maf_row(g, vc, "p." + chg, 0.40, pos=1000 + i) for i, (g, chg, vc) in enumerate(cases)])
            maf = parse_maf_variants(p)
        self.assertEqual(len(maf), len(cases))
        for (gene, change, _vc), v in zip(cases, maf):
            typed = "%s %s" % (gene, change)
            r = parse(typed)
            self.assertEqual(r["token"], v["token"], typed)
            self.assertEqual(r["category"], v["pathogenicity"], typed)
            used = v["pathogenicity"] not in ("vus", "benign_polymorphism")
            self.assertEqual(r["status"], "accepted" if used else "recorded_not_used", typed)
        # recorded but not used: reported with the reason, never a driver / anchor / gate bypass / accepted token
        for typed in ("TP53 P72R", "TP53 P47S", "TP53 A347T", "NPM1 W288C", "ASXL1 G646W", "RUNX1 P400L", "WT1 R462W",
                      "KIT N822K", "IDH1 G97D", "SRSF2 R15W", "SF3B1 A100V"):
            res = IP._resolve_typed_token(typed)
            self.assertEqual(res["status"], "recorded_not_used", typed)
            self.assertIn(res["category"], ("vus", "benign_polymorphism"), typed)
            self.assertEqual(IP.normalize_mutations([typed]), ([], [typed]), typed)
            self.assertEqual(IP._accepted_typed_tokens([typed]), [], typed)
            self.assertFalse(IP._has_aml_defining_lesion([], None, manual_tokens=[typed])[0], typed)
            fields = IP._typed_ingest_fields([typed])
            self.assertIn("recorded but not used", fields["unrecognized_mutation_reasons"][typed], typed)
            (rec,) = fields["recorded_not_used_mutations"]
            self.assertEqual((rec["token"], rec["gene"]), (typed, typed.split()[0]), typed)
            self.assertIn(rec["category"], ("vus", "benign_polymorphism"), typed)
            self.assertTrue(rec["change"] and rec["reason"].startswith("recorded but not used"), typed)
            (row,) = fields["typed_mutations"]
            self.assertEqual((row["status"], row["engine_token"], row["anchor"]), ("recorded_not_used", None, None), typed)
        # a polymorphism typed next to a real driver adds nothing to the anchors
        self.assertEqual(IP.normalize_mutations(["NPM1", "TP53 P72R"]), (["NPM1"], ["TP53 P72R"]))

    def test_negations_and_look_alikes_are_never_findings(self):
        import ingest_patient as IP
        for s in self.NOT_FINDINGS:
            self.assertEqual(IP.normalize_mutations([s]), ([], [s]), s)
            self.assertEqual(IP._accepted_typed_tokens([s]), [], s)
            self.assertFalse(IP._has_aml_defining_lesion([], None, manual_tokens=[s])[0], s)
            self.assertTrue(IP._typed_ingest_fields([s])["unrecognized_mutation_reasons"][s].strip(), s)
        # the reason says why
        reasons = IP._typed_ingest_fields(["FLT3 wt", "KMT2A mutated", "NPM1; FLT3", "ETV6::RUNX1", "ETV6::RUNX1T1",
                                           "RUNX1T1.fs"])["unrecognized_mutation_reasons"]
        self.assertIn("negative", reasons["FLT3 wt"])
        self.assertIn("rearrangement", reasons["KMT2A mutated"])
        self.assertIn("commas", reasons["NPM1; FLT3"])
        self.assertIn("not a fusion the engine models", reasons["ETV6::RUNX1"])
        self.assertIn("not a fusion the engine models", reasons["ETV6::RUNX1T1"])
        self.assertIn("fusion partner", reasons["RUNX1T1.fs"])      # not 'RUNX1 T1 fs': RUNX1T1 is another gene
        # genuine findings that only look like a negation or shorthand are kept
        for s, flag in [("WT1", "WT1"), ("WT1 fs", "WT1"), ("WT1 mut", "WT1"), ("7q-", "del7"), ("5q-", "del5"),
                        ("NPM1+", "NPM1"), ("FLT3-ITD+", "FLT3"), ("FLT3 ITD positive", "FLT3"), ("t(15;17)+", "t15_17"),
                        ("TP53 mut", "TP53"), ("NPM1 mutated", "NPM1"), ("IDH1 R132H mutated", "IDH1")]:
            self.assertEqual(IP.normalize_mutations([s]), ([flag], []), s)

    def test_typed_fusion_and_karyotype_names_map_to_supported_flags_only(self):
        import ingest_patient as IP
        from amlmm.modalities.vcf_fusion_ingest import parse_typed_mutation as parse
        flags = {
            "t15_17": ["PML::RARA", "PML-RARA", "RARA::PML", "T(15:17)", "PML-RARA fusion"],
            "t8_21": ["RUNX1::RUNX1T1", "RUNX1-RUNX1T1", "AML1-ETO", "RUNX1-ETO", "t(8:21)"],
            "inv16": ["CBFB::MYH11", "CBFB-MYH11", "t(16;16)", "inv(16)/t(16;16)"],
            "t9_22": ["BCR::ABL1", "BCR-ABL", "BCR-ABL1", "t(9;22)"],
            "t6_9": ["DEK::NUP214", "DEK-CAN", "T(6:9)"],
            "inv3": ["RPN1::MECOM", "GATA2::MECOM", "RUNX1-EVI1", "t(3;3)", "EVI1 rearranged", "MECOM rearranged", "inv(3)(q21q26)"],
            "kmt2a": ["KMT2A::MLLT3", "MLL-AF9", "KMT2A::AFF1", "MLL AF4", "KMT2A rearranged", "MLL rearranged", "t(9;11)",
                      "t(11;19)", "t(4;11)", "t(6;11)", "t(10;11)", "t(9;11)(p22;q23)"],
            "nup98_rearranged": ["NUP98::NSD1", "NUP98-NSD1", "NUP98 rearranged"],
            "del7": ["monosomy 7", "del(7q)", "7q-", "-7/del(7q)"],
            "del5": ["-5", "del(5q)", "5q-", "monosomy 5"],
            "trisomy8": ["trisomy 8"],
            "complex": ["complex karyotype", "CK"],
        }
        for flag, names in flags.items():
            for s in names:
                r = parse(s)
                self.assertEqual((r["status"], r["kind"], r["token"]), ("accepted", "cytogenetic", flag), s)
                self.assertEqual(IP.normalize_mutations([s]), ([flag], []), s)
                # nothing new: a typed karyotype / fusion NAME never bypassed the healthy-marrow gate and still does not
                self.assertFalse(IP._has_aml_defining_lesion([], None, manual_tokens=[s])[0], s)
        # not mapped to anything the engine models: unrecognized, with a reason
        for s in ("t(3;5)", "-17", "del(17p)", "+13", "i(17q)", "KMT2A PTD", "KMT2A::KMT2A", "NUP98", "MECOM", "EVI1"):
            r = IP._resolve_typed_token(s)
            self.assertEqual(r["status"], "unrecognized", s)
            self.assertTrue(r["reason"].strip(), s)
            self.assertEqual(IP.normalize_mutations([s]), ([], [s]), s)

    def test_unrecognized_typed_tokens_keep_their_text_and_get_a_reason(self):
        import ingest_patient as IP
        typed = ["NPM1 W288Cfs*12", "PTPN11", "TP53 P72R", "foo", "TP53 xyz", "NPM1 W288", "FLT3 wt", "KMT2A_PTD"]
        present, unknown = IP.normalize_mutations(typed)
        self.assertEqual(present, ["NPM1"])
        self.assertEqual(unknown, typed[1:])            # report.ingest.unrecognized_mutations: the original strings, in order
        fields = IP._typed_ingest_fields(typed)
        reasons = fields["unrecognized_mutation_reasons"]
        self.assertEqual(list(reasons), typed[1:])      # one reason per unrecognized string, and only for those
        self.assertTrue(all(isinstance(v, str) and v.strip() for v in reasons.values()))
        self.assertIn("no model category", reasons["PTPN11"])
        self.assertIn("recorded but not used", reasons["TP53 P72R"])
        self.assertIn("protein change not mapped to a model category", reasons["TP53 xyz"])
        self.assertIn("only the codon is given", reasons["NPM1 W288"])
        (rec,) = fields["recorded_not_used_mutations"]      # only the variant the rule table calls a VUS / polymorphism
        self.assertEqual(set(rec), {"token", "gene", "change", "category", "reason"})
        self.assertEqual((rec["token"], rec["gene"], rec["change"], rec["category"]),
                         ("TP53 P72R", "TP53", "P72R", "benign_polymorphism"))
        rows = fields["typed_mutations"]
        self.assertEqual([(r["token"], r["status"]) for r in rows],
                         [("NPM1 W288Cfs*12", "accepted"), ("PTPN11", "unrecognized"), ("TP53 P72R", "recorded_not_used"),
                          ("foo", "unrecognized"), ("TP53 xyz", "unrecognized"), ("NPM1 W288", "unrecognized"),
                          ("FLT3 wt", "unrecognized"), ("KMT2A_PTD", "unrecognized")])
        self.assertTrue(all(set(r) == {"token", "status", "engine_token", "anchor", "reason"} for r in rows))
        self.assertEqual(rows[0]["engine_token"], "NPM1_exon12_frameshift")
        self.assertIsNone(rows[1]["engine_token"])

    def test_one_authority_decides_for_every_consumer_of_a_typed_token(self):
        """normalize_mutations (present flags), _accepted_typed_tokens (what therapy / survival / COMPASS get), the gate
        and the report's per-token rows all read _resolve_typed_token: no token is 'unrecognized' and used at once."""
        import ingest_patient as IP
        everything = (list(self.SPELLINGS) + list(self.LEGACY) + self.NOT_FINDINGS
                      + ["TP53 P72R", "NPM1 W288C", "PTPN11 E139D", "JAK2 V617F", "BCOR fs", "TET2 fs", "CEBPA fs",
                         "KMT2A_SNV", "NPM1_other", "t15_17", "kmt2a", "NPM1_exon12", "complex karyotype", "-5"])
        for t in everything:
            status = IP._resolve_typed_token(t)["status"]
            present, unknown = IP.normalize_mutations([t])
            accepted = IP._accepted_typed_tokens([t])
            fields = IP._typed_ingest_fields([t])
            used = status == "accepted"
            self.assertEqual(bool(present), used, t)
            self.assertEqual(bool(accepted), used, t)
            self.assertEqual(unknown == [t], not used, t)
            self.assertEqual(t in fields["unrecognized_mutation_reasons"], not used, t)
            self.assertEqual(fields["typed_mutations"][0]["status"], status, t)
            if IP._has_aml_defining_lesion([], None, manual_tokens=[t])[0]:
                self.assertTrue(used, t)
            # whatever is accepted anchors something the arbiter knows
            for flag in present:
                self.assertIn(flag, IP.arbiter.ANCHOR_MAP, t)
        # an accepted typed variant reaches the sequenced-variant list (therapy / survival) under its engine token
        present, _ = IP.normalize_mutations(["NPM1 W288Cfs*12", "IDH1 R132H", "FLT3 D835Y", "TP53 P72R"])
        accepted = IP._accepted_typed_tokens(["NPM1 W288Cfs*12", "IDH1 R132H", "FLT3 D835Y", "TP53 P72R"])
        self.assertEqual(accepted, ["NPM1_exon12_frameshift", "IDH1_R132", "FLT3_TKD"])
        self.assertEqual(IP._preserve_sequenced_variants(accepted, present),      # the same mapping a sequenced FLT3_TKD gets
                         ["NPM1_exon12_frameshift", "IDH1_R132", "FLT3_TKD_D835/I836"])

    # ---- item 2: VCF / MAF files that cannot be used -------------------------------------------------------------------
    def test_vcf_records_without_gene_annotation_are_counted_and_warned(self):
        import ingest_patient as IP
        from types import SimpleNamespace
        want = "3 variant records had no gene annotation (CSQ/ANN/GENE) and were skipped; annotate the VCF with VEP/SnpEff"
        rows = [("chr13", 28034100, "A", "AGCATGC", "PASS", "DP=200", ["0/1:130,70:200"]),
                ("chr2", 208248388, "C", "T", "PASS", "DP=150", ["0/1:100,50:150"]),
                ("chr17", 7675088, "C", "T", ".", "AF=0.4", ["0/1:60,40:100"]),
                ("chr1", 5, "C", "T", "LowQual", "DP=90", ["0/1:60,40:100"])]          # filtered out: not counted
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "unannotated.vcf")
            _write_paired_vcf(p, ["TUMOR"], rows)
            w = []
            self.assertEqual(parse_vcf_variants(p, warnings=w), [])
            self.assertEqual(w, [want])
            # and it reaches report.sequencing_ingest.warnings
            _, _, _, summary = IP._load_sequencing_files(SimpleNamespace(vcf=p, maf=None, fusions=None))
            self.assertEqual(summary["n_variants"], 0)
            self.assertEqual(summary["warnings"], [want])
            # a partly annotated file: what is annotated is used, the rest is counted
            p2 = os.path.join(td, "partly.vcf")
            _write_paired_vcf(p2, ["TUMOR"], rows[:3] + [("chr2", 208248389, "C", "T", "PASS",
                                                          "GENE=IDH1;HGVSP=p.R132H;CONSEQUENCE=missense_variant", ["0/1:60,40:100"])])
            w = []
            self.assertEqual([v["token"] for v in parse_vcf_variants(p2, warnings=w)], ["IDH1_R132"])
            self.assertEqual(w, [want])
            # an annotated file with no driver gene says nothing about annotation
            p3 = os.path.join(td, "annotated.vcf")
            _write_paired_vcf(p3, ["TUMOR"], [("chr1", 5, "C", "T", "PASS", "GENE=OBSCN;HGVSP=p.R1L", ["0/1:60,40:100"])])
            w = []
            self.assertEqual(parse_vcf_variants(p3, warnings=w), [])
            self.assertEqual(w, [])

    def test_maf_rows_without_a_gene_are_counted_and_warned(self):
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "blank_gene.maf")
            _write_maf(p, [_maf_row("TP53", "Missense_Mutation", "p.R175H", 0.40),
                           _maf_row("", "Missense_Mutation", "p.R132H", 0.40, pos=2),
                           _maf_row("", "Nonsense_Mutation", "p.R196*", 0.40, pos=3)])
            w = []
            self.assertEqual([v["token"] for v in parse_maf_variants(p, warnings=w)], ["TP53"])
            self.assertIn("2 MAF rows had no gene (blank Hugo_Symbol) and were skipped.", w)

    def test_empty_and_header_only_files_warn_and_the_analysis_continues(self):
        import ingest_patient as IP
        import pandas as pd
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as td:
            def make(name, text):
                path = os.path.join(td, name)
                with open(path, "w", encoding="utf-8") as f:
                    f.write(text)
                return path
            empty_maf, empty_vcf, empty_fus = make("empty.maf", ""), make("empty.vcf", ""), make("empty_fusions.tsv", "")
            header_maf = make("header.maf", "Hugo_Symbol\tVariant_Classification\tHGVSp_Short\n")
            header_vcf = make("header.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n")
            for kw in ({"maf": empty_maf}, {"maf": header_maf}, {"vcf": empty_vcf}, {"vcf": header_vcf}):
                args = SimpleNamespace(**dict({"vcf": None, "maf": None, "fusions": None}, **kw))
                extra, eln, _wit, summary = IP._load_sequencing_files(args)     # an empty MAF used to abort with EmptyDataError
                self.assertEqual((extra, eln, summary["n_variants"]), ([], None, 0), kw)
                self.assertTrue(any("has no variants" in x for x in summary["warnings"]), (kw, summary["warnings"]))
            _, _, _, summary = IP._load_sequencing_files(SimpleNamespace(vcf=None, maf=None, fusions=empty_fus))
            self.assertEqual(summary["n_fusions"], 0)
            self.assertTrue(any("has no fusions" in x for x in summary["warnings"]), summary["warnings"])
            # called directly, with no list for the warnings: a readable ValueError, never the raw pandas EmptyDataError
            with self.assertRaises(ValueError) as cm:
                parse_maf_variants(empty_maf)
            self.assertNotIsInstance(cm.exception, pd.errors.EmptyDataError)
            self.assertIn("has no variants", str(cm.exception))

    def test_maf_without_a_gene_column_names_the_missing_column(self):
        import ingest_patient as IP
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "no_hugo.maf")
            self._write_tsv(p, ["Chromosome", "Start_Position", "Variant_Classification", "HGVSp_Short"],
                            [["17", 7675088, "Missense_Mutation", "p.R175H"]])
            w = []
            self.assertEqual(parse_maf_variants(p, warnings=w), [])
            self.assertEqual(len(w), 1)
            self.assertIn("Hugo_Symbol", w[0])
            self.assertIn("column", w[0])
            _, _, _, summary = IP._load_sequencing_files(SimpleNamespace(vcf=None, maf=p, fusions=None))
            self.assertEqual(summary["n_variants"], 0)
            self.assertEqual(summary["warnings"], w)
            with self.assertRaises(ValueError) as cm:
                parse_maf_variants(p)
            self.assertIn("Hugo_Symbol", str(cm.exception))

    def test_cohort_maf_still_aborts_but_a_sample_id_still_subsets_it(self):
        import ingest_patient as IP
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "cohort.maf")
            self._write_tsv(p, ["Hugo_Symbol", "Variant_Classification", "HGVSp_Short", "t_alt_count", "t_depth", "Tumor_Sample_Barcode"],
                            [["TP53", "Missense_Mutation", "p.R175H", 40, 100, "PT01"],
                             ["IDH1", "Missense_Mutation", "p.R132H", 40, 100, "PT02"]])
            with self.assertRaises(ValueError) as cm:                                 # (guard) the deliberate abort stays
                parse_maf_variants(p)
            self.assertIn("Multi-sample cohort MAF", str(cm.exception))
            with self.assertRaises(ValueError) as cm:
                IP._load_sequencing_files(SimpleNamespace(vcf=None, maf=p, fusions=None))
            self.assertIn("Multi-sample cohort MAF", str(cm.exception))
            self.assertEqual([v["token"] for v in parse_maf_variants(p, sample_id="PT02")], ["IDH1_R132"])
            self.assertEqual([v["token"] for v in parse_maf_variants(p, sample_id="PT02", warnings=[])], ["IDH1_R132"])

    # ---- item 3: tumor-column name scoring ----------------------------------------------------------------------------------
    def test_tumor_column_name_scoring_uses_token_boundaries(self):
        from amlmm.modalities.vcf_fusion_ingest import _pick_tumor_sample_idx as pick
        for names, want in [   # the names alone decide: (index, no warning)
                (["NORMAL", "TUMOR"], 1), (["BA2730_N", "BA2730_T"], 1), (["NORMAN", "TUMOR"], 1),
                (["Tumor_Norman", "Normal_Norman"], 0), (["Normal_Norman", "Tumor_Norman"], 1), (["NORMAN_T", "NORMAN_N"], 0),
                (["NON_TUMOR", "TUMOR_X"], 1), (["TUMOR_X", "NON_TUMOR"], 0), (["NOT_TUMOR", "TUMOR"], 1),
                (["P1_NON_TUMOR", "P1_TUMOR"], 1), (["PT_NONTUMOR", "PT_TUMOR"], 1),
                (["TCGA-AB-2802-03A", "TCGA-AB-2802-10A"], 0), (["TCGA-AB-2802-10A", "TCGA-AB-2802-03A"], 1),
                (["TCGA-AB-2802-11A-01D", "TCGA-AB-2802-01A-01D"], 1), (["TCGA-AB-2802-03A-01D", "TCGA-AB-2802-11A-01D"], 0),
                (["SJAML001_G", "SJAML001_D"], 1), (["SJAML001_D", "SJAML001_G"], 0),
                (["1234-NB", "1234-TB"], 1), (["1234-TB", "1234-NB"], 0)]:
            self.assertEqual(pick(names), (want, None), names)
        # NORMAN is a name (not 'normal') and a bare T0 / T1 is a time point (not 'tumor'): the names say nothing, so the
        # first column is used WITH a warning (not a silent pick)
        for names in (["NORMAN", "S2"], ["X_T0", "X_T1"]):
            idx, warn = pick(names)
            self.assertEqual(idx, 0, names)
            self.assertIn("could not be identified", warn, names)
        idx, warn = pick(["X_T1", "X_N"])
        self.assertEqual(idx, 0)
        self.assertIsNotNone(warn)
        # the allele-fraction fallback and its warning are kept
        idx, warn = pick(["NORMAN", "S2"], afs_provider=lambda: ([0.10, 0.45], 12))
        self.assertEqual(idx, 1)
        self.assertIn("mean alt-allele fraction", warn)

    # ---- item 4: TP53 missense without a protein change ---------------------------------------------------------------------
    def test_tp53_missense_without_a_protein_change_says_so(self):
        import ingest_patient as IP
        from types import SimpleNamespace
        want = ("TP53 missense without a protein change cannot be classified; ELN risk set to indeterminate for TP53 - "
                "supply HGVSp_Short to classify it")
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "minimal.maf")
            self._write_tsv(p, ["Hugo_Symbol", "Variant_Classification"], [["TP53", "Missense_Mutation"]])
            w = []
            vs = parse_maf_variants(p, warnings=w)
            self.assertEqual([(v["token"], v["pathogenicity"]) for v in vs], [("TP53_other", "vus")])
            self.assertEqual(w.count(want), 1, w)
            hint = build_genetic_witness_result(variants=vs, fusions=[]).evidence["eln_2022_hint"]
            self.assertTrue(hint["eln_2022"].startswith("Indeterminate"), hint["eln_2022"])
            self.assertFalse(hint["definite"])
            _, _, _, summary = IP._load_sequencing_files(SimpleNamespace(vcf=None, maf=p, fusions=None))
            self.assertIn(want, summary["warnings"])
            # a truncating TP53 needs no protein change: classified, no such warning
            p2 = os.path.join(td, "nonsense.maf")
            self._write_tsv(p2, ["Hugo_Symbol", "Variant_Classification"], [["TP53", "Nonsense_Mutation"]])
            w = []
            vs = parse_maf_variants(p2, warnings=w)
            self.assertEqual([v["pathogenicity"] for v in vs], ["pathogenic_like"])
            self.assertEqual([x for x in w if "without a protein change" in x], [])
            # with HGVSp_Short the same row is classified and nothing is said
            w = []
            p3 = os.path.join(td, "with_protein.maf")
            _write_maf(p3, [_maf_row("TP53", "Missense_Mutation", "p.R175H", 0.4)])
            parse_maf_variants(p3, warnings=w)
            self.assertEqual(w, [])
            # a VCF annotated without HGVSP: same warning, naming what to supply
            vp = os.path.join(td, "no_hgvsp.vcf")
            _write_paired_vcf(vp, ["TUMOR"], [("chr17", 7675088, "C", "T", "PASS", "GENE=TP53;CONSEQUENCE=missense_variant",
                                               ["0/1:60,40:100"]),
                                              ("chr12", 112888210, "G", "A", "PASS", "GENE=PTPN11;CONSEQUENCE=missense_variant",
                                               ["0/1:60,40:100"])])
            w = []
            parse_vcf_variants(vp, warnings=w)
            self.assertIn("TP53 missense without a protein change cannot be classified; ELN risk set to indeterminate for TP53 "
                          "- supply an HGVSP annotation (VEP/SnpEff) to classify it", w)
            self.assertTrue(any(x.startswith("PTPN11 missense without a protein change cannot be classified;") for x in w), w)


    def test_blank_variant_classification_is_blank_and_not_the_text_nan(self):
        # An empty Variant_Classification cell is NaN (truthy): it was read as the text "nan" and shown as the variant's consequence.
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "blank_class.maf")
            _write_maf(p, [_maf_row("TP53", "", "p.R175H", 0.40)])
            vs = parse_maf_variants(p)
            self.assertEqual([v["token"] for v in vs], ["TP53"])
            self.assertIsNone(vs[0]["consequence"])

if __name__ == "__main__":
    unittest.main(verbosity=2)
