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


if __name__ == "__main__":
    unittest.main(verbosity=2)
