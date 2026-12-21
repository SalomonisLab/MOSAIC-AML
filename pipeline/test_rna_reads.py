"""Tests of the RNA-read evidence module (pipeline/amlmm/modalities/rna_reads.py).

Each test writes a small BAM file of its own (see test_bam_reader.py for the writer), counts the evidence with a miniature catalogue, and
checks what the reads show. A last group checks the real catalogue and rates files that ship with the app."""
import json
import math
import os
import random
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "amlmm", "modalities"))
sys.path.insert(0, HERE)
import bam_reader as B
import rna_reads as R
from test_bam_reader import write_bam

REFS19 = [("chr1", 249250621)] + [("chr%d" % k, 242193529) for k in range(2, 6)]
REFS = [("chr1", 248956422), ("chr2", 242193529), ("chr3", 198295559), ("chr4", 190214555), ("chr5", 181538259)]
HEADER38 = "@HD\tVN:1.0\tSO:coordinate\n" + "".join("@SQ\tSN:%s\tLN:%d\n" % r for r in REFS) + "@PG\tID:STAR\tPN:STAR\tVN:2.7.0f\n"
HEADER_HISAT = HEADER38.replace("STAR\tPN:STAR\tVN:2.7.0f", "hisat2\tPN:hisat2\tVN:2.2.1")
HEADER19 = HEADER38.replace("248956422", "249250621")
PAIRED = B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST
PAIRED_REV = B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_SECOND | B.FLAG_REVERSE


def dna(n, seed):
    rnd = random.Random(seed)
    return "".join(rnd.choice("ACGT") for _ in range(n))


EXON = dna(300, 7)                                  # the made-up FLT3 exon for the duplication test: chr4:3000001-3000300
CDS1 = "ATG" + "GCT" * 8 + "CAA" + "GCT" * 20      # codon 10 is CAA (Gln): C>T at its first base makes TAA
CDS2 = "GCT" * 30 + "TAA"
CAT = {
    "version": 0,
    "rule": {"min_mapq": 20, "min_baseq": 20, "validated_profile": {"build": "hg38", "aligner": "star", "min_read_length": 75, "min_paired_fraction": 0.5},
             "hotspot": {"min_alt": 3, "min_vaf": 0.05, "min_depth": 8}, "npm1": {"min_alt": 3, "min_vaf": 0.01, "min_depth": 20},
             "itd": {"min_reads": 3, "min_fraction": 0.005, "min_depth": 30, "ignore_lengths": [73]},
             "denovo": {"min_alt": 3, "min_vaf": 0.10, "min_depth": 10, "both_strands": True, "splice_min_alt": 5, "splice_min_vaf": 0.2,
                        "min_gene_depth": 20, "population_af": 0.001, "cohort_fraction": 0.01}},
    "hotspots": [{"category": "HOT_A", "kind": "snv", "hg38": ["chr2", 1000100, "C", "T"], "hg19": ["chr2", 1000100, "C", "T"]},
                 {"category": "HOT_A", "kind": "snv", "hg38": ["chr2", 1000100, "C", "G"], "hg19": ["chr2", 1000100, "C", "G"]},
                 {"category": "HOT_Q", "kind": "snv", "hg38": ["chr2", 1000500, "G", "A"], "hg19": ["chr2", 1000500, "G", "A"], "min_mapq": 0}],
    "npm1": {"category": "NPM1_TEST", "chrom": "chr3", "window": [2000001, 2000200], "anchors": [2000090, 2000110], "insertion_length": 4},
    "flt3": {"category": "ITD_TEST", "chrom": "chr4", "exons": [[3000001, 3000300, EXON]], "jm": [3000050, 3000250], "window": [3000001, 3000300]},
    "denovo": {"genes": {"TESTG": {"chrom": "chr5", "strand": "+", "exons": [[4000100, 4000100 + len(CDS1) - 1], [4000300, 4000300 + len(CDS2) - 1]],
                                   "cds": [[4000100, 4000100 + len(CDS1) - 1, dna(3, 1) + CDS1 + dna(3, 2)],
                                           [4000300, 4000300 + len(CDS2) - 1, dna(3, 3) + CDS2 + dna(3, 4)]]}},
               "categories": {"TESTG": "TEST_GENE"}, "exclude": [], "blacklist": [], "hot_positions": []},
}


def read(name, ref_id, pos1, cigar, seq, flag=PAIRED, mapq=60):
    return (name, ref_id, pos1 - 1, cigar, seq, None, flag, mapq)


def cover(prefix, ref_id, start1, length, n, flag_cycle=(PAIRED, PAIRED_REV), seq=None, edits=None):
    """n reads of `length` bases starting at `start1` (1-based) with the sequence `seq` (default all A); `edits` {1-based position: base}."""
    out = []
    for i in range(n):
        s = list(seq or "A" * length)
        for p, b in (edits or {}).items():
            s[p - start1] = b
        out.append(read("%s%d" % (prefix, i), ref_id, start1, "%dM" % length, "".join(s), flag_cycle[i % len(flag_cycle)]))
    return out


class _Base(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.path = os.path.join(self.dir, "t.bam")
        R._CACHE.clear()
        self.cat = json.loads(json.dumps(CAT))

    def tearDown(self):
        import shutil
        shutil.rmtree(self.dir, ignore_errors=True)

    def write(self, reads, header=HEADER38, refs=REFS):
        write_bam(self.path, refs, sorted(reads, key=lambda r: (r[1], r[2])), header, block_size=4000)

    def evidence(self, **kw):
        return R.extract_evidence(self.path, catalogue=self.cat, **kw)


class HotspotTests(_Base):
    def test_a_site_with_mutant_reads_is_positive_one_without_is_negative_and_a_thin_one_is_low_coverage(self):
        # 80-base reads from 1000061 cover 1000100 (index 39); 30 of 90 show T there
        reads = cover("m", 1, 1000061, 80, 30, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 60, edits={1000100: "C"})
        reads += cover("q", 1, 1000461, 80, 6, edits={1000500: "G"})                                  # HOT_Q: only 6 reads, none mutant
        self.write(reads)
        ev = self.evidence(sources=("hotspot",))
        a = ev["categories"]["HOT_A"]
        self.assertEqual((a["status"], a["alt_reads"], a["depth"]), ("positive", 30, 90))
        self.assertAlmostEqual(a["vaf"], 30 / 90.0, places=3)
        self.assertEqual(a["site"], "chr2:1000100 C>T")
        self.assertEqual(ev["categories"]["HOT_Q"]["status"], "low_coverage")
        self.assertTrue(ev["profile"]["validated"])
        self.write(cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}))
        self.assertEqual(self.evidence(sources=("hotspot",))["categories"]["HOT_A"]["status"], "negative")

    def test_two_mutant_reads_or_a_tiny_fraction_do_not_count(self):
        self.write(cover("m", 1, 1000061, 80, 2, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}))
        self.assertEqual(self.evidence(sources=("hotspot",))["categories"]["HOT_A"]["status"], "negative")
        self.write(cover("m", 1, 1000061, 80, 4, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 120, edits={1000100: "C"}))         # 4 of 124 = 3.2 percent
        self.assertEqual(self.evidence(sources=("hotspot",))["categories"]["HOT_A"]["status"], "negative")

    def test_a_site_that_needs_mapping_quality_zero_is_read_with_it(self):
        reads = [read("u%d" % i, 1, 1000461, "80M", "A" * 39 + "A" + "A" * 40, mapq=0) for i in range(10)]
        reads += [read("v%d" % i, 1, 1000461, "80M", "A" * 39 + "G" + "A" * 40, mapq=60) for i in range(5)]
        self.write(reads)
        q = self.evidence(sources=("hotspot",))["categories"]["HOT_Q"]                              # HOT_A (mapq 20) would see only the 5 good reads
        self.assertEqual((q["depth"], q["alt_reads"]), (15, 10))
        self.assertEqual(q["status"], "positive")

    def test_hg19_reads_use_the_hg19_coordinates_and_are_not_a_validated_profile(self):
        self.write(cover("m", 1, 1000061, 80, 30, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}), header=HEADER19, refs=REFS19)
        ev = self.evidence()
        self.assertEqual(ev["profile"]["build"], "hg19")
        self.assertFalse(ev["profile"]["validated"])
        self.assertEqual(ev["categories"]["HOT_A"]["status"], "positive")
        self.assertTrue(any("not run" in n for n in ev["notes"]))
        self.assertNotIn("NPM1_TEST", ev["categories"])

    def test_chromosome_names_without_chr_are_found(self):
        refs = [(n[3:], ln) for n, ln in REFS]
        text = "@HD\tVN:1.0\tSO:coordinate\n" + "".join("@SQ\tSN:%s\tLN:%d\n" % r for r in refs) + "@PG\tID:STAR\tPN:STAR\n"
        write_bam(self.path, refs, sorted(cover("m", 1, 1000061, 80, 30, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}), key=lambda r: (r[1], r[2])), text, block_size=4000)
        self.assertEqual(self.evidence(sources=("hotspot",))["categories"]["HOT_A"]["status"], "positive")


class ProfileTests(_Base):
    def test_a_bam_from_another_aligner_gets_hotspots_only(self):
        self.write(cover("m", 1, 1000061, 80, 30, edits={1000100: "T"}) + cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}), header=HEADER_HISAT)
        ev = self.evidence()
        self.assertEqual(ev["profile"]["aligner"], "hisat2")
        self.assertFalse(ev["profile"]["validated"])
        self.assertEqual(set(ev["categories"]), {"HOT_A", "HOT_Q"})
        self.assertTrue(ev["notes"])

    def test_short_reads_are_not_the_validated_profile(self):
        self.write(cover("m", 1, 1000081, 50, 30, edits={1000100: "T"}) + cover("w", 1, 1000081, 50, 60))
        ev = self.evidence(sources=("hotspot",))
        self.assertEqual(ev["profile"]["read_length"], 50)
        self.assertFalse(ev["profile"]["validated"])

    def test_a_bam_without_an_index_is_refused_in_plain_words(self):
        self.write(cover("w", 1, 1000061, 80, 20, edits={1000100: "C"}))
        os.remove(self.path + ".bai")
        with self.assertRaises(R.RnaReadsError) as cm:
            self.evidence()
        self.assertIn("samtools index", str(cm.exception))

    def test_a_file_that_is_not_a_bam_is_refused_in_plain_words(self):
        with open(self.path, "wb") as fh:
            fh.write(b"not a bam" * 100)
        with self.assertRaises(R.RnaReadsError):
            self.evidence()


class Npm1Tests(_Base):
    def test_four_base_insertions_over_the_window_are_counted(self):
        reads = [read("i%d" % i, 2, 2000051, "50M4I30M", "A" * 50 + "TCTG" + "A" * 30, PAIRED if i % 2 else PAIRED_REV) for i in range(12)]   # anchor 2000100
        reads += cover("w", 2, 2000051, 80, 80)
        self.write(reads)
        e = self.evidence(sources=("npm1",))["categories"]["NPM1_TEST"]
        self.assertEqual((e["status"], e["alt_reads"]), ("positive", 12))
        self.assertGreater(e["depth"], 80)

    def test_an_insertion_of_another_length_is_not_the_npm1_insertion(self):
        reads = [read("i%d" % i, 2, 2000051, "50M6I30M", "A" * 50 + "TCTGAA" + "A" * 30) for i in range(12)] + cover("w", 2, 2000051, 80, 80)
        self.write(reads)
        self.assertEqual(self.evidence(sources=("npm1",))["categories"]["NPM1_TEST"]["status"], "negative")


class ItdTests(_Base):
    def itd_reads(self, n, length=30, start1=3000021):
        # 80 aligned bases from start1, then a soft clip that repeats the `length` bases ending at the last aligned base
        end = start1 + 80 - 1
        out = []
        for i in range(n):
            aligned = EXON[start1 - 3000001:start1 - 3000001 + 80]
            clip = EXON[end - 3000001 + 1 - length:end - 3000001 + 1]
            out.append(read("d%d" % i, 3, start1, "80M%dS" % length, aligned + clip, PAIRED if i % 2 else PAIRED_REV))
        return out

    def test_clipped_reads_that_repeat_the_transcript_show_a_duplication_of_that_length(self):
        reads = self.itd_reads(8, 30) + [read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(150)]
        self.write(reads)
        e = self.evidence(sources=("itd",))["categories"]["ITD_TEST"]
        self.assertEqual((e["status"], e["alt_reads"], e["itd_length"]), ("positive", 8, 30))
        self.assertAlmostEqual(e["vaf"], 8 / float(e["depth"]), places=3)

    def test_reads_with_an_inserted_copy_count_as_well(self):
        seq = EXON[:60] + EXON[40:60] + EXON[60:100]
        reads = [read("d%d" % i, 3, 3000101, "60M20I40M", seq) for i in range(6)] + [read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(150)]
        self.write(reads)
        e = self.evidence(sources=("itd",))["categories"]["ITD_TEST"]
        self.assertEqual((e["status"], e["alt_reads"], e["itd_length"]), ("positive", 6, 20))

    def test_the_artefact_length_73_is_ignored_and_two_reads_are_too_few(self):
        reads = self.itd_reads(8, 73) + self.itd_reads(2, 30, 3000041) + [read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(150)]
        self.write(reads)
        e = self.evidence(sources=("itd",))["categories"]["ITD_TEST"]
        self.assertEqual(e["status"], "negative")
        self.assertEqual(e["alt_reads"], 2)

    def test_too_few_reads_over_the_region_is_low_coverage(self):
        self.write([read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(10)])
        self.assertEqual(self.evidence(sources=("itd",))["categories"]["ITD_TEST"]["status"], "low_coverage")

    def test_reads_flagged_as_duplicates_are_not_counted(self):
        dup = [t[:6] + (t[6] | B.FLAG_DUPLICATE, t[7]) for t in self.itd_reads(8, 30)]
        self.write(dup + [read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(150)])
        e = self.evidence(sources=("itd",))["categories"]["ITD_TEST"]
        self.assertEqual((e["status"], e["alt_reads"]), ("negative", 0))
        self.write(self.itd_reads(8, 30) + [read("w%d" % i, 3, 3000041, "100M", EXON[40:140]) for i in range(150)])
        self.assertEqual(self.evidence(sources=("itd",))["categories"]["ITD_TEST"]["status"], "positive")


class DenovoTests(_Base):
    cds1 = staticmethod(lambda: CDS1)

    def gene_reads(self, alt_reads=30, wt_reads=70, cigar_alt=None):
        # exon 1 starts at 4000100; codon 10 starts at index 27 -> position 4000127. Reads of 100 bases from 4000100 cover it.
        s = (CDS1 + "A" * 100)[:100]
        reads = []
        for i in range(alt_reads):
            seq = list(s); seq[27] = "T"
            reads.append(read("a%d" % i, 4, 4000100, "100M", "".join(seq), PAIRED if i % 2 else PAIRED_REV))
        for i in range(wt_reads):
            reads.append(read("w%d" % i, 4, 4000100, "100M", s, PAIRED if i % 2 else PAIRED_REV))
        return reads

    def test_a_nonsense_change_in_the_coding_exon_is_called(self):
        self.write(self.gene_reads())
        e = self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]
        self.assertEqual(e["status"], "positive")
        self.assertEqual(e["alt_reads"], 30)
        self.assertIn("nonsense", e["site"])
        self.assertIn("Q10*", e["site"])

    def test_a_missense_or_synonymous_change_is_not_a_truncating_variant(self):
        s = (CDS1 + "A" * 100)[:100]
        reads = []
        for i in range(30):                                          # GCT -> GAT (Ala -> Asp) at codon 2, middle base
            seq = list(s); seq[4] = "A"
            reads.append(read("a%d" % i, 4, 4000100, "100M", "".join(seq), PAIRED if i % 2 else PAIRED_REV))
        reads += [read("w%d" % i, 4, 4000100, "100M", s, PAIRED if i % 2 else PAIRED_REV) for i in range(70)]
        self.write(reads)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "negative")

    def test_a_change_on_one_strand_only_is_not_called(self):
        s = (CDS1 + "A" * 100)[:100]
        seq = list(s); seq[27] = "T"
        reads = [read("a%d" % i, 4, 4000100, "100M", "".join(seq), PAIRED) for i in range(30)] + [read("w%d" % i, 4, 4000100, "100M", s, PAIRED_REV) for i in range(70)]
        self.write(reads)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "negative")

    def test_a_frameshift_deletion_is_called_and_an_in_frame_one_is_not(self):
        s = CDS1[:30] + CDS1[32:] + "A" * 100                       # a 2-base deletion after index 29
        reads = [read("a%d" % i, 4, 4000100, "30M2D70M", (CDS1[:30] + CDS1[32:102] + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(25)]
        reads += [read("w%d" % i, 4, 4000100, "100M", (CDS1 + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(75)]
        self.write(reads)
        e = self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]
        self.assertEqual((e["status"], e["alt_reads"]), ("positive", 25))
        self.assertIn("deletion of 2 bases", e["site"])
        reads = [read("a%d" % i, 4, 4000100, "30M3D70M", (CDS1[:30] + CDS1[33:103] + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(25)]
        reads += [read("w%d" % i, 4, 4000100, "100M", (CDS1 + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(75)]
        self.write(reads)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "negative")

    def test_a_deletion_at_a_splice_site_is_labelled_as_such_not_as_a_frameshift(self):
        exon_end = 4000100 + len(CDS1) - 1
        stored = CDS1 + CDS1[:0] + self.cat["denovo"]["genes"]["TESTG"]["cds"][0][2][-3:]         # the exon and the 3 bases the model keeps after it
        seq = (stored + "A" * 100)[:100]
        cigar = "%dM3D%dM" % (exon_end + 2 - 4000100 + 1, 100 - (exon_end + 2 - 4000100 + 1))      # the deletion starts right after the second intron base
        reads = [read("a%d" % i, 4, 4000100, cigar, seq, PAIRED if i % 2 else PAIRED_REV) for i in range(25)]
        reads += [read("w%d" % i, 4, 4000100, "100M", seq, PAIRED if i % 2 else PAIRED_REV) for i in range(75)]
        self.write(reads)
        e = self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]
        self.assertEqual((e["status"], e["alt_reads"]), ("positive", 25))
        self.assertIn("deletion of 3 bases (splice site)", e["site"])
        self.assertNotIn("frameshift", e["site"])

    def test_the_population_list_and_the_cohort_list_remove_a_candidate_but_a_hotspot_position_is_exempt(self):
        self.write(self.gene_reads())
        self.cat["denovo"]["exclude"] = ["snv:chr5:4000127:C>T"]
        self.cat["denovo"].pop("exclude_set", None)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "negative")
        self.cat["denovo"]["exclude"] = []
        self.cat["denovo"]["blacklist"] = ["snv:chr5:4000127:C>T"]
        for k in ("exclude_set", "blacklist_set", "hot_set"):
            self.cat["denovo"].pop(k, None)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "negative")
        self.cat["denovo"]["hot_positions"] = ["chr5:4000127"]
        for k in ("exclude_set", "blacklist_set", "hot_set"):
            self.cat["denovo"].pop(k, None)
        self.assertEqual(self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]["status"], "positive")

    def test_a_gene_with_thin_coverage_is_low_coverage_not_negative(self):
        self.write([read("w%d" % i, 4, 4000100, "100M", (CDS1 + "A" * 100)[:100], PAIRED) for i in range(5)])
        e = self.evidence(sources=("denovo",))["categories"]["TEST_GENE"]
        self.assertEqual(e["status"], "low_coverage")

    def test_candidates_can_be_kept_to_build_a_cohort_filter(self):
        self.write(self.gene_reads())
        ev = self.evidence(sources=("denovo",), keep_candidates=True)
        cands = ev["denovo_candidates"]["TESTG"]["candidates"]
        self.assertEqual(len(cands), 1)
        self.assertEqual(cands[0][3], "snv:chr5:4000127:C>T")


class CombineTests(unittest.TestCase):
    RATE = {"lr_positive_strong": 20.0, "lr_positive_weak": 4.0, "lr_negative": 0.5, "strong_min_alt_reads": 10, "strong_min_vaf": 0.15}
    STRONG = {"status": "positive", "alt_reads": 30, "vaf": 0.3}
    WEAK = {"status": "positive", "alt_reads": 4, "vaf": 0.06}

    def odds(self, p0, ratio):
        return (p0 / (1 - p0) * ratio) / (1 + p0 / (1 - p0) * ratio)

    def test_a_strong_finding_multiplies_the_odds_by_the_strong_ratio_and_a_weak_one_by_the_weak_ratio(self):
        p, llr = R.combine_probability(0.10, self.STRONG, self.RATE, validated=False)
        self.assertAlmostEqual(p, self.odds(0.1, 20.0), places=6)
        self.assertAlmostEqual(llr, math.log(20.0), places=9)
        p, llr = R.combine_probability(0.10, self.WEAK, self.RATE, validated=False)
        self.assertAlmostEqual(p, self.odds(0.1, 4.0), places=6)
        self.assertAlmostEqual(llr, math.log(4.0), places=9)

    def test_a_finding_is_strong_only_when_both_the_read_count_and_the_share_reach_the_limits(self):
        grade = lambda alt, vaf: R.positive_ratio({"status": "positive", "alt_reads": alt, "vaf": vaf}, self.RATE)
        self.assertEqual(grade(10, 0.15), (20.0, "strong"))
        self.assertEqual(grade(9, 0.5), (4.0, "weak"))
        self.assertEqual(grade(500, 0.149), (4.0, "weak"))
        self.assertEqual(grade(None, None), (4.0, "weak"))
        self.assertEqual(R.positive_ratio({"status": "positive", "alt_reads": 3, "vaf": 0.01}, {"lr_positive": 7.0, "lr_negative": 0.5}), (7.0, None))   # a rate with one ratio

    def test_absence_counts_only_on_the_validated_profile_and_only_when_covered(self):
        p, _ = R.combine_probability(0.30, {"status": "negative"}, self.RATE, validated=True)
        self.assertAlmostEqual(p, self.odds(0.3, 0.5), places=6)
        self.assertEqual(R.combine_probability(0.30, {"status": "negative"}, self.RATE, validated=False), (0.30, 0.0))
        self.assertEqual(R.combine_probability(0.30, {"status": "low_coverage"}, self.RATE, validated=True), (0.30, 0.0))

    def test_reads_refine_a_likelihood_they_do_not_create_one(self):
        self.assertEqual(R.combine_probability(None, self.STRONG, self.RATE, validated=True), (None, 0.0))

    def test_a_positive_finding_never_shows_more_than_the_ceiling_and_never_lowers_a_likelihood(self):
        big = dict(self.RATE, lr_positive_strong=1000.0)
        p, llr = R.combine_probability(0.5, self.STRONG, big, validated=True)
        self.assertEqual(p, R.MAX_PROBABILITY)
        self.assertGreater(llr, 0)
        small = dict(self.RATE, lr_positive_strong=3.0)
        p, _ = R.combine_probability(0.97, self.STRONG, small, validated=True)
        self.assertGreaterEqual(p, 0.97)                                 # expression alone already gave more than the ceiling: not pulled down
        p, _ = R.combine_probability(0.97, {"status": "negative"}, small, validated=True)
        self.assertLess(p, 0.97)                                         # the ceiling does not touch negative evidence

    def test_extreme_probabilities_stay_finite(self):
        for p0 in (0.0, 1.0, 1e-9):
            p, _ = R.combine_probability(p0, self.STRONG, self.RATE, validated=True)
            self.assertTrue(0.0 < p < 1.0)

    def test_the_sentence_says_what_was_looked_at(self):
        neg = lambda src, **kw: R.describe(dict({"status": "negative", "source": src}, **kw))
        self.assertEqual(R.describe({"status": "positive", "source": "hotspot", "alt_reads": 3, "depth": 40, "vaf": 0.075, "site": "chr1:5 A>C"}),
                         "3 of 40 RNA reads show the change (chr1:5 A>C, 7.5%)")
        self.assertIn("show no nonsense, frameshift or splice-site change; missense changes were not examined", neg("denovo", gene_depth=212.4))
        self.assertIn("212 reads per base on average", neg("denovo", gene_depth=212.4))
        self.assertIn("show no 4-base insertion", neg("npm1", depth=300))
        self.assertIn("show no tandem duplication", neg("itd", depth=250))
        self.assertIn("up to 90 reads at the deepest", neg("hotspot", depth=90))
        self.assertEqual(R.describe({"status": "low_coverage"}), "too few RNA reads cover the site to say")

    def test_apply_to_predictions_updates_the_record_and_keeps_the_expression_value(self):
        preds = [{"mutation": "DNMT3A_R882", "calibrated_probability": 0.12, "confidence": "ok"},
                 {"mutation": "ABSTAINED", "calibrated_probability": None, "confidence": "abstain: weak (CV AUROC 0.60)"},
                 {"mutation": "NO_EVIDENCE", "calibrated_probability": 0.4, "confidence": "ok"},
                 {"mutation": "THIN", "calibrated_probability": 0.3, "confidence": "ok", "call": "absent"}]
        evidence = {"profile": {"validated": True}, "categories": {
            "DNMT3A_R882": {"source": "hotspot", "status": "positive", "alt_reads": 12, "depth": 80, "vaf": 0.15, "site": "chr2:25234373 C>T"},
            "ABSTAINED": {"source": "hotspot", "status": "positive", "alt_reads": 90, "depth": 100, "vaf": 0.9, "site": "chr1:5 A>C"},
            "THIN": {"source": "hotspot", "status": "low_coverage", "alt_reads": 0, "depth": 3, "vaf": 0.0, "site": None}}}
        weak = dict(self.RATE, lr_positive_strong=100.0, lr_positive_weak=5.0)
        rates = {"categories": {"DNMT3A_R882": weak, "ABSTAINED": weak, "THIN": weak}}
        info = R.apply_to_predictions(preds, evidence, rates)
        a, b, c, d = preds
        self.assertEqual(a["expression_probability"], 0.12)
        self.assertGreater(a["calibrated_probability"], 0.9)
        self.assertEqual(a["calibration_scope"], "expression+reads")
        self.assertEqual(a["call"], "present")
        self.assertEqual(a["read_evidence"]["support"], "strong")
        self.assertIn("12 of 80", a["read_evidence"]["sentence"])
        self.assertIn("Expression alone gave 12%", a["calibration_basis"])
        self.assertNotIn("read_evidence", b)                             # the model abstains on it: the reads do not create a rating
        self.assertIsNone(b["calibrated_probability"])
        self.assertEqual(b["confidence"], "abstain: weak (CV AUROC 0.60)")
        self.assertNotIn("read_evidence", c)
        self.assertEqual(c["calibrated_probability"], 0.4)
        self.assertNotIn("call", c)
        self.assertEqual(d["read_evidence"]["status"], "low_coverage")   # thin reads are recorded but change nothing
        self.assertEqual(d["calibrated_probability"], 0.3)
        self.assertEqual(info, {"validated_profile": True, "categories_with_reads": 2, "probabilities_changed": 1})

    def test_a_weak_finding_is_recorded_as_weak_and_moves_the_likelihood_less(self):
        evidence = {"profile": {"validated": True}, "categories": {"C": {"source": "denovo", "status": "positive", "alt_reads": 4, "depth": 60, "vaf": 0.07, "site": "chr1:9 C>T nonsense Q2*"}}}
        preds = [{"mutation": "C", "calibrated_probability": 0.10, "confidence": "ok", "call": "absent"}]
        R.apply_to_predictions(preds, evidence, {"categories": {"C": self.RATE}})
        self.assertEqual(preds[0]["read_evidence"]["support"], "weak")
        self.assertAlmostEqual(preds[0]["calibrated_probability"], round(self.odds(0.10, 4.0), 4), places=4)
        self.assertEqual(preds[0]["call"], "absent")

    def test_reads_that_show_nothing_turn_a_present_call_into_absent_on_the_validated_profile_only(self):
        rate = {"categories": {"C": dict(self.RATE, lr_negative=0.05)}}
        ev = lambda ok: {"profile": {"validated": ok}, "categories": {"C": {"source": "hotspot", "status": "negative", "depth": 300}}}
        mk = lambda: [{"mutation": "C", "calibrated_probability": 0.6, "confidence": "ok", "call": "present"}]
        a = mk(); R.apply_to_predictions(a, ev(True), rate)
        self.assertEqual((a[0]["call"], a[0]["expression_call"]), ("absent", "present"))
        self.assertLess(a[0]["calibrated_probability"], 0.1)
        b = mk(); R.apply_to_predictions(b, ev(False), rate)
        self.assertEqual((b[0]["call"], b[0]["calibrated_probability"]), ("present", 0.6))
        self.assertEqual(b[0]["read_evidence"]["status"], "negative")

    def test_a_category_without_a_rate_is_left_alone(self):
        preds = [{"mutation": "X", "calibrated_probability": 0.2, "confidence": "ok"}]
        R.apply_to_predictions(preds, {"profile": {"validated": True}, "categories": {"X": {"source": "hotspot", "status": "positive"}}}, {"categories": {}})
        self.assertEqual(preds[0]["calibrated_probability"], 0.2)
        self.assertNotIn("read_evidence", preds[0])


class IngestPlumbingTests(_Base):
    """`ingest_patient._rna_read_evidence`: what the analysis does with --bam / --read-evidence, never failing the run and never leaking a path."""

    @classmethod
    def setUpClass(cls):
        import ingest_patient as IP
        cls.IP = IP

    def args(self, **kw):
        import types
        return types.SimpleNamespace(bam=kw.get("bam"), read_evidence=kw.get("read_evidence"))

    def test_no_reads_given_means_nothing_to_report(self):
        self.assertIsNone(self.IP._rna_read_evidence(self.args(), self.dir))

    def test_a_bam_is_counted_and_only_its_file_name_is_kept(self):
        self.write(cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}))
        out = self.IP._rna_read_evidence(self.args(bam=self.path), self.dir)
        self.assertTrue(out["available"])
        self.assertEqual(out["source"], "t.bam")
        self.assertEqual(out["evidence"]["profile"]["build"], "hg38")
        self.assertTrue(os.path.exists(os.path.join(self.dir, "rna_read_evidence.json")))
        self.assertNotIn(self.dir, json.dumps({k: v for k, v in out.items() if k != "evidence"}))

    def test_a_bam_without_an_index_is_reported_plainly_and_the_run_goes_on(self):
        self.write(cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}))
        os.remove(self.path + ".bai")
        out = self.IP._rna_read_evidence(self.args(bam=self.path), self.dir)
        self.assertFalse(out["available"])
        self.assertIn(".bai", out["reason"])
        self.assertNotIn(self.dir, out["reason"])

    def test_a_file_that_is_not_a_bam_is_reported_plainly(self):
        with open(self.path, "wb") as fh:
            fh.write(b"not a bam")
        out = self.IP._rna_read_evidence(self.args(bam=self.path), self.dir)
        self.assertFalse(out["available"])
        self.assertIn("cannot be read as a BAM", out["reason"])

    def test_an_evidence_file_counted_elsewhere_is_used_and_a_wrong_one_is_refused(self):
        self.write(cover("w", 1, 1000061, 80, 60, edits={1000100: "C"}))
        ev = self.evidence(sources=("hotspot",))
        ev["catalogue_version"] = R.load_catalogue().get("version")           # the version the app ships; the test catalogue's own version is 0
        good = os.path.join(self.dir, "ev.json")
        with open(good, "w") as fh:
            json.dump(ev, fh)
        out = self.IP._rna_read_evidence(self.args(read_evidence=good), self.dir)
        self.assertTrue(out["available"])
        self.assertEqual(out["source"], "ev.json")
        old = os.path.join(self.dir, "old.json")                              # counted with another catalogue: its likelihoods do not apply
        with open(old, "w") as fh:
            json.dump(dict(ev, catalogue_version="some other version"), fh)
        out = self.IP._rna_read_evidence(self.args(read_evidence=old), self.dir)
        self.assertFalse(out["available"])
        self.assertIn("catalogue version", out["reason"])
        self.assertIn("some other version", out["reason"])
        bad = os.path.join(self.dir, "bad.json")
        with open(bad, "w") as fh:
            json.dump({"schema": 99, "categories": {}, "profile": {}}, fh)
        out = self.IP._rna_read_evidence(self.args(read_evidence=bad), self.dir)
        self.assertFalse(out["available"])
        self.assertIn("not an RNA-read evidence file", out["reason"])


class ShippedFilesTests(unittest.TestCase):
    """The catalogue and rates that ship with the app are well formed and agree with each other."""

    @classmethod
    def setUpClass(cls):
        cls.have = os.path.exists(R.CATALOGUE_PATH) and os.path.exists(R.RATES_PATH)
        if cls.have:
            cls.cat = R.load_catalogue()
            cls.rates = R.load_rates()

    def setUp(self):
        if not self.have:
            self.skipTest("the catalogue and rates files are not built yet")

    def test_every_hotspot_site_has_both_builds_and_a_category(self):
        for s in self.cat["hotspots"]:
            self.assertEqual(len(s["hg38"]), 4)
            self.assertEqual(len(s["hg19"]), 4)
            self.assertTrue(s["category"])
            self.assertEqual(len(s["hg38"][2]), 1)
            self.assertEqual(len(s["hg38"][3]), 1)

    def test_the_gene_models_translate_to_whole_codons_with_no_premature_stop(self):
        """GENCODE's coding exons end before the stop codon, so a model is right when it reads in frame from the start codon and never meets a stop.
        (GENCODE's WT1 starts at an upstream CUG codon, not an AUG.)"""
        for g, m in self.cat["denovo"]["genes"].items():
            gene = R._Gene(g, m)
            self.assertEqual(len(gene.cdna) % 3, 0, g)
            protein = "".join(R._CODON[gene.cdna[i:i + 3]] for i in range(0, len(gene.cdna), 3))
            self.assertNotIn("*", protein, g)
            self.assertEqual(gene.cdna[:3], "CTG" if g == "WT1" else "ATG", g)

    def test_rates_are_positive_and_ordered(self):
        grade = self.rates["settings"]["grade"]
        for cat, r in self.rates["categories"].items():
            self.assertGreaterEqual(r["lr_positive_strong"], 1.0, cat)          # a finding never lowers a likelihood
            self.assertGreaterEqual(r["lr_positive_weak"], 1.0, cat)
            self.assertLessEqual(r["lr_negative"], 1.0, cat)                    # and an absence never raises it
            self.assertGreater(r["lr_negative"], 0.0, cat)
            self.assertEqual(r["strong_min_alt_reads"], grade["strong_min_alt_reads"], cat)
            self.assertEqual(r["strong_min_vaf"], grade["flt3_itd_strong_min_share"] if r["source"] == "itd" else grade["strong_min_share"], cat)
            for key in ("sensitivity_strong", "sensitivity_weak", "false_positive_rate_strong", "false_positive_rate_weak"):
                self.assertTrue(0.0 < r[key] < 1.0, "%s %s" % (cat, key))
            self.assertLessEqual(r["sensitivity_strong"] + r["sensitivity_weak"], 0.97 + 1e-6, cat)

    def test_a_category_the_model_does_not_rate_has_no_rates(self):
        for cat, why in self.rates["not_used"].items():
            self.assertNotIn(cat, self.rates["categories"])
            self.assertTrue(why)
        self.assertIn("CBL", self.rates["not_used"])                            # abstained: the reads refine a rating, they do not create one

    def test_every_category_with_a_rate_can_be_produced_by_the_catalogue(self):
        known = {s["category"] for s in self.cat["hotspots"]} | {self.cat["npm1"]["category"], self.cat["flt3"]["category"]} | set(self.cat["denovo"]["categories"].values())
        for cat in self.rates["categories"]:
            self.assertIn(cat, known)


if __name__ == "__main__":
    unittest.main(verbosity=2)
