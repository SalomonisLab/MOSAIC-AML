"""Tests of the RNA-read evidence module (pipeline/amlmm/modalities/rna_reads.py).

Each test writes a small BAM file of its own (see test_bam_reader.py for the writer), counts the evidence with a miniature catalogue, and
checks what the reads show. A last group checks the real catalogue and rates files that ship with the app."""
import collections
import copy
import csv
import io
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

try:                                                      # the fit of the ratios is a script of this repository, not part of the app: it needs numpy and scikit-learn
    sys.path.insert(0, os.path.join(HERE, "..", "scripts", "rna_reads"))
    import fit_rates as FR
except ImportError:
    FR = None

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


class DeletionHotspotTests(_Base):
    """A deletion hotspot (FLT3 I836del in the shipped catalogue) counts the reads whose deletion of the catalogued length starts right after a base of the window around its anchor,
    as a share of the reads over the anchor, with the thresholds of a substitution."""
    ANCHOR = 1002000                                                                           # the base before the deleted bases (VCF style); CATG>C deletes 3 bases

    def setUp(self):
        super().setUp()
        self.cat["rule"]["hotspot_deletion"] = {"shift_before": 3, "shift_after": 3}
        self.cat["hotspots"].append({"category": "HOT_D", "kind": "deletion", "name": "X1del", "hg38": ["chr2", self.ANCHOR, "CATG", "C"], "donors": 5, "public": 9})

    def deleted(self, prefix, n, after=0, length=3, total=80):
        """n reads of `total` bases that start 39 bases before the anchor, with `length` bases deleted right after the base `after` bases past the anchor."""
        left = 40 + after
        return [read("%s%d" % (prefix, i), 1, self.ANCHOR - 39, "%dM%dD%dM" % (left, length, total - left), "A" * total, PAIRED if i % 2 else PAIRED_REV) for i in range(n)]

    def plain(self, prefix, n):
        return cover(prefix, 1, self.ANCHOR - 39, 80, n)

    def entry(self, reads):
        self.write(reads)
        return self.evidence(sources=("hotspot",))["categories"]["HOT_D"]

    def test_reads_with_the_deletion_are_a_positive_finding_with_their_share_of_the_reads(self):
        e = self.entry(self.deleted("d", 30) + self.plain("w", 60))
        self.assertEqual((e["status"], e["alt_reads"], e["depth"]), ("positive", 30, 90))
        self.assertAlmostEqual(e["vaf"], 30 / 90.0, places=3)
        self.assertEqual(e["site"], "chr2:1002000 X1del")

    def test_a_deletion_the_aligner_places_a_few_bases_either_way_still_counts_one_too_far_does_not(self):
        for after in (-3, -2, 2, 3):
            self.assertEqual(self.entry(self.deleted("d", 30, after=after) + self.plain("w", 60))["alt_reads"], 30, "shifted by %d" % after)
        self.assertEqual(self.entry(self.deleted("d", 30, after=7) + self.plain("w", 60))["alt_reads"], 30)        # the window runs to 7 bases past the anchor: the 4 bases of CATG and 3 more
        self.assertEqual(self.entry(self.deleted("d", 30, after=8) + self.plain("w", 60))["alt_reads"], 0)
        self.assertEqual(self.entry(self.deleted("d", 30, after=-5) + self.plain("w", 60))["alt_reads"], 0)
        self.assertEqual(self.entry(self.deleted("d", 30, after=-4) + self.plain("w", 60))["alt_reads"], 0)        # the window starts 3 bases before the anchor, so 4 before is out

    def test_a_deletion_that_covers_the_anchor_is_over_the_anchor_for_the_share(self):
        e = self.entry(self.deleted("d", 30, after=-2) + self.plain("w", 60))        # the anchor base is deleted in these 30 reads: it is still a read over the anchor
        self.assertEqual((e["alt_reads"], e["depth"]), (30, 60))
        self.assertAlmostEqual(e["vaf"], 30 / 90.0, places=3)

    def test_deletions_of_another_length_do_not_count(self):
        self.assertEqual(self.entry(self.deleted("d", 30, length=2) + self.plain("w", 60))["alt_reads"], 0)
        self.assertEqual(self.entry(self.deleted("d", 30, length=6) + self.plain("w", 60))["alt_reads"], 0)

    def test_the_length_that_counts_is_the_length_the_catalogue_gives_for_the_deletion(self):
        self.cat["hotspots"][-1] = {"category": "HOT_D", "kind": "deletion", "name": "X2del", "hg38": ["chr2", self.ANCHOR, "CATGCAT", "C"], "donors": 1, "public": 2}          # 6 bases deleted
        self.assertEqual(self.entry(self.deleted("d", 30, length=6) + self.plain("w", 60))["alt_reads"], 30)
        self.assertEqual(self.entry(self.deleted("d", 30, length=3) + self.plain("w", 60))["alt_reads"], 0)         # the 3 bases of I836del are not this deletion
        self.assertEqual(self.entry(self.deleted("d", 30, length=9) + self.plain("w", 60))["alt_reads"], 0)

    def test_a_share_never_passes_one_even_when_reads_with_the_deletion_do_not_cover_the_anchor(self):
        beside = [read("b%d" % i, 1, self.ANCHOR + 2, "4M3D76M", "A" * 80, PAIRED if i % 2 else PAIRED_REV) for i in range(30)]       # the deletion starts 5 bases past the anchor: in the window, not over the anchor
        e = self.entry(beside + self.plain("w", 10))
        self.assertEqual((e["status"], e["alt_reads"], e["depth"], e["vaf"]), ("positive", 30, 10, 1.0))                  # 30 reads against 10 over the anchor: the share is 1, not 3

    def test_two_reads_or_a_tiny_share_or_thin_coverage_are_not_a_finding(self):
        self.assertEqual(self.entry(self.deleted("d", 2) + self.plain("w", 60))["status"], "negative")
        self.assertEqual(self.entry(self.deleted("d", 4) + self.plain("w", 120))["status"], "negative")            # 4 of 124 is 3.2 percent
        self.assertEqual(self.entry(self.deleted("d", 2) + self.plain("w", 8))["status"], "negative")             # 2 of 10 is a large share, but two reads are too few
        self.assertEqual(self.entry(self.deleted("d", 3) + self.plain("w", 57))["status"], "positive")            # three reads and 5.0 percent are enough
        self.assertEqual(self.entry(self.deleted("d", 3) + self.plain("w", 58))["status"], "negative")            # 3 of 61 is 4.9 percent
        self.assertEqual(self.entry(self.plain("w", 6))["status"], "low_coverage")

    def test_the_site_shown_for_the_category_is_the_one_the_reads_show_best(self):
        self.cat["hotspots"].append({"category": "HOT_D", "kind": "snv", "hg38": ["chr2", self.ANCHOR + 20, "A", "T"], "donors": 1, "public": 0})
        snv = lambda n: [read("s%d" % i, 1, self.ANCHOR - 39, "80M", "A" * 59 + "T" + "A" * 20, PAIRED if i % 2 else PAIRED_REV) for i in range(n)]
        e = self.entry(self.deleted("d", 30) + snv(5) + self.plain("w", 60))
        self.assertEqual((e["site"], e["alt_reads"]), ("chr2:1002000 X1del", 30))
        e = self.entry(self.deleted("d", 5) + snv(30) + self.plain("w", 60))
        self.assertEqual((e["site"], e["alt_reads"]), ("chr2:1002020 A>T", 30))

    def test_the_deletion_is_not_looked_for_in_an_hg19_alignment(self):
        self.write(self.deleted("d", 30) + self.plain("w", 60) + cover("m", 1, 1000061, 80, 30, edits={1000100: "T"}), header=HEADER19, refs=REFS19)
        ev = self.evidence(sources=("hotspot",))
        self.assertEqual(ev["profile"]["build"], "hg19")
        self.assertNotIn("HOT_D", ev["categories"])
        self.assertEqual(ev["categories"]["HOT_A"]["status"], "positive")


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
            self.assertTrue(0.0 < p <= 1.0)                              # finite; a likelihood of 1.0 stays 1.0, the reads cannot raise what is certain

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


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


# two made-up genes for the fusion tests: GENEA on the plus strand of chr1, GENEB on the minus strand of chr2, three exons of 140 bases each
FA, FB = dna(420, 11), dna(420, 12)
FUSION_GENES = {
    "GENEA": {"chrom": "chr1", "strand": "+", "transcript": "TA", "exons": [[1, 5000001, 5000140, FA[0:140]], [2, 5000301, 5000440, FA[140:280]], [3, 5000601, 5000740, FA[280:420]]]},
    "GENEB": {"chrom": "chr2", "strand": "-", "transcript": "TB", "exons": [[1, 6000601, 6000740, FB[0:140]], [2, 6000301, 6000440, FB[140:280]], [3, 6000001, 6000140, FB[280:420]]]},
}
FUSION_RULE = {"k": 20, "shifts": [-3, 0, 3], "min_clip": 8, "found_min_fragments": 5, "background_rate": 0.01}


def fusion_read_a(name, flag=PAIRED, a_bases=60, b_bases=40):
    """A fragment of the GENEA exon 2 > GENEB exon 2 fusion, read from the GENEA side: the end of GENEA exon 2 aligned (plus strand), the start of GENEB exon 2 clipped."""
    return read(name, 0, 5000440 - a_bases + 1, "%dM%dS" % (a_bases, b_bases), FA[280 - a_bases:280] + FB[140:140 + b_bases], flag)


def fusion_read_b(name, flag=PAIRED_REV, b_bases=60, a_bases=40):
    """The same junction read from the GENEB side: GENEB is on the minus strand, so the aligned bases are the reverse complement of the start of its exon 2."""
    return read(name, 1, 6000440 - b_bases + 1, "%dM%dS" % (b_bases, a_bases), rc(FB[140:140 + b_bases]) + rc(FA[280 - a_bases:280]), flag)


class FusionTests(_Base):
    def setUp(self):
        super().setUp()
        self.cat["rule"]["fusion"] = dict(FUSION_RULE)
        self.cat["fusions"] = {"genes": json.loads(json.dumps(FUSION_GENES)), "categories": {"fus_test": ["GENEA>GENEB"]}, "excluded": []}

    def found(self, **kw):
        return self.evidence(sources=("fusion",), **kw)["fusions"]

    def test_fragments_across_the_junction_are_found_from_either_gene(self):
        self.write([fusion_read_a("a%d" % i) for i in range(4)] + [fusion_read_b("b%d" % i) for i in range(3)])
        f = self.found()
        e = f["categories"]["fus_test"]
        self.assertTrue(f["scanned"])
        self.assertEqual((e["status"], e["fragments"], e["pair"]), ("positive", 7, "GENEA:2|GENEB:2"))
        self.assertEqual(e["site"], "GENEA exon 2 to GENEB exon 2")
        self.assertEqual(f["clipped_reads"], 7)

    def test_four_fragments_are_not_enough_and_five_are(self):
        self.write([fusion_read_a("a%d" % i) for i in range(4)])
        e = self.found()["categories"]["fus_test"]
        self.assertEqual((e["status"], e["fragments"]), ("none", 4))
        self.write([fusion_read_a("a%d" % i) for i in range(5)])
        self.assertEqual(self.found()["categories"]["fus_test"]["status"], "positive")

    def test_the_two_mates_of_a_fragment_count_once(self):
        mate1 = [fusion_read_a("m%d" % i, flag=B.FLAG_PAIRED | B.FLAG_FIRST) for i in range(5)]
        mate2 = [fusion_read_b("m%d" % i, flag=B.FLAG_PAIRED | B.FLAG_SECOND | B.FLAG_REVERSE) for i in range(5)]
        self.write(mate1 + mate2)
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 5)

    def test_duplicates_secondary_and_barely_clipped_reads_are_not_counted(self):
        reads = [fusion_read_a("d%d" % i, flag=PAIRED | B.FLAG_DUPLICATE) for i in range(6)]
        reads += [fusion_read_a("s%d" % i, flag=PAIRED | B.FLAG_SECONDARY) for i in range(6)]
        reads += [fusion_read_a("c%d" % i, b_bases=7) for i in range(6)]                 # a clip of 7 bases: the junction is there, but the rule asks for 8
        self.write(reads)
        e = self.found()["categories"]["fus_test"]
        self.assertEqual((e["status"], e["fragments"]), ("none", 0))
        self.assertIsNone(e["pair"])

    def test_reads_that_do_not_cross_the_junction_are_not_counted(self):
        # the same GENEA reads, clipped, but the clipped bases are another gene's sequence
        other = dna(40, 99)
        self.write([read("x%d" % i, 0, 5000381, "60M40S", FA[220:280] + other) for i in range(8)])
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 0)

    def test_a_junction_in_the_background_list_is_not_looked_for(self):
        self.write([fusion_read_a("a%d" % i) for i in range(8)])
        self.cat["fusions"]["excluded"] = ["GENEA:2|GENEB:2"]
        e = self.found()["categories"]["fus_test"]
        self.assertEqual((e["status"], e["fragments"]), ("none", 0))

    def test_the_best_junction_of_a_category_is_reported_and_all_are_kept_on_request(self):
        # GENEA exon 1 > GENEB exon 3 as well, with fewer fragments
        extra = [read("e%d" % i, 0, 5000140 - 60 + 1, "60M40S", FA[80:140] + FB[280:320], PAIRED) for i in range(3)]
        self.write([fusion_read_a("a%d" % i) for i in range(6)] + extra)
        f = self.found(keep_candidates=True)
        self.assertEqual(f["categories"]["fus_test"]["pair"], "GENEA:2|GENEB:2")
        self.assertEqual(f["pairs"]["GENEA:2|GENEB:2"], 6)
        self.assertEqual(f["pairs"]["GENEA:1|GENEB:3"], 3)

    def test_a_grch37_bam_is_not_scanned_and_says_why(self):
        self.write([fusion_read_a("a%d" % i) for i in range(8)], header=HEADER19, refs=REFS19)
        ev = self.evidence(sources=("fusion",))
        self.assertNotIn("fusions", ev)
        self.assertTrue(any("fusion-junction scan was not run" in n for n in ev["notes"]))

    def test_a_bam_with_almost_no_soft_clipped_reads_says_a_junction_could_not_have_been_seen(self):
        self.write([fusion_read_a("a%d" % i) for i in range(8)])
        ev = self.evidence(sources=("fusion",))
        self.assertTrue(any("Almost no soft-clipped reads were found in the fusion genes (8)" in n for n in ev["notes"]), ev["notes"])
        self.assertEqual(ev["fusions"]["categories"]["fus_test"]["status"], "positive")        # a note only: the finding itself is as it was
        self.write([fusion_read_a("a%d" % i) for i in range(R.MIN_CLIPPED_READS + 5)])
        ev = self.evidence(sources=("fusion",))
        self.assertFalse(any("soft-clipped reads" in n for n in ev["notes"]), ev["notes"])

    def test_the_scan_needs_only_the_fusion_source(self):
        self.write([fusion_read_a("a%d" % i) for i in range(8)])
        ev = self.evidence(sources=("fusion",))
        self.assertEqual(ev["categories"], {})
        self.assertIn("fusions", ev)


class FusionVerifyTests(FusionTests):
    """The same reads with the whole-read check on: a read counts only when all of it agrees with the junction transcript (at most 2 different bases)."""

    def setUp(self):
        super().setUp()
        self.cat["rule"]["fusion"]["max_mismatches"] = 2

    def test_a_read_that_shares_only_a_few_bases_with_the_junction_is_not_counted(self):
        # 12 bases of the partner exon (enough for a shifted k-mer) and then bases of no gene
        self.write([read("p%d" % i, 0, 5000381, "60M40S", FA[220:280] + FB[140:152] + dna(28, 40 + i)) for i in range(6)])
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 0)
        del self.cat["rule"]["fusion"]["max_mismatches"]                         # without the check the k-mer alone counts them
        self.cat.pop("_fusion_index", None)
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 6)

    def test_sequencing_errors_are_tolerated_up_to_the_limit(self):
        def with_errors(i, n):
            s = list(FA[220:280] + FB[140:180])
            for k in range(n):                                                    # errors in the clipped bases, clear of the junction k-mers
                s[75 + 5 * k] = "A" if s[75 + 5 * k] != "A" else "C"
            return read("e%d" % i, 0, 5000381, "60M40S", "".join(s))
        self.write([with_errors(i, 2) for i in range(5)])
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 5)
        self.write([with_errors(i, 3) for i in range(5)])
        self.assertEqual(self.found()["categories"]["fus_test"]["fragments"], 0)


class FusionCombineTests(unittest.TestCase):
    RATE = {"lr_found": 300.0}
    FOUND = {"status": "positive", "source": "fusion", "fragments": 12, "starts": 9, "pair": "PML:3|RARA:3", "site": "PML exon 3 to RARA exon 3"}
    NONE = {"status": "none", "source": "fusion", "fragments": 0, "starts": 0, "pair": None, "site": None}
    META = {"t15_17": {"threshold": 0.45, "urgent": True}, "inv16": {"threshold": 0.5, "urgent": False}, "complex_or_del7": {"threshold": 0.2, "urgent": False, "ceiling": "possible"}}

    def result(self):
        return {"available": True, "predictions": [
            {"fusion": "complex_or_del7", "calibrated_probability": 0.3, "call": "absent", "urgent_apl_screen": False},
            {"fusion": "inv16", "calibrated_probability": 0.02, "call": "absent", "urgent_apl_screen": False},
            {"fusion": "t15_17", "calibrated_probability": 0.10, "call": "absent", "urgent_apl_screen": False}],
            "called_fusions": [], "suspected_apl": False}

    def test_a_finding_raises_the_odds_and_is_capped_where_the_ceiling_is(self):
        p, llr = R.combine_fusion(0.02, self.FOUND, self.RATE)
        self.assertAlmostEqual(llr, math.log(300.0))
        self.assertAlmostEqual(p, 1 / (1 + math.exp(-(math.log(0.02 / 0.98) + math.log(300.0)))), places=6)
        self.assertEqual(R.combine_fusion(0.6, self.FOUND, self.RATE)[0], R.MAX_PROBABILITY)
        self.assertEqual(R.combine_fusion(0.97, self.FOUND, self.RATE)[0], 0.97)           # a likelihood already above the ceiling is left where it was

    def test_no_junction_reads_change_nothing_and_a_ratio_below_one_is_read_as_one(self):
        self.assertEqual(R.combine_fusion(0.4, self.NONE, self.RATE), (0.4, 0.0))
        self.assertEqual(R.combine_fusion(0.4, self.FOUND, {"lr_found": 0.2}), (0.4, 0.0))
        self.assertEqual(R.combine_fusion(None, self.FOUND, self.RATE), (None, 0.0))        # no signature likelihood: the reads do not create one
        self.assertEqual(R.combine_fusion(0.4, None, self.RATE), (0.4, 0.0))

    def test_apl_junction_reads_make_the_urgent_screen_flag_and_the_summary_follow(self):
        res = self.result()
        ev = {"fusions": {"scanned": True, "clipped_reads": 9000, "categories": {"t15_17": self.FOUND, "inv16": self.NONE}}}
        out = R.apply_to_fusions(res, ev, self.META, {"fusions": {"categories": {"t15_17": self.RATE, "inv16": self.RATE}}})
        apl = [r for r in res["predictions"] if r["fusion"] == "t15_17"][0]
        self.assertEqual(apl["call"], "present")
        self.assertTrue(apl["urgent_apl_screen"])
        self.assertEqual(apl["expression_call"], "absent")
        self.assertEqual(apl["expression_probability"], 0.10)
        self.assertGreater(apl["calibrated_probability"], 0.9)
        self.assertEqual(apl["read_evidence"]["sentence"], "12 RNA reads join PML exon 3 to RARA exon 3")
        self.assertEqual(apl["calibration_scope"], "expression+reads")
        self.assertEqual(res["called_fusions"], ["t15_17"])
        self.assertTrue(res["suspected_apl"])
        self.assertEqual(res["predictions"][0]["fusion"], "t15_17")                          # most likely first
        inv = [r for r in res["predictions"] if r["fusion"] == "inv16"][0]
        self.assertEqual(inv["calibrated_probability"], 0.02)
        self.assertNotIn("read_evidence", inv)
        self.assertEqual((out["scanned"], out["found"], out["probabilities_changed"]), (True, ["t15_17"], 1))

    def test_a_signature_with_a_word_ceiling_is_never_called_by_reads(self):
        res = self.result()
        ev = {"fusions": {"scanned": True, "categories": {"complex_or_del7": self.FOUND}}}
        R.apply_to_fusions(res, ev, self.META, {"fusions": {"categories": {"complex_or_del7": self.RATE}}})
        r = [r for r in res["predictions"] if r["fusion"] == "complex_or_del7"][0]
        self.assertEqual(r["call"], "absent")

    def test_a_malformed_entry_part_way_leaves_every_record_as_it_was(self):
        res = self.result()
        before = json.dumps(res)
        bad = {"source": "fusion", "fragments": 7}                                            # no status
        ev = {"fusions": {"scanned": True, "categories": {"complex_or_del7": self.FOUND, "inv16": bad, "t15_17": self.FOUND}}}
        rates = {"fusions": {"categories": {"complex_or_del7": self.RATE, "inv16": self.RATE, "t15_17": self.RATE}}}
        with self.assertRaises(KeyError):
            R.apply_to_fusions(res, ev, self.META, rates)
        self.assertEqual(json.dumps(res), before)                                              # the first record was not changed before the second failed
        ev["fusions"]["categories"]["inv16"] = self.NONE                                       # the same reads with a readable entry are applied
        self.assertEqual(R.apply_to_fusions(res, ev, self.META, rates)["probabilities_changed"], 2)

    def test_nothing_happens_without_a_scan_or_without_rates(self):
        res = self.result()
        before = json.dumps(res)
        self.assertEqual(R.apply_to_fusions(res, {"fusions": {"scanned": False}}, self.META, {"fusions": {"categories": {}}})["scanned"], False)
        self.assertEqual(R.apply_to_fusions(res, {}, self.META, {"fusions": {"categories": {}}})["scanned"], False)
        R.apply_to_fusions(res, {"fusions": {"scanned": True, "categories": {"t15_17": self.FOUND}}}, self.META, {"fusions": {"categories": {}}})
        self.assertEqual(json.dumps(res), before)
        self.assertEqual(R.apply_to_fusions({"available": False}, {"fusions": {"scanned": True}}, self.META, {})["scanned"], False)

    def test_the_mutation_tables_kmt2a_fusion_row_is_judged_by_the_same_reads(self):
        preds = [{"mutation": "KMT2A_fusion", "calibrated_probability": 0.05, "call": "absent", "confidence": "ok"},
                 {"mutation": "NPM1_exon12_frameshift", "calibrated_probability": 0.3, "call": "absent", "confidence": "ok"}]
        found = {"status": "positive", "source": "fusion", "fragments": 31, "starts": 20, "pair": "KMT2A:9|MLLT3:6", "site": "KMT2A exon 9 to MLLT3 exon 6"}
        ev = {"profile": {"validated": True}, "categories": {}, "fusions": {"scanned": True, "categories": {"kmt2a": found}}}
        out = R.apply_to_predictions(preds, ev, {"categories": {}, "fusions": {"categories": {"kmt2a": self.RATE}}})
        k = preds[0]
        self.assertEqual((k["call"], k["expression_call"], k["expression_probability"]), ("present", "absent", 0.05))
        self.assertGreater(k["calibrated_probability"], 0.7)
        self.assertEqual(k["read_evidence"]["source"], "fusion")
        self.assertEqual(k["read_evidence"]["support"], "strong")
        self.assertIn("31 RNA reads join KMT2A exon 9 to MLLT3 exon 6", k["calibration_basis"])
        self.assertEqual(preds[1]["calibrated_probability"], 0.3)
        self.assertEqual((out["categories_with_reads"], out["probabilities_changed"]), (1, 1))
        ev["fusions"]["scanned"] = False                                                     # no scan: the row stays as expression alone
        preds[0].pop("read_evidence")
        preds[0]["calibrated_probability"] = 0.05
        self.assertEqual(R.apply_to_predictions(preds, ev, {"categories": {}, "fusions": {"categories": {"kmt2a": self.RATE}}})["categories_with_reads"], 0)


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


class MissenseTests(_Base):
    """The scan of missense and in-frame changes in the coding sequence of a loss-of-function gene (a second finding of the category)."""
    KINDS = ["missense", "inframe_ins", "inframe_del", "stop_lost"]

    def setUp(self):
        super(MissenseTests, self).setUp()
        self.cat["denovo"]["missense"] = {"categories": {"TEST_GENE": {"gene": "TESTG", "kinds": list(self.KINDS)}}}

    def reads(self, idx=4, base="A", alt=30, wt=70, flags=None):
        # codon 2 is GCT (Ala) at index 3-5: its middle base C > A makes GAT (Asp), position 4000104; codon 10 is CAA: C > T at index 27 makes TAA
        s = (CDS1 + "A" * 100)[:100]
        seq = list(s)
        seq[idx] = base
        both = flags or (PAIRED, PAIRED_REV)
        return ([read("a%d" % i, 4, 4000100, "100M", "".join(seq), both[i % len(both)]) for i in range(alt)]
                + [read("w%d" % i, 4, 4000100, "100M", s, PAIRED if i % 2 else PAIRED_REV) for i in range(wt)])

    def scan(self, **kw):
        ev = self.evidence(sources=("denovo",), **kw)
        return ev, ev["missense"]["categories"]["TEST_GENE"]

    def reset_sets(self):
        for k in ("exclude_set", "blacklist_set", "hot_set"):
            self.cat["denovo"].pop(k, None)

    def test_a_missense_change_is_a_finding_of_its_own_and_the_truncating_call_is_left_alone(self):
        self.write(self.reads())
        ev, m = self.scan()
        self.assertEqual((m["status"], m["alt_reads"], m["depth"], m["kind"]), ("positive", 30, 100, "missense"))
        self.assertIn("A2D", m["site"])
        self.assertAlmostEqual(m["vaf"], 0.3, places=3)
        self.assertEqual(ev["categories"]["TEST_GENE"]["status"], "negative")          # a missense change is not a truncating variant
        self.assertTrue(ev["missense"]["scanned"])

    def test_a_synonymous_change_is_not_a_missense_finding(self):
        self.write(self.reads(idx=5, base="C"))                                          # GCT > GCC, still Ala
        self.assertEqual(self.scan()[1]["status"], "negative")

    def test_a_nonsense_change_is_a_truncating_finding_and_not_a_missense_one(self):
        self.write(self.reads(idx=27, base="T"))
        ev, m = self.scan()
        self.assertEqual(m["status"], "negative")
        self.assertEqual(ev["categories"]["TEST_GENE"]["status"], "positive")

    def test_an_in_frame_deletion_counts_for_the_scan_and_a_frameshift_for_the_truncating_call(self):
        wt = [read("w%d" % i, 4, 4000100, "100M", (CDS1 + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(75)]
        three = [read("a%d" % i, 4, 4000100, "30M3D70M", (CDS1[:30] + CDS1[33:103] + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(25)]
        self.write(three + wt)
        ev, m = self.scan()
        self.assertEqual((m["status"], m["alt_reads"], m["kind"]), ("positive", 25, "inframe_del"))
        self.assertIn("deletion of 3 bases", m["site"])
        self.assertEqual(ev["categories"]["TEST_GENE"]["status"], "negative")
        two = [read("a%d" % i, 4, 4000100, "30M2D70M", (CDS1[:30] + CDS1[32:102] + "A" * 100)[:100], PAIRED if i % 2 else PAIRED_REV) for i in range(25)]
        self.write(two + wt)
        ev, m = self.scan()
        self.assertEqual(m["status"], "negative")
        self.assertEqual(ev["categories"]["TEST_GENE"]["status"], "positive")

    def test_a_change_on_one_strand_only_is_not_a_finding(self):
        self.write(self.reads(flags=(PAIRED,)))
        self.assertEqual(self.scan()[1]["status"], "negative")

    def test_the_population_list_and_the_cohort_list_remove_a_candidate_and_a_hotspot_position_is_not_exempt(self):
        self.write(self.reads())
        self.cat["denovo"]["exclude"] = ["snv:chr5:4000104:C>A"]
        self.reset_sets()
        self.assertEqual(self.scan()[1]["status"], "negative")
        self.cat["denovo"]["exclude"] = []
        self.cat["denovo"]["blacklist"] = ["snv:chr5:4000104:C>A"]
        self.reset_sets()
        self.assertEqual(self.scan()[1]["status"], "negative")
        self.cat["denovo"]["hot_positions"] = ["chr5:4000104"]          # a hotspot is a category of its own: the cohort list still removes it here
        self.reset_sets()
        self.assertEqual(self.scan()[1]["status"], "negative")

    def test_a_category_can_leave_out_a_codon_or_be_limited_to_a_range_or_to_some_kinds(self):
        self.write(self.reads())
        spec = self.cat["denovo"]["missense"]["categories"]["TEST_GENE"]
        spec["exclude_codons"] = [2]
        self.assertEqual(self.scan()[1]["status"], "negative")
        spec.pop("exclude_codons")
        spec["codons"] = [3, 10]
        self.assertEqual(self.scan()[1]["status"], "negative")
        spec["codons"] = [1, 3]
        self.assertEqual(self.scan()[1]["status"], "positive")
        spec.pop("codons")
        spec["kinds"] = ["inframe_ins", "inframe_del", "stop_lost"]
        self.assertEqual(self.scan()[1]["status"], "negative")

    def test_thin_coverage_is_low_coverage_for_the_scan_too(self):
        self.write(self.reads(alt=2, wt=3))
        self.assertEqual(self.scan()[1]["status"], "low_coverage")

    def test_a_gene_the_catalogue_has_no_scan_for_gets_no_missense_block(self):
        self.write(self.reads())
        self.cat["denovo"].pop("missense")
        self.assertNotIn("missense", self.evidence(sources=("denovo",)))

    def test_candidates_keep_their_kind_and_the_scan_can_be_recomputed_from_them(self):
        self.write(self.reads())
        ev, live = self.scan(keep_candidates=True)
        cands = ev["denovo_candidates"]["TESTG"]["candidates"]
        self.assertEqual(len(cands), 1)
        self.assertEqual(cands[0][3:], ["snv:chr5:4000104:C>A", "chr5:4000104 C>A missense A2D", "missense", "A2D"])
        found = {g: ([tuple(c) for c in d["candidates"]], d["mean_depth"]) for g, d in ev["denovo_candidates"].items()}
        self.assertEqual(R._missense_calls(found, self.cat)["TEST_GENE"], live)
        self.assertEqual(R._denovo_calls(found, self.cat)["TEST_GENE"]["status"], "negative")     # the truncating call ignores it

    def test_a_candidate_of_an_older_file_is_a_truncating_one_and_never_a_missense_one(self):
        old = {"TESTG": ([(30, 0.3, 100, "snv:chr5:4000127:C>T", "chr5:4000127 C>T nonsense Q10*")], 100.0)}
        R._prepare(self.cat)
        self.assertEqual(R._denovo_calls(old, self.cat)["TEST_GENE"]["status"], "positive")
        self.assertEqual(R._missense_calls(old, self.cat)["TEST_GENE"]["status"], "negative")

    def test_the_amino_acid_position_is_read_from_the_change(self):
        self.assertEqual([R._aa_position(a) for a in ("R882H", "A2D", "Q10*", "", None, "X")], [882, 2, 10, None, None, None])

    def test_each_scan_entry_says_in_words_what_the_scan_searched(self):
        self.write(self.reads())
        spec = self.cat["denovo"]["missense"]["categories"]["TEST_GENE"]
        self.assertEqual(self.scan()[1]["scope"], "missense or in-frame change")
        spec["codons"] = [1, 3]
        self.assertEqual(self.scan()[1]["scope"], "missense change in codons 1 to 3")                          # a codon limit leaves out the changes that have no amino-acid position
        spec.pop("codons")
        spec["exclude_codons"] = [882]
        self.assertEqual(self.scan()[1]["scope"], "missense or in-frame change outside codon 882")
        spec.pop("exclude_codons")
        spec["kinds"] = ["inframe_ins", "inframe_del", "stop_lost"]
        ev, m = self.scan()
        self.assertEqual((m["status"], m["scope"]), ("negative", "in-frame or stop-lost change"))           # a negative entry carries it too

    def test_the_words_of_the_scope_follow_the_kinds_and_the_codon_limits_of_the_category(self):
        words = R._scope_words
        default = ["missense", "inframe_ins", "inframe_del", "stop_lost"]
        self.assertEqual(words({}), "missense or in-frame change")
        self.assertEqual(words({"kinds": default}), "missense or in-frame change")
        self.assertEqual(words({"kinds": ["missense"], "codons": [94, 312]}), "missense change in codons 94 to 312")
        self.assertEqual(words({"kinds": default, "codons": [94, 312]}), "missense change in codons 94 to 312")             # the limit leaves the changes without a position out
        self.assertEqual(words({"kinds": ["missense"]}), "missense change")
        self.assertEqual(words({"kinds": default, "exclude_codons": [882]}), "missense or in-frame change outside codon 882")
        self.assertEqual(words({"kinds": default, "exclude_codons": [882, 883]}), "missense or in-frame change outside codons 882, 883")
        self.assertEqual(words({"kinds": ["inframe_ins", "inframe_del", "stop_lost"]}), "in-frame or stop-lost change")


class MissenseCombineTests(unittest.TestCase):
    LR = {"N": 0.2, "Tw": 5.0, "Ts": 30.0, "M": 12.0, "TwM": 40.0, "TsM": 300.0}
    RATE = {"lr_positive_strong": 20.0, "lr_positive_weak": 4.0, "lr_negative": 0.5, "strong_min_alt_reads": 10, "strong_min_vaf": 0.15,
            "missense": {"lr": LR, "ceiling": 0.49}}
    STRONG = {"status": "positive", "alt_reads": 30, "vaf": 0.3}
    WEAK = {"status": "positive", "alt_reads": 4, "vaf": 0.06}
    NEG = {"status": "negative", "source": "denovo", "gene_depth": 200.0}
    M_POS = {"status": "positive", "alt_reads": 12, "depth": 60, "vaf": 0.2, "site": "chr1:5 A>C missense A2D", "kind": "missense"}
    M_NEG = {"status": "negative"}

    def odds(self, p0, ratio):
        return (p0 / (1 - p0) * ratio) / (1 + p0 / (1 - p0) * ratio)

    def test_the_six_states(self):
        s = lambda t, m: R.missense_state(t, self.RATE, m)
        self.assertEqual([s(self.NEG, self.M_NEG), s(self.WEAK, self.M_NEG), s(self.STRONG, self.M_NEG), s(self.NEG, self.M_POS), s(self.WEAK, self.M_POS), s(self.STRONG, self.M_POS)],
                         list(R.MISSENSE_STATES))

    def test_a_category_without_scan_ratios_or_evidence_or_coverage_has_no_state(self):
        plain = {k: v for k, v in self.RATE.items() if k != "missense"}
        self.assertIsNone(R.missense_state(self.NEG, plain, self.M_POS))
        self.assertIsNone(R.missense_state(self.NEG, self.RATE, None))
        self.assertIsNone(R.missense_state({"status": "low_coverage"}, self.RATE, self.M_NEG))
        self.assertIsNone(R.missense_state(self.NEG, self.RATE, {"status": "low_coverage"}))

    def test_each_state_multiplies_the_odds_by_its_own_ratio(self):
        for t, m, st in ((self.WEAK, self.M_NEG, "Tw"), (self.STRONG, self.M_NEG, "Ts"), (self.WEAK, self.M_POS, "TwM")):
            p, llr = R.combine_probability(0.02, t, self.RATE, True, m)
            self.assertAlmostEqual(p, min(self.odds(0.02, self.LR[st]), R.MAX_PROBABILITY), places=6, msg=st)
            self.assertAlmostEqual(llr, math.log(self.LR[st]), places=9)

    def test_a_missense_change_alone_is_shown_as_at_most_possible_but_never_pulls_down_what_expression_gave(self):
        p, llr = R.combine_probability(0.05, self.NEG, self.RATE, True, self.M_POS)
        self.assertAlmostEqual(p, self.odds(0.05, 12.0), places=6)                    # 0.387: below the ceiling, so the ratio acts as it is
        self.assertGreater(llr, 0)
        p, _ = R.combine_probability(0.20, self.NEG, self.RATE, True, self.M_POS)
        self.assertEqual(p, 0.49)                                                       # the ratio would give 0.75: the ceiling holds it under "likely"
        self.assertLess(p, R.LIKELY_AT)
        p, _ = R.combine_probability(0.60, self.NEG, self.RATE, True, self.M_POS)
        self.assertEqual(p, 0.60)                                                       # expression alone already said likely: not lowered, not raised
        p, _ = R.combine_probability(0.20, self.STRONG, self.RATE, True, self.M_POS)
        self.assertEqual(p, R.MAX_PROBABILITY)                                          # with a truncating finding too the usual ceiling applies

    def test_no_finding_lowers_a_likelihood_on_the_validated_profile_only(self):
        p, llr = R.combine_probability(0.30, self.NEG, self.RATE, True, self.M_NEG)
        self.assertAlmostEqual(p, self.odds(0.30, 0.2), places=6)
        self.assertLess(llr, 0)
        self.assertEqual(R.combine_probability(0.30, self.NEG, self.RATE, False, self.M_NEG), (0.30, 0.0))
        p, _ = R.combine_probability(0.30, self.NEG, self.RATE, False, self.M_POS)      # a finding counts on any profile
        self.assertGreater(p, 0.30)

    def test_without_scan_evidence_the_old_three_state_rule_applies(self):
        p, _ = R.combine_probability(0.10, self.STRONG, self.RATE, True)
        self.assertAlmostEqual(p, self.odds(0.10, 20.0), places=6)
        p, _ = R.combine_probability(0.30, self.NEG, self.RATE, True)
        self.assertAlmostEqual(p, self.odds(0.30, 0.5), places=6)
        self.assertEqual(R.combine_probability(None, self.NEG, self.RATE, True, self.M_POS), (None, 0.0))      # the scan refines a rating, it does not create one

    def evidence(self, truncating, missense):
        return {"profile": {"validated": True}, "categories": {"G": truncating}, "missense": {"scanned": True, "categories": {"G": missense}}}

    def test_a_missense_finding_is_recorded_with_its_state_and_the_row_stays_below_likely(self):
        preds = [{"mutation": "G", "calibrated_probability": 0.20, "confidence": "ok", "call": "absent"}]
        info = R.apply_to_predictions(preds, self.evidence(self.NEG, self.M_POS), {"categories": {"G": self.RATE}})
        r, e = preds[0], preds[0]["read_evidence"]
        self.assertEqual((r["calibrated_probability"], r["call"], r["expression_probability"]), (0.49, "absent", 0.20))
        self.assertEqual((e["state"], e["status"], e["support"]), ("M", "positive", "missense"))
        self.assertEqual(e["missense"], {"alt_reads": 12, "depth": 60, "vaf": 0.2, "site": "chr1:5 A>C missense A2D", "kind": "missense"})
        self.assertEqual(e["sentence"], "12 of 60 RNA reads show a missense change (chr1:5 A>C missense A2D, 20.0%)")
        self.assertEqual(info["probabilities_changed"], 1)
        self.assertEqual(info["missense"], {"scanned": True, "found": ["G"], "ceiling": 0.49})       # the report says the scan ran, where it found something, and its ceiling

    def test_the_summary_mentions_the_scan_only_when_it_ran_and_the_rates_have_ratios_for_it(self):
        preds = lambda: [{"mutation": "G", "calibrated_probability": 0.20, "confidence": "ok", "call": "absent"}]
        plain = {k: v for k, v in self.RATE.items() if k != "missense"}
        self.assertNotIn("missense", R.apply_to_predictions(preds(), self.evidence(self.NEG, self.M_NEG), {"categories": {"G": plain}}))        # rates made before the scan
        no_scan = {"profile": {"validated": True}, "categories": {"G": self.NEG}}
        self.assertNotIn("missense", R.apply_to_predictions(preds(), no_scan, {"categories": {"G": self.RATE}}))                              # evidence made before the scan
        info = R.apply_to_predictions(preds(), self.evidence(self.NEG, self.M_NEG), {"categories": {"G": self.RATE}})
        self.assertEqual(info["missense"], {"scanned": True, "found": [], "ceiling": 0.49})

    def test_the_summary_reports_the_lowest_ceiling_of_the_categories_with_the_scan(self):
        evidence = {"profile": {"validated": True}, "categories": {"G": self.NEG, "H": self.NEG}, "missense": {"scanned": True, "categories": {"G": self.M_NEG, "H": self.M_NEG}}}
        rates = {"categories": {"G": self.RATE, "H": dict(self.RATE, missense={"lr": self.LR, "ceiling": 0.30})}}
        preds = [{"mutation": m, "calibrated_probability": 0.20, "confidence": "ok", "call": "absent"} for m in ("G", "H")]
        self.assertEqual(R.apply_to_predictions(preds, evidence, rates)["missense"]["ceiling"], 0.30)

    def test_both_findings_are_described_and_can_make_the_row_likely(self):
        preds = [{"mutation": "G", "calibrated_probability": 0.20, "confidence": "ok", "call": "absent"}]
        trunc = {"source": "denovo", "status": "positive", "alt_reads": 30, "depth": 100, "vaf": 0.3, "site": "chr1:9 C>T nonsense Q2*", "gene_depth": 200.0}
        R.apply_to_predictions(preds, self.evidence(trunc, self.M_POS), {"categories": {"G": self.RATE}})
        r, e = preds[0], preds[0]["read_evidence"]
        self.assertEqual((e["state"], e["support"], r["call"], r["calibrated_probability"]), ("TsM", "strong", "present", 0.95))
        self.assertTrue(e["sentence"].startswith("30 of 100 RNA reads show the change (chr1:9 C>T nonsense Q2*, 30.0%); 12 of 60 RNA reads show a missense change"))

    def test_no_finding_in_a_scanned_gene_says_so_and_thin_coverage_changes_nothing(self):
        preds = [{"mutation": "G", "calibrated_probability": 0.30, "confidence": "ok", "call": "present"}]
        R.apply_to_predictions(preds, self.evidence(self.NEG, self.M_NEG), {"categories": {"G": self.RATE}})
        self.assertEqual(preds[0]["read_evidence"]["sentence"],
                         "RNA reads cover the gene (200 reads per base on average) and show no nonsense, frameshift, splice-site, missense or in-frame change")
        self.assertLess(preds[0]["calibrated_probability"], 0.30)
        thin = [{"mutation": "G", "calibrated_probability": 0.30, "confidence": "ok", "call": "present"}]
        R.apply_to_predictions(thin, self.evidence({"source": "denovo", "status": "low_coverage", "gene_depth": 8.0}, {"status": "low_coverage"}), {"categories": {"G": self.RATE}})
        self.assertEqual(thin[0]["calibrated_probability"], 0.30)
        self.assertNotIn("state", thin[0]["read_evidence"])

    def test_a_hotspot_category_with_the_scan_says_what_the_scan_searched(self):
        hot = {"source": "hotspot", "status": "negative", "depth": 90}
        self.assertIn("none of them shows the change; the scan of the coding sequence also shows no missense or in-frame change", R.describe(hot, self.M_NEG))
        dbd = dict(self.M_NEG, scope="missense change in codons 94 to 312")
        self.assertTrue(R.describe(hot, dbd).endswith("the scan of the coding sequence also shows no missense change in codons 94 to 312"))
        self.assertNotIn("scan of the coding sequence", R.describe(hot))

    def test_the_sentence_for_no_finding_in_a_gene_names_only_what_its_scan_looked_for(self):
        gene = {"source": "denovo", "status": "negative", "gene_depth": 200.0}
        lof = R.describe(gene, {"status": "negative", "scope": "in-frame or stop-lost change"})               # TP53's truncating category: a missense change counts elsewhere
        self.assertTrue(lof.endswith("show no nonsense, frameshift, splice-site, in-frame or stop-lost change"))
        self.assertNotIn("missense", lof)
        dn = R.describe(gene, {"status": "negative", "scope": "missense or in-frame change outside codon 882"})
        self.assertTrue(dn.endswith("show no nonsense, frameshift, splice-site, missense or in-frame change outside codon 882"))

    SITES_T = "chr1:100 C>T nonsense Q10*"

    def test_two_findings_at_one_place_are_one_change(self):
        same = R.same_event
        self.assertTrue(same("chr17:7673773 G>A", "chr17:7673773 G>A missense R282C"))                        # a hotspot the hotspot counter and the scan both report
        self.assertTrue(same("chr1:100 C>T nonsense Q10*", "chr1:103 insertion of 3 bases (in frame insertion)"))    # within one codon
        self.assertTrue(same("chr1:100 deletion of 2 bases (frameshift)", "chr1:97 C>A missense A2D"))
        self.assertFalse(same("chr1:100 C>T nonsense Q10*", "chr1:104 C>A missense A2D"))                    # 4 bases away: another change
        self.assertFalse(same("chr1:100 C>T", "chr2:100 C>T"))                                                 # another chromosome
        self.assertTrue(same("chrX:40063785 C>T", "chrX:40063787 C>A missense A2D"))                          # BCOR, BCORL1, PHF6, STAG2 and ZRSR2 sit on chromosome X
        self.assertFalse(same("chrX:40063785 C>T", "chrY:40063785 C>T"))
        self.assertTrue(same("chrM:100 C>T", "chrM:101 C>A"))
        for none in (None, "", "the site"):
            self.assertFalse(same(none, "chr1:100 C>T"))
            self.assertFalse(same("chr1:100 C>T", none))

    def test_one_change_seen_twice_leaves_the_state_at_tw_or_ts_and_two_changes_make_a_pair(self):
        strong, weak = dict(self.STRONG, site=self.SITES_T), dict(self.WEAK, site=self.SITES_T)
        near = dict(self.M_POS, site="chr1:101 C>A missense A2D")
        far = dict(self.M_POS, site="chr1:400 C>A missense A9D")
        s = lambda t, m: R.missense_state(t, self.RATE, m)
        self.assertEqual((s(strong, near), s(weak, near), s(strong, far), s(weak, far)), ("Ts", "Tw", "TsM", "TwM"))
        self.assertEqual(s(self.NEG, near), "M")                                                              # no finding of its own to be the same as
        one = R.combine_probability(0.02, strong, self.RATE, True, near)
        self.assertEqual(one, R.combine_probability(0.02, strong, self.RATE, True, self.M_NEG))                # worth what the truncating finding alone is worth
        self.assertLess(one[1], R.combine_probability(0.02, strong, self.RATE, True, far)[1])

    def test_a_change_seen_twice_is_said_once_and_is_not_counted_as_a_scan_finding(self):
        trunc = {"source": "denovo", "status": "positive", "alt_reads": 30, "depth": 100, "vaf": 0.3, "site": self.SITES_T, "gene_depth": 200.0}
        preds = [{"mutation": "G", "calibrated_probability": 0.02, "confidence": "ok", "call": "absent"}]
        info = R.apply_to_predictions(preds, self.evidence(trunc, dict(self.M_POS, site="chr1:101 C>A missense A2D")), {"categories": {"G": self.RATE}})
        e = preds[0]["read_evidence"]
        self.assertEqual((e["state"], e["support"]), ("Ts", "strong"))
        self.assertNotIn("missense", e)
        self.assertEqual(e["sentence"], "30 of 100 RNA reads show the change (chr1:100 C>T nonsense Q10*, 30.0%)")
        self.assertEqual(info["missense"]["found"], [])
        preds = [{"mutation": "G", "calibrated_probability": 0.02, "confidence": "ok", "call": "absent"}]
        info = R.apply_to_predictions(preds, self.evidence(trunc, dict(self.M_POS, site="chr1:400 C>A missense A9D")), {"categories": {"G": self.RATE}})
        e = preds[0]["read_evidence"]
        self.assertEqual(e["state"], "TsM")
        self.assertEqual(e["missense"]["site"], "chr1:400 C>A missense A9D")
        self.assertIn("; 12 of 60 RNA reads show a missense change (chr1:400 C>A missense A9D", e["sentence"])
        self.assertEqual(info["missense"]["found"], ["G"])

    def test_a_negative_entry_beside_a_scan_finding_does_not_hide_the_finding(self):
        neg = {"source": "hotspot", "status": "negative", "depth": 90, "site": "chr1:5 A>C"}                  # the best site the counter looked at, with no read that shows the change
        sentence = R.describe(neg, self.M_POS)                                                                  # the scan's finding is at the same place: it is the only finding there is
        self.assertTrue(sentence.startswith("12 of 60 RNA reads show a missense change"), sentence)
        pos = dict(neg, status="positive", alt_reads=30, vaf=0.3, depth=100, site="chr1:5 A>C")                # when the category's own finding is there, it is said once
        self.assertEqual(R.describe(pos, self.M_POS), "30 of 100 RNA reads show the change (chr1:5 A>C, 30.0%)")

    def test_a_raise_of_a_hair_is_a_change_and_no_raise_is_not(self):
        self.assertEqual(R._moved(0.5005, 0.5, 0.01), (0.5005, 0.01))
        self.assertEqual(R._moved(0.5, 0.5, 0.01), (0.5, 0.0))
        self.assertEqual(R._moved(0.6, 0.5, 0.0), (0.6, 0.0))
        self.assertEqual(R._moved(0.4, 0.5, -0.3), (0.4, -0.3))                                                  # a lowering (no finding) is reported as it is

    def test_a_ceiling_that_leaves_the_likelihood_where_it_was_says_the_reads_changed_nothing(self):
        self.assertEqual(R.combine_probability(0.60, self.NEG, self.RATE, True, self.M_POS), (0.60, 0.0))     # expression alone is already above the ceiling of a missense change alone
        p, llr = R.combine_probability(0.30, self.NEG, self.RATE, True, self.M_POS)
        self.assertEqual(p, 0.49)
        self.assertGreater(llr, 0)                                                                            # raised to the ceiling: a change
        self.assertEqual(R.combine_probability(0.97, self.STRONG, self.RATE, True), (0.97, 0.0))               # above the 95% ceiling of any finding
        preds = [{"mutation": "G", "calibrated_probability": 0.60, "confidence": "ok", "call": "present"}]
        info = R.apply_to_predictions(preds, self.evidence(self.NEG, self.M_POS), {"categories": {"G": self.RATE}})
        self.assertEqual(preds[0]["read_evidence"]["log_likelihood_ratio"], 0.0)                               # the report says the reads did not change it
        self.assertNotIn("expression_probability", preds[0])
        self.assertEqual(preds[0]["calibrated_probability"], 0.60)
        self.assertEqual(info["probabilities_changed"], 0)


def abstained_record(cat, cv=0.334):
    """The record of a category the expression model cannot rate, as the pipeline has it when the reads are folded in: the shape `BulkMutationPredictor.predict` gives a weak
    category (ingest_patient adds the mutation name and the source), after the real calibration step (`calibration_utils.calibrate_predictions`) has run on it."""
    from amlmm import calibration_utils
    rec = {"probability": 0.31, "cohort_percentile": 0.31, "calibrated_probability": None, "calibration_basis": None, "call": "absent", "threshold": 0.8, "cv_auroc": cv,
           "n_pos_train": 13, "confidence": "abstain: weak (CV AUROC %.2f)" % cv, "mutation": cat, "heldout_auc": None, "supplied_truth": None,
           "source": "bulk_rna (BeatAML-trained, variant-level)"}
    calibration_utils.calibrate_predictions([rec], None, units=({}, {}))
    return rec


class ReadsAloneTests(unittest.TestCase):
    """A category the expression model cannot rate (CBL and SMC1A: cross-validated AUROC below 0.65) is rated by the patient's RNA reads alone, from the share of BeatAML
    patients who carry it and the category's own ratios, and never above its ceiling, which is under the word "likely". The records are made by the real steps."""
    LR = {"N": 0.2, "Tw": 5.0, "Ts": 30.0, "M": 12.0, "TwM": 40.0, "TsM": 300.0}
    RATE = {"lr_positive_strong": 20.0, "lr_positive_weak": 4.0, "lr_negative": 0.5, "strong_min_alt_reads": 10, "strong_min_vaf": 0.15}
    PRIOR = 0.02
    ALONE = dict(RATE, reads_only={"prior": PRIOR, "ceiling": 0.49})
    ALONE_AUROC = dict(ALONE, auroc_with_reads=0.9, reads_only=dict(ALONE["reads_only"], auroc=0.84, auroc_ci95=[0.44, 0.99], carrier_specimens=7, carrier_donors=5))
    STRONG = {"source": "denovo", "status": "positive", "alt_reads": 30, "depth": 100, "vaf": 0.3, "site": "chr11:119278000 C>T nonsense Q10*", "gene_depth": 200.0}
    WEAK = dict(STRONG, alt_reads=4, depth=60, vaf=0.07)
    NEG = {"source": "denovo", "status": "negative", "gene_depth": 200.0}
    THIN = {"source": "denovo", "status": "low_coverage", "gene_depth": 8.0}
    M_POS = {"status": "positive", "alt_reads": 12, "depth": 60, "vaf": 0.2, "site": "chr11:119280000 A>C missense A2D", "kind": "missense"}
    M_NEG = {"status": "negative"}

    def odds(self, p0, ratio):
        return (p0 / (1 - p0) * ratio) / (1 + p0 / (1 - p0) * ratio)

    def evidence(self, entry, validated=True):
        return {"profile": {"validated": validated}, "categories": {"CBL": entry}}

    def rates(self, **over):
        return {"categories": {"CBL": dict(self.ALONE, **over)}}

    def test_a_finding_raises_the_carrier_rate_to_the_categorys_own_ceiling_and_no_further_while_other_categories_keep_the_95_percent_ceiling(self):
        big = dict(self.ALONE, lr_positive_strong=5000.0)
        p, llr = R.combine_probability(self.PRIOR, self.STRONG, big, validated=True)
        self.assertEqual(p, 0.49)
        self.assertGreater(llr, 0)
        self.assertLess(R.READS_ONLY_CEILING, R.LIKELY_AT)                                              # the word "likely" starts at 50%
        plain = {k: v for k, v in big.items() if k != "reads_only"}
        self.assertEqual(R.combine_probability(self.PRIOR, self.STRONG, plain, validated=True)[0], R.MAX_PROBABILITY)
        self.assertEqual((R._limit(plain, 0.95), R._limit(big, 0.95), R._limit(big, 0.30)), (0.95, 0.49, 0.30))      # the ceiling only ever lowers a limit
        p, _ = R.combine_probability(self.PRIOR, self.WEAK, self.ALONE, validated=False)
        self.assertAlmostEqual(p, self.odds(self.PRIOR, 4.0), places=6)                                 # a weak finding is below the ceiling: its ratio acts as it is
        self.assertEqual(R.combine_probability(None, self.STRONG, self.ALONE, validated=True), (None, 0.0))      # the function rates nothing by itself: the caller gives the carrier rate

    def test_the_missense_scan_is_held_to_the_same_ceiling(self):
        scan = lambda ceiling, lr, own: dict(self.ALONE, reads_only={"prior": self.PRIOR, "ceiling": own}, missense={"lr": dict(self.LR, **lr), "ceiling": ceiling})
        low = scan(0.39, {}, 0.15)
        p, _ = R.combine_probability(self.PRIOR, self.NEG, low, True, self.M_POS)                      # a missense change alone: 0.02 times 12 would give 0.197
        self.assertEqual(p, 0.15)
        p, _ = R.combine_probability(self.PRIOR, self.STRONG, low, True, self.M_POS)                   # both findings: a category with a model reaches 95%, this one stops at its own ceiling
        self.assertEqual(p, 0.15)
        p, _ = R.combine_probability(self.PRIOR, self.NEG, scan(0.39, {"M": 100.0}, 0.49), True, self.M_POS)
        self.assertEqual(p, 0.39)                                                                       # the scan's own ceiling still holds when it is the lower of the two
        p, _ = R.combine_probability(self.PRIOR, self.NEG, low, True, self.M_NEG)
        self.assertAlmostEqual(p, self.odds(self.PRIOR, 0.2), places=6)                                 # no finding in a scanned gene lowers it: a ceiling does not touch that
        self.assertLess(p, self.PRIOR)

    def test_the_reads_alone_rate_a_category_the_model_cannot_rate_from_its_carrier_rate(self):
        preds = [abstained_record("CBL")]
        info = R.apply_to_predictions(preds, self.evidence(self.STRONG), self.rates(lr_positive_strong=5000.0))
        r = preds[0]
        self.assertEqual((r["calibrated_probability"], r["call"], r["calibration_scope"], r["expression_call"]), (0.49, "absent", "reads_only", "absent"))
        self.assertTrue(r["confidence"].startswith("abstain"))                                          # kept: the treatment, drug and survival layers skip a row that says so
        self.assertNotIn("expression_probability", r)                                                   # the expression model gave no likelihood to keep
        self.assertEqual((r["read_evidence"]["status"], r["read_evidence"]["support"]), ("positive", "strong"))
        for words in ("30 of 100 RNA reads show the change", "from the patient's RNA reads alone", "2.0% of the BeatAML patients carry it", "at most 49%"):
            self.assertIn(words, r["calibration_basis"])
        self.assertEqual(info, {"validated_profile": True, "categories_with_reads": 1, "probabilities_changed": 1, "reads_alone": {"rated": ["CBL"], "ceiling": 0.49}})

    def test_a_finding_below_the_ceiling_and_a_validated_absence_move_the_carrier_rate_as_the_ratios_say(self):
        for entry, validated, ratio, support in ((self.WEAK, False, 4.0, "weak"), (self.NEG, True, 0.5, None)):
            preds = [abstained_record("CBL")]
            info = R.apply_to_predictions(preds, self.evidence(entry, validated), self.rates())
            r = preds[0]
            self.assertAlmostEqual(r["calibrated_probability"], self.odds(self.PRIOR, ratio), places=4)
            self.assertEqual((r["calibration_scope"], r["call"]), ("reads_only", "absent"))
            self.assertEqual(r["read_evidence"].get("support"), support)
            self.assertEqual(info["reads_alone"], {"rated": ["CBL"], "ceiling": 0.49})
        self.assertLess(r["calibrated_probability"], self.PRIOR)                                        # the last was an absence: the likelihood went below the carrier rate

    def test_reads_that_say_nothing_leave_the_row_an_unrated_one(self):
        for entry, validated in ((self.THIN, True), (self.NEG, False)):                                 # too few reads; an absence on a profile that was not validated
            preds = [abstained_record("CBL")]
            before = copy.deepcopy(preds[0])
            info = R.apply_to_predictions(preds, self.evidence(entry, validated), {"categories": {"CBL": self.ALONE_AUROC}})
            r = preds[0]
            self.assertIsNone(r["calibrated_probability"])
            seen = r.pop("read_evidence")
            self.assertEqual(seen["log_likelihood_ratio"], 0.0)
            self.assertFalse({"reads_alone", "auroc_with_reads"} & set(seen))                           # no cross-validated AUROC beside a row that has no likelihood
            self.assertEqual(r, before)                                                                 # only the record of what the reads showed was added
            self.assertEqual(info, {"validated_profile": validated, "categories_with_reads": 0, "probabilities_changed": 0})      # and nothing the reads refined or rated

    def test_a_row_the_reads_rate_alone_carries_the_auroc_of_the_reads_alone_with_its_range_and_never_one_that_says_with_reads(self):
        preds = [abstained_record("CBL")]
        R.apply_to_predictions(preds, self.evidence(self.STRONG), {"categories": {"CBL": self.ALONE_AUROC}})
        seen = preds[0]["read_evidence"]
        self.assertEqual(seen["reads_alone"], {"auroc": 0.84, "ci95": [0.44, 0.99], "carrier_specimens": 7, "carrier_donors": 5})
        self.assertNotIn("auroc_with_reads", seen)                                                      # that one is expression and reads together: this row has no expression model
        rated = [{"mutation": "G", "calibrated_probability": 0.2, "confidence": "ok", "call": "absent", "source": "bulk_rna (BeatAML-trained, variant-level)"}]
        R.apply_to_predictions(rated, {"profile": {"validated": True}, "categories": {"G": self.STRONG}}, {"categories": {"G": dict(self.RATE, auroc_with_reads=0.9)}})
        self.assertEqual(rated[0]["read_evidence"]["auroc_with_reads"], 0.9)                           # a category the model rates keeps its expression-and-reads AUROC ...
        self.assertNotIn("reads_alone", rated[0]["read_evidence"])                                      # ... and has no reads-alone one
        plain = [abstained_record("CBL")]
        R.apply_to_predictions(plain, self.evidence(self.STRONG), self.rates())                         # rates written without the AUROC: the row has neither
        self.assertFalse({"reads_alone", "auroc_with_reads"} & set(plain[0]["read_evidence"]))

    def test_a_category_the_reads_could_not_rate_is_not_counted_among_those_they_gave_a_likelihood(self):
        rates = {"categories": {c: self.ALONE_AUROC for c in ("CBL", "SMC1A")}}
        preds = [abstained_record("CBL"), abstained_record("SMC1A")]
        ev = {"profile": {"validated": True}, "categories": {"CBL": self.STRONG, "SMC1A": self.THIN}}   # CBL is read well, SMC1A is covered too thinly to say
        info = R.apply_to_predictions(preds, ev, rates)
        self.assertEqual((info["categories_with_reads"], info["probabilities_changed"], info["reads_alone"]["rated"]), (1, 1, ["CBL"]))
        self.assertIsNone(preds[1]["calibrated_probability"])
        self.assertEqual(preds[1]["read_evidence"]["status"], "low_coverage")
        self.assertFalse({"reads_alone", "auroc_with_reads"} & set(preds[1]["read_evidence"]))
        thin = [abstained_record("CBL"), abstained_record("SMC1A")]                                     # a BAM that covers neither: nothing was refined, nothing was rated
        info = R.apply_to_predictions(thin, {"profile": {"validated": True}, "categories": {"CBL": self.THIN, "SMC1A": self.THIN}}, rates)
        self.assertEqual(info, {"validated_profile": True, "categories_with_reads": 0, "probabilities_changed": 0})
        rated = [{"mutation": "G", "calibrated_probability": 0.2, "confidence": "ok", "call": "absent", "source": "bulk_rna (BeatAML-trained, variant-level)"}]
        info = R.apply_to_predictions(rated, {"profile": {"validated": True}, "categories": {"G": self.THIN}}, {"categories": {"G": self.RATE}})
        self.assertEqual((info["categories_with_reads"], info["probabilities_changed"]), (1, 0))       # a category the model rates is counted whatever they showed: they could have refined it

    def test_the_basis_of_a_row_the_reads_rate_alone_names_the_lower_ceiling_of_a_missense_or_in_frame_change_alone(self):
        def row(rate, entry=None, missense=None):
            preds = [abstained_record("CBL")]
            ev = {"profile": {"validated": True}, "categories": {"CBL": entry or self.STRONG}}
            if missense:
                ev["missense"] = {"scanned": True, "categories": {"CBL": missense}}
            R.apply_to_predictions(preds, ev, {"categories": {"CBL": rate}})
            return preds[0]
        scan = lambda ceiling: dict(self.ALONE, missense={"lr": dict(self.LR, M=100.0), "ceiling": ceiling})
        r = row(scan(0.39), self.NEG, self.M_POS)                                                        # a missense change alone is held to its own, lower ceiling
        self.assertEqual(r["calibrated_probability"], 0.39)
        self.assertIn("at most 49% (39% for a missense or in-frame change alone).", r["calibration_basis"])
        self.assertIn("at most 49%.", row(self.ALONE)["calibration_basis"])                             # no scan: one ceiling
        self.assertNotIn("39%", row(self.ALONE)["calibration_basis"])
        for ceiling in (0.49, 0.60):                                                                      # a scan ceiling that is not lower adds nothing
            self.assertNotIn("for a missense", row(scan(ceiling))["calibration_basis"])

    def test_the_summary_names_the_lowest_ceiling_of_the_categories_the_reads_rated_alone(self):
        low = dict(self.ALONE, reads_only={"prior": self.PRIOR, "ceiling": 0.30}, lr_positive_strong=5000.0)
        high = dict(self.ALONE, lr_positive_strong=5000.0)
        for order in (("CBL", "SMC1A"), ("SMC1A", "CBL")):                                                # whichever comes first
            preds = [abstained_record(c) for c in order]
            info = R.apply_to_predictions(preds, {"profile": {"validated": True}, "categories": {c: self.STRONG for c in order}}, {"categories": {"CBL": high, "SMC1A": low}})
            self.assertEqual(info["reads_alone"], {"rated": list(order), "ceiling": 0.30})
            self.assertEqual({r["mutation"]: r["calibrated_probability"] for r in preds}, {"CBL": 0.49, "SMC1A": 0.30})

    def test_only_the_weak_model_of_the_shipped_caller_is_rated_by_the_reads(self):
        def rec(**kw):
            r = abstained_record("CBL")
            r.update(kw)
            return r
        cases = {
            "the shipped caller's weak model": (rec(), True),
            "a caller re-referenced to a cohort": (rec(source="bulk_rna (BeatAML-trained), re-referenced to cohort X"), False),
            "another caller": (rec(source="cohort adapter"), False),
            "the whole panel abstaining for its input": (rec(confidence="abstain: insufficient genes matched (10 of the model's 500, at least 300 are needed)"), False),
            "a model with no cross-validated AUROC": (rec(confidence="abstain: unknown"), False),
            "a model that rates it": (rec(confidence="ok", calibrated_probability=0.3, calibration_scope="internal_beataml_variant_oof"), False),
        }
        for name, (r, alone) in cases.items():
            info = R.apply_to_predictions([r], self.evidence(self.STRONG), self.rates())
            self.assertEqual(r.get("calibration_scope") == "reads_only", alone, name)
            self.assertEqual("reads_alone" in info, alone, name)

    def test_every_other_row_is_as_it_was_whatever_the_rates_say_about_the_categories_the_reads_rate_alone(self):
        def preds():
            return [{"mutation": "DNMT3A_R882", "calibrated_probability": 0.12, "confidence": "ok", "call": "absent", "source": "bulk_rna (BeatAML-trained, variant-level)"},
                    abstained_record("CBL"), abstained_record("SMC1A"), abstained_record("SETBP1")]        # SETBP1: a weak model whose rates have no `reads_only` block
        ev = {"profile": {"validated": True}, "categories": {c: self.STRONG for c in ("DNMT3A_R882", "CBL", "SMC1A", "SETBP1")}}
        plain = {k: v for k, v in self.ALONE.items() if k != "reads_only"}
        with_alone = {"categories": {"DNMT3A_R882": self.RATE, "CBL": self.ALONE, "SMC1A": self.ALONE, "SETBP1": self.RATE}}
        without = {"categories": {"DNMT3A_R882": self.RATE, "CBL": plain, "SMC1A": plain, "SETBP1": self.RATE}}
        a, b = preds(), preds()
        info_a, info_b = R.apply_to_predictions(a, ev, with_alone), R.apply_to_predictions(b, ev, without)
        self.assertEqual((a[0], a[3]), (b[0], b[3]))                                                    # the rated row and the unrated one without `reads_only`
        self.assertGreater(a[0]["calibrated_probability"], 0.12)                                        # (the reads did work on the rated row)
        self.assertIsNone(a[3]["calibrated_probability"])
        self.assertNotIn("read_evidence", a[3])
        self.assertEqual([r["calibration_scope"] for r in a[1:3]], ["reads_only", "reads_only"])
        self.assertEqual([r["calibration_scope"] for r in b[1:3]], ["abstained", "abstained"])            # without the block they are left alone, as in v0.2.9
        self.assertEqual((info_a["probabilities_changed"], info_b["probabilities_changed"]), (3, 1))
        self.assertEqual(info_a["reads_alone"], {"rated": ["CBL", "SMC1A"], "ceiling": 0.49})
        self.assertNotIn("reads_alone", info_b)

    def test_the_schema_takes_a_row_the_reads_rate_alone_and_refuses_what_is_not_one(self):
        from amlmm import report_schema as RS

        def errors(record):
            report = {"mode": "bulk_panel", "calibration_applied_in_pipeline": True, "mutation_predictions": [record]}
            return [e for e in RS.validate_patient_report(report) if "mutation_predictions[0]" in e]
        good = [abstained_record("CBL")]
        R.apply_to_predictions(good, self.evidence(self.STRONG), self.rates())
        self.assertEqual(good[0]["calibration_scope"], "reads_only")
        self.assertEqual(errors(good[0]), [])
        self.assertEqual(errors(abstained_record("CBL")), [])                                           # a weak row nothing rated is as valid as ever
        bad = {
            "no likelihood": dict(good[0], calibrated_probability=None),
            "a likelihood that is not a number": dict(good[0], calibrated_probability="0.4"),
            "a likelihood above 1": dict(good[0], calibrated_probability=1.2),
            "a likelihood of 50%, which is likely": dict(good[0], calibrated_probability=0.5),
            "a present call": dict(good[0], call="present"),
            "no evidence": {k: v for k, v in good[0].items() if k != "read_evidence"},
        }
        for name, r in bad.items():
            self.assertTrue(any("rated by the reads alone" in e for e in errors(r)), name)
        self.assertTrue(errors(dict(abstained_record("CBL"), calibrated_probability=0.3)))            # any other weak row still has no likelihood ...
        self.assertTrue(errors(dict(abstained_record("CBL"), call="present")))                        # ... and no present call

    def test_the_survival_drug_response_and_treatment_layers_do_not_use_a_row_the_reads_rate_alone(self):
        import drug_layer
        import survival_layer
        from amlmm import therapy
        plain = [abstained_record("CBL"), abstained_record("SMC1A")]
        rated = copy.deepcopy(plain)
        big = dict(self.ALONE, lr_positive_strong=5000.0)
        R.apply_to_predictions(rated, {"profile": {"validated": True}, "categories": {c: self.STRONG for c in ("CBL", "SMC1A")}}, {"categories": {c: big for c in ("CBL", "SMC1A")}})
        self.assertEqual([r["calibrated_probability"] for r in rated], [0.49, 0.49])                    # rated, at the ceiling
        self.assertEqual(survival_layer._mut_probs(rated, []), survival_layer._mut_probs(plain, []))
        self.assertEqual(drug_layer._mutations_for_drug_layer(rated, []), drug_layer._mutations_for_drug_layer(plain, []))
        self.assertEqual(therapy.build_panels(rated), therapy.build_panels(plain))
        loose = [dict(r, confidence="ok") for r in rated]                                               # the control: what keeps them out is the abstain confidence the rows keep
        self.assertEqual(survival_layer._mut_probs(loose, []), {"CBL": 0.49, "SMC1A": 0.49})
        self.assertEqual(drug_layer._mutations_for_drug_layer(loose, [])["CBL"], 0.49)


@unittest.skipIf(FR is None, "numpy and scikit-learn are not installed")
class FitScanTests(unittest.TestCase):
    """The six-state ratios of the missense scan, fitted by scripts/rna_reads/fit_rates.py, on a made-up cohort."""

    def cohort(self):
        rnd = random.Random(5)
        rows = []
        found_m = {"status": "positive", "alt_reads": 8, "depth": 50, "vaf": 0.16, "kind": "missense", "site": "chr1:5 A>C missense A2D"}
        for i in range(600):
            y = 1 if i % 8 == 0 else 0
            u = rnd.random()
            truncating = (y and u < 0.30)
            missense = (y and 0.30 <= u < 0.75) or ((not y) and u < 0.02)
            rows.append({"cat": "SCAN", "sid": "S%d" % i, "donor": "D%d" % (i // 2), "p": 0.10 if y else 0.04, "y": y, "source": "denovo",
                         "status": "positive" if truncating else "negative", "abstained": False, "alt": 12 if truncating else 0, "vaf": 0.3 if truncating else 0.0,
                         "ms": found_m if missense else {"status": "negative"}})
            rows.append({"cat": "PLAIN", "sid": "S%d" % i, "donor": "D%d" % (i // 2), "p": 0.10 if y else 0.04, "y": y, "source": "hotspot",
                         "status": "positive" if (y and u < 0.5) else "negative", "abstained": False, "alt": 12, "vaf": 0.3, "ms": None})
        return rows

    def test_a_row_is_put_in_one_of_six_states_or_none(self):
        g = FR.GRADE
        row = lambda status, alt, vaf, ms: {"source": "denovo", "status": status, "alt": alt, "vaf": vaf, "ms": ms}
        yes, no, low = {"status": "positive"}, {"status": "negative"}, {"status": "low_coverage"}
        self.assertEqual([FR.state6_of(row("negative", 0, 0.0, no), g), FR.state6_of(row("positive", 4, 0.05, no), g), FR.state6_of(row("positive", 30, 0.3, no), g),
                          FR.state6_of(row("negative", 0, 0.0, yes), g), FR.state6_of(row("positive", 4, 0.05, yes), g), FR.state6_of(row("positive", 30, 0.3, yes), g)],
                         list(R.MISSENSE_STATES))
        self.assertIsNone(FR.state6_of(row("negative", 0, 0.0, None), g))                    # a category without the scan
        self.assertIsNone(FR.state6_of(row("low_coverage", 0, 0.0, no), g))
        self.assertIsNone(FR.state6_of(row("negative", 0, 0.0, low), g))

    def test_the_ratios_are_shares_over_shares_a_finding_never_lowers_and_no_finding_never_raises(self):
        T = self.cohort()
        FR.set_states(T, FR.GRADE)
        rates = FR.rates6_from([(r["cat"], r["y"], r["state6"]) for r in T])
        self.assertEqual(set(rates), {"SCAN"})
        pc, pn, n1, n0 = rates["SCAN"]
        self.assertAlmostEqual(sum(pc.values()), 1.0, places=9)
        self.assertAlmostEqual(sum(pn.values()), 1.0, places=9)
        self.assertEqual((n1, n0), (75, 525))
        lr = FR.ratios6(pc, pn)
        self.assertLessEqual(lr["N"], 1.0)
        self.assertTrue(all(lr[s] >= 1.0 for s in R.MISSENSE_STATES[1:]))
        self.assertGreater(lr["M"], 5.0)                                                   # most carriers show a missense change, 2 in 100 non-carriers do
        for s in R.MISSENSE_STATES[1:]:
            self.assertGreaterEqual(pn[s], FR.FPR_FLOOR)                                  # never trusted to have fewer false findings than the floor

    def test_two_findings_are_worth_at_least_as_much_as_either_alone_even_when_the_pair_is_rarer_than_the_floor(self):
        pc = {"N": 0.30, "Tw": 0.05, "Ts": 0.40, "M": 0.15, "TwM": 0.012, "TsM": 0.088}
        pn = {"N": 0.95, "Tw": 0.01, "Ts": 0.01, "M": 0.03, "TwM": 0.003, "TsM": 0.003}           # the pairs sit at the floor of the share of non-carriers: their own ratios are 4.0 and 29.3
        lr = FR.ratios6(pc, pn)
        self.assertAlmostEqual(lr["Tw"], 5.0)
        self.assertAlmostEqual(lr["M"], 5.0)
        self.assertAlmostEqual(lr["Ts"], 40.0)
        self.assertAlmostEqual(lr["TwM"], 5.0)                                                    # raised to the larger of its parts (4.0 would put the pair below each of them)
        self.assertAlmostEqual(lr["TsM"], 40.0)                                                   # likewise (29.3 below the strong finding alone)
        self.assertLessEqual(lr["N"], 1.0)
        above = FR.ratios6(dict(pc, TwM=0.03), pn)
        self.assertAlmostEqual(above["TwM"], 10.0)                                                # a pair that is already above its parts keeps its own ratio

    def test_the_cross_fit_gives_a_held_out_row_ratios_from_other_donors_and_leaves_a_category_without_the_scan_alone(self):
        T = self.cohort()
        FR.set_states(T, FR.GRADE)
        FR.cross_fit(T, FR.GRADE, 0)
        scan = [r for r in T if r["cat"] == "SCAN"]
        self.assertTrue(all(r["rate"] and "missense" in r["rate"] for r in scan))
        self.assertEqual(R.MISSENSE_STATES, tuple(scan[0]["rate"]["missense"]["lr"]))
        self.assertEqual(scan[0]["rate"]["missense"]["ceiling"], FR.MISSENSE_CEILING)
        self.assertTrue(all("missense" not in r["rate"] for r in T if r["cat"] == "PLAIN"))
        with_scan = FR.after(T)
        FR.cross_fit(T, FR.GRADE, 0, scan=False)
        self.assertTrue(all("missense" not in r["rate"] for r in T))
        without = FR.after(T)
        self.assertTrue(all(a == b for a, b, r in zip(with_scan, without, T) if r["cat"] == "PLAIN"))

    def test_a_missense_change_alone_stays_below_likely_and_the_scan_finds_carriers_the_truncating_scan_missed(self):
        T = self.cohort()
        FR.set_states(T, FR.GRADE)
        FR.cross_fit(T, FR.GRADE, 0)
        after = FR.after(T)
        only_m = [(r, p) for r, p in zip(T, after) if r["state6"] == "M"]
        self.assertGreater(len(only_m), 20)
        self.assertTrue(all(p <= max(FR.MISSENSE_CEILING, r["p"]) + 1e-12 for r, p in only_m))
        self.assertTrue(all(p < R.LIKELY_AT for r, p in only_m))
        carriers_only_m = [r for r, _p in only_m if r["y"]]
        self.assertGreater(len(carriers_only_m), 20)
        self.assertTrue(all(p > r["p"] for r, p in only_m))                                # the scan raises every such row, up to the ceiling

    def test_one_change_seen_twice_is_one_finding_in_the_fit_as_in_the_app(self):
        g = FR.GRADE
        row = lambda site, ms_site, status="positive": {"source": "hotspot", "status": status, "alt": 30, "vaf": 0.3, "site": site,
                                                       "ms": {"status": "positive", "site": ms_site}}
        self.assertEqual(FR.state6_of(row("chr17:7673773 G>A", "chr17:7673773 G>A missense R282C"), g), "Ts")
        self.assertEqual(FR.state6_of(row("chr17:7673773 G>A", "chr17:7674220 C>T missense R248Q"), g), "TsM")
        hidden = row("chr17:7673773 G>A", "chr17:7673773 G>A missense R282C", status="negative")                 # a hotspot the singleton rule hid: the scan's own finding counts
        self.assertEqual(FR.state6_of(hidden, g), "M")

    def test_the_scoring_path_counts_one_change_seen_twice_once_as_the_app_does(self):
        lr6 = {"N": 0.5, "Tw": 4.0, "Ts": 20.0, "M": 2.0, "TwM": 4.0, "TsM": 40.0}
        rate = {"lr_positive_strong": 20.0, "lr_positive_weak": 4.0, "lr_negative": 0.5, "strong_min_alt_reads": 10, "strong_min_vaf": 0.15, "missense": {"lr": lr6, "ceiling": 0.39}}
        site = "chr17:7673773 G>A"
        row = {"cat": "TP53_hotspot_DBD", "p": 0.20, "y": 1, "source": "hotspot", "status": "positive", "alt": 30, "vaf": 0.30, "site": site,
               "ms": {"status": "positive", "site": site + " missense R282C"}, "abstained": False, "rate": rate}
        entry = {"status": "positive", "alt_reads": 30, "vaf": 0.30, "site": site}
        p_app, _ = R.combine_probability(0.20, entry, rate, True, row["ms"])
        self.assertAlmostEqual(float(FR.after([row])[0]), p_app, places=12)                                    # one change: the state Ts (ratio 20), not TsM (ratio 40)
        self.assertAlmostEqual(p_app, 0.20 / 0.80 * 20 / (1 + 0.20 / 0.80 * 20), places=9)
        other = dict(row, ms={"status": "positive", "site": "chr17:7674220 C>T missense R248Q"})              # another change: both count
        p_two, _ = R.combine_probability(0.20, entry, rate, True, other["ms"])
        self.assertAlmostEqual(float(FR.after([other])[0]), p_two, places=12)
        self.assertGreater(p_two, p_app)

    def test_a_hotspot_finding_of_a_carrier_at_a_site_one_donor_carries_counts_as_none_and_no_other_finding_does(self):
        import numpy as np
        hide = FR.hidden_by_singleton
        sites = {"chr1:100 G>A"}
        self.assertTrue(hide("hotspot", "positive", 1, "chr1:100 G>A", sites))
        self.assertFalse(hide("hotspot", "positive", 0, "chr1:100 G>A", sites))                               # a false finding of a non-carrier stays
        self.assertFalse(hide("denovo", "positive", 1, "chr1:100 G>A", sites))                                 # another source stays
        self.assertFalse(hide("hotspot", "negative", 1, "chr1:100 G>A", sites))
        self.assertFalse(hide("hotspot", "positive", 1, "chr1:200 G>A", sites))                                # a site that more donors carry stays
        with tempfile.TemporaryDirectory() as d:
            np.savez(os.path.join(d, "ba.npz"), samples=np.array(["S%d" % i for i in range(5)]), subjects=np.array(["P%d" % i for i in range(5)]))
            oof = {}
            for cat, ys in (("HOT", [1, 1, 0, 1, 0]), ("DEN", [1, 0, 0, 0, 1])):
                oof[cat + "__oof"], oof[cat + "__y"], oof[cat + "__idx"] = np.array([0.1] * 5), np.array(ys), np.arange(5)
            np.savez(os.path.join(d, "oof_shipped.npz"), **oof)
            with open(os.path.join(d, "shipped_model.json"), "w") as fh:
                json.dump({"models": {c: {"n_pos": 3, "n_total": 5, "cv_auroc": None} for c in ("HOT", "DEN")}}, fh)
            ev = lambda source, status, site: (source, status, site, 30, 0.3, None)
            evidence = {("S0", "HOT"): ev("hotspot", "positive", "chr1:100 G>A"), ("S1", "HOT"): ev("hotspot", "positive", "chr1:200 G>A"),
                        ("S2", "HOT"): ev("hotspot", "positive", "chr1:100 G>A"), ("S3", "HOT"): ev("hotspot", "negative", ""),
                        ("S4", "DEN"): ev("denovo", "positive", "chr1:100 G>A")}
            original = FR.singleton_sites
            FR.singleton_sites = lambda: sites
            try:
                rows, _missing, _skipped, _models = FR.expression_table(d, evidence)
            finally:
                FR.singleton_sites = original
        status = {(r[0], r[1]): r[6] for r in rows}
        self.assertEqual(status, {("HOT", "S0"): "negative", ("HOT", "S1"): "positive", ("HOT", "S2"): "positive", ("HOT", "S3"): "negative", ("DEN", "S4"): "positive"})

    def test_a_site_two_donors_carry_is_not_a_single_donor_site(self):
        head = "category\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tdonors\tspecimens\n"
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "hotspot_sites.tsv")
            with open(path, "w", newline="") as fh:
                fh.write(head + "".join("KRAS_G12\tchr12\t%d\tC\tT\tchr12\t%d\tC\tT\t%d\t%d\n" % (pos, pos - 1000, donors, donors + 1) for pos, donors in ((100, 1), (200, 2), (300, 3))))
            self.assertEqual(FR.singleton_sites(path), {"chr12:100 C>T"})

    def test_the_pooled_share_and_the_prior_strength_shape_every_share_of_a_category(self):
        rows = [("C", 1, "Ts")] * 4 + [("C", 0, "N")] * 100 + [("D", 1, "M")] * 2 + [("D", 0, "N")] * 50
        pc, pn, n1, n0 = FR.rates6_from(rows)["C"]
        self.assertEqual((FR.PRIOR, n1, n0), (6.0, 4, 100))
        self.assertAlmostEqual(pc["Ts"], (4 + 6.0 * 4.5 / 9) / (4 + 6.0), places=9)                              # 0.7: the pooled share is (count + 0.5) / (rows + 3)
        self.assertAlmostEqual(pc["M"], (0 + 6.0 * 2.5 / 9) / (4 + 6.0), places=9)                              # 1/6: a state no carrier of C shows, pulled toward what the carriers of D show
        self.assertAlmostEqual(pc["N"], (0 + 6.0 * 0.5 / 9) / (4 + 6.0), places=9)
        self.assertAlmostEqual(sum(pc.values()), 1.0, places=9)
        self.assertAlmostEqual(pn["N"], 1 - 5 * FR.FPR_FLOOR, places=9)                                         # every false state at the floor of 3 in 1,000

    def test_a_category_the_model_cannot_rate_is_rated_by_the_reads_alone_and_the_ratios_of_another_do_not_move(self):
        T = self.cohort()
        FR.set_states(T, FR.GRADE)
        FR.cross_fit(T, FR.GRADE, 0)
        plain = [r["rate"] for r in T if r["cat"] == "PLAIN"]
        extra = lambda carriers: [{"cat": "ABST", "sid": "A%d" % i, "donor": "D%d" % i, "p": 0.1, "y": 1 if i < carriers else 0, "source": "hotspot",
                                   "status": "positive" if i < carriers else "negative", "abstained": True, "alt": 12, "vaf": 0.3, "ms": None} for i in range(300)]
        fit = lambda carriers, **kw: self.fitted(extra(carriers), **kw)
        T2 = fit(100)
        abst = [r for r in T2 if r["cat"] == "ABST"]
        self.assertTrue(all(r["rate"] is not None for r in abst))                                                # 100 carriers: the reads rate it, in every fold
        self.assertTrue(all(r["rate"]["reads_only"] == {"prior": 0.1, "ceiling": R.READS_ONLY_CEILING} for r in abst))      # from its carrier rate, up to its ceiling
        self.assertTrue(all("reads_only" not in r["rate"] for r in T2 if r["cat"] == "PLAIN"))
        self.assertTrue([r["rate"] for r in T2 if r["cat"] == "PLAIN"] == plain, "the ratios of another category moved")      # its rows are not among those the others' shares are shrunk toward
        self.assertTrue(all(r["rate"]["reads_only"]["ceiling"] == 0.3 for r in fit(100, alone_ceiling=0.3) if r["cat"] == "ABST"))
        self.assertTrue(all(r["rate"] is None for r in fit(100, reads_only=False) if r["cat"] == "ABST"))      # switched off: the rule of v0.2.9, the reads refine a rating and do not create one
        self.assertTrue(all(r["rate"] is None for r in fit(2) if r["cat"] == "ABST"))                           # fewer than 3 carriers measured: no ratios, so no rating either
        self.assertTrue(all(r["rate"] is not None for r in fit(3) if r["cat"] == "ABST"))

    def fitted(self, extra, **kw):
        T = self.cohort() + extra
        FR.set_states(T, FR.GRADE)
        FR.cross_fit(T, FR.GRADE, 0, **kw)
        return T

    def alone_cohort(self, carriers=100):
        extra = [{"cat": "ABST", "sid": "A%d" % i, "donor": "D%d" % (i // 2), "p": 0.3, "y": 1 if i < carriers else 0, "source": "hotspot",
                  "status": "positive" if i < carriers else "negative", "abstained": True, "alt": 12, "vaf": 0.3, "ms": None} for i in range(300)]
        return self.cohort() + extra

    def test_the_start_of_a_held_out_fold_leaves_the_fold_s_own_donors_out_of_the_cohort_rate(self):
        m = {"donors_pos": 10, "donors_total": 566}
        rows = [{"fold": 0, "y": 1, "donor": "A"}, {"fold": 0, "y": 1, "donor": "A"}, {"fold": 0, "y": 0, "donor": "B"}, {"fold": 0, "y": 0, "donor": "C"},
                {"fold": 1, "y": 1, "donor": "D"}, {"fold": 1, "y": 1, "donor": "E"}, {"fold": 2, "y": 0, "donor": "F"}]
        self.assertAlmostEqual(FR.start_for_fold(rows, 0, m), (10 - 1) / float(566 - 3))             # donor A has two carrier specimens and is one carrier donor; A, B and C are three donors
        self.assertAlmostEqual(FR.start_for_fold(rows, 1, m), (10 - 2) / float(566 - 2))
        self.assertAlmostEqual(FR.start_for_fold(rows, 2, m), 10 / float(566 - 1))                   # a fold with no carrier: all the cohort's carriers stay
        self.assertAlmostEqual(FR.start_for_fold(rows, 4, m), 10 / 566.0)                            # a fold with no rows: the cohort's own rate

    def test_the_carrier_rate_a_category_starts_from_counts_donors_and_not_specimens(self):
        m = {"n_pos": 13, "n_total": 615, "donors_pos": 10, "donors_total": 566}                     # CBL in the caller's cohort: 13 carrier specimens of 10 donors, among 615 specimens of 566
        self.assertAlmostEqual(FR.carrier_rate(m), 10 / 566.0)
        self.assertNotAlmostEqual(FR.carrier_rate(m), 13 / 615.0, places=3)
        with self.assertRaises(KeyError):                                                            # a record without donor counts is not silently counted in specimens
            FR.carrier_rate({"n_pos": 13, "n_total": 615})

    def scan_extra(self, n=300, carriers=100, source="denovo"):
        """A category the model does not rate, with scan results of its own (a missense finding in half of its specimens), whose profile differs from the others'."""
        found = {"status": "positive", "alt_reads": 8, "depth": 50, "vaf": 0.16, "kind": "missense", "site": "chr9:1 A>C missense A2D"}
        return [{"cat": "ABST", "sid": "A%d" % i, "donor": "D%d" % i, "p": 0.3, "y": 1 if i < carriers else 0, "source": source,
                 "status": "positive" if (i < carriers or i % 3 == 0) else "negative", "abstained": True, "alt": 12, "vaf": 0.3,
                 "ms": found if i % 2 == 0 else {"status": "negative"}} for i in range(n)]

    def test_the_gate_counts_carrier_donors_that_were_covered_and_not_specimens_or_carriers_with_low_coverage(self):
        row = lambda cat, sid, donor, y, status="positive", state6=None: {"cat": cat, "sid": sid, "donor": donor, "y": y, "status": status, "state6": state6}
        T = ([row("ONEDONOR", "a%d" % i, "d1", 1) for i in range(3)] + [row("ONEDONOR", "n", "d9", 0, "negative")]                               # three specimens of one donor
             + [row("THIN", "b1", "d1", 1), row("THIN", "b2", "d2", 1), row("THIN", "b3", "d3", 1, "low_coverage"), row("THIN", "n", "d9", 0, "negative")]      # the third carrier says nothing
             + [row("ENOUGH", "c%d" % i, "d%d" % i, 1) for i in range(3)] + [row("ENOUGH", "n", "d9", 0, "negative")])
        self.assertEqual(FR.rated_categories(T), {"ENOUGH"})
        six = ([row("TWO", "a%d" % i, "d%d" % (i // 2), 1, state6="M") for i in range(4)] + [row("THREE", "b%d" % i, "d%d" % i, 1, state6="N") for i in range(3)]
               + [row("THREE", "n", "d9", 0, state6=None), row("TWO", "m", "d9", 0, state6="N")])
        self.assertEqual(FR.rated6_categories(six), {"THREE"})                                            # four specimens of two donors are two carriers; three donors are three

    def test_the_categories_the_reads_are_used_for_are_split_into_those_they_refine_and_those_they_rate_alone(self):
        row = lambda cat, i, y, abstained: {"cat": cat, "sid": "%s%d" % (cat, i), "donor": "%s%d" % (cat, i), "y": y, "abstained": abstained, "status": "positive"}
        T = ([row("REFINED", i, 1 if i < 3 else 0, False) for i in range(10)] + [row("FEW", i, 1 if i < 2 else 0, False) for i in range(10)]
             + [row("ALONE", i, 1 if i < 3 else 0, True) for i in range(10)] + [row("TOOFEW", i, 1 if i < 2 else 0, True) for i in range(10)])
        expr_used, alone, used, few, abstained = FR.split_categories(T)
        self.assertEqual((expr_used, alone, used), (["REFINED"], ["ALONE"], ["ALONE", "REFINED"]))
        self.assertEqual((few, abstained), ({"FEW"}, {"ALONE", "TOOFEW"}))                              # a category the model rates but too few carriers: unused; one it cannot rate, too few: unused

    def test_the_final_ratios_of_the_other_categories_do_not_move_when_categories_rated_alone_are_added_and_those_start_from_donor_counts(self):
        def final(extra, auroc=True):
            T = self.cohort() + extra
            FR.set_states(T, FR.GRADE)
            alone = sorted({r["cat"] for r in extra})
            used = ["PLAIN", "SCAN"] + alone
            record = {c: {"source": next(r["source"] for r in T if r["cat"] == c), "expression_only": {"auroc": 0.7}, "reads": {"auroc": 0.8}} for c in used}
            models = {c: {"donors_pos": 50, "donors_total": 150} for c in alone}
            ranges = {c: {"auroc": 0.9, "ci95": [0.8, 1.0], "carrier_specimens": 100, "carrier_donors": 50} for c in alone} if auroc else None
            return FR.final_ratios(T, used, alone, record, models, ranges)
        base = final([])
        both = final(self.scan_extra())
        self.assertEqual({c: both[c] for c in ("PLAIN", "SCAN")}, base)                                  # the shares they are shrunk toward do not include the category the reads rate alone
        self.assertIn("missense", both["SCAN"])                                                          # (and the six-state shares are among those)
        self.assertIn("missense", both["ABST"])                                                          # it has six-state ratios of its own, from its own rows
        self.assertEqual(both["ABST"]["reads_only"], {"prior": round(50 / 150.0, 5), "donors_positive": 50, "donors": 150, "ceiling": R.READS_ONLY_CEILING, "auroc": 0.9,
                                                       "auroc_ci95": [0.8, 1.0], "carrier_specimens": 100, "carrier_donors": 50})
        self.assertFalse({"auroc_with_reads", "auroc_expression_only"} & set(both["ABST"]))              # a category the model does not rate has neither
        self.assertEqual((both["SCAN"]["auroc_with_reads"], both["SCAN"]["auroc_expression_only"]), (0.8, 0.7))
        self.assertEqual(set(final(self.scan_extra(), auroc=False)["ABST"]["reads_only"]), {"prior", "donors_positive", "donors", "ceiling"})      # no AUROC given: none shipped

    def test_the_six_state_shares_the_other_categories_are_shrunk_toward_leave_out_a_category_rated_alone_that_has_scan_results(self):
        base, both = self.fitted([]), self.fitted(self.scan_extra())
        for cat in ("PLAIN", "SCAN"):                                                                    # compared with == so that a failure does not print and diff six hundred rates
            same = [r["rate"] for r in both if r["cat"] == cat] == [r["rate"] for r in base if r["cat"] == cat]
            self.assertTrue(same, "%s: the shares it is shrunk toward moved when a category rated alone was added" % cat)
        self.assertTrue(all("missense" in r["rate"] for r in both if r["cat"] == "ABST"))
        self.assertTrue(all("missense" in r["rate"] for r in both if r["cat"] == "SCAN"))

    def test_the_final_fit_gives_six_state_ratios_only_to_a_category_with_three_carrier_donors_that_have_a_scan_result(self):
        def model_rated(cat, with_scan, without_scan, non_carriers):
            """A category the expression model rates: carriers of one donor each, the first `with_scan` of them with a scan result, and non-carriers that all have one."""
            scan = {"status": "negative"}
            rows = [{"cat": cat, "sid": "%sc%d" % (cat, i), "donor": "%s-c%d" % (cat, i), "p": 0.1, "y": 1, "source": "denovo", "status": "positive", "abstained": False,
                     "alt": 12, "vaf": 0.3, "ms": scan if i < with_scan else None} for i in range(with_scan + without_scan)]
            return rows + [{"cat": cat, "sid": "%sn%d" % (cat, i), "donor": "%s-n%d" % (cat, i), "p": 0.04, "y": 0, "source": "denovo", "status": "negative", "abstained": False,
                            "alt": 0, "vaf": 0.0, "ms": scan} for i in range(non_carriers)]
        T = self.cohort() + model_rated("TWO6", 2, 3, 40) + model_rated("THREE6", 3, 0, 40)
        FR.set_states(T, FR.GRADE)
        used = ["PLAIN", "SCAN", "THREE6", "TWO6"]
        self.assertEqual(FR.rated_categories(T), set(used))                                              # all four are rated from their carriers (TWO6 has five carrier donors)
        self.assertEqual(FR.rated6_categories(T), {"SCAN", "THREE6"})                                    # but only two of TWO6's have a scan result: too few for six states; three are enough
        sources = {r["cat"]: r["source"] for r in T}
        record = {c: {"source": sources[c], "expression_only": {"auroc": 0.7}, "reads": {"auroc": 0.8}} for c in used}
        out = FR.final_ratios(T, used, [], record, {})
        self.assertEqual(sorted(c for c in used if "missense" in out[c]), ["SCAN", "THREE6"])            # the same rule as the cross-fit's; TWO6 has six-state shares in the fit, but none shipped
        self.assertEqual((out["THREE6"]["missense"]["carriers"], out["THREE6"]["missense"]["non_carriers"]), (3, 40))

    def test_the_callers_models_count_the_patients_that_carry_a_category_in_donors_from_the_shipped_files(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            np.savez(os.path.join(d, "ba.npz"), samples=np.array(["s%d" % i for i in range(7)]), subjects=np.array(["d1", "d1", "d1", "d2", "d3", "d4", "d4"]))        # seven specimens of four donors
            np.savez(os.path.join(d, "oof_shipped.npz"), **{"CBL__oof": np.linspace(0.1, 0.9, 7), "CBL__idx": np.arange(7), "CBL__y": np.array([1, 1, 1, 1, 0, 0, 0])})      # four carrier specimens: d1 three times, d2 once
            with open(os.path.join(d, "shipped_model.json"), "w") as fh:
                json.dump({"models": {"CBL": {"cv_auroc": 0.33, "n_pos": 4, "n_total": 7}, "NOOOF": {"cv_auroc": 0.9}}}, fh)
            models = FR.caller_models(d)
        self.assertEqual((models["CBL"]["donors_pos"], models["CBL"]["donors_total"]), (2, 4))          # two patients carry it among four, and not four specimens of seven
        self.assertAlmostEqual(FR.carrier_rate(models["CBL"]), 0.5)
        self.assertNotIn("donors_pos", models["NOOOF"])                                                  # a category with no out-of-fold score has nothing to count

    def test_every_category_of_the_caller_without_ratios_says_why(self):
        models = {c: {"cv_auroc": v} for c, v in (("RATED", 0.9), ("ALONE", 0.5), ("WEAKFEW", 0.5), ("WEAKNONE", 0.4), ("NOAUROC", None), ("FEW", 0.9),
                                                  ("KMT2A_fusion", 0.8), ("NOSOURCE", 0.9), ("NOROWS", 0.9))}
        out = FR.not_used_reasons(models, {"RATED": {}, "ALONE": {}}, {"RATED", "ALONE", "WEAKFEW", "FEW"}, {"ALONE", "WEAKFEW"}, {"FEW"}, {"NOSOURCE"})
        self.assertEqual(sorted(out), ["FEW", "KMT2A_fusion", "NOAUROC", "NOROWS", "NOSOURCE", "WEAKFEW", "WEAKNONE"])      # those with ratios are not listed
        self.assertIn("fewer than 3 carriers were measured with reads, too few for the reads to rate it alone", out["WEAKFEW"])
        for c in ("WEAKNONE", "NOAUROC"):                                                                # the model does not rate it, and the cohort has no rows for it
            self.assertTrue(out[c].endswith("and no read evidence is counted for it"), c)
            self.assertIn("cross-validated AUROC below 0.65", out[c])
        self.assertEqual(out["FEW"], "fewer than 3 carriers among the specimens measured")
        self.assertTrue(out["KMT2A_fusion"].startswith("the reads of this row are the fusion-junction reads"))
        self.assertEqual(out["NOSOURCE"], "no read evidence is counted for this category")
        self.assertEqual(out["NOROWS"], "no read evidence in the measured specimens")

    def test_the_reads_alone_effect_is_also_measured_from_a_start_without_the_held_out_fold_and_every_start_is_put_back(self):
        import numpy as np
        T = self.alone_cohort() + [{"cat": "ABS2", "sid": "B%d" % i, "donor": "D%d" % (i // 3 + 150), "p": 0.2, "y": 1 if i < 40 else 0, "source": "hotspot",
                                    "status": "positive" if i < 40 else "negative", "abstained": True, "alt": 12, "vaf": 0.3, "ms": None} for i in range(300)]
        y = np.array([r["y"] for r in T])
        models = {"ABST": {"n_pos": 100, "n_total": 300, "donors_pos": 50, "donors_total": 150}, "ABS2": {"n_pos": 40, "n_total": 300, "donors_pos": 14, "donors_total": 100}}
        before = [r["p"] for r in T]
        out = FR.start_sensitivity(T, y, models, ["ABST", "ABS2"], (0, 1))
        self.assertEqual([r["p"] for r in T], before)                                                # every start is back where it was
        self.assertEqual((out["seeds"], out["categories"]), ([0, 1], ["ABST", "ABS2"]))
        self.assertEqual(out["carrier_rate"]["ABST"], {"rate": round(50 / 150.0, 5), "donors_positive": 50, "donors": 150, "specimens_positive": 100, "specimens": 300})
        self.assertEqual(out["carrier_rate"]["ABS2"]["rate"], round(14 / 100.0, 5))                    # donors, not the 40 of 300 specimens
        for name in ("training_cohort", "fold_left_out"):
            self.assertEqual(set(out[name]["per_seed"]), {"0", "1"})
            self.assertEqual(set(out[name]["difference"]), {"likely_real", "unlikely_real", "false_likely", "log_loss"})
            for m, d in out[name]["difference"].items():                                              # rated minus not rated, seed by seed
                want = [out[name]["per_seed"][s]["rated"][m] - out[name]["per_seed"][s]["not_rated"][m] for s in ("0", "1")]
                self.assertEqual((d["mean"], d["min"], d["max"]), (round(sum(want) / 2.0, 5), round(min(want), 5), round(max(want), 5)), (name, m))
                self.assertEqual((d["seeds_below_zero"], d["seeds_above_zero"]), (sum(1 for x in want if x < 0), sum(1 for x in want if x > 0)), (name, m))
        for s in (0, 1):                                                                              # the shipped side is the ordinary run, next to the same run with the rule switched off
            self.assertEqual(out["training_cohort"]["per_seed"][str(s)]["rated"], FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s), y)))
            self.assertEqual(out["training_cohort"]["per_seed"][str(s)]["not_rated"], FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s, reads_only=False), y)))
        FR.set_states(T, FR.GRADE)                                                                    # the second side of seed 0 by hand: each held-out fold's rows start from the cohort rate without that fold
        FR.cross_fit(T, FR.GRADE, 0)
        for cat in ("ABST", "ABS2"):
            rows = [r for r in T if r["cat"] == cat]
            for f in range(FR.FOLDS):
                held = [r for r in rows if r["fold"] == f]
                start = (models[cat]["donors_pos"] - len({r["donor"] for r in held if r["y"]})) / float(models[cat]["donors_total"] - len({r["donor"] for r in held}))
                for r in held:
                    r["p"] = start
        self.assertEqual(out["fold_left_out"]["per_seed"]["0"]["rated"], FR.headline(FR.words(FR.after(T), y)))
        for r, p in zip(T, before):
            r["p"] = p
        real = FR.start_for_fold                                                                      # the second side takes its start from start_for_fold, and only that side
        try:
            FR.start_for_fold = lambda rows, fold, m: 0.9
            moved = FR.start_sensitivity(T, y, models, ["ABST", "ABS2"], (0, 1))
        finally:
            FR.start_for_fold = real
        self.assertEqual(moved["training_cohort"], out["training_cohort"])
        self.assertNotEqual(moved["fold_left_out"], out["fold_left_out"])
        # other starts: half the carrier rate, twice it, and one constant for every category; each worked out by hand for two seeds
        self.assertEqual(set(out["other_starts"]), {"half", "double", "constant_1_percent", "constant_3_percent"})
        by_hand = {"half": lambda c: 0.5 * models[c]["donors_pos"] / float(models[c]["donors_total"]), "double": lambda c: 2.0 * models[c]["donors_pos"] / float(models[c]["donors_total"]),
                   "constant_1_percent": lambda c: 0.01, "constant_3_percent": lambda c: 0.03}
        for name, start in by_hand.items():
            o = out["other_starts"][name]
            self.assertTrue(o["start"], name)
            self.assertEqual(set(o["difference"]), {"likely_real", "unlikely_real", "false_likely", "log_loss"}, name)
            for r in T:
                if r["cat"] in models:
                    r["p"] = start(r["cat"])
            want = {m: [] for m in o["difference"]}
            for s in (0, 1):
                on, off = FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s), y)), FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s, reads_only=False), y))
                for m in want:
                    want[m].append(on[m] - off[m])
            for r, p in zip(T, before):
                r["p"] = p
            for m, d in o["difference"].items():
                self.assertEqual((d["mean"], d["min"], d["max"]), (round(sum(want[m]) / 2.0, 5), round(min(want[m]), 5), round(max(want[m]), 5)), (name, m))
        self.assertNotEqual(out["other_starts"]["half"]["difference"], out["other_starts"]["double"]["difference"])       # the starts are not all the same
        self.assertEqual([r["p"] for r in T], before)

    def test_how_many_rows_of_the_categories_rated_alone_reach_possible_is_counted_per_seed_for_real_and_for_not_mutated_rows(self):
        import numpy as np
        T = self.alone_cohort() + [{"cat": "ABS2", "sid": "B%d" % i, "donor": "D%d" % (i // 3 + 150), "p": 0.2, "y": 1 if i < 40 else 0, "source": "hotspot",
                                    "status": "positive" if i < 40 else "negative", "abstained": True, "alt": 12, "vaf": 0.3, "ms": None} for i in range(300)]
        y = np.array([r["y"] for r in T])
        at = {c: [i for i, r in enumerate(T) if r["cat"] == c] for c in ("ABST", "ABS2")}
        real_of = {c: [i for i in ix if y[i]] for c, ix in at.items()}
        none_of = {c: [i for i in ix if not y[i]] for c, ix in at.items()}
        seen = []

        def fake(T_, g, seed, **kw):                                                                 # known probabilities for each seed, so that every count can be worked out by hand
            seen.append(seed)
            p = np.full(len(T_), 0.9)                                                                 # the other categories: far above the line, and not counted
            for c in at:
                p[at[c]] = 0.01
            p[real_of["ABST"][:seed + 2]] = 0.2                                                       # exactly on the line: possible (the line is 'from 20%')
            p[none_of["ABST"][:seed + 1]] = 0.1999                                                    # just under it: not possible
            p[none_of["ABST"][10:12]] = 0.45                                                          # two not mutated rows at possible, in every seed
            p[real_of["ABS2"][:1]] = 0.49                                                             # one real row of the other category, in every seed
            p[none_of["ABS2"][:seed]] = 0.3                                                           # and seed non-mutated ones
            return p
        real_run = FR.run_cv
        FR.run_cv = fake
        try:
            out = FR.possible_by_seed(T, y, ["ABST", "ABS2"], seeds=4)
        finally:
            FR.run_cv = real_run
        self.assertEqual(seen, [0, 1, 2, 3])                                                          # one donor-fold seed after another, from 0
        self.assertEqual(out["seeds"], 4)
        a, b = out["categories"]["ABST"], out["categories"]["ABS2"]
        self.assertEqual(a["real"]["per_seed"], [2, 3, 4, 5])
        self.assertEqual(a["not_mutated"]["per_seed"], [2, 2, 2, 2])
        self.assertEqual((a["real"]["mean"], a["real"]["min"], a["real"]["max"]), (3.5, 2, 5))
        self.assertEqual((a["not_mutated"]["mean"], a["not_mutated"]["min"], a["not_mutated"]["max"]), (2.0, 2, 2))
        self.assertEqual(b["real"]["per_seed"], [1, 1, 1, 1])
        self.assertEqual(b["not_mutated"]["per_seed"], [0, 1, 2, 3])
        self.assertEqual((b["not_mutated"]["mean"], b["not_mutated"]["min"], b["not_mutated"]["max"]), (1.5, 0, 3))
        self.assertEqual(out["both"]["real"]["per_seed"], [3, 4, 5, 6])                              # the two categories together, seed by seed
        self.assertEqual(out["both"]["not_mutated"]["per_seed"], [2, 3, 4, 5])
        self.assertEqual((out["both"]["real"]["mean"], out["both"]["real"]["min"], out["both"]["real"]["max"]), (4.5, 3, 6))
        self.assertEqual(set(out["categories"]), {"ABST", "ABS2"})                                    # only the categories rated alone, not the ones the model rates (SCAN, PLAIN: far above the line)

    def test_what_stands_behind_the_likelihoods_of_a_category_rated_alone_is_told_without_any_identifier(self):
        import numpy as np
        miss = lambda site, alt=8, depth=50, vaf=0.16: {"status": "positive", "alt_reads": alt, "depth": depth, "vaf": vaf, "kind": "missense", "site": site}
        none = {"status": "negative"}
        def row(cat, donor, y, state6, status="negative", site=None, alt=0, vaf=0.0, ms=none):
            return {"cat": cat, "sid": "X-%s-%d" % (donor, id(object()) % 1000), "donor": donor, "y": y, "state6": state6, "status": status, "site": site, "alt": alt, "vaf": vaf, "ms": ms,
                    "abstained": True, "source": "denovo", "p": 0.02}
        T = [row("ALN", "D1", 1, "M", ms=miss("chr1:10 T>C missense A1B")),                                   # two specimens of one donor with the same missense finding
             row("ALN", "D1", 1, "M", ms=miss("chr1:10 T>C missense A1B")),
             row("ALN", "D2", 1, "Ts", status="positive", site="chr1:20 C>T nonsense Q5*", alt=12, vaf=0.4),     # a truncating finding of the category's own
             row("ALN", "D3", 1, "N"),                                                                           # nothing found
             row("ALN", "D4", 0, "M", ms=miss("chr1:10 T>C missense A1B", alt=5, depth=40, vaf=0.12)),            # a non-carrier that shows the same change
             row("ALN", "D5", 0, "Tw", status="positive", site="chr1:30 deletion of 1 base (frameshift)", alt=3, vaf=0.1904),
             row("ALN", "D6", 0, "N"),
             row("OTHER", "D1", 1, "M", ms=miss("chr9:9 A>G missense Z9Z"))]                                      # a category that is not rated alone: left out
        p = np.array([0.157, 0.157, 0.49, 0.003, 0.2, 0.1, 0.01, 0.9])
        out = FR.alone_facts(T, p, ["ALN"])
        self.assertEqual(set(out), {"ALN"})
        a = out["ALN"]
        self.assertEqual(a["carriers"], {"specimens": 4, "donors": 3})                                       # four carrier specimens of three donors
        self.assertEqual(a["carrier_states"], {"M": {"specimens": 2, "donors": 1}, "N": {"specimens": 1, "donors": 1}, "Ts": {"specimens": 1, "donors": 1}})
        self.assertEqual(a["carrier_scan_findings"], [{"change": "T>C missense A1B", "specimens": 2, "donors": 1}])      # the coordinate is left out
        self.assertEqual(a["carriers_with_own_finding"], {"specimens": 1, "donors": 1})
        self.assertEqual(a["non_carrier_findings"], [{"found_by": "own", "change": "deletion of 1 base (frameshift)", "alt_reads": 3, "depth": None, "vaf": 0.19},
                                                       {"found_by": "scan", "change": "T>C missense A1B", "alt_reads": 5, "depth": 40, "vaf": 0.12}])
        self.assertEqual(a["carrier_likelihoods_seed_0"], [0.003, 0.157, 0.157, 0.49])                       # the carriers' own, sorted: the non-carriers' 0.2, 0.1 and 0.01 are not in it
        text = json.dumps(out)
        for forbidden in ("D1", "D2", "D5", "chr1", "sid", "X-"):                                              # no donor, specimen or coordinate
            self.assertNotIn(forbidden, text)

    def test_the_auroc_of_a_category_rated_alone_comes_with_a_donor_bootstrap_range_and_the_donors_behind_it(self):
        import numpy as np
        T = self.alone_cohort()
        ranked = np.array([0.9 if r["y"] else 0.1 for r in T])                                       # every carrier above every non-carrier
        a = FR.alone_auroc_ranges(T, ranked, ["ABST"], resamples=200)["ABST"]
        self.assertEqual((a["auroc"], a["ci95"]), (1.0, [1.0, 1.0]))
        self.assertEqual((a["carrier_specimens"], a["carrier_donors"]), (100, 50))                  # two specimens of each of 50 donors
        self.assertEqual(a["resamples"], 200)
        self.assertLessEqual(a["resamples_with_both_classes"], 200)
        self.assertGreater(a["resamples_with_both_classes"], 150)
        b = FR.alone_auroc_ranges(T, np.full(len(T), 0.2), ["ABST"], resamples=200)["ABST"]
        self.assertEqual((b["auroc"], b["ci95"]), (0.5, [0.5, 0.5]))                                 # no ranking at all
        self.assertEqual(FR.alone_auroc_ranges(T, ranked, ["ABST"], resamples=200), {"ABST": a})     # the same draws every time
        mixed = np.array([(0.9 if int(r["sid"][1:]) % 10 < 7 else 0.1) if (r["cat"] == "ABST" and r["y"]) else 0.5 for r in T])      # 70 of the 100 carriers above every non-carrier, 30 below
        m = FR.alone_auroc_ranges(T, mixed, ["ABST"], resamples=200)["ABST"]
        self.assertAlmostEqual(m["auroc"], 0.7, places=3)
        self.assertLess(m["ci95"][0], 0.7)
        self.assertGreater(m["ci95"][1], 0.7)                                                         # a range that holds its AUROC and is not a point
        self.assertEqual(set(FR.alone_auroc_ranges(T, mixed, ["ABST", "PLAIN"], resamples=50)), {"ABST", "PLAIN"})
        # the same range worked out the long way: the donors drawn by the same generator, their rows written out one by one, the 2.5th and 97.5th percentiles of the AUROCs
        from sklearn.metrics import roc_auc_score
        donors = sorted({r["donor"] for r in T})
        draws = np.random.RandomState(0).randint(0, len(donors), size=(200, len(donors)))
        abst = {d: [(r["y"], mixed[i]) for i, r in enumerate(T) if r["cat"] == "ABST" and r["donor"] == d] for d in donors}
        values = []
        for draw in draws:
            pairs = [pair for k in draw for pair in abst[donors[k]]]
            if 0 < sum(p[0] for p in pairs) < len(pairs):
                values.append(roc_auc_score([p[0] for p in pairs], [p[1] for p in pairs]))
        self.assertEqual(m["resamples_with_both_classes"], len(values))
        self.assertEqual(m["ci95"], [round(float(x), 4) for x in np.percentile(values, [2.5, 97.5])])

    def test_a_resample_that_holds_no_carrier_or_no_non_carrier_has_no_auroc_and_is_left_out_of_the_range_and_counted_out(self):
        import numpy as np
        from sklearn.metrics import roc_auc_score
        # four donors of two specimens, the first donor holds both carriers: a draw of four donors misses it three times in four, and a draw of only that donor holds no non-carrier
        T = [{"cat": "RARE", "sid": "R%d" % i, "donor": "D%d" % (i // 2), "y": 1 if i < 2 else 0} for i in range(8)]
        p = np.array([0.9, 0.4, 0.5, 0.3, 0.6, 0.2, 0.45, 0.1])                                      # the AUROC is 9 of 12 pairs and moves with the donors drawn
        a = FR.alone_auroc_ranges(T, p, ["RARE"], resamples=200)["RARE"]
        donors = sorted({r["donor"] for r in T})
        draws = np.random.RandomState(0).randint(0, len(donors), size=(200, len(donors)))
        by_donor = {d: [(r["y"], p[i]) for i, r in enumerate(T) if r["donor"] == d] for d in donors}
        values = []
        for draw in draws:
            pairs = [pair for k in draw for pair in by_donor[donors[k]]]
            if 0 < sum(x[0] for x in pairs) < len(pairs):
                values.append(roc_auc_score([x[0] for x in pairs], [x[1] for x in pairs]))
        self.assertLess(100, len(values))
        self.assertLess(len(values), 200)                                                              # some draws hold only one class here
        self.assertEqual((a["auroc"], a["resamples"], a["carrier_specimens"], a["carrier_donors"]), (0.75, 200, 2, 1))
        self.assertEqual(a["resamples_with_both_classes"], len(values))                                # and they are counted out
        self.assertEqual(a["ci95"], [round(float(x), 4) for x in np.percentile(values, [2.5, 97.5])])
        self.assertTrue(all(0.0 <= x <= 1.0 for x in a["ci95"]))                                       # a draw with no carrier would have made the range NaN
        # no draw at all holds both classes: no range, nothing counted in
        few = [{"cat": "FEW", "sid": "F%d" % i, "donor": "D%d" % (i // 2), "y": 1 if i >= 4 else 0} for i in range(6)]       # three donors, the carriers all in the last
        self.assertEqual(np.random.RandomState(0).randint(0, 3, size=(1, 3)).tolist(), [[0, 1, 0]])      # the one draw is donors 0, 1, 0: no carrier in it
        f = FR.alone_auroc_ranges(few, np.array([0.1, 0.3, 0.2, 0.4, 0.8, 0.6]), ["FEW"], resamples=1)["FEW"]
        self.assertEqual((f["auroc"], f["ci95"], f["resamples"], f["resamples_with_both_classes"]), (1.0, None, 1, 0))

    def test_the_ceiling_of_a_missense_change_alone_stays_under_the_therapy_gate_and_the_word_likely(self):
        from amlmm import therapy
        self.assertEqual(FR.MISSENSE_CEILING, 0.39)
        self.assertLess(FR.MISSENSE_CEILING, therapy.MIN_THERAPY_CAL_PROB)
        self.assertLess(therapy.MIN_THERAPY_CAL_PROB, R.LIKELY_AT)

    def test_the_donor_folds_depend_on_the_seed_are_shuffled_and_hold_a_fifth_of_the_donors_each(self):
        import collections
        T = [{"donor": "D%d" % i} for i in range(20)]
        by_seed = []
        for seed in (0, 1, 2):
            FR.fold_assignment(T, seed)
            by_seed.append([r["fold"] for r in T])
            self.assertEqual(sorted(collections.Counter(by_seed[-1]).values()), [4] * FR.FOLDS)
        self.assertEqual(len({tuple(b) for b in by_seed}), 3)                                                      # another seed, other folds
        unshuffled = [i % FR.FOLDS for i in range(20)]
        self.assertTrue(all(b != unshuffled for b in by_seed))                                                     # the donors are shuffled before they are dealt out

    def test_the_sums_of_a_donor_are_the_sums_of_all_its_rows(self):
        T = [{"donor": "D1"}, {"donor": "D1"}, {"donor": "D2"}]
        A = FR.donor_matrix(T, [0.6, 0.1, 0.3], [1, 1, 0])
        self.assertEqual(A.shape, (2, 8))                                                                          # one row for each donor, not for each specimen
        self.assertEqual(list(A[0][:5]), [1, 1, 1, 1, 0])                                                         # likely and real, likely, unlikely and real, unlikely, likely and not real
        self.assertAlmostEqual(A[0][5], -(math.log(0.6) + math.log(0.1)), places=9)
        self.assertEqual(list(A[0][6:]), [2, 2])
        self.assertEqual(list(A[1][:5]), [0, 0, 0, 0, 0])
        self.assertAlmostEqual(A[1][5], -math.log(0.7), places=9)
        self.assertEqual(list(A[1][6:]), [1, 0])
        self.assertEqual(float(FR.effect_metrics(A.sum(axis=0))["likely_real"]), 1.0)

    def test_the_scan_effect_draws_whole_donors_the_same_ones_for_both_fits_and_one_seed_after_another(self):
        import numpy as np
        T = self.cohort()
        y = np.array([r["y"] for r in T])
        p_scan, p_none = FR.run_cv(T, FR.GRADE, 0), FR.run_cv(T, FR.GRADE, 0, scan=False)
        e = FR.scan_effect(T, y, p_scan, p_none, seeds=3, resamples=60)
        self.assertEqual((e["donors"], e["resamples"], e["seeds"]["count"]), (300, 60, 3))
        for m in ("likely_real", "unlikely_real", "log_loss"):
            lo, hi = e["scan"][m]["ci95"]
            self.assertLess(lo, hi, m)                                                                              # the resamples differ: they draw many donors, not one
        same = FR.scan_effect(T, y, p_scan, p_scan, seeds=1, resamples=40)
        for m in FR.EFFECT_METRICS:
            self.assertEqual(same["difference"][m], {"value": 0.0, "ci95": [0.0, 0.0]}, m)                        # the same donors in both fits: nothing to tell apart
        self.assertLess(e["difference"]["unlikely_real"]["value"], 0)
        self.assertLess(e["difference"]["unlikely_real"]["ci95"][1], 0)
        self.assertLess(e["difference"]["log_loss"]["ci95"][1], 0)
        diffs = []
        for s in range(3):
            a = FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s), y))
            b = FR.headline(FR.words(FR.run_cv(T, FR.GRADE, s, scan=False), y))
            diffs.append(a["log_loss"] - b["log_loss"])
        self.assertGreater(len({round(x, 6) for x in diffs}), 1)                                                   # the seeds give different folds
        self.assertAlmostEqual(e["seeds"]["difference"]["log_loss"]["mean"], round(float(np.mean(diffs)), 5), places=9)
        self.assertAlmostEqual(e["seeds"]["difference"]["log_loss"]["min"], round(float(np.min(diffs)), 5), places=9)

    def test_the_direction_of_the_auroc_with_the_scan_is_told_for_the_categories_that_have_both(self):
        rec = lambda a, b, scan=True, used=True: {"missense_scan": scan, "reads_used": used, "reads_without_scan": {"auroc": a}, "reads": {"auroc": b}}
        out = FR.auroc_direction({"A": rec(0.80, 0.90), "B": rec(0.90, 0.80), "C": rec(0.85, 0.85), "D": rec(0.7, 0.9, scan=False), "E": rec(0.7, 0.9, used=False),
                                  "F": rec(None, 0.9), "G": rec(0.8, None), "H": rec(0.84991, 0.84994)})
        self.assertEqual(out, {"higher": [["A", 0.8, 0.9]], "lower": [["B", 0.9, 0.8]], "equal": [["C", 0.85, 0.85], ["H", 0.8499, 0.8499]], "categories": 4})      # H: the same to 4 decimals

    def test_the_fit_and_the_app_put_every_row_in_the_same_state(self):
        rnd = random.Random(3)
        g = FR.GRADE
        rate = {"lr_positive_strong": 20.0, "lr_positive_weak": 4.0, "lr_negative": 0.5, "strong_min_alt_reads": g["alt"], "strong_min_vaf": g["vaf"],
                "missense": {"lr": {s: 2.0 for s in R.MISSENSE_STATES}, "ceiling": 0.39}}
        seen = set()
        for _ in range(400):
            status, alt, vaf = rnd.choice(["positive", "negative"]), rnd.choice([3, 12, 40]), rnd.choice([0.05, 0.3])
            site = "chr1:%d C>T" % rnd.choice([100, 200])
            ms = {"status": rnd.choice(["positive", "negative"]), "site": "chr1:%d C>A missense" % rnd.choice([100, 102, 105, 200])}
            entry = {"status": status, "alt_reads": alt, "vaf": vaf, "site": site}
            row = {"source": "denovo", "status": status, "alt": alt, "vaf": vaf, "site": site, "ms": ms}
            self.assertEqual(R.missense_state(entry, rate, ms), FR.state6_of(row, g), (entry, ms))
            seen.add(FR.state6_of(row, g))
        self.assertEqual(seen, set(R.MISSENSE_STATES))

    def test_a_donors_own_labels_never_reach_its_own_ratios(self):
        T = self.cohort()
        FR.set_states(T, FR.GRADE)
        FR.cross_fit(T, FR.GRADE, 0)
        donor = T[0]["donor"]
        mine = [i for i, r in enumerate(T) if r["donor"] == donor]
        flipped = [dict(r, y=1) if r["donor"] == donor else dict(r) for r in T]                                  # every row of the donor now says carrier: the counts of its states move
        FR.set_states(flipped, FR.GRADE)
        FR.cross_fit(flipped, FR.GRADE, 0)
        self.assertEqual([T[i]["rate"] for i in mine], [flipped[i]["rate"] for i in mine])                      # the donor's rows are scored by ratios fitted on other donors only
        self.assertTrue(any(a["rate"] != b["rate"] for a, b in zip(T, flipped) if a["donor"] != donor))          # while the flip does reach the other donors' ratios

    def test_the_specimens_of_a_donor_are_never_in_different_folds(self):
        T = self.cohort()
        for seed in (0, 1, 2):
            FR.fold_assignment(T, seed)
            folds = {}
            for r in T:
                folds.setdefault(r["donor"], set()).add(r["fold"])
            self.assertTrue(all(len(v) == 1 for v in folds.values()), seed)
            self.assertEqual(len({r["fold"] for r in T}), FR.FOLDS)

    def test_no_category_is_trusted_to_find_more_than_the_cap_of_its_carriers_in_either_fit(self):
        three = FR.rates_from([("C", "hotspot", 1, "strong")] * 60 + [("C", "hotspot", 0, "negative")] * 400)["C"]       # every carrier shows a strong finding
        pc, pn = three[0], three[1]
        self.assertAlmostEqual(pc["strong"] + pc["weak"], FR.SENS_CAP, places=9)
        self.assertAlmostEqual(FR.ratios(pc, pn)["negative"], (1 - FR.SENS_CAP) / (1 - 2 * FR.FPR_FLOOR), places=6)
        six = FR.rates6_from([("C", 1, "Ts")] * 60 + [("C", 0, "N")] * 400)["C"]
        pc6, pn6 = six[0], six[1]
        self.assertAlmostEqual(pc6["N"], 1 - FR.SENS_CAP, places=9)
        self.assertAlmostEqual(sum(pc6.values()), 1.0, places=9)
        self.assertAlmostEqual(FR.ratios6(pc6, pn6)["N"], (1 - FR.SENS_CAP) / pn6["N"], places=9)

    def test_a_hotspot_site_that_one_donor_carries_counts_as_one_even_when_the_donor_has_two_specimens(self):
        head = "category\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tdonors\tspecimens\n"
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "hotspot_sites.tsv")
            with open(path, "w", newline="") as fh:
                fh.write(head + "TP53_hotspot_DBD\tchr17\t7673773\tG\tA\tchr17\t7577091\tG\tA\t1\t2\n" + "DNMT3A_R882\tchr2\t25234373\tC\tT\tchr2\t25457242\tC\tT\t39\t45\n")
            self.assertEqual(FR.singleton_sites(path), {"chr17:7673773 G>A"})
            old = os.path.join(d, "old.tsv")                                   # a table whose `donors` column counts specimens is refused
            with open(old, "w", newline="") as fh:
                fh.write(head.replace("\tspecimens", "") + "TP53_hotspot_DBD\tchr17\t7673773\tG\tA\tchr17\t7577091\tG\tA\t2\n")
            with self.assertRaises(SystemExit):
                FR.singleton_sites(old)

    def test_a_site_one_donor_carries_stays_visible_when_two_public_patients_share_it(self):
        head = "category\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tdonors\tspecimens\n"
        pub_head = "kind\tcategory\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tprotein\tpatients\tstudies\n"
        with tempfile.TemporaryDirectory() as d:
            sites = os.path.join(d, "hotspot_sites.tsv")
            with open(sites, "w", newline="") as fh:
                fh.write(head + "".join("KRAS_G12\tchr12\t%d\tC\tT\tchr12\t%d\tC\tT\t%d\t%d\n" % (pos, pos - 1000, donors, donors) for pos, donors in
                                       ((100, 1), (200, 1), (300, 1), (400, 2), (500, 1))))
            pub = os.path.join(d, "public_alleles.tsv")
            with open(pub, "w", newline="") as fh:
                fh.write(pub_head + "snv\tKRAS_G12\tchr12\t100\tC\tT\tchr12\t-900\tC\tT\tG12D\t2\taml_stjude_2024\n"            # two public patients: the site is in the catalogue without the donor
                         + "snv\tKRAS_G12\tchr12\t200\tC\tT\tchr12\t-800\tC\tT\tG12D\t1\taml_stjude_2024\n"                  # one is not enough
                         + "snv\tKRAS_G12\tchr12\t500\tC\tT\tchr12\t-500\tC\tT\tG12D\t5\taml_target_gdc,aml_stjude_2024\n"
                         + "indel\tFLT3_TKD_D835/I836\t\t\t\t\t\t\t\t\tI836del\t9\taml_target_gdc\n")                              # an indel has no site
            self.assertEqual(FR.public_support(pub), {"chr12:100 C>T": 2, "chr12:200 C>T": 1, "chr12:500 C>T": 5})
            self.assertEqual(FR.singleton_sites(sites, pub), {"chr12:200 C>T", "chr12:300 C>T"})                                 # one donor, fewer than two public patients
            self.assertEqual(FR.singleton_sites(sites, os.path.join(d, "none.tsv")), {"chr12:100 C>T", "chr12:200 C>T", "chr12:300 C>T", "chr12:500 C>T"})   # no public table: none is supported

    def test_a_category_the_final_fit_rates_is_rated_in_every_fold_also_where_fewer_than_two_carriers_are_left_to_learn_from(self):
        donors = {"THREE": ["D0", "D1", "D4"], "TWO": ["D2", "D3"]}                  # three carrier donors; with the right seed two of them are in one fold, which leaves one carrier of THREE to learn from
        rows = []
        for cat, carriers in donors.items():
            for i in range(300):
                y = 1 if i < len(carriers) else 0
                rows.append({"cat": cat, "sid": "%s%d" % (cat, i), "donor": carriers[i] if y else "N%d" % i, "p": 0.1 if y else 0.05, "y": y, "source": "hotspot",
                             "status": "positive" if y else "negative", "abstained": False, "alt": 12, "vaf": 0.3, "ms": None, "site": None})
        FR.set_states(rows, FR.GRADE)
        carriers_of_three = [r for r in rows if r["cat"] == "THREE" and r["y"]]
        seed = next(s for s in range(200) if (FR.fold_assignment(rows, s), len({r["fold"] for r in carriers_of_three}))[1] < 3)
        FR.cross_fit(rows, FR.GRADE, seed=seed)
        three, two = [r for r in rows if r["cat"] == "THREE"], [r for r in rows if r["cat"] == "TWO"]
        self.assertTrue(all(r["rate"] is not None for r in three))                  # three carriers: rated, as the final fit rates it
        self.assertTrue(all(r["rate"] is None for r in two))                        # two carriers: not rated, in the final fit either
        in_one_fold = collections.Counter(r["fold"] for r in carriers_of_three)
        self.assertGreaterEqual(max(in_one_fold.values()), 2)                       # two carriers are held out together: the training rows of that fold hold one carrier of THREE at most
        for r in three:
            self.assertGreaterEqual(r["rate"]["lr_positive_strong"], 1.0)
            self.assertLessEqual(r["rate"]["lr_negative"], 1.0)

    FOUND = {"status": "positive", "alt_reads": 8, "depth": 50, "vaf": 0.16, "kind": "missense", "site": "chr1:5 A>C missense A2D"}                # a result of the missense scan: a change
    NONE = {"status": "negative"}                                                                                                                 # ... no change
    LOW = {"status": "low_coverage"}                                                                                                              # ... too few reads to say

    def gate_cohort(self, carriers):
        """Rows of made-up categories of the de novo source. `carriers` is {category: [(status of the category's own evidence, result of the scan), ...]}, one row per carrier; then 300
        covered non-carriers of each category, every one with a scan result."""
        rows = []
        for cat, spec in carriers.items():
            for i in range(len(spec) + 300):
                y = 1 if i < len(spec) else 0
                status, ms = spec[i] if y else ("negative", self.NONE)
                rows.append({"cat": cat, "sid": "%s%d" % (cat, i), "donor": "%s-D%d" % (cat, i), "p": 0.1 if y else 0.05, "y": y, "source": "denovo", "status": status, "abstained": False,
                             "alt": 12 if status == "positive" else 0, "vaf": 0.3 if status == "positive" else 0.0, "ms": ms, "site": None})
        return rows

    def test_a_category_is_rated_from_three_carriers_with_their_own_evidence_covered_and_gets_six_states_from_three_with_a_scan_result(self):
        T = self.gate_cohort({"EXACT3": [("positive", self.FOUND)] * 3,                                                 # 3 carriers, 3 with a scan result: both
                              "TWO": [("positive", self.FOUND)] * 2,                                                    # 2 carriers: neither
                              "LOWCOV": [("positive", self.FOUND)] + [("low_coverage", self.LOW)] * 3,                  # 4 labelled carriers, 1 covered: neither (SETBP1 in BeatAML)
                              "FEWSCAN": [("positive", self.FOUND)] * 2 + [("positive", self.LOW)] * 2})                # 4 covered carriers, 2 with a scan result: ratios, no six states
        FR.set_states(T, FR.GRADE)
        self.assertEqual(FR.rated_categories(T), {"EXACT3", "FEWSCAN"})
        self.assertEqual(FR.rated6_categories(T), {"EXACT3"})
        FR.cross_fit(T, FR.GRADE, seed=0)
        rows = lambda cat: [r for r in T if r["cat"] == cat]
        for cat in ("EXACT3", "FEWSCAN"):
            self.assertTrue(all(r["rate"] is not None for r in rows(cat)), cat)                                        # rated in every fold, whichever fold a carrier is held out in
        for cat in ("TWO", "LOWCOV"):
            self.assertTrue(all(r["rate"] is None for r in rows(cat)), cat)
        self.assertTrue(all("missense" in r["rate"] for r in rows("EXACT3")))
        self.assertTrue(all("missense" not in r["rate"] for r in rows("FEWSCAN")))

    def test_the_public_patients_of_a_site_are_not_added_up_over_the_rows_of_the_table_that_name_it(self):
        pub_head = "kind\tcategory\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tprotein\tpatients\tstudies\n"
        with tempfile.TemporaryDirectory() as d:
            pub = os.path.join(d, "public_alleles.tsv")
            with open(pub, "w", newline="") as fh:
                fh.write(pub_head + "snv\tNRAS_G12\tchr1\t100\tC\tT\tchr1\t-900\tC\tT\tG12D\t2\ts1\n" + "snv\tKRAS_G12\tchr1\t100\tC\tT\tchr1\t-900\tC\tT\tG12D\t2\ts1\n")
            self.assertEqual(FR.public_support(pub), {"chr1:100 C>T": 2})                                               # the same two patients named under two categories: two, not four

    def test_the_scan_columns_of_the_evidence_table_are_read(self):
        ix = {h: i for i, h in enumerate("specimen category source status alt_reads depth vaf gene_depth validated_profile build site ms_status ms_alt_reads ms_depth ms_vaf ms_kind ms_site".split())}
        row = ["S1", "C", "denovo", "negative", "0", "", "0.0", "200", "1", "hg38", "", "positive", "12", "60", "0.2", "missense", "chr1:5 A>C missense A2D"]
        self.assertEqual(FR.scan_entry(row, ix), {"status": "positive", "alt_reads": 12, "depth": 60, "vaf": 0.2, "kind": "missense", "site": "chr1:5 A>C missense A2D"})
        row[11:] = ["", "", "", "", "", ""]
        self.assertIsNone(FR.scan_entry(row, ix))                                          # a category without the scan
        self.assertIsNone(FR.scan_entry(row[:11], ix))                                     # a table made before the scan existed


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

    def test_every_hotspot_site_has_a_category_a_substitution_has_both_builds_and_a_deletion_is_an_anchored_in_frame_allele_of_hg38(self):
        kinds = {}
        for s in self.cat["hotspots"]:
            kinds.setdefault(s["kind"], []).append(s)
            self.assertEqual(len(s["hg38"]), 4)
            self.assertTrue(s["category"])
            self.assertGreaterEqual(s["donors"], 0)
            self.assertGreaterEqual(s["public"], 0)
            self.assertGreater(s["donors"] + s["public"], 0)                           # every site was seen in at least one patient
            if s["kind"] == "snv":
                self.assertEqual(len(s["hg19"]), 4)                                    # the app reads hg19 files too
                self.assertEqual([len(x) for x in (s["hg38"][2], s["hg38"][3], s["hg19"][2], s["hg19"][3])], [1, 1, 1, 1])
            else:
                ref, alt = s["hg38"][2], s["hg38"][3]
                self.assertNotIn("hg19", s)                                            # the deletion is looked for in hg38 files only
                self.assertEqual(len(alt), 1)                                          # VCF style: the base before the deleted bases
                self.assertEqual((len(ref) - 1) % 3, 0)                                # in frame
                self.assertEqual(ref[0], alt)
                self.assertTrue(s["name"])
        self.assertEqual(set(kinds), {"snv", "deletion"})
        self.assertEqual([(s["category"], s["name"]) for s in kinds["deletion"]], [("FLT3_TKD_D835/I836", "I836del")])
        self.assertEqual(self.cat["rule"]["hotspot_deletion"], {"shift_before": 3, "shift_after": 3})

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

    def test_a_category_the_model_does_not_rate_is_rated_by_the_reads_alone_or_not_at_all(self):
        for cat, why in self.rates["not_used"].items():
            self.assertNotIn(cat, self.rates["categories"])
            self.assertTrue(why)
        alone = {c: r["reads_only"] for c, r in self.rates["categories"].items() if "reads_only" in r}
        self.assertEqual(sorted(alone), ["CBL", "SMC1A"])                       # the two weak models of the shipped caller that enough carriers were measured for
        for c, ro in alone.items():
            self.assertEqual(set(ro), {"prior", "donors_positive", "donors", "ceiling", "auroc", "auroc_ci95", "carrier_specimens", "carrier_donors"}, c)
            self.assertTrue(0.0 < ro["prior"] < 0.1, c)
            self.assertEqual(ro["prior"], round(ro["donors_positive"] / float(ro["donors"]), 5), c)     # the share of the caller's training patients (donors) who carry it
            self.assertEqual(ro["ceiling"], R.READS_ONLY_CEILING, c)
            self.assertEqual(ro["ceiling"], self.rates["settings"]["reads_alone_ceiling"], c)
            self.assertLess(ro["ceiling"], R.LIKELY_AT, c)                      # what the reads alone show is at most "possible"
            lo, hi = ro["auroc_ci95"]
            self.assertTrue(0.5 < ro["auroc"] <= 1.0 and 0.0 <= lo <= ro["auroc"] <= hi <= 1.0, c)      # the AUROC of the reads alone lies inside its own range
            self.assertGreaterEqual(ro["carrier_donors"], 3, c)                 # rated alone only when at least three carrier donors were measured with reads
            self.assertGreaterEqual(ro["carrier_specimens"], ro["carrier_donors"], c)
            for key in ("auroc_expression_only", "auroc_with_reads"):           # the model does not rate it: no AUROC of the model, and none of model and reads together
                self.assertNotIn(key, self.rates["categories"][c], c)
            self.assertNotIn(c, self.rates["not_used"])
        self.assertIn("FLT3_other_TKD_or_JM", self.rates["not_used"])           # a weak model too, but no read evidence is counted for it

    def test_the_categories_the_reads_rate_alone_are_those_the_shipped_model_cannot_rate_and_start_from_its_carrier_rates(self):
        try:
            from amlmm.bulk_predictor import BulkMutationPredictor
        except ImportError:
            self.skipTest("numpy and scikit-learn are not installed")
        models = BulkMutationPredictor.load(os.path.join(HERE, "bulk_mutation_predictor.pkl")).models
        weak = {c for c, m in models.items() if m.get("cv_auroc") is None or m["cv_auroc"] < 0.65}
        for c, rate in self.rates["categories"].items():
            self.assertEqual("reads_only" in rate, c in weak, c)                # a model that rates a category is refined by the reads, one that cannot is replaced by them: never both
            if "reads_only" in rate:
                ro = rate["reads_only"]                                          # counted in patients (donors), and a patient can have several specimens in the caller's cohort
                self.assertLessEqual(ro["donors_positive"], models[c]["n_pos"], c)
                self.assertLessEqual(ro["donors"], models[c]["n_total"], c)
                path = os.path.join(HERE, "..", "deliverables", "rna_reads_evidence.json")
                if os.path.exists(path):                                         # the measurement counted the same cohort both ways
                    with open(path, encoding="utf-8") as fh:
                        counted = json.load(fh)["reads_alone_start"]["carrier_rate"][c]
                    self.assertEqual((counted["specimens_positive"], counted["specimens"]), (models[c]["n_pos"], models[c]["n_total"]), c)
                    self.assertEqual((counted["donors_positive"], counted["donors"], counted["rate"]), (ro["donors_positive"], ro["donors"], ro["prior"]), c)

    def test_every_category_with_a_rate_can_be_produced_by_the_catalogue(self):
        known = {s["category"] for s in self.cat["hotspots"]} | {self.cat["npm1"]["category"], self.cat["flt3"]["category"]} | set(self.cat["denovo"]["categories"].values())
        for cat in self.rates["categories"]:
            self.assertIn(cat, known)

    def test_the_junction_index_builds_from_the_shipped_catalogue(self):
        fx = R._Fusions(self.cat)
        self.assertEqual(set(fx.category), {"inv16", "t8_21", "t15_17", "kmt2a"})
        self.assertGreater(len(fx.labels), 5000)
        for label in ("CBFB:5|MYH11:33", "PML:6|RARA:3", "PML:3|RARA:3", "RUNX1:6|RUNX1T1:3", "KMT2A:9|MLLT3:6"):        # the usual junctions of the four categories
            self.assertIn(label, fx.labels)
        for label in self.cat["fusions"]["excluded"]:                                                                       # background in BeatAML: not looked for
            self.assertNotIn(label, fx.labels)
        self.assertTrue(all(len(k) == fx.k and set(k) <= set("ACGT") for k in fx.kmers))
        self.assertEqual(self.cat["rule"]["fusion"]["found_min_fragments"], fx.found_min)

    def test_fusion_ratios_cover_the_catalogues_categories_and_never_lower_a_likelihood(self):
        fr = self.rates["fusions"]
        self.assertEqual(set(fr["categories"]), set(self.cat["fusions"]["categories"]))
        self.assertEqual(fr["settings"]["found_min_fragments"], self.cat["rule"]["fusion"]["found_min_fragments"])
        for cat, r in fr["categories"].items():
            self.assertGreaterEqual(r["lr_found"], 1.0, cat)
            self.assertTrue(0.0 < r["false_positive_rate"] < 1.0 and 0.0 < r["sensitivity"] <= 0.97, cat)
        self.assertEqual(self.rates["catalogue_version"], self.cat["version"])

    def test_the_site_table_counts_donors_and_the_catalogue_carries_the_same_counts(self):
        path = os.path.join(HERE, "..", "scripts", "rna_reads", "data", "hotspot_sites.tsv")
        with open(path, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertTrue(all(1 <= int(r["donors"]) <= int(r["specimens"]) for r in rows))
        self.assertEqual({(r["category"], r["pos_hg38"], r["alt_hg38"]) for r in rows if r["donors"] == "1" and int(r["specimens"]) > 1},       # one donor, several specimens
                         {("KRAS_G13", "25245348", "G"), ("TP53_hotspot_DBD", "7673773", "A"), ("TP53_hotspot_DBD", "7673823", "A"), ("TP53_hotspot_DBD", "7674230", "T")})
        snv = [s for s in self.cat["hotspots"] if s["kind"] == "snv"]
        seen = [s for s in snv if s["donors"] > 0]
        self.assertEqual(len(rows), len(seen))                                                                                                    # one catalogue site for each row of the BeatAML table
        self.assertEqual({(s["category"], s["hg38"][1], s["hg38"][3]): s["donors"] for s in seen},
                         {(r["category"], int(r["pos_hg38"]), r["alt_hg38"]): int(r["donors"]) for r in rows})
        # the public cohorts: counts of patients per allele, no identifiers
        with open(os.path.join(HERE, "..", "scripts", "rna_reads", "data", "public_alleles.tsv"), newline="", encoding="utf-8") as fh:
            pub = [r for r in csv.DictReader(fh, delimiter="\t")]
        self.assertTrue(all(r["kind"] in ("snv", "indel") for r in pub))
        self.assertEqual(set(pub[0]), {"kind", "category", "chrom_hg38", "pos_hg38", "ref_hg38", "alt_hg38", "chrom_hg19", "pos_hg19", "ref_hg19", "alt_hg19", "protein", "patients", "studies"})
        counts = {(r["category"], r["chrom_hg38"], int(r["pos_hg38"]), r["ref_hg38"], r["alt_hg38"]): int(r["patients"]) for r in pub if r["kind"] == "snv"}
        self.assertTrue(all(n >= 1 for n in counts.values()))
        by_key = {(s["category"], s["hg38"][0], s["hg38"][1], s["hg38"][2], s["hg38"][3]): s for s in snv}
        self.assertEqual({k: s["public"] for k, s in by_key.items()}, {k: counts.get(k, 0) for k in by_key})                                     # the public count of every site
        added = {k for k, s in by_key.items() if s["donors"] == 0}
        self.assertEqual(added, {k for k, n in counts.items() if n >= 2 and k not in {(r["category"], r["chrom_hg38"], int(r["pos_hg38"]), r["ref_hg38"], r["alt_hg38"]) for r in rows}})
        self.assertEqual(len(added), 12)
        self.assertIn(("PTPN11_E76", "chr12", 112450406, "G", "A"), added)                                                                      # PTPN11 E76K: 14 public patients, no BeatAML exome call
        self.assertIn(("TP53_hotspot_DBD", "chr17", 7675190, "C", "T"), added)                                                                  # TP53 C141Y: two public patients
        # the deletion hotspots
        with open(os.path.join(HERE, "..", "scripts", "rna_reads", "data", "hotspot_deletions.tsv"), newline="", encoding="utf-8") as fh:
            dels = list(csv.DictReader(fh, delimiter="\t"))
        deletions = [s for s in self.cat["hotspots"] if s["kind"] == "deletion"]
        self.assertEqual([(d["category"], d["name"], int(d["donors"]), int(d["public_patients"])) for d in dels if d["name"] == "I836del"], [("FLT3_TKD_D835/I836", "I836del", 7, 9)])
        self.assertEqual([(s["category"], s["name"], tuple(s["hg38"]), s["donors"], s["public"]) for s in deletions],
                         [(d["category"], d["name"], (d["chrom_hg38"], int(d["pos_hg38"]), d["ref_hg38"], d["alt_hg38"]), int(d["donors"]), int(d["public_patients"])) for d in dels if d["name"] == "I836del"])

    def test_the_missense_scan_covers_the_loss_of_function_categories_and_its_ratios_are_ordered(self):
        spec = self.cat["denovo"]["missense"]["categories"]
        for cat, s in spec.items():
            self.assertIn(s["gene"], self.cat["denovo"]["genes"], cat)
            self.assertTrue(set(s["kinds"]) <= set(R.MISSENSE_KINDS) and s["kinds"], cat)
        for gene, cat in self.cat["denovo"]["categories"].items():
            self.assertEqual(spec[cat]["gene"], gene)
        self.assertEqual(spec["DNMT3A_nonR882"]["exclude_codons"], [882])
        self.assertEqual(spec["TP53_hotspot_DBD"]["codons"], [94, 312])
        self.assertEqual(spec["TP53_hotspot_DBD"]["kinds"], ["missense"])                       # a codon limit leaves out the changes that have no amino-acid position
        self.assertNotIn("missense", spec["TP53_LOF/splice/frameshift"]["kinds"])             # a missense change of TP53 counts for its DNA-binding-domain category
        ceiling = self.rates["settings"]["missense_only_ceiling"]
        self.assertLess(ceiling, R.LIKELY_AT)
        from amlmm import therapy                                                              # a missense change alone must not start a therapy suggestion
        self.assertLess(ceiling, therapy.MIN_THERAPY_CAL_PROB)
        scanned = 0
        for cat, r in self.rates["categories"].items():
            ms = r.get("missense")
            if ms is None:
                continue
            scanned += 1
            self.assertIn(cat, spec)
            self.assertEqual(set(ms["lr"]), set(R.MISSENSE_STATES), cat)
            self.assertEqual(ms["ceiling"], ceiling, cat)
            self.assertTrue(0.0 < ms["lr"]["N"] <= 1.0, cat)                                   # no finding never raises a likelihood
            for st in R.MISSENSE_STATES[1:]:
                self.assertGreaterEqual(ms["lr"][st], 1.0, "%s %s" % (cat, st))                  # a finding never lowers one
            for pair, single in (("TwM", "Tw"), ("TsM", "Ts")):                                  # two findings are worth at least as much as either alone
                self.assertGreaterEqual(ms["lr"][pair], max(ms["lr"][single], ms["lr"]["M"]), "%s %s" % (cat, pair))
            self.assertAlmostEqual(sum(ms["sensitivity"].values()), 1.0, places=2, msg=cat)
        self.assertGreater(scanned, 10)


@unittest.skipUnless(os.path.exists(R.CATALOGUE_PATH), "the catalogue is not built yet")
class CollectEvidenceTests(unittest.TestCase):
    """scripts/rna_reads/collect_evidence.py turns the per-BAM json files into one table; a file whose id is not in the id map is left out, and the run says so."""

    def collect(self, idmap_text):
        import contextlib
        import gzip
        import importlib.util
        spec = importlib.util.spec_from_file_location("collect_evidence", os.path.join(HERE, "..", "scripts", "rna_reads", "collect_evidence.py"))
        CE = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(CE)
        with tempfile.TemporaryDirectory() as d:
            folder = os.path.join(d, "json")
            os.makedirs(folder)
            for ident in ("u1", "u2", "u3"):
                ev = {"id": ident, "profile": {"validated": True, "build": "hg38"},
                      "categories": {"CAT_A": {"source": "hotspot", "status": "negative", "alt_reads": 0, "depth": 100, "vaf": 0.0, "site": None}}}
                with open(os.path.join(folder, ident + ".json"), "w") as fh:
                    json.dump(ev, fh)
            idmap, out = os.path.join(d, "map.tsv"), os.path.join(d, "out.tsv.gz")
            with open(idmap, "w") as fh:
                fh.write(idmap_text)
            argv, buf = sys.argv, io.StringIO()
            sys.argv = ["collect_evidence.py", folder, idmap, R.CATALOGUE_PATH, out]
            try:
                with contextlib.redirect_stdout(buf):
                    CE.main()
            finally:
                sys.argv = argv
            with gzip.open(out, "rt") as fh:
                rows = [line.split("\t") for line in fh.read().splitlines()][1:]
        return buf.getvalue(), rows

    def test_a_file_without_a_specimen_in_the_id_map_is_left_out_and_said_so(self):
        text, rows = self.collect("uuid\tspecimen\nu1\tSPEC1\nu2\tSPEC2\n")
        self.assertEqual(sorted(r[0] for r in rows), ["SPEC1", "SPEC2"])
        self.assertIn("2 specimens (2 on the validated profile), 2 rows, 0 failed", text)
        self.assertIn("1 json files have no specimen in the id map and were left out (first: u3)", text)

    def test_nothing_is_said_when_every_file_has_its_specimen(self):
        text, rows = self.collect("u1\tSPEC1\nu2\tSPEC2\nu3\tSPEC3\n")
        self.assertEqual(len(rows), 3)
        self.assertNotIn("have no specimen", text)


class SiteTableTests(unittest.TestCase):
    """scripts/rna_reads/provenance/build_hotspot_sites.py: how many donors and how many RNA specimens carry a hotspot substitution."""

    @classmethod
    def setUpClass(cls):
        import importlib.util
        path = os.path.join(HERE, "..", "scripts", "rna_reads", "provenance", "build_hotspot_sites.py")
        spec = importlib.util.spec_from_file_location("build_hotspot_sites", path)
        cls.M = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.M)

    class Lifter(object):
        def lift(self, chrom, pos):
            return ("chr9", 5000 - int(pos), "-") if str(chrom) == "9" else ("chr" + str(chrom), int(pos) + 1000, "+")

    def test_two_specimens_of_one_donor_are_one_donor(self):
        hot = ["TP53_hotspot_DBD"]
        variants = [(hot, "17", 100, "G", "A", True, "R1"), (hot, "17", 100, "G", "A", True, "R2"),            # a donor's diagnosis and relapse specimens
                    (hot, "17", 100, "G", "A", True, "R1"),                                                    # a second exome row of the same specimen
                    (hot, "17", 200, "C", "T", True, "R3"), (hot, "17", 200, "C", "T", True, "R4")]            # two donors
        rows, unlifted = self.M.site_table(self.M.carriers(variants), self.Lifter(), {"R1": "P1", "R2": "P1", "R3": "P2", "R4": "P3"})
        by_pos = {r[2]: r for r in rows}
        self.assertEqual((by_pos[1100][9], by_pos[1100][10]), (1, 2))                                           # donors, specimens
        self.assertEqual((by_pos[1200][9], by_pos[1200][10]), (2, 2))
        self.assertEqual(unlifted, 0)

    def test_a_specimen_the_donor_table_does_not_know_counts_as_a_donor_of_its_own(self):
        variants = [(["IDH1_R132"], "2", 10, "G", "A", True, "R1"), (["IDH1_R132"], "2", 10, "G", "A", True, "R2")]
        rows, _ = self.M.site_table(self.M.carriers(variants), self.Lifter(), {"R1": "P1"})
        self.assertEqual((rows[0][9], rows[0][10]), (2, 2))

    def test_every_specimen_the_donor_table_does_not_know_is_a_donor_of_its_own(self):
        variants = [(["IDH1_R132"], "2", 10, "G", "A", True, s) for s in ("R1", "R2", "R3")]
        rows, _ = self.M.site_table(self.M.carriers(variants), self.Lifter(), {"R1": "P1"})
        self.assertEqual((rows[0][9], rows[0][10]), (3, 3))

    def test_a_site_on_the_minus_strand_is_complemented_and_only_hotspot_substitutions_with_a_specimen_count(self):
        hot = ["NRAS_G12"]
        variants = [(hot, "9", 100, "G", "A", True, "R1"),
                    (hot, "9", 101, "G", "A", False, "R1"),                                                     # an indel
                    (["NOT_A_HOTSPOT"], "9", 102, "G", "A", True, "R1"),
                    (hot, "9", 103, "G", "A", True, None),                                                      # no RNA specimen
                    ([], "9", 104, "G", "A", True, "R1")]                                                       # in no category
        found = self.M.carriers(variants)
        self.assertEqual(list(found), [("NRAS_G12", "9", 100, "G", "A")])
        rows, _ = self.M.site_table(found, self.Lifter(), {})
        self.assertEqual(rows[0][:9], ("NRAS_G12", "chr9", 4900, "C", "T", "chr9", 100, "G", "A"))


class PublicSourcesTests(unittest.TestCase):
    """The alleles that public AML cohorts add to the catalogue (provenance/build_public_alleles.py), the in-frame deletions (provenance/build_hotspot_deletions.py) and how
    build_catalogue.py puts them together with the BeatAML sites."""

    @classmethod
    def setUpClass(cls):
        import importlib.util
        folder = os.path.join(HERE, "..", "scripts", "rna_reads", "provenance")
        cls.M = {}
        for name in ("build_public_alleles", "build_hotspot_deletions"):
            spec = importlib.util.spec_from_file_location(name, os.path.join(folder, name + ".py"))
            cls.M[name] = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(cls.M[name])
        cls.PA, cls.HD = cls.M["build_public_alleles"], cls.M["build_hotspot_deletions"]
        sys.path.insert(0, os.path.join(HERE, "..", "scripts", "rna_reads"))
        import build_catalogue
        cls.BC = build_catalogue

    class Lifter(object):
        """hg19 to hg38: 1,000 bases further on the plus strand, a made-up chromosome 9 on the minus strand, one base that does not lift."""
        def lift(self, chrom, pos):
            c = str(chrom) if str(chrom).startswith("chr") else "chr" + str(chrom)
            if int(pos) == 1:
                return None
            return (c, 5000 - int(pos), "-") if c == "chr9" else (c, int(pos) + 1000, "+")

    def call(self, gene, protein, patient, study="s1", build="GRCh37", chrom="chr12", pos=100, ref="C", alt="T", mutation_type="Missense_Mutation", variant_type="SNP"):
        return {"gene": gene, "study": study, "patient": patient, "build": build, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "protein": protein, "type": mutation_type,
                "variant_type": variant_type}

    CATEGORIES = {"PTPN11_E76", "KRAS_Q61", "FLT3_TKD_D835/I836"}

    def test_a_substitution_is_counted_in_patients_across_studies_and_lifted_to_hg38(self):
        rows = [self.call("PTPN11", "E76K", "P1", "s1", pos=100), self.call("PTPN11", "E76K", "P2", "s2", pos=100), self.call("PTPN11", "E76K", "P1", "s2", pos=100)]   # P1 is in two studies
        snv, indel, skipped = self.PA.alleles(rows, self.Lifter(), self.CATEGORIES)
        self.assertEqual(list(snv), [("PTPN11_E76", "chr12", 1100, "C", "T")])
        e = snv[("PTPN11_E76", "chr12", 1100, "C", "T")]
        self.assertEqual(e["patients"], {"P1", "P2"})                                                                  # a patient is counted once, in whichever study
        self.assertEqual(e["studies"], {"s1", "s2"})
        self.assertEqual(e["hg19"], ("chr12", 100, "C", "T"))
        self.assertEqual(skipped, {})
        snv, _, _ = self.PA.alleles([self.call("PTPN11", "E76K", "P3", build="GRCh38", chrom="chr12", pos=1100)], self.Lifter(), self.CATEGORIES)
        self.assertEqual(snv[("PTPN11_E76", "chr12", 1100, "C", "T")]["hg19"], None)                                   # an hg38 call has no hg19 position of its own

    def test_a_site_on_the_minus_strand_is_complemented(self):
        snv, _, _ = self.PA.alleles([self.call("KRAS", "Q61H", "P1", chrom="chr9", pos=100, ref="A", alt="C")], self.Lifter(), self.CATEGORIES)
        self.assertEqual(list(snv), [("KRAS_Q61", "chr9", 4900, "T", "G")])
        self.assertEqual(snv[("KRAS_Q61", "chr9", 4900, "T", "G")]["hg19"], ("chr9", 100, "A", "C"))

    def test_what_is_not_a_missense_substitution_or_in_frame_indel_of_a_hotspot_category_is_left_out_and_counted(self):
        rows = [self.call("PTPN11", "", "P1"),                                                                         # no protein change
                self.call("PTPN11", "E76*", "P1", mutation_type="Nonsense_Mutation"),
                self.call("PTPN11", "E76K", "P1", variant_type="DNP", ref="CC", alt="TT"),                             # not a single-base substitution
                self.call("TET2", "Q1234K", "P1"),                                                                    # a gene of no hotspot category
                self.call("KRAS", "K117N", "P1"),                                                                     # a codon outside the categories
                self.call("PTPN11", "E76K", "P1", pos=1),                                                              # does not lift
                self.call("PTPN11", "E76K", "P1", build="GRCh36")]
        snv, indel, skipped = self.PA.alleles(rows, self.Lifter(), self.CATEGORIES)
        self.assertEqual((len(snv), len(indel)), (0, 0))
        self.assertEqual(skipped, {"no protein change": 1, "not a missense substitution or an in-frame indel": 2, "not in a hotspot category": 2, "not lifted to hg38": 1, "other build GRCh36": 1})

    def test_an_in_frame_indel_is_counted_by_its_protein_change_and_makes_no_site(self):
        rows = [self.call("FLT3", "I836del", "P1", mutation_type="In_Frame_Del", variant_type="DEL"), self.call("FLT3", "I836del", "P2", "s2", mutation_type="In_Frame_Del", variant_type="DEL"),
                self.call("FLT3", "I836del", "P2", "s1", mutation_type="In_Frame_Del", variant_type="DEL"),
                self.call("FLT3", "I836_M837insG", "P3", mutation_type="In_Frame_Ins", variant_type="INS")]                         # an in-frame insertion is an indel too
        snv, indel, skipped = self.PA.alleles(rows, self.Lifter(), self.CATEGORIES)
        self.assertEqual(len(snv), 0)
        self.assertEqual({k: len(v["patients"]) for k, v in indel.items()}, {("FLT3_TKD_D835/I836", "I836del"): 2, ("FLT3_TKD_D835/I836", "I836_M837insG"): 1})
        self.assertEqual(skipped, {})

    def test_the_table_has_counts_and_coordinates_and_no_patient_identifier(self):
        rows = [self.call("PTPN11", "E76K", "PATIENT-A", "s1"), self.call("PTPN11", "E76K", "PATIENT-B", "s2"), self.call("PTPN11", "E76K", "PATIENT-A", "s2"),      # three calls, two patients
                self.call("FLT3", "I836del", "PATIENT-C", "s1", mutation_type="In_Frame_Del", variant_type="DEL")]
        snv, indel, _ = self.PA.alleles(rows, self.Lifter(), self.CATEGORIES)
        table = self.PA.table(snv, indel)
        self.assertEqual(table[0], ["indel", "FLT3_TKD_D835/I836", "", "", "", "", "", "", "", "", "I836del", 1, "s1"])                     # sorted by kind, then category
        self.assertEqual(table[1], ["snv", "PTPN11_E76", "chr12", 1100, "C", "T", "chr12", 100, "C", "T", "E76K", 2, "s1,s2"])
        self.assertFalse(any("PATIENT" in str(cell) for row in table for cell in row))
        self.assertEqual(len(self.PA.HEAD), len(table[0]))

    def test_an_in_frame_deletion_is_an_anchored_one_whose_length_is_a_multiple_of_three(self):
        is_del = self.HD.is_deletion
        self.assertTrue(is_del("CATG", "C"))
        self.assertTrue(is_del("CGGCGGCTGTGGTGTGAGTCCGGGG", "C"))                                                      # SRSF2 P95_R102del: 24 bases
        for ref, alt in (("CATGA", "C"), ("CAT", "C"), ("CATG", "T"), ("C", "C"), ("C", "T"), ("CATG", "CA"), ("CATG", "CATGCAT"), ("C*TG", "C"), ("", ""), (None, None)):
            self.assertFalse(is_del(ref, alt), (ref, alt))

    def test_deletions_are_collected_by_category_name_and_specimen_and_only_for_hotspot_categories_with_an_rna_specimen(self):
        variants = [(["FLT3_TKD_D835/I836"], "I836del", "13", 100, "CATG", "C", "R1"), (["FLT3_TKD_D835/I836"], "I836del", "13", 100, "CATG", "C", "R2"),
                    (["FLT3_TKD_D835/I836"], "I836del", "13", 100, "CATG", "C", "R1"),                                  # the same specimen again
                    (["FLT3_TKD_D835/I836"], "I836del", "13", 100, "CATG", "C", None),                                  # no RNA specimen
                    (["TET2"], "Q1del", "4", 50, "CATG", "C", "R3"),                                                    # not a hotspot category
                    (["FLT3_TKD_D835/I836"], "D835Y", "13", 101, "C", "T", "R4"),                                       # a substitution
                    ([], "I836del", "13", 100, "CATG", "C", "R5")]
        found = self.HD.carriers(variants)
        self.assertEqual(found, {("FLT3_TKD_D835/I836", "I836del", "13", 100, "CATG", "C"): {"R1", "R2"}})

    def test_the_deletion_table_counts_donors_lifts_the_anchor_and_leaves_out_a_deletion_on_the_minus_strand(self):
        found = {("FLT3_TKD_D835/I836", "I836del", "13", 100, "CATG", "C"): {"R1", "R2", "R3"},
                 ("SRSF2", "P95_R102del", "chr9", 100, "CATG", "C"): {"R4"}}                                           # the made-up chain puts chromosome 9 on the minus strand
        rows, unlifted = self.HD.deletion_table(found, self.Lifter(), {"R1": "P1", "R2": "P1", "R3": "P2"}, {("FLT3_TKD_D835/I836", "I836del"): 9})
        self.assertEqual(unlifted, 1)
        self.assertEqual(rows, [("FLT3_TKD_D835/I836", "I836del", "chr13", 1100, "CATG", "C", "chr13", 100, "CATG", "C", 2, 3, 9)])    # donors 2, specimens 3
        self.assertEqual(self.HD.protein_name("p.I836del"), "I836del")
        self.assertEqual(self.HD.protein_name(None), "")

    def test_the_public_patients_of_a_deletion_are_those_of_its_row_of_the_allele_table_and_a_substitution_row_is_not_a_deletion(self):
        head = "kind\tcategory\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tprotein\tpatients\tstudies\n"
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "public_alleles.tsv")
            with open(path, "w", newline="") as fh:
                fh.write(head + "indel\tFLT3_TKD_D835/I836\t\t\t\t\t\t\t\t\tI836del\t9\taml_target_gdc\n" + "indel\tKRAS_G13\t\t\t\t\t\t\t\t\tG13dup\t2\taml_target_gdc\n"
                         + "snv\tPTPN11_E76\tchr12\t900\tG\tA\tchr12\t800\tG\tA\tE76K\t14\ts1\n")
            self.assertEqual(self.HD.public_counts(path), {("FLT3_TKD_D835/I836", "I836del"): 9, ("KRAS_G13", "G13dup"): 2})
            self.assertEqual(self.HD.public_counts(os.path.join(d, "none.tsv")), {})                                    # no table: no public support

    def test_the_catalogue_holds_the_beataml_sites_then_public_alleles_of_two_patients_then_the_deletion_hotspot(self):
        BC = self.BC
        site_head = "category\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tdonors\tspecimens\n"
        pub_head = "kind\tcategory\tchrom_hg38\tpos_hg38\tref_hg38\talt_hg38\tchrom_hg19\tpos_hg19\tref_hg19\talt_hg19\tprotein\tpatients\tstudies\n"
        del_head = "\t".join(["category", "name", "chrom_hg38", "pos_hg38", "ref_hg38", "alt_hg38", "chrom_hg19", "pos_hg19", "ref_hg19", "alt_hg19", "donors", "specimens", "public_patients"]) + "\n"
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "hotspot_sites.tsv"), "w", newline="") as fh:
                fh.write(site_head + "KRAS_Q61\tchr12\t300\tT\tA\tchr12\t200\tT\tA\t4\t5\n" + "U2AF1_S34\tchr21\t800\tG\tA\tchr21\t700\tG\tA\t1\t1\n")
            with open(os.path.join(d, "public_alleles.tsv"), "w", newline="") as fh:
                fh.write(pub_head
                         + "snv\tKRAS_Q61\tchr12\t300\tT\tA\tchr12\t200\tT\tA\tQ61H\t3\ts1\n"                          # a BeatAML site that public patients carry too
                         + "snv\tPTPN11_E76\tchr12\t900\tG\tA\tchr12\t800\tG\tA\tE76K\t14\ts1,s2\n"                   # public only, 14 patients: added
                         + "snv\tPTPN11_E76\tchr12\t901\tA\tC\tchr12\t801\tA\tC\tE76A\t1\ts1\n"                       # one patient only: not added
                         + "snv\tU2AF1_S34\tchr21\t850\tT\tC\t\t\t\t\tS34P\t2\ts1\n"                                 # public only, no hg19 position
                         + "indel\tFLT3_TKD_D835/I836\t\t\t\t\t\t\t\t\tI836del\t9\ts1\n")
            with open(os.path.join(d, "hotspot_deletions.tsv"), "w", newline="") as fh:
                fh.write(del_head + "FLT3_TKD_D835/I836\tI836del\tchr13\t28018497\tCATG\tC\tchr13\t28592634\tCATG\tC\t7\t8\t9\n"
                         + "SRSF2\tP95_R102del\tchr17\t76736853\tCGG\tC\tchr17\t74732935\tCGG\tC\t9\t9\t1\n")            # a deletion the catalogue does not scan
            before = BC.DATA
            BC.DATA = d
            try:
                sites = BC.hotspots()
            finally:
                BC.DATA = before
        self.assertEqual(sites, [
            {"category": "KRAS_Q61", "kind": "snv", "hg38": ["chr12", 300, "T", "A"], "hg19": ["chr12", 200, "T", "A"], "donors": 4, "public": 3},
            {"category": "U2AF1_S34", "kind": "snv", "hg38": ["chr21", 800, "G", "A"], "hg19": ["chr21", 700, "G", "A"], "donors": 1, "public": 0, "min_mapq": 0},
            {"category": "PTPN11_E76", "kind": "snv", "hg38": ["chr12", 900, "G", "A"], "hg19": ["chr12", 800, "G", "A"], "donors": 0, "public": 14},
            {"category": "U2AF1_S34", "kind": "snv", "hg38": ["chr21", 850, "T", "C"], "donors": 0, "public": 2, "min_mapq": 0},
            {"category": "FLT3_TKD_D835/I836", "kind": "deletion", "name": "I836del", "hg38": ["chr13", 28018497, "CATG", "C"], "donors": 7, "public": 9}])

    def test_the_catalogue_looks_for_the_deletion_in_hg38_only_and_keeps_it_out_of_the_substitution_positions(self):
        if not os.path.exists(R.CATALOGUE_PATH):
            self.skipTest("the catalogue is not built yet")
        cat = R.load_catalogue()
        snv = [s for s in cat["hotspots"] if s["kind"] == "snv"]
        self.assertEqual(cat["denovo"]["hot_positions"], sorted({"%s:%d" % (s["hg38"][0], s["hg38"][1]) for s in snv}))
        self.assertEqual(cat["version"], 4)

    # ---- the builders themselves, on the files the repository ships ---------------------------------------------------------------------------------------------------------
    STUDIES = ("aml_target_2018_pub", "aml_target_gdc", "aml_stjude_2024", "mnm_washu_2016")
    GENES = ("DNMT3A", "FLT3", "IDH1", "IDH2", "NRAS", "KRAS", "PTPN11", "SF3B1", "U2AF1", "KIT", "JAK2", "TP53", "SRSF2")

    def answer(self, patient, sample, protein="E76K", pos=100):
        """One mutation of cBioPortal's answer (SUMMARY projection) as build_public_alleles.calls() reads it; no patient id when `patient` is None."""
        x = {"sampleId": sample, "ncbiBuild": "GRCh37", "chr": "12", "startPosition": pos, "referenceAllele": "C", "variantAllele": "T", "proteinChange": protein,
             "mutationType": "Missense_Mutation", "variantType": "SNP"}
        if patient:
            x["patientId"] = patient
        return x

    def make_cache(self, folder, answers=None):
        """The folder of raw answers that calls(folder, offline=True) reads: the answer of the gene endpoint for every gene and a list of mutations for every (study, gene)."""
        for i, gene in enumerate(self.GENES):
            with open(os.path.join(folder, "gene_%s.json" % gene), "w") as fh:
                json.dump({"entrezGeneId": 100 + i}, fh)
        for study in self.STUDIES:
            for gene in self.GENES:
                with open(os.path.join(folder, "%s__%s.json" % (study, gene)), "w") as fh:
                    json.dump((answers or {}).get((study, gene), []), fh)

    def test_every_gene_of_a_hotspot_category_is_read_in_the_four_cohorts_and_in_no_other_cohort(self):
        with tempfile.TemporaryDirectory() as d:
            self.make_cache(d, {(s, g): [self.answer("%s/%s" % (s, g), "%s/%s-T" % (s, g), protein="X1Y")] for s in self.STUDIES for g in self.GENES})
            rows = self.PA.calls(d, offline=True)
        self.assertEqual({(r["study"], r["gene"]) for r in rows}, {(s, g) for s in self.STUDIES for g in self.GENES})
        self.assertEqual(len(rows), len(self.STUDIES) * len(self.GENES))
        self.assertNotIn("laml_tcga_pub", {r["study"] for r in rows})                                                   # TCGA-LAML checks the sites, so it must not choose them
        self.assertLessEqual({c.split("_")[0] for c in self.PA.hotspot_categories()}, set(self.GENES))              # every gene that has a hotspot category is one of them

    def test_a_call_keeps_the_fields_the_allele_table_is_made_from(self):
        with tempfile.TemporaryDirectory() as d:
            self.make_cache(d, {("aml_stjude_2024", "KRAS"): [dict(self.answer("P7", "P7-T", protein="G12D", pos=25245350), ncbiBuild="GRCh38", chr="12")]})
            rows = self.PA.calls(d, offline=True)
        self.assertEqual(rows, [{"gene": "KRAS", "study": "aml_stjude_2024", "patient": "P7", "build": "GRCh38", "chrom": "chr12", "pos": 25245350, "ref": "C", "alt": "T",
                                 "protein": "G12D", "type": "Missense_Mutation", "variant_type": "SNP"}])

    def test_a_patient_with_two_samples_and_a_patient_in_two_cohorts_is_one_patient_and_a_call_without_a_patient_id_falls_back_to_its_sample(self):
        with tempfile.TemporaryDirectory() as d:
            self.make_cache(d, {("aml_target_2018_pub", "PTPN11"): [self.answer("P1", "P1-a")], ("aml_target_gdc", "PTPN11"): [self.answer("P1", "P1-b")],            # the two TARGET releases share patients
                                ("mnm_washu_2016", "PTPN11"): [self.answer("P2", "P2-diagnosis"), self.answer("P2", "P2-relapse"), self.answer(None, "S3")]})
            rows = self.PA.calls(d, offline=True)
        self.assertEqual(sorted(r["patient"] for r in rows), ["P1", "P1", "P2", "P2", "S3"])                            # never the sample of a patient that has an id
        snv, _, _ = self.PA.alleles(rows, self.Lifter(), self.CATEGORIES)
        self.assertEqual(snv[("PTPN11_E76", "chr12", 1100, "C", "T")]["patients"], {"P1", "P2", "S3"})

    def test_an_answer_missing_from_the_cache_stops_an_offline_run_instead_of_asking_the_server(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(SystemExit):
                self.PA.calls(d, offline=True)

    def test_every_allele_seen_is_written_and_shows_its_commonest_protein_change_whatever_the_order_of_the_calls(self):
        rows = [self.call("PTPN11", "E76K", "A", "s1"), self.call("PTPN11", "E76K", "B", "s1"), self.call("PTPN11", "E76Q", "C", "s2"),                 # one allele (1100 C>T) named E76K twice, E76Q once
                self.call("PTPN11", "E76A", "D", "s3", pos=101, ref="A", alt="C"),                                                                  # an allele of one patient
                self.call("PTPN11", "E76G", "E", "s1", pos=102, ref="A", alt="G"), self.call("PTPN11", "E76V", "F", "s2", pos=102, ref="A", alt="G")]   # named once each: the later name
        tables = []
        for order in (rows, rows[::-1]):
            snv, _, _ = self.PA.alleles(order, self.Lifter(), self.CATEGORIES)
            tables.append(self.PA.table(snv, {}))
        self.assertEqual(tables[0], tables[1])
        by_position = {row[3]: row for row in tables[0]}
        self.assertEqual(by_position[1100][10:], ["E76K", 3, "s1,s2"])
        self.assertEqual(by_position[1101][10:], ["E76A", 1, "s3"])                                                    # written: the consumers apply their own minimum of patients
        self.assertEqual(by_position[1102][10:], ["E76V", 2, "s1,s2"])

    def test_the_shipped_catalogue_is_what_build_catalogue_makes_of_the_data_files_and_the_deletion_stays_out_of_the_substitution_filters(self):
        if not os.path.exists(R.CATALOGUE_PATH):
            self.skipTest("the catalogue is not built yet")
        built = json.loads(json.dumps(self.BC.build()))                                                                  # through json, as the file is written
        with open(R.CATALOGUE_PATH, encoding="utf-8") as fh:
            shipped = json.load(fh)
        self.assertEqual(sorted(built), sorted(shipped))
        for part in sorted(built):
            self.assertEqual(built[part], shipped[part], "%s differs from the shipped file: run scripts/rna_reads/build_catalogue.py" % part)
        self.assertEqual(built["version"], 4)
        self.assertEqual(built["rule"]["hotspot_deletion"], {"shift_before": 3, "shift_after": 3})
        deletions = [s for s in built["hotspots"] if s["kind"] == "deletion"]
        self.assertEqual([(s["category"], s["name"], s["hg38"]) for s in deletions], [("FLT3_TKD_D835/I836", "I836del", ["chr13", 28018497, "CATG", "C"])])
        self.assertEqual(sum(1 for s in built["hotspots"] if s["kind"] == "snv" and s["donors"] == 0), 12)                # the 12 alleles that only public patients carry
        self.assertFalse({"%s:%d" % (s["hg38"][0], s["hg38"][1]) for s in deletions} & set(built["denovo"]["hot_positions"]))      # a deletion's anchor is not a substitution hotspot position


if __name__ == "__main__":
    unittest.main(verbosity=2)
