"""Tests of the dependency-free BAM reader (pipeline/amlmm/modalities/bam_reader.py).

The tests write small BAM files themselves (BGZF blocks, the BAM records, a BAI index) with a few bases per block so that reads cross
block boundaries, then read them back and compare with what was written."""
import os
import struct
import sys
import tempfile
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "amlmm", "modalities"))
import bam_reader as B

SEQ_CODES = "=ACMGRSVTWYHKDBN"
CIGAR_OPS = "MIDNSHP=X"


def _bgzf_block(data):
    comp = zlib.compressobj(6, zlib.DEFLATED, -15)
    c = comp.compress(data) + comp.flush()
    bsize = len(c) + 25
    head = bytes([31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0]) + struct.pack("<H", bsize)
    return head + c + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


def _bgzf(data, block_size):
    """(file bytes, starts of every block) with `block_size` uncompressed bytes per block, ending with the empty EOF block."""
    out = []
    starts = []
    pos = 0
    for i in range(0, len(data), block_size):
        blk = _bgzf_block(data[i:i + block_size])
        starts.append(pos)
        out.append(blk)
        pos += len(blk)
    out.append(_bgzf_block(b""))
    return b"".join(out), starts


def make_read(qname, ref_id, pos, cigar, seq, qual=None, flag=0, mapq=60):
    ops = [(int(n), o) for n, o in __import__("re").findall(r"(\d+)([MIDNSHP=X])", cigar)]
    end = pos + sum(n for n, o in ops if o in "MDN=X")
    qual = qual if qual is not None else [30] * len(seq)
    packed = bytearray()
    for i in range(0, len(seq), 2):
        hi = SEQ_CODES.index(seq[i])
        lo = SEQ_CODES.index(seq[i + 1]) if i + 1 < len(seq) else 0
        packed.append((hi << 4) | lo)
    name = qname.encode() + b"\x00"
    body = struct.pack("<iiBBHHHiiii", ref_id, pos, len(name), mapq, B.reg2bin(pos, max(end, pos + 1)), len(ops), flag, len(seq), -1, -1, 0)
    body += name + b"".join(struct.pack("<I", (n << 4) | CIGAR_OPS.index(o)) for n, o in ops) + bytes(packed) + bytes(qual)
    return struct.pack("<i", len(body)) + body, end


def write_bam(path, refs, reads, header_text="", block_size=150, index=True):
    """reads: list of (qname, ref_id, pos, cigar, seq[, qual, flag, mapq]) in coordinate order. Writes path and path + '.bai'."""
    head = b"BAM\x01" + struct.pack("<i", len(header_text)) + header_text.encode() + struct.pack("<i", len(refs))
    for name, ln in refs:
        head += struct.pack("<i", len(name) + 1) + name.encode() + b"\x00" + struct.pack("<i", ln)
    stream = bytearray(head)
    spans = []
    for r in reads:
        rec, end = make_read(*r)
        beg = len(stream)
        stream += rec
        spans.append((r[1], r[2], end, beg, len(stream)))
    data = bytes(stream)
    blob, starts = _bgzf(data, block_size)
    with open(path, "wb") as fh:
        fh.write(blob)

    def voff(u):
        k = u // block_size
        return (starts[k] << 16) | (u % block_size) if k < len(starts) else (len(blob) - 28) << 16

    if index:
        idx = struct.pack("<4si", b"BAI\x01", len(refs))
        for rid in range(len(refs)):
            bins, ivals = {}, {}
            for (r, pos, end, ub, ue) in spans:
                if r != rid:
                    continue
                b = B.reg2bin(pos, max(end, pos + 1))
                bins.setdefault(b, []).append((voff(ub), voff(ue)))
                for w in range(pos >> 14, (max(end, pos + 1) - 1 >> 14) + 1):
                    ivals.setdefault(w, voff(ub))
            idx += struct.pack("<i", len(bins))
            for b, ch in sorted(bins.items()):
                merged = [ch[0]]
                for c in ch[1:]:
                    if c[0] <= merged[-1][1]:
                        merged[-1] = (merged[-1][0], c[1])
                    else:
                        merged.append(c)
                idx += struct.pack("<Ii", b, len(merged)) + b"".join(struct.pack("<QQ", x, y) for x, y in merged)
            n_iv = (max(ivals) + 1) if ivals else 0
            idx += struct.pack("<i", n_iv)
            last = 0
            for w in range(n_iv):
                last = ivals.get(w, last)
                idx += struct.pack("<Q", last)
        with open(path + ".bai", "wb") as fh:
            fh.write(idx)


HEADER = "@HD\tVN:1.0\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chr2\tLN:242193529\n@RG\tID:rg1\tSM:aq-BA9999R\n@PG\tID:STAR\tPN:STAR\tVN:2.7.0f\n"
REFS = [("chr1", 248956422), ("chr2", 242193529)]


class ReaderTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.path = os.path.join(self.dir, "t.bam")

    def tearDown(self):
        import shutil
        shutil.rmtree(self.dir, ignore_errors=True)

    def reads(self):
        out = []
        for i in range(60):                                   # 60 reads along chr1, 5 000 bases apart, so they fall in several 16 kb windows
            out.append(("r%02d" % i, 0, 1000 + 5000 * i, "10M", "ACGTACGTAC"))
        out.append(("spl", 1, 100, "5M20N5M", "ACGTTACGGT"))
        out.append(("del", 1, 130, "4M3D4M", "ACGTACGT"))
        out.append(("ins", 1, 150, "4M2I4M", "ACGTGGACGT"))
        out.append(("clip", 1, 170, "3S7M", "TTTCCGGAAC"))
        return out

    def test_header_and_names(self):
        write_bam(self.path, REFS, self.reads(), HEADER)
        with B.BamFile(self.path) as bam:
            self.assertEqual(bam.references, REFS)
            self.assertEqual(bam.build(), "hg38")
            self.assertEqual(bam.aligner(), "star")
            self.assertEqual(bam.header_lines("RG")[0]["SM"], "aq-BA9999R")
            self.assertEqual(bam.resolve_name("2"), "chr2")
            self.assertEqual(bam.resolve_name("chr2"), "chr2")
            self.assertIsNone(bam.resolve_name("chr7"))

    def test_hg19_is_recognised_by_the_length_of_chromosome_1(self):
        write_bam(self.path, [("1", 249250621)], [("a", 0, 5, "5M", "ACGTA")], "@SQ\tSN:1\tLN:249250621\n@PG\tID:TopHat\tPN:tophat\n")
        with B.BamFile(self.path) as bam:
            self.assertEqual(bam.build(), "hg19")
            self.assertEqual(bam.aligner(), "tophat")

    def test_fetch_returns_the_overlapping_reads_across_block_boundaries(self):
        write_bam(self.path, REFS, self.reads(), HEADER, block_size=97)
        with B.BamFile(self.path) as bam:
            got = [r.qname for r in bam.fetch("chr1", 1000 + 5000 * 20 + 3, 1000 + 5000 * 20 + 4)]
            self.assertEqual(got, ["r20"])
            got = [r.qname for r in bam.fetch("chr1", 1000 + 5000 * 20 - 1, 1000 + 5000 * 23 + 2)]
            self.assertEqual(got, ["r20", "r21", "r22", "r23"])
            self.assertEqual([r.qname for r in bam.fetch("chr1", 0, 999)], [])
            self.assertEqual([r.qname for r in bam.fetch("chr1", 1010, 1011)], [])                # one past the end of r00

    def test_the_index_and_a_full_scan_agree(self):
        write_bam(self.path, REFS, self.reads(), HEADER, block_size=211)
        with B.BamFile(self.path) as indexed:
            self.assertTrue(indexed.has_index())
            for lo, hi in ((0, 400000), (96000, 100000), (1005, 1006), (299000, 310000)):
                a = [(r.qname, r.pos) for r in indexed.fetch("chr1", lo, hi)]
                os.rename(self.path + ".bai", self.path + ".bai.off")
                try:
                    with B.BamFile(self.path) as scan:
                        self.assertFalse(scan.has_index())
                        b = [(r.qname, r.pos) for r in scan.fetch("chr1", lo, hi)]
                finally:
                    os.rename(self.path + ".bai.off", self.path + ".bai")
                self.assertEqual(a, b, (lo, hi))

    def test_a_base_a_deletion_a_splice_an_insertion_and_a_clip(self):
        write_bam(self.path, REFS, self.reads(), HEADER)
        with B.BamFile(self.path) as bam:
            r = {x.qname: x for x in bam.fetch("chr2", 0, 1000)}
            self.assertEqual(B.base_at(r["spl"], 100), ("A", 30))
            self.assertEqual(B.base_at(r["spl"], 104), ("T", 30))          # last base before the skip
            self.assertEqual(B.base_at(r["spl"], 110), (">", 0))            # inside the 20-base splice
            self.assertEqual(B.base_at(r["spl"], 125), ("A", 30))           # first base after it: 100+5+20 = 125 (the sixth base of the read)
            self.assertEqual(B.base_at(r["spl"], 99), None)
            self.assertEqual(B.base_at(r["del"], 133), ("T", 30))           # last base before the 3-base deletion
            self.assertEqual(B.base_at(r["del"], 134), ("*", 0))
            self.assertEqual(B.base_at(r["del"], 136), ("*", 0))
            self.assertEqual(B.base_at(r["del"], 137), ("A", 30))           # first base after it
            self.assertEqual(B.insertions(r["ins"]), [(153, 2, "GG")])
            self.assertEqual(B.base_at(r["ins"], 154), ("A", 30))           # the inserted bases take no reference position
            self.assertEqual(B.soft_clips(r["clip"]), [("L", 3, 170, "TTT")])
            self.assertEqual(B.base_at(r["clip"], 170), ("C", 30))
            self.assertEqual(B.base_at(r["clip"], 169), None)

    def test_flags_and_mapping_quality_are_exposed(self):
        reads = [("a", 0, 10, "4M", "ACGT", [40, 40, 40, 40], B.FLAG_REVERSE | B.FLAG_DUPLICATE, 3)]
        write_bam(self.path, REFS, reads, HEADER)
        with B.BamFile(self.path) as bam:
            (r,) = list(bam.fetch("chr1", 0, 100))
            self.assertTrue(r.flag & B.FLAG_REVERSE)
            self.assertTrue(r.flag & B.FLAG_DUPLICATE)
            self.assertEqual(r.mapq, 3)
            self.assertEqual(list(r.qual), [40, 40, 40, 40])
            self.assertEqual(B.bases(r), "ACGT")

    def test_a_file_that_is_not_a_bam_is_refused_with_a_plain_message(self):
        with open(self.path, "wb") as fh:
            fh.write(b"this is a text file, not a BAM\n" * 20)
        with self.assertRaises(B.BamError):
            B.BamFile(self.path)

    def test_a_gzip_file_that_is_not_bgzf_is_refused(self):
        import gzip
        with gzip.open(self.path, "wb") as fh:
            fh.write(b"BAM\x01" + b"\x00" * 100)
        with self.assertRaises(B.BamError):
            B.BamFile(self.path)

    def test_reg2bins_contains_the_bin_of_every_read_that_overlaps(self):
        import random
        rnd = random.Random(1)
        for _ in range(300):
            pos = rnd.randint(0, 200_000_000)
            ln = rnd.randint(1, 5000)
            qs = rnd.randint(max(0, pos - 100), pos + ln - 1)
            self.assertIn(B.reg2bin(pos, pos + ln), B.reg2bins(qs, qs + 1))


class PileupTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.path = os.path.join(self.dir, "p.bam")

    def tearDown(self):
        import shutil
        shutil.rmtree(self.dir, ignore_errors=True)

    def pile(self, reads, start=100, end=110, **kw):
        write_bam(self.path, REFS, sorted(reads, key=lambda r: (r[1], r[2])), HEADER, block_size=131)
        with B.BamFile(self.path) as bam:
            return B.pileup(bam, "chr1", start, end, **kw)

    def test_bases_are_counted_by_strand_and_weak_reads_are_ignored(self):
        reads = [("f1", 0, 98, "10M", "TTAAAAAAAA"), ("f2", 0, 99, "10M", "TAAAAAAAAA"), ("f3", 0, 100, "10M", "AAAAAAAAAA"),
                 ("r1", 0, 95, "10M", "CCCCCGGCCC", None, B.FLAG_REVERSE), ("r2", 0, 100, "10M", "GGGGGGGGGG", None, B.FLAG_REVERSE),
                 ("lowq", 0, 100, "10M", "TTTTTTTTTT", [10] * 10),                                       # base quality 10: ignored
                 ("lowmq", 0, 100, "10M", "TTTTTTTTTT", None, 0, 5),                                     # mapping quality 5: ignored
                 ("dup", 0, 100, "10M", "TTTTTTTTTT", None, B.FLAG_DUPLICATE),
                 ("sec", 0, 100, "10M", "TTTTTTTTTT", None, B.FLAG_SECONDARY),
                 ("unm", 0, 100, "10M", "TTTTTTTTTT", None, B.FLAG_UNMAPPED)]
        site = self.pile(reads)[100]
        self.assertEqual(site.strand("A"), (3, 0))
        self.assertEqual(site.strand("G"), (0, 2))                                                        # r1 shows G at 100 (95..104 = CCCCCGGCCC), r2 shows G
        self.assertEqual(site.count("T"), 0)                                                              # low quality, low mapping quality, duplicate, secondary, unmapped
        self.assertEqual(site.depth(), 5)

    def test_nothing_is_counted_outside_the_region(self):
        pile = self.pile([("a", 0, 95, "20M", "A" * 20)], start=100, end=103)
        self.assertEqual(sorted(pile), [100, 101, 102])

    def test_mates_that_overlap_are_counted_once_and_the_better_base_wins(self):
        m1 = ("pair", 0, 100, "10M", "AAAAAAAAAA", [30] * 10, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST)
        m2 = ("pair", 0, 105, "10M", "AAAAATTTTT", [30] * 10, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_SECOND | B.FLAG_REVERSE)
        pile = self.pile([m1, m2], start=100, end=115)
        self.assertEqual(pile[103].depth(), 1)
        self.assertEqual(pile[106].depth(), 1)                                                          # covered by both mates, counted once
        self.assertEqual(pile[106].count("A"), 1)                                                       # the mates agree: the first one is kept
        self.assertEqual(pile[112].depth(), 1)
        both = self.pile([m1, m2], start=100, end=115, overlap_once=False)
        self.assertEqual(both[106].depth(), 2)
        # where the mates disagree the base with the higher quality is kept
        m3 = ("pair2", 0, 100, "10M", "AAAAAAAAAA", [25] * 10, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST)
        m4 = ("pair2", 0, 105, "10M", "CCCCCCCCCC", [35] * 10, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_SECOND | B.FLAG_REVERSE)
        pile = self.pile([m3, m4], start=100, end=115)
        self.assertEqual((pile[107].count("A"), pile[107].count("C")), (0, 1))
        self.assertEqual((pile[102].count("A"), pile[102].count("C")), (1, 0))

    def test_reads_of_an_anomalous_pair_are_skipped_unless_asked_for(self):
        reads = [("orphan", 0, 100, "10M", "ACGTACGTAC", None, B.FLAG_PAIRED | B.FLAG_FIRST), ("fine", 0, 100, "10M", "ACGTACGTAC", None, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST),
                 ("single", 0, 100, "10M", "ACGTACGTAC")]
        self.assertEqual(self.pile(reads)[100].depth(), 2)
        self.assertEqual(self.pile(reads, skip_orphans=False)[100].depth(), 3)

    def test_deletions_splice_skips_and_insertions(self):
        reads = [("d", 0, 98, "4M3D6M", "ACGTACGTAC"), ("n", 0, 100, "3M20N5M", "ACGTTACG"), ("i", 0, 99, "3M4I5M", "ACGTTTTAAAAA")]
        pile = self.pile(reads, start=98, end=125)
        self.assertEqual(pile[101].dels_after, {3: 1})                                                   # the base before the deletion carries it
        self.assertEqual(pile[101].deletion_reads(3), 1)
        self.assertEqual(pile[101].deletion_reads(2), 0)
        self.assertEqual(pile[103].dels, 1)                                                              # 98..101 aligned, 102..104 deleted
        self.assertEqual(pile[104].dels, 1)
        self.assertEqual(pile[110].skips, 1)                                                             # inside the 20-base splice
        self.assertEqual(pile[101].ins, {"TTTT": 1})                                                     # the base before the insertion carries it
        self.assertEqual(pile[101].insertion_reads(4), 1)
        self.assertEqual(pile[101].insertion_reads(3), 0)

    def test_an_insertion_or_deletion_seen_by_both_mates_is_counted_once_after_the_overlap_adjustment(self):
        # both mates cover the anchor base 101 and both carry the same 3-base deletion after it; the fragment counts once
        m1 = ("pair", 0, 98, "4M3D6M", "ACGTACGTAC", None, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST)
        m2 = ("pair", 0, 99, "3M3D6M", "CGTACGTAC", None, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_SECOND | B.FLAG_REVERSE)
        pile = self.pile([m1, m2], start=98, end=112)
        self.assertEqual(pile[101].deletion_reads(3), 1)
        both = self.pile([m1, m2], start=98, end=112, overlap_once=False)
        self.assertEqual(both[101].deletion_reads(3), 2)

    def test_a_pair_whose_first_mate_is_far_upstream_is_not_confused_with_a_later_pair(self):
        reads = []
        for k in range(1500):                                                                            # enough reads to trigger the periodic clean-up
            reads.append(("q%04d" % k, 0, 100, "10M", "ACGTACGTAC", None, B.FLAG_PAIRED | B.FLAG_PROPER_PAIR | B.FLAG_FIRST))
        pile = self.pile(reads, start=100, end=102)
        self.assertEqual(pile[100].depth(), 1500)

if __name__ == "__main__":
    unittest.main(verbosity=2)
