"""A small reader for coordinate-sorted, indexed BAM files that needs nothing but the Python standard library.

It reads the BGZF blocks, the header and the BAI index, and returns the alignments that overlap a region. It is meant for counting the
reads that cover a handful of positions (a hotspot catalogue), not for scanning a whole file; it does not write anything and does not
need samtools. Alignments come back as `Read` tuples; helper functions turn one into the base it shows at a reference position, or
into its insertions and soft clips.

Positions here are 0-based and ends are exclusive, like the BAM file itself; the callers that talk about "chr2:208248388" convert.
Python 3.8 or later.
"""
import os
import struct
import zlib
from collections import OrderedDict, namedtuple

_SEQ_CODES = "=ACMGRSVTWYHKDBN"
_CIGAR_OPS = "MIDNSHP=X"
_BYTE_TO_BASES = [_SEQ_CODES[b >> 4] + _SEQ_CODES[b & 15] for b in range(256)]
_REF_CONSUMING = frozenset("MDN=X")
_QUERY_CONSUMING = frozenset("MIS=X")

FLAG_PAIRED = 0x1
FLAG_PROPER_PAIR = 0x2
FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_FIRST = 0x40
FLAG_SECOND = 0x80
FLAG_SECONDARY = 0x100
FLAG_QCFAIL = 0x200
FLAG_DUPLICATE = 0x400
FLAG_SUPPLEMENTARY = 0x800

# one alignment; `seq_raw` is the packed 4-bit sequence (decode with `bases()`), `qual` is the Phred bytes (0xFF = missing)
Read = namedtuple("Read", "qname flag ref_id pos end mapq cigar l_seq seq_raw qual")


class BamError(Exception):
    """The file is not a BAM this reader can use (not BGZF, truncated, no index when one was needed)."""


def reg2bins(beg, end):
    """The UCSC binning scheme of the BAM specification: every bin that can hold a read overlapping [beg, end)."""
    end -= 1
    bins = [0]
    for shift, offset in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
        bins.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
    return bins


def reg2bin(beg, end):
    """The bin a read covering [beg, end) is stored in."""
    end -= 1
    if beg >> 14 == end >> 14:
        return ((1 << 15) - 1) // 7 + (beg >> 14)
    if beg >> 17 == end >> 17:
        return ((1 << 12) - 1) // 7 + (beg >> 17)
    if beg >> 20 == end >> 20:
        return ((1 << 9) - 1) // 7 + (beg >> 20)
    if beg >> 23 == end >> 23:
        return ((1 << 6) - 1) // 7 + (beg >> 23)
    if beg >> 26 == end >> 26:
        return ((1 << 3) - 1) // 7 + (beg >> 26)
    return 0


class _BlockReader(object):
    """BGZF blocks by file offset, with a small cache of the ones just used."""

    def __init__(self, fh, cache_blocks=48):
        self.fh = fh
        self.cache = OrderedDict()
        self.cache_blocks = cache_blocks

    def block(self, coff):
        """(uncompressed bytes, offset of the next block) for the block starting at file offset `coff`; (b"", coff) at the end."""
        hit = self.cache.get(coff)
        if hit is not None:
            self.cache.move_to_end(coff)
            return hit
        self.fh.seek(coff)
        head = self.fh.read(12)
        if len(head) < 12:
            return b"", coff
        if head[0] != 0x1F or head[1] != 0x8B:
            raise BamError("not a BGZF file (bad gzip header at offset %d)" % coff)
        xlen = struct.unpack_from("<H", head, 10)[0]
        extra = self.fh.read(xlen)
        bsize = None
        i = 0
        while i + 4 <= len(extra):
            si1, si2, slen = extra[i], extra[i + 1], struct.unpack_from("<H", extra, i + 2)[0]
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", extra, i + 4)[0]
            i += 4 + slen
        if bsize is None:
            raise BamError("not a BGZF block (no BC field) at offset %d" % coff)
        total = bsize + 1
        cdata = self.fh.read(total - 12 - xlen - 8)
        self.fh.read(8)
        data = zlib.decompress(cdata, -15) if cdata else b""
        out = (data, coff + total)
        self.cache[coff] = out
        if len(self.cache) > self.cache_blocks:
            self.cache.popitem(last=False)
        return out


class _Cursor(object):
    """Sequential reading of the uncompressed BAM stream from a virtual offset."""

    def __init__(self, blocks, voffset):
        self.blocks = blocks
        self.coff = voffset >> 16
        self.buf, self.next_coff = blocks.block(self.coff)
        self.pos = voffset & 0xFFFF

    def voffset(self):
        if self.pos >= len(self.buf) and self.buf:
            return self.next_coff << 16
        return (self.coff << 16) | self.pos

    def read(self, n):
        out = []
        need = n
        while need > 0:
            if self.pos >= len(self.buf):
                if not self.buf:
                    break
                self.coff = self.next_coff
                self.buf, self.next_coff = self.blocks.block(self.coff)
                self.pos = 0
                if not self.buf:
                    break
                continue
            take = self.buf[self.pos:self.pos + need]
            out.append(take)
            self.pos += len(take)
            need -= len(take)
        return b"".join(out)


def _parse_cigar(raw):
    return [(_CIGAR_OPS[c & 15], c >> 4) for c in struct.unpack("<%dI" % (len(raw) // 4), raw)]


def _aligned_end(pos, cigar):
    end = pos
    for op, n in cigar:
        if op in _REF_CONSUMING:
            end += n
    return end


def _read_record(cur):
    """The next alignment from the cursor, or None at the end of the stream."""
    head = cur.read(4)
    if len(head) < 4:
        return None
    (size,) = struct.unpack("<i", head)
    body = cur.read(size)
    if len(body) < size:
        raise BamError("truncated BAM record")
    ref_id, pos, l_name, mapq, _bin, n_cig, flag, l_seq, _nref, _npos, _tlen = struct.unpack_from("<iiBBHHHiiii", body, 0)
    o = 32
    qname = body[o:o + l_name - 1].decode("ascii", "replace")
    o += l_name
    cigar = _parse_cigar(body[o:o + 4 * n_cig])
    o += 4 * n_cig
    sl = (l_seq + 1) // 2
    seq_raw = body[o:o + sl]
    o += sl
    qual = body[o:o + l_seq]
    return Read(qname, flag, ref_id, pos, _aligned_end(pos, cigar), mapq, cigar, l_seq, seq_raw, qual)


def bases(read):
    """The read sequence as a string of A, C, G, T, N ... (decoded from the packed form)."""
    s = "".join(_BYTE_TO_BASES[b] for b in read.seq_raw)
    return s[:read.l_seq]


class BamFile(object):
    """An open BAM file and its index.

    >>> with BamFile("x.bam") as bam:                       # looks for x.bam.bai or x.bai
    ...     for read in bam.fetch("chr2", 208248387, 208248388):
    ...         ...
    """

    def __init__(self, path, index_path=None):
        self.path = path
        self.fh = open(path, "rb")
        self._blocks = _BlockReader(self.fh)
        self.references = []
        self.text = ""
        self._index = None
        self._index_path = index_path
        try:
            self._read_header()
        except Exception:
            self.fh.close()
            raise
        self._ref_ids = {n: i for i, (n, _l) in enumerate(self.references)}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def close(self):
        try:
            self.fh.close()
        except Exception:
            pass

    # ---- header ----------------------------------------------------------------------------------------------------------
    def _read_header(self):
        cur = _Cursor(self._blocks, 0)
        magic = cur.read(4)
        if magic != b"BAM\x01":
            raise BamError("not a BAM file (missing the BAM magic bytes)")
        (l_text,) = struct.unpack("<i", cur.read(4))
        self.text = cur.read(l_text).decode("ascii", "replace").rstrip("\x00")
        (n_ref,) = struct.unpack("<i", cur.read(4))
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", cur.read(4))
            name = cur.read(l_name)[:-1].decode("ascii", "replace")
            (l_ref,) = struct.unpack("<i", cur.read(4))
            self.references.append((name, l_ref))
        self._first_record = cur.voffset()

    def reference_names(self):
        return [n for n, _l in self.references]

    def header_lines(self, tag):
        """The header lines that start with `@<tag>` as lists of 'KEY:value' fields (for @RG, @PG, @SQ ...)."""
        out = []
        for line in self.text.split("\n"):
            if line.startswith("@" + tag + "\t"):
                out.append(dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f))
        return out

    # ---- index -----------------------------------------------------------------------------------------------------------
    def _find_index(self):
        cands = [self._index_path] if self._index_path else [self.path + ".bai", os.path.splitext(self.path)[0] + ".bai"]
        for c in cands:
            if c and os.path.exists(c):
                return c
        return None

    def _load_index(self):
        if self._index is not None:
            return self._index
        p = self._find_index()
        if p is None:
            self._index = False
            return self._index
        with open(p, "rb") as fh:
            data = fh.read()
        if data[:4] != b"BAI\x01":
            raise BamError("%s is not a BAM index (.bai)" % p)
        o = 4
        (n_ref,) = struct.unpack_from("<i", data, o)
        o += 4
        index = []
        for _ in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", data, o)
            o += 4
            bins = {}
            for _b in range(n_bin):
                bin_id, n_chunk = struct.unpack_from("<Ii", data, o)
                o += 8
                chunks = [struct.unpack_from("<QQ", data, o + 16 * k) for k in range(n_chunk)]
                o += 16 * n_chunk
                bins[bin_id] = chunks
            (n_intv,) = struct.unpack_from("<i", data, o)
            o += 4
            intervals = list(struct.unpack_from("<%dQ" % n_intv, data, o)) if n_intv else []
            o += 8 * n_intv
            index.append((bins, intervals))
        self._index = index
        return self._index

    def has_index(self):
        return bool(self._load_index())

    # ---- reading ---------------------------------------------------------------------------------------------------------
    def fetch(self, chrom, start, end):
        """The alignments that overlap [start, end) on `chrom` (name as in the BAM header; use `resolve_name` for chr-less names)."""
        ref_id = self._ref_ids.get(chrom)
        if ref_id is None or end <= start:
            return
        index = self._load_index()
        if not index:
            # no index: scan the whole file (fine for small files and tests)
            cur = _Cursor(self._blocks, self._first_record)
            while True:
                r = _read_record(cur)
                if r is None:
                    return
                if r.ref_id == ref_id and r.pos < end and r.end > start:
                    yield r
                if r.ref_id > ref_id or (r.ref_id == ref_id and r.pos >= end):
                    if r.ref_id != -1:
                        return
            return
        if ref_id >= len(index):
            return
        bins, intervals = index[ref_id]
        min_off = intervals[start >> 14] if (start >> 14) < len(intervals) else (intervals[-1] if intervals else 0)
        chunks = []
        for b in reg2bins(start, end):
            for beg, cend in bins.get(b, ()):
                if cend > min_off:
                    chunks.append((max(beg, min_off) if beg < min_off else beg, cend))
        chunks.sort()
        merged = []
        for beg, cend in chunks:
            if merged and beg <= merged[-1][1]:
                if cend > merged[-1][1]:
                    merged[-1] = (merged[-1][0], cend)
            else:
                merged.append((beg, cend))
        for beg, cend in merged:
            cur = _Cursor(self._blocks, beg)
            while cur.voffset() < cend:
                r = _read_record(cur)
                if r is None:
                    break
                if r.ref_id != ref_id or r.pos >= end:
                    break
                if r.end > start:
                    yield r

    def resolve_name(self, chrom):
        """The header's name for a chromosome given with or without 'chr' ('chr5' / '5'; 'chrM' / 'MT')."""
        names = self._ref_ids
        c = str(chrom)
        alts = [c]
        bare = c[3:] if c.startswith("chr") else c
        alts += [bare, "chr" + bare]
        if bare in ("M", "MT"):
            alts += ["chrM", "MT", "M"]
        for a in alts:
            if a in names:
                return a
        return None

    def build(self):
        """'hg38', 'hg19' or None, from the length of chromosome 1 in the header."""
        for name, ln in self.references:
            if name in ("chr1", "1"):
                return {248956422: "hg38", 249250621: "hg19"}.get(ln)
        return None

    def aligner(self):
        """A short lower-case name of the aligner written in the @PG lines ('star', 'tophat', 'hisat2' ...), or ''."""
        names = " ".join((p.get("ID", "") + " " + p.get("PN", "")) for p in self.header_lines("PG")).lower()
        for key in ("star", "tophat", "hisat2", "hisat", "subread", "bwa", "minimap2", "gsnap"):
            if key in names:
                return key
        return ""


# ---- per-read helpers ----------------------------------------------------------------------------------------------------
def base_at(read, refpos):
    """What `read` shows at 0-based reference position `refpos`: (base, quality) for an aligned base, ('*', 0) for a deleted
    position, ('>', 0) for a position skipped by a splice (N), or None if the read does not cover the position at all."""
    if refpos < read.pos or refpos >= read.end:
        return None
    ref = read.pos
    q = 0
    for op, n in read.cigar:
        if op in "M=X":
            if ref <= refpos < ref + n:
                i = q + (refpos - ref)
                byte = read.seq_raw[i >> 1]
                base = _SEQ_CODES[byte >> 4] if i % 2 == 0 else _SEQ_CODES[byte & 15]
                qual = read.qual[i] if i < len(read.qual) else 0
                return base, qual
            ref += n
            q += n
        elif op == "I" or op == "S":
            q += n
        elif op == "D":
            if ref <= refpos < ref + n:
                return "*", 0
            ref += n
        elif op == "N":
            if ref <= refpos < ref + n:
                return ">", 0
            ref += n
    return None


def insertions(read):
    """[(reference position of the base before the insertion, length, inserted bases)] for each I operation."""
    out = []
    ref = read.pos
    q = 0
    seq = None
    for op, n in read.cigar:
        if op in "M=X":
            ref += n
            q += n
        elif op == "I":
            if seq is None:
                seq = bases(read)
            out.append((ref - 1, n, seq[q:q + n]))
            q += n
        elif op == "S":
            q += n
        elif op in "DN":
            ref += n
    return out


def soft_clips(read):
    """[(side, length, reference position of the junction, clipped bases)] for a clip at the start ('L') and at the end ('R').
    For 'L' the junction is the first aligned position; for 'R' it is the first position after the last aligned base."""
    out = []
    if not read.cigar:
        return out
    seq = None
    op, n = read.cigar[0]
    if op == "S":
        seq = bases(read)
        out.append(("L", n, read.pos, seq[:n]))
    op, n = read.cigar[-1]
    if op == "S" and len(read.cigar) > 1:
        if seq is None:
            seq = bases(read)
        out.append(("R", n, read.end, seq[len(seq) - n:]))
    return out


# ---- allele counts per position (what `samtools mpileup -q 20 -Q 20 -B` reports) --------------------------------------------
DEFAULT_EXCLUDE = FLAG_UNMAPPED | FLAG_SECONDARY | FLAG_QCFAIL | FLAG_DUPLICATE
_SLOT = {"A": 0, "C": 2, "G": 4, "T": 6}


class SiteCounts(object):
    """Reads that show each base at one position, by strand, plus deletions, splice skips and insertions after the position.

    `bases` is [A forward, A reverse, C forward, C reverse, G forward, G reverse, T forward, T reverse]."""
    __slots__ = ("bases", "dels", "skips", "ins", "dels_after")

    def __init__(self):
        self.bases = [0] * 8
        self.dels = 0                  # reads with a deleted base at this position
        self.skips = 0                 # reads that splice over this position
        self.ins = {}                  # {inserted bases: reads} for insertions right after this position
        self.dels_after = {}           # {length: reads} for deletions that start right after this position

    def count(self, base):
        """Reads showing `base` (both strands)."""
        i = _SLOT[base]
        return self.bases[i] + self.bases[i + 1]

    def strand(self, base):
        i = _SLOT[base]
        return self.bases[i], self.bases[i + 1]

    def depth(self):
        """Reads that show an A, C, G or T here (deletions and skips are not counted)."""
        return sum(self.bases)

    def insertion_reads(self, length=None):
        """Reads with an insertion right after this position (of exactly `length` bases when given)."""
        return sum(n for seq, n in self.ins.items() if length is None or len(seq) == length)

    def deletion_reads(self, length=None):
        """Reads whose deletion starts right after this position (of exactly `length` bases when given)."""
        return sum(n for ln, n in self.dels_after.items() if length is None or ln == length)


def _name_bit(qname):
    """The bit samtools (htslib 1.13 and later) takes from a read name to decide which mate keeps its base where two mates agree:
    khash's X31 string hash followed by Wang's integer hash, 32-bit, lowest bit."""
    h = ord(qname[0]) if qname else 0
    if h:
        for ch in qname[1:]:
            h = ((h << 5) - h + ord(ch)) & 0xFFFFFFFF
    k = h
    k = (k + (~(k << 15) & 0xFFFFFFFF)) & 0xFFFFFFFF
    k ^= k >> 10
    k = (k + ((k << 3) & 0xFFFFFFFF)) & 0xFFFFFFFF
    k ^= k >> 6
    k = (k + (~(k << 11) & 0xFFFFFFFF)) & 0xFFFFFFFF
    k ^= k >> 16
    return k & 1


def _tweak(a_base, a_qual, b_base, b_qual, a_keeps):
    """Qualities of two overlapping mates' bases at one position after samtools' overlap adjustment: (quality of a, quality of b).
    Bases that agree: the sum (at most 200) goes to the mate chosen by the read-name bit, the other drops to 0. Bases that
    disagree: the higher quality is kept at 0.8 times its value, the other drops to 0 (an exact tie follows the name bit)."""
    if a_base == b_base:
        s = a_qual + b_qual
        s = 200 if s > 200 else s
        return (s, 0) if a_keeps else (0, s)
    if a_qual > b_qual:
        return int(0.8 * a_qual), 0
    if a_qual < b_qual:
        return 0, int(0.8 * b_qual)
    return (int(0.8 * a_qual), 0) if a_keeps else (0, int(0.8 * b_qual))


def _bump(site, kind, key, step):
    d = site.ins if kind == "ins" else site.dels_after
    d[key] = d.get(key, 0) + step
    if d[key] == 0:
        del d[key]


def pileup(bam, chrom, start, end, min_mapq=20, min_baseq=20, exclude_flags=DEFAULT_EXCLUDE, overlap_once=True, skip_orphans=True):
    """{0-based position: SiteCounts} over [start, end) from the alignments of `bam` (a BamFile), the way `samtools mpileup -q <min_mapq>
    -Q <min_baseq> -B` counts them.

    Reads with a mapping quality below `min_mapq` or a flag in `exclude_flags` are ignored, and so are bases below `min_baseq`. Reads
    that are paired but not flagged as a proper pair (anomalous or orphan reads) are skipped unless `skip_orphans=False`. Where the
    two mates of a proper pair both show a base at a position, the fragment counts once, with samtools' rule for which mate keeps it
    (see `_tweak`); `overlap_once=False` counts every read instead. Deletions, splice skips and insertions are counted per read.
    The counts of deletions and skips do not follow samtools' base-quality rule and are not meant to match it."""
    out = {}
    if end <= start:
        return out
    pending = {}                                  # qname -> (end, {position: (base, quality, strand offset)}, {anchor: [[kind, key, counted], ...]})
    n_seen = 0

    def site_at(rp):
        s = out.get(rp)
        if s is None:
            s = out[rp] = SiteCounts()
        return s

    for read in bam.fetch(chrom, start, end):
        flag = read.flag
        if read.mapq < min_mapq or flag & exclude_flags:
            continue
        paired = flag & FLAG_PAIRED
        if skip_orphans and paired and not flag & FLAG_PROPER_PAIR:
            continue
        n_seen += 1
        if overlap_once and n_seen % 512 == 0:
            for k in [k for k, v in pending.items() if v[0] < read.pos]:
                del pending[k]
        seq = bases(read)
        qual = read.qual
        nq = len(qual)
        off = 1 if flag & FLAG_REVERSE else 0
        first = None
        mine = None
        if overlap_once and paired:
            first = pending.pop(read.qname, None)
            if first is None:
                mine = (read.end, {}, {})
        a_keeps = _name_bit(read.qname) if first is not None else 0
        ref = read.pos
        q = 0
        post_q = 0                                # quality of the last aligned base after the overlap adjustment (the anchor of an insertion)
        anchor_pos = -2
        for op, n in read.cigar:
            if op == "M" or op == "=" or op == "X":
                lo = ref if ref > start else start
                hi = ref + n if ref + n < end else end
                for rp in range(lo, hi):
                    i = q + (rp - ref)
                    b = seq[i]
                    qu = qual[i] if i < nq else 0
                    if first is not None and rp in first[1]:
                        pb, pq, poff = first[1][rp]
                        aq, bq = _tweak(pb, pq, b, qu, a_keeps)
                        was = pq >= min_baseq and pb in _SLOT
                        now = aq >= min_baseq and pb in _SLOT
                        if was != now:
                            site_at(rp).bases[_SLOT[pb] + poff] += 1 if now else -1
                        for ev in first[2].get(rp, ()):
                            if ev[2] != (aq >= min_baseq):
                                ev[2] = aq >= min_baseq
                                _bump(site_at(rp), ev[0], ev[1], 1 if ev[2] else -1)
                        qu = bq
                    elif mine is not None:
                        mine[1][rp] = (b, qu, off)
                    if qu >= min_baseq and b in _SLOT:
                        site_at(rp).bases[_SLOT[b] + off] += 1
                    post_q = qu
                    anchor_pos = rp
                ref += n
                q += n
                if hi < ref:                      # the block ends past the region: the base before the next operation is outside it
                    anchor_pos = -2
            elif op == "I":
                p = ref - 1
                if start <= p < end and q > 0 and anchor_pos == p:
                    ev = ["ins", seq[q:q + n], post_q >= min_baseq]
                    if ev[2]:
                        _bump(site_at(p), "ins", ev[1], 1)
                    if mine is not None:
                        mine[2].setdefault(p, []).append(ev)
                q += n
            elif op == "D":
                p = ref - 1
                if start <= p < end and anchor_pos == p:
                    ev = ["del", n, post_q >= min_baseq]
                    if ev[2]:
                        _bump(site_at(p), "del", n, 1)
                    if mine is not None:
                        mine[2].setdefault(p, []).append(ev)
                for rp in range(max(ref, start), min(ref + n, end)):
                    site_at(rp).dels += 1
                ref += n
            elif op == "N":
                for rp in range(max(ref, start), min(ref + n, end)):
                    site_at(rp).skips += 1
                ref += n
            elif op == "S":
                q += n
        if mine is not None and (mine[1] or mine[2]):
            pending[read.qname] = mine
    return out


if __name__ == "__main__":
    import sys
    with BamFile(sys.argv[1]) as b:
        print("build:", b.build(), "aligner:", b.aligner(), "references:", len(b.references), "index:", b.has_index())
        for rg in b.header_lines("RG")[:2]:
            print("RG:", rg)
        if len(sys.argv) > 4:
            n = 0
            for r in b.fetch(sys.argv[2], int(sys.argv[3]), int(sys.argv[4])):
                n += 1
            print("reads in region:", n)
