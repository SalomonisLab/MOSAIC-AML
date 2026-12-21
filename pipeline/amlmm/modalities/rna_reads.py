"""Mutation and fusion evidence from the patient's own RNA-seq reads.

The expression model (bulk_mutation_predictor) rates ~50 mutation categories from gene expression alone. When the patient's aligned
RNA reads (a coordinate-sorted, indexed BAM) are available, the reads themselves can show the mutation: a hotspot substitution is
seen in the reads that cover it, the NPM1 4-base insertion is an insertion in those reads, an FLT3 internal tandem duplication is a
run of soft-clipped reads that repeat the transcript, and a truncating variant in a loss-of-function gene is a nonsense,
frameshift or splice-site change that no population database lists. A fusion shows as reads that join the two genes: a read soft-clipped at the
end of one gene's exon whose clipped part is the start of the other gene's exon (inv(16), t(8;21), t(15;17) and the KMT2A rearrangements).

This module counts that evidence (`extract_evidence`) and folds it into the expression probability (`combine_probability`,
`apply_to_predictions`). It needs only the Python standard library (the BAM is read by `bam_reader`, which is checked against
`samtools mpileup`). The catalogue of sites and gene models (`rna_reads_catalogue.json`) and the likelihood ratios
(`rna_reads_rates.json`) are built from the BeatAML cohort by `scripts/rna_reads/`; nothing is fitted at run time.

A missense or in-frame change in the coding sequence of a loss-of-function gene is read the same way (`_missense_calls`): it is a second finding of the category
unless it is the change the category's own finding already shows (the same place, within one codon: `same_event`), and the pair (truncating finding, missense
finding) is one of six states, each with its own likelihood ratio. A missense change alone can make a mutation possible and never likely, because a read cannot
tell a driver from a harmless change.

A fusion finding (at least `found_min_fragments` fragments across one junction that is not background in the cohort) raises the fusion screen's
likelihood and never lowers it. A mutation finding is graded by its read support: a finding with many reads that are a large share of the reads at the site is
"strong", any other is "weak", and each grade has its own likelihood ratio, because they are right at very different rates. The reads
refine a likelihood the expression model gives. For a category the expression model cannot rate (its cross-validated AUROC is below 0.65: CBL and SMC1A) the reads
give a likelihood alone, from the share of BeatAML patients who carry the mutation and the same ratios, never above `READS_ONLY_CEILING`: the ratios of such a
category rest on a handful of carriers, so what the reads alone show is at most "possible". The other layers (treatment, drugs, survival) do not use such a rating.

Absence of reads counts as evidence against a mutation only for the profile it was measured on (hg38, STAR, 100 bp, paired); on
any other profile only a positive finding changes a probability, because another aligner or read length can fail to show a
mutation that is there (TopHat does not align the NPM1 insertion at all).
"""
import json
import math
import os
import re
import time

try:
    from . import bam_reader as B
except ImportError:                                       # run as a script from this folder
    import bam_reader as B

SCHEMA = 2
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CATALOGUE_PATH = os.path.join(PIPE, "rna_reads_catalogue.json")
RATES_PATH = os.path.join(PIPE, "rna_reads_rates.json")

LIKELY_AT = 0.5
# A likelihood the reads raise is shown as at most this. Against the exome labels the findings raised to this ceiling were right about 94% of
# the time in BeatAML cross-validation (the exome misses some real mutations, so the true share is higher) and 93% in TCGA-LAML.
MAX_PROBABILITY = 0.95
# What the reads alone can make of a category the expression model cannot rate: at most this, under the 50 percent of the word "likely" (a choice, not a fit: the ratios of
# CBL and SMC1A rest on 7 carriers each, and a rating that rests on so few should not claim more than "possible").
READS_ONLY_CEILING = 0.49
# The record of a category the expression model cannot rate starts like this (amlmm/bulk_predictor.py) and has no likelihood of its own.
WEAK_MODEL = "abstain: weak"
BEATAML_SOURCE = "bulk_rna (BeatAML-trained"
# Fewer soft-clipped reads than this in the fusion genes of a BAM: the alignment probably does not report soft clips (end-to-end or TopHat), so a fusion junction could not
# be seen. (In 510 BeatAML BAMs the lowest count is 96 and the median 8,872.) It only adds a note to the report; it changes no likelihood.
MIN_CLIPPED_READS = 50
TRUNCATING = ("nonsense", "frameshift", "splice_site", "start_lost")
MISSENSE_KINDS = ("missense", "inframe_ins", "inframe_del", "stop_lost")
MISSENSE_STATES = ("N", "Tw", "Ts", "M", "TwM", "TsM")        # no finding; truncating (weak, strong); missense only; both
_KIND_WORDS = {"missense": "missense change", "inframe_ins": "in-frame insertion", "inframe_del": "in-frame deletion", "stop_lost": "stop-lost change"}
# A missense finding at the place of the category's own finding is one change seen twice, not two: a hotspot substitution that the hotspot counter and the scan both
# report, or the substitution that the misaligned reads of an indel leave beside it. Same chromosome and at most this many bases apart (one codon).
SAME_EVENT_BASES = 3
_SITE_AT = re.compile(r"^(chr\w+):(\d+)")
_COMP = str.maketrans("ACGTN", "TGCAN")
_CODON = {}
for _i, _a in enumerate("TCAG"):
    for _j, _b in enumerate("TCAG"):
        for _k, _c in enumerate("TCAG"):
            _CODON[_a + _b + _c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * _i + 4 * _j + _k]


class RnaReadsError(Exception):
    """The reads cannot be used (no index, a build that is not recognised, ...); the message is written for the person running the analysis."""


# ---- catalogue and rates -------------------------------------------------------------------------------------------------
_CACHE = {}


def load_catalogue(path=None):
    p = path or CATALOGUE_PATH
    if p not in _CACHE:
        with open(p, "r", encoding="utf-8") as fh:
            _CACHE[p] = json.load(fh)
    return _CACHE[p]


def load_rates(path=None):
    p = path or RATES_PATH
    if p not in _CACHE:
        with open(p, "r", encoding="utf-8") as fh:
            _CACHE[p] = json.load(fh)
    return _CACHE[p]


# ---- the sequencing profile ----------------------------------------------------------------------------------------------
def read_profile(bam, catalogue):
    """What the reads were made and aligned with, and whether that is the profile the likelihood ratios were measured on."""
    build, aligner = bam.build(), bam.aligner()
    lengths, paired = [], 0
    if build in ("hg38", "hg19"):
        windows = [(site[build][0], int(site[build][1]) - 1, int(site[build][1])) for site in catalogue["hotspots"] if site.get(build)]
        if build == "hg38":
            windows += [(catalogue["npm1"]["chrom"], catalogue["npm1"]["window"][0] - 1, catalogue["npm1"]["window"][1]),
                        (catalogue["flt3"]["chrom"], catalogue["flt3"]["window"][0] - 1, catalogue["flt3"]["window"][1])]
            windows += [(m["chrom"], m["cds"][0][0] - 1, m["cds"][0][1]) for m in catalogue["denovo"]["genes"].values()]
        for chrom, lo, hi in windows:
            name = bam.resolve_name(chrom)
            if name is None:
                continue
            for read in bam.fetch(name, lo, hi):
                lengths.append(read.l_seq)
                paired += 1 if read.flag & B.FLAG_PAIRED else 0
            if len(lengths) >= 300:
                break
    lengths.sort()
    median = lengths[len(lengths) // 2] if lengths else None
    need = catalogue["rule"]["validated_profile"]
    is_paired = bool(lengths and paired / float(len(lengths)) >= need["min_paired_fraction"])
    validated = bool(build == need["build"] and aligner == need["aligner"] and median is not None and median >= need["min_read_length"] and is_paired)
    return {"build": build, "aligner": aligner or None, "read_length": median, "paired": is_paired, "validated": validated,
            "validated_profile": "%s, %s, reads of %d bases or more, paired" % (need["build"], need["aligner"].upper(), need["min_read_length"])}


# ---- hotspot substitutions -----------------------------------------------------------------------------------------------
def _hotspot_evidence(bam, catalogue, build):
    """One entry per hotspot category: the site of the category that the reads show best (a substitution: the reads that show the alternative base; a deletion hotspot: the
    reads whose deletion of the catalogued length starts right after a base of the window `rule.hotspot_deletion` around its anchor, as a share of the reads over the anchor)."""
    rule = catalogue["rule"]["hotspot"]
    q = catalogue["rule"]
    per_cat = {}
    for site in catalogue["hotspots"]:
        coord = site.get(build)
        if not coord:
            continue
        name = bam.resolve_name(coord[0])
        if name is None:
            continue
        pos0 = int(coord[1]) - 1
        deletion = site.get("kind") == "deletion"
        if deletion:
            span = q["hotspot_deletion"]
            lo, hi = pos0 - span["shift_before"], pos0 + len(coord[2]) + span["shift_after"] + 1
        else:
            lo, hi = pos0, pos0 + 1
        pile = B.pileup(bam, name, lo, hi, min_mapq=site.get("min_mapq", q["min_mapq"]), min_baseq=q["min_baseq"])
        sc = pile.get(pos0)
        cat = per_cat.setdefault(site["category"], {"depth": 0, "best": None})
        if sc is None:
            continue
        depth = sc.depth()
        cat["depth"] = max(cat["depth"], depth)
        if deletion:
            alt = sum(s.deletion_reads(len(coord[2]) - len(coord[3])) for s in pile.values())
            spanning = depth + sc.dels                        # the reads over the anchor: those that show its base and those that have it deleted (an aligner may put the deletion over it)
            ref = max(spanning - alt, 0)
            vaf = min(1.0, alt / float(spanning)) if spanning else 0.0
            label = "%s:%d %s" % (coord[0], coord[1], site["name"])
        else:
            alt, ref = sc.count(coord[3]), sc.count(coord[2])
            vaf = alt / float(alt + ref) if alt + ref else 0.0
            label = "%s:%d %s>%s" % (coord[0], coord[1], coord[2], coord[3])
        called = alt >= rule["min_alt"] and vaf >= rule["min_vaf"]
        cand = (1 if called else 0, alt, {"alt_reads": alt, "ref_reads": ref, "depth": depth, "vaf": round(vaf, 4), "site": label, "called": called})
        if cat["best"] is None or cand[:2] > cat["best"][:2]:
            cat["best"] = cand
    out = {}
    for cat, v in per_cat.items():
        best = v["best"][2] if v["best"] else {"alt_reads": 0, "ref_reads": 0, "depth": v["depth"], "vaf": 0.0, "site": None, "called": False}
        status = "positive" if best["called"] else ("negative" if v["depth"] >= rule["min_depth"] else "low_coverage")
        entry = {"source": "hotspot", "status": status, "alt_reads": best["alt_reads"], "depth": v["depth"], "vaf": best["vaf"], "site": best["site"]}
        out[cat] = entry
    return out


# ---- NPM1 exon 12 insertion ----------------------------------------------------------------------------------------------
def _npm1_evidence(bam, catalogue):
    n = catalogue["npm1"]
    rule = catalogue["rule"]["npm1"]
    name = bam.resolve_name(n["chrom"])
    if name is None:
        return {}
    lo, hi = n["anchors"]
    pile = B.pileup(bam, name, lo - 1, hi, min_mapq=catalogue["rule"]["min_mapq"], min_baseq=catalogue["rule"]["min_baseq"])
    ins = sum(sc.insertion_reads(n["insertion_length"]) for sc in pile.values())
    depth = max([sc.depth() for sc in pile.values()] or [0])
    vaf = ins / float(depth) if depth else 0.0
    called = ins >= rule["min_alt"] and vaf >= rule["min_vaf"]
    status = "positive" if called else ("negative" if depth >= rule["min_depth"] else "low_coverage")
    return {n["category"]: {"source": "npm1", "status": status, "alt_reads": ins, "depth": depth, "vaf": round(vaf, 4),
                            "site": "%s:%d-%d insertion of %d bases" % (n["chrom"], lo, hi, n["insertion_length"])}}


# ---- FLT3 internal tandem duplication ------------------------------------------------------------------------------------
class _Flt3(object):
    """FLT3 exons joined into transcript coordinates, so a duplication that crosses an exon junction is recognised."""

    def __init__(self, cat):
        self.chrom = cat["chrom"]
        self.exons = sorted((int(s), int(e), seq.upper()) for s, e, seq in cat["exons"])
        self.cdna = "".join(x[2] for x in self.exons)
        self.offsets, o = [], 0
        for s, e, seq in self.exons:
            self.offsets.append(o)
            o += len(seq)
        self.jm = tuple(cat["jm"])
        self.window = tuple(cat["window"])
        self.lo, self.hi = self.exons[0][0] - 5, self.exons[-1][1] + 5

    def to_cdna(self, g):
        """Transcript index of reference position g (1-based), or None when g is not in a listed exon."""
        for k, (s, e, _seq) in enumerate(self.exons):
            if s <= g <= e:
                return self.offsets[k] + (g - s)
        return None

    def dup_len(self, clip, side, junction_c, k=16, step=3, maxfiller=24):
        """Length of the tandem duplication (copy plus any filler bases) when the clipped bases repeat transcript sequence from before
        the junction, else 0. A clip can begin with a few novel filler bases, so probes are tried from several offsets."""
        n = len(clip)
        if n < k:
            return 0
        if side == "R":                      # the clip follows the aligned part; junction_c = transcript index of the first clipped base
            for s in range(0, min(maxfiller, n - k) + 1, step):
                i = self.cdna.find(clip[s:s + k])
                while i >= 0:
                    if 3 <= junction_c - i <= 900:
                        return junction_c - i + s
                    i = self.cdna.find(clip[s:s + k], i + 1)
        else:                                # the clip precedes the aligned part; junction_c = transcript index of the first aligned base
            for s in range(0, min(maxfiller, n - k) + 1, step):
                probe = clip[n - s - k:n - s]
                i = self.cdna.find(probe)
                while i >= 0:
                    e = i + k - 1
                    if 3 <= e - junction_c + 1 <= 900:
                        return e - junction_c + 1 + s
                    i = self.cdna.find(probe, i + 1)
        return 0


def _itd_evidence(bam, catalogue):
    cat = catalogue["flt3"]
    rule = catalogue["rule"]["itd"]
    name = bam.resolve_name(cat["chrom"])
    if name is None:
        return {}
    F = _Flt3(cat)
    lengths = {}
    depth = 0
    seen = set()
    for read in bam.fetch(name, F.window[0] - 1, F.window[1]):
        if read.flag & (B.FLAG_UNMAPPED | B.FLAG_SECONDARY | B.FLAG_QCFAIL | B.FLAG_SUPPLEMENTARY | B.FLAG_DUPLICATE) or read.mapq < catalogue["rule"]["min_mapq"] or not read.cigar:
            continue
        key = (read.qname, read.flag & B.FLAG_FIRST, read.flag & B.FLAG_SECOND, read.pos, tuple(read.cigar))
        if key in seen:
            continue
        seen.add(key)
        blocks, events, ref = [], [], read.pos + 1                 # 1-based inclusive blocks, like the SAM text the rule was written on
        qpos = 0
        for op, n in read.cigar:
            if op in "M=X":
                blocks.append((ref, ref + n - 1)); ref += n; qpos += n
            elif op == "I":
                events.append((ref - 1, n)); qpos += n
            elif op in "DN":
                ref += n
            elif op == "S":
                qpos += n
        if not blocks:
            continue
        first_clip = read.cigar[0][1] if read.cigar[0][0] == "S" else 0
        last_clip = read.cigar[-1][1] if read.cigar[-1][0] == "S" else 0
        aln_start, aln_end = blocks[0][0], blocks[-1][1]
        if not (aln_end >= F.lo and aln_start <= F.hi):
            continue
        hit = False
        for p, n in events:
            if F.jm[0] - 60 <= p <= F.jm[1] + 60 and n >= 6:
                lengths[n] = lengths.get(n, 0) + 1
                hit = True
        if any(b0 <= F.jm[1] and b1 >= F.jm[0] for b0, b1 in blocks):
            depth += 1
        if hit:
            continue
        seq = None
        if last_clip >= 12:
            c0 = F.to_cdna(aln_end)
            if c0 is not None:
                seq = B.bases(read)
                n = F.dup_len(seq[len(seq) - last_clip:], "R", c0 + 1)
                if n:
                    lengths[n] = lengths.get(n, 0) + 1
                    continue
        if first_clip >= 12:
            c0 = F.to_cdna(aln_start)
            if c0 is not None:
                seq = seq or B.bases(read)
                n = F.dup_len(seq[:first_clip], "L", c0)
                if n:
                    lengths[n] = lengths.get(n, 0) + 1
    ignore = set(rule["ignore_lengths"])
    usable = [(n, ln) for ln, n in lengths.items() if ln not in ignore]
    top_n, top_len = max(usable) if usable else (0, None)
    frac = top_n / float(depth) if depth else 0.0
    called = top_n >= rule["min_reads"] and frac >= rule["min_fraction"]
    status = "positive" if called else ("negative" if depth >= rule["min_depth"] else "low_coverage")
    return {cat["category"]: {"source": "itd", "status": status, "alt_reads": top_n, "depth": depth, "vaf": round(frac, 4), "itd_length": top_len,
                              "site": "%s:%d-%d tandem duplication" % (cat["chrom"], F.jm[0], F.jm[1])}}


# ---- de novo truncating variants in loss-of-function genes ---------------------------------------------------------------
class _Gene(object):
    """Consequence of a substitution or small indel in the canonical transcript of one driver gene (hg38)."""

    def __init__(self, name, model):
        self.name = name
        self.chrom = model["chrom"]
        self.strand = model["strand"]
        cds = [(int(s), int(e)) for s, e, _x in model["cds"]]
        self.cds = cds
        self.exons = sorted((int(s), int(e)) for s, e in model["exons"])
        self.base = {}
        for (s, e), (_s, _e, seq) in zip(cds, model["cds"]):          # the stored sequence runs from s - 3 to e + 3
            for k, b in enumerate(seq.upper()):
                self.base[s - 3 + k] = b
        order = sorted(cds) if self.strand == "+" else sorted(cds)[::-1]
        self.cds_pos, cdna, n = {}, [], 0
        for s, e in order:
            for g in (range(s, e + 1) if self.strand == "+" else range(e, s - 1, -1)):
                self.cds_pos[g] = n
                b = self.base[g]
                cdna.append(b if self.strand == "+" else b.translate(_COMP))
                n += 1
        self.cdna = "".join(cdna)
        self.splice = set()
        for k, (s, e) in enumerate(self.exons):
            if k > 0:
                self.splice.update((s - 1, s - 2))
            if k < len(self.exons) - 1:
                self.splice.update((e + 1, e + 2))

    def snv(self, pos, ref, alt):
        """('missense'|'nonsense'|'synonymous'|'start_lost'|'stop_lost'|'splice_site'|'intron'|'refmismatch'|'utr', amino-acid change)"""
        if pos in self.cds_pos:
            idx = self.cds_pos[pos]
            ci = idx // 3
            c = self.cdna[3 * ci:3 * ci + 3]
            if len(c) < 3:
                return "utr", ""
            a = alt if self.strand == "+" else alt.translate(_COMP)
            r = ref if self.strand == "+" else ref.translate(_COMP)
            if c[idx % 3] != r:
                return "refmismatch", ""
            c2 = c[:idx % 3] + a + c[idx % 3 + 1:]
            aa1, aa2 = _CODON.get(c, "?"), _CODON.get(c2, "?")
            if aa1 == aa2:
                return "synonymous", ""
            if aa2 == "*":
                return "nonsense", "%s%d*" % (aa1, ci + 1)
            if ci == 0 and self.cdna[:3] == "ATG":            # WT1's model starts at an upstream CUG codon: a change there is not a lost start
                return "start_lost", ""
            if aa1 == "*":
                return "stop_lost", ""
            return "missense", "%s%d%s" % (aa1, ci + 1, aa2)
        if pos in self.splice:
            return "splice_site", ""
        return "intron", ""

    def indel(self, pos, length, is_ins):
        """`pos` is the base before the insertion / before the deleted bases. Only the effect on the reading frame is judged."""
        inside = (pos in self.cds_pos) or ((pos + 1) in self.cds_pos)
        near_splice = any(p in self.splice for p in (pos, pos + 1, pos + 2 if not is_ins else pos + 1))
        if not inside and not near_splice:
            return "intron"
        if near_splice and not inside:
            return "splice_site"
        return "frameshift" if length % 3 else ("inframe_ins" if is_ins else "inframe_del")


def _bases(n):
    return "1 base" if n == 1 else "%d bases" % n


def _denovo_candidates(bam, catalogue, only=None):
    """{gene: ([candidates], mean depth over the coding bases)} - every truncating, missense or in-frame change with enough reads that the population
    database does not list. A candidate is (reads, fraction, depth, key, description, kind, amino-acid change). The cohort filter (`_denovo_calls`,
    `_missense_calls`) is applied afterwards, so the candidates of a whole cohort can be used to find the changes that recur."""
    dn = catalogue["denovo"]
    rule = catalogue["rule"]["denovo"]
    q = catalogue["rule"]
    exclude = dn["exclude_set"]
    out = {}
    for gname, model in dn["genes"].items():
        if only is not None and gname not in only:
            continue
        name = bam.resolve_name(model["chrom"])
        if name is None:
            continue
        chrom = model["chrom"]
        gene = _Gene(gname, model)
        total_depth = 0
        cds_len = sum(e - s + 1 for s, e in gene.cds)
        cands = []
        for (s, e) in gene.cds:
            pile = B.pileup(bam, name, s - 4, e + 3, min_mapq=q["min_mapq"], min_baseq=q["min_baseq"])
            for pos0, sc in pile.items():
                pos = pos0 + 1
                depth = sc.depth()
                if s <= pos <= e:
                    total_depth += depth
                if depth < rule["min_depth"]:
                    continue
                ref = gene.base.get(pos)
                if ref is not None:
                    for b in "ACGT":
                        if b == ref:
                            continue
                        n = sc.count(b)
                        if n < rule["min_alt"]:
                            continue
                        vaf = n / float(depth)
                        f, r = sc.strand(b)
                        if vaf < rule["min_vaf"] or (rule["both_strands"] and (f < 1 or r < 1)):
                            continue
                        kind, aa = gene.snv(pos, ref, b)
                        if kind not in TRUNCATING and kind not in MISSENSE_KINDS:
                            continue
                        if kind == "splice_site" and (n < rule["splice_min_alt"] or vaf < rule["splice_min_vaf"]):
                            continue
                        key = "snv:%s:%d:%s>%s" % (chrom, pos, ref, b)
                        if key in exclude:
                            continue
                        cands.append((n, round(vaf, 4), depth, key, "%s:%d %s>%s %s%s" % (chrom, pos, ref, b, kind.replace("_", " "), (" " + aa) if aa else ""),
                                      kind, aa))
                for seq, n in sc.ins.items():
                    if n >= rule["min_alt"] and n / float(depth) >= rule["min_vaf"]:
                        kind = gene.indel(pos, len(seq), True)
                        if kind in TRUNCATING or kind in MISSENSE_KINDS:
                            cands.append((n, round(n / float(depth), 4), depth, "ins:%s:%d:%s" % (chrom, pos, seq),
                                          "%s:%d insertion of %s (%s)" % (chrom, pos, _bases(len(seq)), kind.replace("_", " ")), kind, ""))
                for ln, n in sc.dels_after.items():
                    if n >= rule["min_alt"] and n / float(depth) >= rule["min_vaf"]:
                        kind = gene.indel(pos, ln, False)
                        if kind in TRUNCATING or kind in MISSENSE_KINDS:
                            cands.append((n, round(n / float(depth), 4), depth, "del:%s:%d:%d" % (chrom, pos, ln),
                                          "%s:%d deletion of %s (%s)" % (chrom, pos, _bases(ln), kind.replace("_", " ")), kind, ""))
        out[gname] = (cands, total_depth / float(cds_len) if cds_len else 0.0)
    return out


def _denovo_calls(found, catalogue):
    """Evidence per category from the candidates: a candidate that the cohort filter lists (a change seen in at least 1 percent of the
    BeatAML specimens, i.e. an alignment artefact or an unlisted polymorphism) does not count unless it sits on a hotspot of the catalogue."""
    dn = catalogue["denovo"]
    rule = catalogue["rule"]["denovo"]
    out = {}
    for gname, (cands, mean_depth) in found.items():
        chrom = dn["genes"][gname]["chrom"]
        keep = []
        for c in cands:
            if len(c) > 5 and c[5] not in TRUNCATING:             # a missense or in-frame candidate (`_missense_calls`); a candidate of an older file has no kind
                continue
            parts = c[3].split(":")
            at = "%s:%s" % (parts[1], parts[2])
            if c[3] in dn["blacklist_set"] and at not in dn["hot_set"]:
                continue
            keep.append(c)
        cat = dn["categories"][gname]
        if keep:
            n, vaf, depth, _key, label = max(keep)[:5]
            out[cat] = {"source": "denovo", "status": "positive", "alt_reads": n, "depth": depth, "vaf": vaf, "site": label, "gene_depth": round(mean_depth, 1)}
        else:
            out[cat] = {"source": "denovo", "status": "negative" if mean_depth >= rule["min_gene_depth"] else "low_coverage", "alt_reads": 0,
                        "depth": None, "vaf": 0.0, "site": None, "gene_depth": round(mean_depth, 1)}
    return out


def _aa_position(aa):
    """The number in an amino-acid change such as 'R882H' (None when there is none)."""
    digits = ""
    for ch in (aa or "")[1:]:
        if not ch.isdigit():
            break
        digits += ch
    return int(digits) if digits else None


def _site_at(site):
    """(chromosome, first position) at the start of a finding's site label ('chr17:7673773 G>A', 'chr4:105234 deletion of 2 bases (frameshift)'), None when it has none."""
    m = _SITE_AT.match(site or "")
    return (m.group(1), int(m.group(2))) if m else None


def same_event(site_a, site_b, bases=SAME_EVENT_BASES):
    """True when two findings of one category sit at the same place: the same chromosome and at most `bases` bases apart (one codon). The reads show one change, however
    many ways the counters report it."""
    a, b = _site_at(site_a), _site_at(site_b)
    return bool(a and b and a[0] == b[0] and abs(a[1] - b[1]) <= bases)


def _scope_words(spec):
    """What the scan of one category looks for, in the words of the report (so `describe` says only what was searched). A codon limit (`codons`) leaves out every change that
    has no amino-acid position, in-frame insertions and deletions and stop-lost changes among them (`_missense_calls`), so with it only missense changes are searched."""
    kinds = spec.get("kinds") or MISSENSE_KINDS
    if "missense" not in kinds:
        words = "in-frame or stop-lost change"
    elif "codons" in spec or kinds == ["missense"]:
        words = "missense change"
    else:
        words = "missense or in-frame change"
    if "codons" in spec:
        words += " in codons %d to %d" % (spec["codons"][0], spec["codons"][1])
    if spec.get("exclude_codons"):
        words += " outside codon%s %s" % ("s" if len(spec["exclude_codons"]) > 1 else "", ", ".join(str(c) for c in spec["exclude_codons"]))
    return words


def _missense_calls(found, catalogue):
    """Evidence per category from the scan of missense and in-frame changes in the coding sequence: {category: {"status": "positive"|"negative"|
    "low_coverage", "alt_reads", "depth", "vaf", "site", "kind", "gene_depth", "scope"}}. The categories and what counts for each (the kinds of change, a codon
    the category leaves out, the codons it is limited to) are `catalogue["denovo"]["missense"]`; `scope` says it in words. A change listed in the population database is not a
    candidate (`_denovo_candidates`) and a change the cohort filter lists (seen in at least 1 percent of the BeatAML specimens) does not count, with no
    exception for hotspots: a hotspot is a category of its own."""
    dn = catalogue["denovo"]
    ms = dn.get("missense")
    if not ms:
        return {}
    rule = catalogue["rule"]["denovo"]
    out = {}
    for cat, spec in ms["categories"].items():
        if spec["gene"] not in found:
            continue
        cands, mean_depth = found[spec["gene"]]
        scope = _scope_words(spec)
        keep = []
        for c in cands:
            if len(c) < 7 or c[5] not in spec["kinds"] or c[3] in dn["blacklist_set"]:
                continue
            pos = _aa_position(c[6])
            if pos is not None and pos in spec.get("exclude_codons", ()):
                continue
            if "codons" in spec and (pos is None or not (spec["codons"][0] <= pos <= spec["codons"][1])):
                continue
            keep.append(c)
        if keep:
            n, vaf, depth, _key, label, kind, _aa = max(keep)
            out[cat] = {"status": "positive", "alt_reads": n, "depth": depth, "vaf": vaf, "site": label, "kind": kind, "gene_depth": round(mean_depth, 1), "scope": scope}
        else:
            out[cat] = {"status": "negative" if mean_depth >= rule["min_gene_depth"] else "low_coverage", "alt_reads": 0, "depth": None, "vaf": 0.0, "site": None,
                        "kind": None, "gene_depth": round(mean_depth, 1), "scope": scope}
    return out


def _denovo_evidence(bam, catalogue, only=None):
    return _denovo_calls(_denovo_candidates(bam, catalogue, only), catalogue)


def _prepare(catalogue):
    """Sets built once from the catalogue lists."""
    dn = catalogue["denovo"]
    if "exclude_set" not in dn:
        dn["exclude_set"] = set(dn["exclude"])
        dn["blacklist_set"] = set(dn["blacklist"])
        dn["hot_set"] = set(dn["hot_positions"])
    return catalogue


# ---- fusion junctions ----------------------------------------------------------------------------------------------------
def _revcomp(s):
    return s.translate(_COMP)[::-1]


class _Fusions(object):
    """The junction sequences of the fusion categories, built once from the exons of the catalogue.

    For every junction "A:i|B:j" (exon i of the 5' gene A spliced to exon j of the 3' gene B) the k bases centred on the junction of the two spliced
    transcripts are listed, and the same bases shifted by each of the catalogue's shifts, on both strands. A read that is soft-clipped by at least
    `min_clip` bases and contains one of them is a candidate; it crosses the junction when the whole read then agrees with the junction transcript
    around it (at most `max_mismatches` different bases), which rules out a read that shares only a few bases with the junction."""

    def __init__(self, cat):
        f, rule = cat["fusions"], cat["rule"]["fusion"]
        self.k = rule["k"]
        self.half = self.k // 2
        self.min_clip = rule["min_clip"]
        self.found_min = rule["found_min_fragments"]
        self.max_mismatch = rule.get("max_mismatches")                  # None: a k-mer match alone counts
        self.span = rule.get("span", 150)                               # bases of each transcript kept either side of a junction to compare a read with
        spliced = {}
        for g, m in f["genes"].items():
            seq, ends, n = [], [], 0
            for _no, _start, _end, s in m["exons"]:
                seq.append(s)
                n += len(s)
                ends.append(n)
            spliced[g] = ("".join(seq), ends)
        self.transcripts = {g: v[0] for g, v in spliced.items()}
        excluded = set(f["excluded"])
        self.labels, self.category, self.kmers, self.junctions = [], [], {}, []
        for category, specs in f["categories"].items():
            for spec in specs:
                a, b = spec.split(">")
                sa, ea = spliced[a]
                sb, eb = spliced[b]
                for i in range(len(ea)):                              # exon i + 1 of the 5' gene ends the transcript part kept
                    for j in range(len(eb)):                          # the 3' gene continues with exon j + 1
                        label = "%s:%d|%s:%d" % (a, i + 1, b, j + 1)
                        cut_a = ea[i]
                        cut_b = eb[j - 1] if j > 0 else 0
                        if label in excluded or cut_a < self.half or len(sb) - cut_b < self.half:
                            continue
                        junction = sa[:cut_a] + sb[cut_b:]
                        pid = len(self.labels)
                        for shift in rule["shifts"]:
                            c = cut_a + shift
                            km = junction[c - self.half:c + self.half]
                            if len(km) != self.k or "N" in km:
                                continue
                            for rev, s_ in ((False, km), (True, _revcomp(km))):
                                hit = self.kmers.setdefault(s_, [])
                                if not hit or hit[-1][0] != pid:
                                    hit.append((pid, rev, shift))
                        self.labels.append(label)
                        self.category.append(category)
                        self.junctions.append((a, cut_a, b, cut_b))
        # the exon windows to read, with 5 bases of flank (the flank catches a read that ends just outside an exon)
        self.windows = [(m["chrom"], max(1, s - 5), e + 5) for m in f["genes"].values() for _no, s, e, _seq in m["exons"]]


def _agrees(fx, seq, p, pid, rev, shift):
    """Does the whole read agree with the junction transcript around the k-mer found at index p (at most `max_mismatches` different bases)?"""
    a, cut_a, b, cut_b = fx.junctions[pid]
    left = fx.transcripts[a][max(0, cut_a - fx.span):cut_a]
    local = left + fx.transcripts[b][cut_b:cut_b + fx.span]
    if rev:                                                           # the read holds the reverse complement of the junction: compare its reverse complement
        seq, p = _revcomp(seq), len(seq) - fx.k - p
    off = len(left) + shift - fx.half - p                             # read[i] stands over local[off + i]
    bad = 0
    for i, base in enumerate(seq):
        j = off + i
        if 0 <= j < len(local) and base != local[j] and base != "N":
            bad += 1
            if bad > fx.max_mismatch:
                return False
    return True


def _fusion_index(catalogue):
    if "_fusion_index" not in catalogue:
        catalogue["_fusion_index"] = _Fusions(catalogue)
    return catalogue["_fusion_index"]


def _fusion_pair_text(label):
    a, b = label.split("|")
    (ga, ea), (gb, eb) = a.split(":"), b.split(":")
    return "%s exon %s to %s exon %s" % (ga, ea, gb, eb)


def _fusion_evidence(bam, catalogue, keep_pairs=False):
    """Count, for every fusion category, the reads that cross one of its junctions.

    Reads that overlap an exon of one of the fusion genes, are soft-clipped by at least `min_clip` bases and contain a junction sequence are counted by
    distinct fragment (read name): a pair of mates counts once. A category's finding is its best junction: {"status": "positive" when it has at least
    `found_min_fragments` fragments, else "none", "pair", "fragments", "starts" (distinct alignment starts among them)}. Absence of junction reads says
    little (reads of a fusion may not cross the junction in this alignment), so only a positive finding is used."""
    fx = _fusion_index(catalogue)
    support = {}                                                      # junction id -> {fragment name: alignment start}
    seen = set()
    clipped = 0
    for chrom, lo, hi in fx.windows:
        name = bam.resolve_name(chrom)
        if name is None:
            continue
        for read in bam.fetch(name, lo - 1, hi):
            if read.flag & B.DEFAULT_EXCLUDE or not read.cigar:
                continue
            key = (read.qname, read.flag & (B.FLAG_FIRST | B.FLAG_SECOND), read.pos)
            if key in seen:
                continue
            seen.add(key)
            first, last = read.cigar[0], read.cigar[-1]
            if not ((first[0] == "S" and first[1] >= fx.min_clip) or (last[0] == "S" and last[1] >= fx.min_clip)):
                continue
            clipped += 1
            seq = B.bases(read)
            for p in range(len(seq) - fx.k + 1):
                hit = fx.kmers.get(seq[p:p + fx.k])
                if hit:
                    for pid, rev, shift in hit:
                        if read.qname in support.get(pid, ()):
                            continue                                  # this fragment already counts for this junction
                        if fx.max_mismatch is None or _agrees(fx, seq, p, pid, rev, shift):
                            support.setdefault(pid, {})[read.qname] = read.pos
    best = {}
    for pid in sorted(support):                                       # ties go to the earlier junction, so the result does not depend on read order
        n = len(support[pid])
        cat = fx.category[pid]
        if cat not in best or n > best[cat][0]:
            best[cat] = (n, pid)
    cats = {}
    for cat in sorted(set(fx.category)):
        n, pid = best.get(cat, (0, None))
        entry = {"source": "fusion", "status": "positive" if n >= fx.found_min else "none", "pair": fx.labels[pid] if pid is not None else None,
                 "fragments": n, "starts": len(set(support[pid].values())) if pid is not None else 0}
        entry["site"] = _fusion_pair_text(entry["pair"]) if entry["pair"] else None
        cats[cat] = entry
    out = {"scanned": True, "clipped_reads": clipped, "categories": cats}
    if keep_pairs:
        out["pairs"] = {fx.labels[pid]: len(q) for pid, q in support.items()}
    return out


# ---- the whole extraction ------------------------------------------------------------------------------------------------
def extract_evidence(bam_path, catalogue=None, index_path=None, sources=("hotspot", "npm1", "itd", "denovo", "fusion"), progress=None, keep_candidates=False):
    """Count the RNA-read evidence for every category of the catalogue in one BAM; returns a JSON-ready dict.

    {"schema", "catalogue_version", "profile": {...}, "categories": {category: {"source", "status": "positive"|"negative"|"low_coverage",
    "alt_reads", "depth", "vaf", "site", ...}}, "missense": {"scanned", "categories": {category: {"status": "positive"|"negative"|"low_coverage", "alt_reads",
    "depth", "vaf", "site", "kind"}}}, "fusions": {"scanned", "clipped_reads", "categories": {category: {"status": "positive"|"none", "pair", "fragments",
    ...}}}, "notes": [...], "seconds"}. With `keep_candidates` the candidates of every gene (before the cohort filter) and the fragments of every junction
    pair are returned too, which is how the cohort filters are built from a cohort."""
    t0 = time.time()
    cat = _prepare(catalogue or load_catalogue())
    notes = []
    candidates = {}
    fusion_out = {}
    missense_out = {}
    say = progress or (lambda *_a: None)
    try:
        bam = B.BamFile(bam_path, index_path=index_path)
    except B.BamError as exc:
        raise RnaReadsError("This file cannot be read as a BAM alignment file: %s. A CRAM file or an unsorted file is not supported." % exc)
    with bam:
        if not bam.has_index():
            raise RnaReadsError("No index found next to the BAM (expected %s.bai). Create it with `samtools index` so the reads at a few hundred "
                                "positions can be read without scanning the whole file." % os.path.basename(bam_path))
        profile = read_profile(bam, cat)
        build = profile["build"]
        evidence = {}
        if build not in ("hg38", "hg19"):
            notes.append("The genome build was not recognised from the header (chromosome 1 length); no RNA-read evidence was counted.")
            sources = ()
        steps = []
        if "hotspot" in sources:
            steps.append(("hotspot substitutions", lambda: _hotspot_evidence(bam, cat, build)))
        scans = [s_ for s_ in ("npm1", "itd", "denovo") if s_ in sources]
        if scans and not (profile["validated"] and build == "hg38"):
            notes.append("The NPM1 insertion, FLT3 duplication and gene scans were not run: they are defined on %s." % profile["validated_profile"])
        elif scans:
            if "npm1" in scans:
                steps.append(("NPM1 insertion", lambda: _npm1_evidence(bam, cat)))
            if "itd" in scans:
                steps.append(("FLT3 tandem duplication", lambda: _itd_evidence(bam, cat)))
            if "denovo" in scans:
                def _dn():
                    found = _denovo_candidates(bam, cat)
                    if keep_candidates:
                        candidates.update({g: {"mean_depth": round(v[1], 1), "candidates": [list(c) for c in v[0]]} for g, v in found.items()})
                    missense_out.update(_missense_calls(found, cat))
                    return _denovo_calls(found, cat)
                steps.append(("variants in loss-of-function genes", _dn))
        if "fusion" in sources:
            if build != "hg38":
                notes.append("The fusion-junction scan was not run: the exon positions it uses are GRCh38 and this BAM is %s." % build)
            else:
                def _fusions():
                    fusion_out.update(_fusion_evidence(bam, cat, keep_pairs=keep_candidates))
                    return {}
                steps.append(("fusion junctions", _fusions))
        for k, (label, fn) in enumerate(steps):
            say(label, k / float(len(steps)))
            try:
                evidence.update(fn())
            except Exception as exc:                    # one source failing must not lose the others
                notes.append("%s could not be counted: %s" % (label, exc))
        say("done", 1.0)
    if fusion_out and fusion_out.get("clipped_reads", 0) < MIN_CLIPPED_READS:
        notes.append("Almost no soft-clipped reads were found in the fusion genes (%d), so this alignment may not report them and a fusion junction could not be seen; "
                     "finding none says little." % fusion_out.get("clipped_reads", 0))
    out = {"schema": SCHEMA, "catalogue_version": cat.get("version"), "profile": profile, "categories": evidence, "notes": notes,
           "seconds": round(time.time() - t0, 1)}
    if fusion_out:
        out["fusions"] = fusion_out
    if missense_out:
        out["missense"] = {"scanned": True, "categories": missense_out}
    if keep_candidates:
        out["denovo_candidates"] = candidates
    return out


# ---- combining the reads with the expression probability ----------------------------------------------------------------------
def _logit(p):
    p = min(max(float(p), 1e-4), 1 - 1e-4)
    return math.log(p / (1 - p))


def _sigmoid(x):
    return 1.0 / (1.0 + math.exp(-max(min(x, 30.0), -30.0)))


def positive_ratio(entry, rate):
    """(likelihood ratio, support) of a positive finding. A rate with `lr_positive_strong` and `lr_positive_weak` grades the finding by its read
    support: strong when at least `strong_min_alt_reads` reads show the change and they are at least `strong_min_vaf` of the reads at the site,
    weak otherwise. A rate with a single `lr_positive` is used as it is (support None)."""
    if "lr_positive_strong" not in rate:
        return rate["lr_positive"], None
    strong = (entry.get("alt_reads") or 0) >= rate["strong_min_alt_reads"] and (entry.get("vaf") or 0.0) >= rate["strong_min_vaf"]
    return (rate["lr_positive_strong"], "strong") if strong else (rate["lr_positive_weak"], "weak")


def missense_state(entry, rate, missense):
    """The state of a category that has a missense scan: N (no finding), Tw / Ts (a weak / strong truncating or hotspot finding), M (a missense or in-frame
    change only) or TwM / TsM (both); None when the category has no scan ratios, the scan did not run, or the gene was not covered well enough to say. A missense
    finding at the place of the category's own finding is that finding seen twice (`same_event`) and leaves the state at Tw / Ts."""
    if not (rate.get("missense") and missense):
        return None
    if entry.get("status") == "low_coverage" or missense.get("status") == "low_coverage":
        return None
    t = ""
    if entry.get("status") == "positive":
        t = "Ts" if positive_ratio(entry, rate)[1] == "strong" else "Tw"
    if missense.get("status") == "positive":
        if t and same_event(entry.get("site"), missense.get("site")):
            return t
        return t + "M" if t else "M"
    return t or "N"


def _moved(p, p_expression, llr):
    """(p, llr), or (p_expression, 0.0) when the ceiling left a raised likelihood where expression alone put it: the reads then changed nothing, and the log likelihood
    ratio says so (the report tells the person it did not change the likelihood)."""
    if llr > 0 and p <= p_expression + 1e-12:
        return p_expression, 0.0
    return p, llr


def _limit(rate, limit):
    """`limit`, the most a positive finding raises a likelihood to, lowered to the category's own ceiling when the reads alone rate it (`rate["reads_only"]`)."""
    ro = rate.get("reads_only")
    return min(limit, ro["ceiling"]) if ro else limit


def _alone_cap_words(rate):
    """The most a likelihood the reads alone give can be shown as, in words: the category's ceiling, and the lower one a missense or in-frame change alone is held to."""
    ro = rate["reads_only"]
    words = "%.0f%%" % (100 * ro["ceiling"])
    ms = rate.get("missense")
    if ms and ms["ceiling"] < ro["ceiling"]:
        words += " (%.0f%% for a missense or in-frame change alone)" % (100 * ms["ceiling"])
    return words


def combine_probability(p_expression, entry, rate, validated, missense=None):
    """(probability, log likelihood ratio used) after the reads are taken into account; the ratio is 0 when the likelihood did not move.

    A positive finding multiplies the odds by the category's positive likelihood ratio of its grade (`positive_ratio`). Absence of reads
    multiplies them by the negative ratio, but only on the validated profile and only when the position was covered; a low-coverage category
    changes nothing. The reads refine a likelihood: a category the expression model cannot rate (`p_expression` None) stays unrated, unless the rates say the reads
    rate it alone (`rate["reads_only"]`, whose `prior` the caller gives as `p_expression` and whose `ceiling` is the most it can be raised to). A positive
    finding raises a likelihood to at most MAX_PROBABILITY (or leaves it where it was, when expression alone already gave more).

    A category with a missense scan (`rate["missense"]`) uses one ratio for each of the six states (`missense_state`) instead. A missense or in-frame change
    alone raises a likelihood to at most `rate["missense"]["ceiling"]`, which is below the line the word "likely" starts at."""
    if entry is None or rate is None or p_expression is None:
        return p_expression, 0.0
    state = missense_state(entry, rate, missense)
    if state is not None:
        if state == "N" and not validated:
            return p_expression, 0.0
        llr = math.log(rate["missense"]["lr"][state])
        p = _sigmoid(_logit(p_expression) + llr)
        if llr > 0:
            p = min(p, max(_limit(rate, rate["missense"]["ceiling"] if state == "M" else MAX_PROBABILITY), p_expression))
        return _moved(p, p_expression, llr)
    status = entry.get("status")
    if status == "positive":
        llr = math.log(positive_ratio(entry, rate)[0])
    elif status == "negative" and validated:
        llr = math.log(rate["lr_negative"])
    else:
        return p_expression, 0.0
    p = _sigmoid(_logit(p_expression) + llr)
    if llr > 0:
        p = min(p, max(_limit(rate, MAX_PROBABILITY), p_expression))         # evidence for a mutation never lowers a likelihood, and never raises it past the ceiling
    return _moved(p, p_expression, llr)


def describe_missense(m):
    """One plain sentence about a missense or in-frame finding."""
    depth = m.get("depth")
    return "%d of %s RNA reads show a %s (%s, %.1f%%)" % (m["alt_reads"], depth if depth is not None else "?", _KIND_WORDS.get(m.get("kind"), "missense change"),
                                                       m.get("site") or "the site", 100.0 * (m.get("vaf") or 0.0))


def describe(entry, missense=None):
    """One plain sentence about what the reads show, for the report. `missense` is the category's missense-scan entry when the scan was run. A missense finding at the
    place of the category's own finding is the same change and is not said twice; what the scan searched is said as its `scope` says it."""
    s = entry.get("status")
    site = entry.get("site") or "the site"
    src = entry.get("source")
    depth = entry.get("depth")
    scanned = bool(missense) and missense.get("status") != "low_coverage"
    scope = (missense or {}).get("scope") or "missense or in-frame change"
    found = None
    if missense and missense.get("status") == "positive" and not (s == "positive" and same_event(entry.get("site"), missense.get("site"))):
        found = describe_missense(missense)
    if s == "positive":
        text = "%d of %s RNA reads show the change (%s, %.1f%%)" % (entry["alt_reads"], depth if depth is not None else "?", site, 100.0 * (entry.get("vaf") or 0.0))
        return text + "; " + found if found else text
    if found and s != "low_coverage":
        return found
    if s == "negative":
        if src == "denovo":
            g = entry.get("gene_depth")
            cover = ("%.0f" % g) if g is not None else "enough"
            if scanned:
                return "RNA reads cover the gene (%s reads per base on average) and show no nonsense, frameshift, splice-site, %s" % (cover, scope)
            return "RNA reads cover the gene (%s reads per base on average) and show no nonsense, frameshift or splice-site change; missense changes were not examined" % cover
        if src == "npm1":
            return "RNA reads cover the NPM1 exon 12 site (%s reads) and show no 4-base insertion" % (depth if depth is not None else "enough")
        if src == "itd":
            return "RNA reads cover the FLT3 juxtamembrane region (%s reads) and show no tandem duplication" % (depth if depth is not None else "enough")
        return ("RNA reads cover the hotspot sites of this category (up to %s reads at the deepest) and none of them shows the change%s"
                % (depth if depth is not None else "enough", "; the scan of the coding sequence also shows no %s" % scope if scanned else ""))
    return "too few RNA reads cover the site to say"


def apply_to_predictions(preds, evidence, rates=None):
    """Fold the read evidence into the mutation prediction records in place; returns a summary dict for the report.

    `preds` are the records of `bulk_mutation_result` (key "mutation"). The reads refine a likelihood the expression model gives; a category the model
    abstains on (no `calibrated_probability`) is left alone, except one whose rates say the reads rate it alone (`rate["reads_only"]`): it gets a likelihood from the
    carrier rate (the `prior`) and the reads, `calibration_scope` "reads_only", and keeps its abstain `confidence` so that no other layer uses it. A record that gets
    read evidence keeps the expression-only likelihood in `expression_probability` and carries the evidence in `read_evidence`."""
    rates = rates or load_rates()
    cats = rates["categories"]
    validated = bool(evidence.get("profile", {}).get("validated"))
    changed, counted = 0, 0
    scan_found, rated_alone = [], []
    for r in preds or []:
        cat = r.get("mutation")
        if cat in MUTATION_FUSION_ROWS:
            n_counted, n_changed = _apply_fusion_row(r, evidence, rates, MUTATION_FUSION_ROWS[cat])
            counted, changed = counted + n_counted, changed + n_changed
            continue
        entry = (evidence.get("categories") or {}).get(cat)
        rate = cats.get(cat)
        p0 = r.get("calibrated_probability")
        alone = False
        if (p0 is None and rate is not None and rate.get("reads_only") and str(r.get("confidence") or "").startswith(WEAK_MODEL)
                and str(r.get("source") or "").startswith(BEATAML_SOURCE) and "re-referenced" not in str(r.get("source"))):
            p0, alone = rate["reads_only"]["prior"], True                    # the expression model cannot rate it: the reads do, from the share of patients who carry it
        if entry is None or rate is None or p0 is None:
            continue
        missense = ((evidence.get("missense") or {}).get("categories") or {}).get(cat) if rate.get("missense") else None
        state = missense_state(entry, rate, missense)
        p, llr = combine_probability(p0, entry, rate, validated, missense)
        if llr != 0.0 or not alone:
            counted += 1                                                   # a category the reads rate alone counts when they gave it a likelihood: a thin BAM leaves it unrated
        info = {"status": entry["status"], "source": entry["source"], "alt_reads": entry.get("alt_reads"), "depth": entry.get("depth"),
                "vaf": entry.get("vaf"), "site": entry.get("site"), "log_likelihood_ratio": round(llr, 3), "sentence": describe(entry, missense)}
        if entry["status"] == "positive":
            info["support"] = positive_ratio(entry, rate)[1]
        if state is not None:
            info["state"] = state
            if state.endswith("M"):                                # the scan's finding counts: alone (M) or beside the category's own finding (TwM, TsM)
                info["missense"] = {k: missense.get(k) for k in ("alt_reads", "depth", "vaf", "site", "kind")}
                scan_found.append(cat)
                if state == "M":                                   # a missense or in-frame change alone: this is the finding the row shows
                    info.update(status="positive", alt_reads=missense.get("alt_reads"), depth=missense.get("depth"), vaf=missense.get("vaf"), site=missense.get("site"),
                                support="missense")
        if not alone and rate.get("auroc_with_reads") is not None:
            info["auroc_with_reads"] = rate["auroc_with_reads"]       # cross-validated on BeatAML, expression and reads together, for the category as a whole
        if alone and llr != 0.0 and rate["reads_only"].get("auroc") is not None:
            ro = rate["reads_only"]                                   # cross-validated on BeatAML: the reads alone, the carriers behind it and the range so few carriers leave
            info["reads_alone"] = {"auroc": ro["auroc"], "ci95": ro.get("auroc_ci95"), "carrier_specimens": ro.get("carrier_specimens"), "carrier_donors": ro.get("carrier_donors")}
        r["read_evidence"] = info
        if llr != 0.0 and alone:
            r["calibrated_probability"] = round(p, 4)
            r["calibration_scope"] = "reads_only"
            r["calibration_basis"] = ("chance this is mutated, from the patient's RNA reads alone: %s. The expression model cannot rate this gene; "
                                      "%.1f%% of the BeatAML patients carry it, and from the reads alone the likelihood is shown as at most %s."
                                      % (info["sentence"], 100 * p0, _alone_cap_words(rate)))
            r["expression_call"] = r.get("call")
            r["call"] = "present" if p >= LIKELY_AT else "absent"
            rated_alone.append(cat)
            changed += 1
        elif llr != 0.0 and not alone:
            r["expression_probability"] = p0
            r["calibrated_probability"] = round(p, 4)
            r["calibration_scope"] = "expression+reads"
            r["calibration_basis"] = ("chance this is mutated, from expression and the patient's RNA reads: %s. Expression alone gave %.0f%%."
                                      % (info["sentence"], 100 * p0))
            r["expression_call"] = r.get("call")
            r["call"] = "present" if p >= LIKELY_AT else "absent"          # the same 50 percent the report's word "likely" starts at
            changed += 1
    summary = {"validated_profile": validated, "categories_with_reads": counted, "probabilities_changed": changed}
    if rated_alone:                                                        # categories the expression model cannot rate, rated by the reads, and the lowest ceiling they were held to
        summary["reads_alone"] = {"rated": rated_alone, "ceiling": min(cats[c]["reads_only"]["ceiling"] for c in rated_alone)}
    ceilings = [c["missense"]["ceiling"] for c in cats.values() if c.get("missense")]
    if (evidence.get("missense") or {}).get("scanned") and ceilings:
        summary["missense"] = {"scanned": True, "found": scan_found, "ceiling": min(ceilings)}      # the report says what a missense change alone can do
    return summary


# ---- fusion junctions: combining them with the signature probability -----------------------------------------------------------
# The mutation table's "KMT2A fusion" row has the label of the fusion screen's KMT2A rearrangement, so the junction reads of that category judge it too.
MUTATION_FUSION_ROWS = {"KMT2A_fusion": "kmt2a"}


def fusion_rate(rates, category):
    return (((rates or {}).get("fusions") or {}).get("categories") or {}).get(category)


def combine_fusion(p_signature, entry, rate):
    """(probability, log likelihood ratio used) of a fusion category once its junction reads are taken into account.

    Only a positive finding counts: it multiplies the odds by the category's `lr_found` (which is never below 1), and never raises a likelihood past
    MAX_PROBABILITY (or lowers it). Reads that show no junction change nothing: the reads of a real fusion often do not cross the junction in the
    alignment, so their absence is weak evidence, and an urgent call such as PML::RARA must not be lowered by it."""
    if entry is None or rate is None or p_signature is None or entry.get("status") != "positive":
        return p_signature, 0.0
    llr = math.log(max(float(rate["lr_found"]), 1.0))
    p = _sigmoid(_logit(p_signature) + llr)
    return min(p, max(MAX_PROBABILITY, p_signature)), llr


def describe_fusion(entry):
    """One plain sentence about what the junction reads show, for the report."""
    if entry.get("status") == "positive":
        return "%d RNA reads join %s" % (entry["fragments"], entry.get("site") or "the two genes")
    return "no RNA read crosses a junction of this fusion (this does not rule it out)"


def _fusion_info(entry, llr):
    return {"status": entry["status"], "source": "fusion", "alt_reads": entry["fragments"], "fragments": entry["fragments"], "starts": entry.get("starts"),
            "pair": entry.get("pair"), "site": entry.get("site"), "log_likelihood_ratio": round(llr, 3), "sentence": describe_fusion(entry), "support": "strong"}


def apply_to_fusions(result, evidence, thresholds, rates=None):
    """Fold the junction reads into the fusion screen's records in place; returns a summary dict for the report.

    `result` is what `bulk_fusion_gate_layer.predict_bulk_fusions` returns; `thresholds` maps a category to the screen's own call rule ({"threshold",
    "urgent", "ceiling"}), so a record the reads raise is called by the same rule as before. A record that gets a finding keeps the signature's likelihood
    in `expression_probability` and carries the finding in `read_evidence`."""
    summary = {"scanned": False, "found": [], "probabilities_changed": 0}
    fx = (evidence or {}).get("fusions")
    if not result or not result.get("available") or not fx or not fx.get("scanned"):
        return summary
    rates = rates or load_rates()
    summary["scanned"] = True
    summary["clipped_reads"] = fx.get("clipped_reads")
    plan = []                                      # every record's new fields are worked out first: an entry that cannot be read leaves the whole result as it was
    for r in result.get("predictions") or []:
        cat = r.get("fusion")
        entry = (fx.get("categories") or {}).get(cat)
        rate, p0 = fusion_rate(rates, cat), r.get("calibrated_probability")
        if entry is None or rate is None or p0 is None:
            continue
        if entry["status"] == "positive":
            summary["found"].append(cat)
        p, llr = combine_fusion(p0, entry, rate)
        if llr == 0.0:
            continue
        rule = (thresholds or {}).get(cat) or {}
        called = p >= rule.get("threshold", LIKELY_AT) and not rule.get("ceiling")
        plan.append((r, p0, p, _fusion_info(entry, llr), bool(called), bool(called and rule.get("urgent"))))
    for r, p0, p, info, called, urgent in plan:
        r["read_evidence"] = info
        r["expression_probability"] = p0
        r["calibrated_probability"] = round(p, 4)
        r["calibration_scope"] = "expression+reads"
        r["expression_call"] = r.get("call")
        r["call"] = "present" if called else "absent"
        r["urgent_apl_screen"] = urgent
    summary["probabilities_changed"] = len(plan)
    if plan:
        preds = result.get("predictions") or []
        preds.sort(key=lambda r: -(r.get("calibrated_probability") or 0.0))
        result["called_fusions"] = [p["fusion"] for p in preds if p.get("call") == "present"]
        result["suspected_apl"] = any(p.get("urgent_apl_screen") for p in preds)
    return summary


def _apply_fusion_row(r, evidence, rates, fusion_category):
    """The mutation table's KMT2A fusion row: (counted, changed). Same fields as a mutation row that gets read evidence."""
    fx = (evidence or {}).get("fusions")
    entry = ((fx or {}).get("categories") or {}).get(fusion_category) if fx and fx.get("scanned") else None
    rate, p0 = fusion_rate(rates, fusion_category), r.get("calibrated_probability")
    if entry is None or rate is None or p0 is None:
        return 0, 0
    p, llr = combine_fusion(p0, entry, rate)
    if llr == 0.0:
        return 1, 0
    info = _fusion_info(entry, llr)
    r["read_evidence"] = info
    r["expression_probability"] = p0
    r["calibrated_probability"] = round(p, 4)
    r["calibration_scope"] = "expression+reads"
    r["calibration_basis"] = ("chance this is present, from expression and the patient's RNA reads: %s. Expression alone gave %.0f%%." % (info["sentence"], 100 * p0))
    r["expression_call"] = r.get("call")
    r["call"] = "present" if p >= LIKELY_AT else "absent"
    return 1, 1


if __name__ == "__main__":
    import sys
    if len(sys.argv) < 2:
        print("usage: rna_reads.py <bam> [output.json] [--sources hotspot,npm1,itd,denovo,fusion]")
        sys.exit(2)
    src = ("hotspot", "npm1", "itd", "denovo", "fusion")
    if "--sources" in sys.argv:
        src = tuple(sys.argv[sys.argv.index("--sources") + 1].split(","))
    ev = extract_evidence(sys.argv[1], sources=src, progress=lambda *a: sys.stderr.write("%s %.0f%%\n" % (a[0], 100 * a[1])))
    text = json.dumps(ev, indent=1)
    if len(sys.argv) > 2 and not sys.argv[2].startswith("--"):
        with open(sys.argv[2], "w") as fh:
            fh.write(text)
    else:
        print(text)
