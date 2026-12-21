"""A small hg19 -> hg38 position lifter that reads a UCSC chain file (no external tool needed).

lift(chrom, pos) takes a 1-based position on hg19 (chrom with or without 'chr') and returns (chrom38, pos38, strand) or None
when the position is in a gap of the chain. Only single positions are lifted; an indel is lifted by its first base and the ref/alt
alleles are reverse-complemented by the caller when the strand is '-'."""
import gzip, bisect


class Lifter:
    def __init__(self, chain_path):
        self.blocks = {}                                   # source chrom -> sorted list of (src_start0, src_end0, tgt_chrom, tgt_start0, strand, tgt_size)
        cur = None
        with gzip.open(chain_path, "rt") as fh:
            for line in fh:
                if line.startswith("chain"):
                    f = line.split()
                    s_chr, s_size, s_start = f[2], int(f[3]), int(f[5])
                    t_chr, t_size, t_strand, t_start = f[7], int(f[8]), f[9], int(f[10])
                    cur = dict(s_chr=s_chr, t_chr=t_chr, s=s_start, t=t_start, strand=t_strand, t_size=t_size)
                elif line.strip() and cur is not None:
                    p = line.split()
                    size = int(p[0])
                    lst = self.blocks.setdefault(cur["s_chr"], [])
                    lst.append((cur["s"], cur["s"] + size, cur["t_chr"], cur["t"], cur["strand"], cur["t_size"]))
                    if len(p) == 3:
                        cur["s"] += size + int(p[1]); cur["t"] += size + int(p[2])
                    else:
                        cur = None
        for k in self.blocks:
            self.blocks[k].sort()
        self.starts = {k: [b[0] for b in v] for k, v in self.blocks.items()}

    def lift(self, chrom, pos):
        c = str(chrom)
        c = c if c.startswith("chr") else "chr" + c
        if c == "chrMT":
            c = "chrM"
        blocks = self.blocks.get(c)
        if not blocks:
            return None
        p0 = int(pos) - 1
        i = bisect.bisect_right(self.starts[c], p0) - 1
        while i >= 0:
            s0, s1, t_chr, t0, strand, t_size = blocks[i]
            if s0 <= p0 < s1:
                off = p0 - s0
                if strand == "+":
                    return t_chr, t0 + off + 1, "+"
                return t_chr, t_size - (t0 + off), "-"
            if p0 >= s1 and i < len(blocks) - 1 and blocks[i + 1][0] > p0:
                return None
            i -= 1
            if i >= 0 and blocks[i][1] <= p0 - 1_000_000:
                return None
        return None


if __name__ == "__main__":
    import sys
    L = Lifter(sys.argv[1])
    for chrom, pos, name in (("2", 209113112, "IDH1 R132H (hg38 chr2:208248389)"), ("5", 170837543, "NPM1 4-bp insertion site (hg38 chr5:171410540)"),
                             ("2", 25457242, "DNMT3A R882H (hg38 chr2:25234373)"), ("1", 115258747, "NRAS G12D (hg38 chr1:114713908)"),
                             ("17", 74732959, "SRSF2 P95 (hg38 chr17:76736877)"), ("9", 5073770, "JAK2 V617F (hg38 chr9:5073770)")):
        print(name, "->", L.lift(chrom, pos))
