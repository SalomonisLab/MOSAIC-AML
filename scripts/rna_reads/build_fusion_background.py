"""Junction pairs that are background: pairs of exons whose junction sequence turns up in the reads of specimens that carry no fusion.

A pair is listed when at least MIN_FRAGMENTS reads (distinct fragments) of it are seen in more than BACKGROUND_RATE of the specimens of the cohort that have
no fusion at all in the clinical table (consensusAMLFusions empty). Counted by a k-mer match alone (no whole-read check) there are 13 such pairs in the four
categories: short stretches shared by two genes, or a splice variant of one gene. Counted as the app does, with the whole read required to agree with the
junction transcript, there are none, so the list is empty and the catalogue leaves nothing out (`excluded` in its fusions section); the script is kept so that
this is checked again whenever the genes, the junction rule or the cohort change.

Input: the folder of per-BAM json files written by rna_reads.py / cluster/extract_cohort.py with `--candidates` (they carry `fusion_pairs`, the fragments of
every junction pair, before the exclusion), an id map (BAM id -> specimen id, or `identity`) and the BeatAML clinical table (xlsx; columns
dbgap_rnaseq_sample and consensusAMLFusions).

usage: python build_fusion_background.py <folder of json> <id map tsv | identity> <clinical.xlsx> [data/fusion_excluded_pairs.tsv]
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_FRAGMENTS = 2
BACKGROUND_RATE = 0.01


def fusion_free_specimens(clinical):
    import pandas as pd
    table = pd.read_excel(clinical, "summary") if "summary" in pd.ExcelFile(clinical).sheet_names else pd.read_excel(clinical)
    out = set()
    for spec, fus in zip(table["dbgap_rnaseq_sample"].astype(str), table["consensusAMLFusions"].astype(str)):
        if fus.strip() in ("", "nan", "None"):
            out.add(spec)
    return out


def main():
    folder, idmap, clinical = sys.argv[1:4]
    dest = sys.argv[4] if len(sys.argv) > 4 else os.path.join(HERE, "data", "fusion_excluded_pairs.tsv")
    names = None
    if idmap != "identity":
        names = {}
        for line in open(idmap):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "uuid":
                names[f[0]] = f[-1] if len(f) == 2 else f[2]
    free = fusion_free_specimens(clinical)
    counted, hits = 0, {}
    for path in sorted(glob.glob(os.path.join(folder, "*.json"))):
        with open(path) as fh:
            ev = json.load(fh)
        if "error" in ev:
            continue
        spec = ev["id"] if names is None else names.get(ev["id"])
        if spec not in free:
            continue
        counted += 1
        pairs = ev.get("fusion_pairs")
        if pairs is None:
            pairs = (ev.get("fusions") or {}).get("pairs") or ev.get("pairs") or {}
        for pair, n in pairs.items():
            if n >= MIN_FRAGMENTS:
                hits[pair] = hits.get(pair, 0) + 1
    rows = sorted(((p, n) for p, n in hits.items() if n / float(counted) > BACKGROUND_RATE), key=lambda t: (-t[1], t[0]))
    with open(dest, "w", newline="\n") as fh:
        fh.write("# Junction pairs seen with at least %d fragments in more than %.0f%% of %d BeatAML specimens that carry no fusion; the catalogue leaves them out.\n"
                 % (MIN_FRAGMENTS, 100 * BACKGROUND_RATE, counted))
        fh.write("# pair\tspecimens\tof\n")
        if not rows:
            fh.write("# (no pair reaches this rate)\n")
        for p, n in rows:
            fh.write("%s\t%d\t%d\n" % (p, n, counted))
    print("%d fusion-free specimens, %d pairs above %.0f%% -> %s" % (counted, len(rows), 100 * BACKGROUND_RATE, dest))


if __name__ == "__main__":
    main()
