"""Turn the per-BAM json files written on the cluster into one table, one row per specimen and category:
specimen, category, source, status, alt_reads, depth, vaf, gene_depth, validated_profile, build, site. The loss-of-function calls are recomputed here from the stored
candidates with the cohort filter of the catalogue given, so the filter can be rebuilt without reading a BAM again.

usage: python collect_evidence.py <evidence folder> <id map tsv: id, specimen | 'identity'> <catalogue.json> <out.tsv.gz>"""
import glob
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "pipeline", "amlmm", "modalities"))
import rna_reads as R


def main():
    folder, idmap, cat_path, out = sys.argv[1:5]
    names = None
    if idmap != "identity":
        names = {}
        for line in open(idmap):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "uuid":
                names[f[0]] = f[-1] if len(f) == 2 else f[2]
    catalogue = R._prepare(R.load_catalogue(cat_path))
    rows, n, failed, validated = [], 0, [], 0
    for f in sorted(glob.glob(os.path.join(folder, "*.json"))):
        ev = json.load(open(f))
        if "error" in ev:
            failed.append((ev["id"], ev["error"]))
            continue
        spec = ev["id"] if names is None else names.get(ev["id"])
        if not spec:
            continue
        n += 1
        validated += 1 if ev["profile"]["validated"] else 0
        cats = dict(ev["categories"])
        if "denovo_candidates" in ev:
            found = {g: ([tuple(c) for c in d["candidates"]], d["mean_depth"]) for g, d in ev["denovo_candidates"].items()}
            cats.update(R._denovo_calls(found, catalogue))
        for c, e in cats.items():
            rows.append((spec, c, e["source"], e["status"], e.get("alt_reads") or 0, "" if e.get("depth") is None else e["depth"], e.get("vaf") or 0.0,
                         "" if e.get("gene_depth") is None else e["gene_depth"], 1 if ev["profile"]["validated"] else 0, ev["profile"]["build"] or "", e.get("site") or ""))
    with gzip.open(out, "wt", newline="\n") as fh:
        fh.write("specimen\tcategory\tsource\tstatus\talt_reads\tdepth\tvaf\tgene_depth\tvalidated_profile\tbuild\tsite\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("%d specimens (%d on the validated profile), %d rows, %d failed -> %s" % (n, validated, len(rows), len(failed), out))
    for ident, err in failed[:10]:
        print("  failed:", ident, err)


if __name__ == "__main__":
    main()
