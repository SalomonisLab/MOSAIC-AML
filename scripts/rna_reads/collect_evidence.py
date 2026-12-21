"""Turn the per-BAM json files written on the cluster into one table, one row per specimen and category:
specimen, category, source, status, alt_reads, depth, vaf, gene_depth, validated_profile, build, site, and for a category that has the missense scan
ms_status, ms_alt_reads, ms_depth, ms_vaf, ms_kind, ms_site (empty for the others). The loss-of-function and missense calls are recomputed here from the stored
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


def _cell(v):
    return "" if v is None else v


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
    rows, n, failed, validated, unmapped = [], 0, [], 0, []
    for f in sorted(glob.glob(os.path.join(folder, "*.json"))):
        ev = json.load(open(f))
        if "error" in ev:
            failed.append((ev["id"], ev["error"]))
            continue
        spec = ev["id"] if names is None else names.get(ev["id"])
        if not spec:
            unmapped.append(ev["id"])          # no specimen in the id map: left out, and said so below
            continue
        n += 1
        validated += 1 if ev["profile"]["validated"] else 0
        cats = dict(ev["categories"])
        miss = dict((ev.get("missense") or {}).get("categories") or {})
        if "denovo_candidates" in ev:
            found = {g: ([tuple(c) for c in d["candidates"]], d["mean_depth"]) for g, d in ev["denovo_candidates"].items()}
            cats.update(R._denovo_calls(found, catalogue))
            miss = R._missense_calls(found, catalogue)
        for c, e in cats.items():
            m = miss.get(c) or {}
            rows.append((spec, c, e["source"], e["status"], e.get("alt_reads") or 0, "" if e.get("depth") is None else e["depth"], e.get("vaf") or 0.0,
                         "" if e.get("gene_depth") is None else e["gene_depth"], 1 if ev["profile"]["validated"] else 0, ev["profile"]["build"] or "", e.get("site") or "",
                         m.get("status") or "", _cell(m.get("alt_reads")), _cell(m.get("depth")), _cell(m.get("vaf")), m.get("kind") or "", m.get("site") or ""))
    with gzip.open(out, "wt", newline="\n") as fh:
        fh.write("specimen\tcategory\tsource\tstatus\talt_reads\tdepth\tvaf\tgene_depth\tvalidated_profile\tbuild\tsite\tms_status\tms_alt_reads\tms_depth\tms_vaf\tms_kind\tms_site\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("%d specimens (%d on the validated profile), %d rows, %d failed -> %s" % (n, validated, len(rows), len(failed), out))
    for ident, err in failed[:10]:
        print("  failed:", ident, err)
    if unmapped:
        print("  %d json files have no specimen in the id map and were left out (first: %s)" % (len(unmapped), ", ".join(unmapped[:5])))


if __name__ == "__main__":
    main()
