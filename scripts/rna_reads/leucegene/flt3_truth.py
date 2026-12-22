"""FLT3 internal tandem duplication in one patient's tumour exome, read from Pindel's output (README.md, "FLT3 tandem duplications"). Written before any
exome had been processed. It shares no code with the app's counter.

usage: python3 flt3_truth.py <pindel output prefix> <samtools depth -a file over FLT3 exon 14> <out.json>"""
import json
import os
import sys

WINDOW = (28033840, 28034390)     # the counter's juxtamembrane window, chr13:28033900-28034330, widened by 60 bases on each side
MIN_LENGTH = 6
MIN_DEPTH = 20                    # median depth over exon 14
MIN_READS = 5                     # supporting reads, each counted once, for a carrier
MAX_READS_NONCARRIER = 1


def records(path):
    """The insertion and tandem-duplication records of one Pindel output file."""
    if not os.path.exists(path):
        return
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or not f[0].isdigit():
                continue
            kind, size = f[1].split()[:2]
            if kind not in ("I", "TD"):
                continue
            extra = int(f[2].split()[1]) if kind == "TD" else 0                     # bases that are not a copy, inserted between the copies
            sample = f[-1].split()
            yield {"length": int(size) + extra, "bp": sorted((int(f[4].split()[1]), int(f[5]))), "reads": int(f[9]),
                   "ref_reads": [int(sample[1]), int(sample[2])], "kind": kind}


def events(found):
    """One event per duplication: records of one length whose first breakpoints lie within that length of each other, their supporting reads added."""
    out = []
    for r in sorted(found, key=lambda r: (r["length"], r["bp"][0])):
        last = out[-1] if out else None
        if last and last["length"] == r["length"] and r["bp"][0] - last["last_start"] <= r["length"]:
            last["reads"] += r["reads"]
            last["records"] += 1
            last["last_start"] = r["bp"][0]
            if r["reads"] > last["main_reads"]:
                last.update(main_reads=r["reads"], bp=r["bp"], ref_reads=r["ref_reads"], kind=r["kind"])
        else:
            out.append(dict(r, records=1, main_reads=r["reads"], last_start=r["bp"][0]))
    return out


def qualifies(e):
    return e["length"] >= MIN_LENGTH and e["length"] % 3 == 0 and e["bp"][0] <= WINDOW[1] and e["bp"][1] >= WINDOW[0]


def call(prefix, depth_path):
    with open(depth_path, encoding="utf-8") as fh:
        depth = sorted(int(line.split("\t")[2]) for line in fh if line.strip())
    median = depth[len(depth) // 2] if depth else 0
    kept = [e for e in events(list(records(prefix + "_SI")) + list(records(prefix + "_TD"))) if qualifies(e)]
    best = max((e["reads"] for e in kept), default=0)
    if median < MIN_DEPTH:
        status = "not determined"
    elif best >= MIN_READS:
        status = "positive"
    else:
        status = "negative" if best <= MAX_READS_NONCARRIER else "not determined"
    return {"status": status, "median_depth_exon14": median,
            "events": [{k: e[k] for k in ("length", "bp", "reads", "ref_reads", "records", "kind")} for e in sorted(kept, key=lambda e: -e["reads"])]}


if __name__ == "__main__":
    prefix, depth_path, out = sys.argv[1:4]
    if not os.path.exists(prefix + "_SI") or not os.path.exists(prefix + "_TD"):
        sys.exit("Pindel wrote no %s_SI / %s_TD" % (prefix, prefix))
    result = call(prefix, depth_path)
    with open(out + ".tmp", "w") as fh:
        json.dump(result, fh, separators=(",", ":"))
    os.replace(out + ".tmp", out)
    print(result["status"], "median depth", result["median_depth_exon14"], "events", result["events"][:3])
