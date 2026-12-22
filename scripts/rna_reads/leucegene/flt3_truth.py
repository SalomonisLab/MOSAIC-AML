"""FLT3 internal tandem duplication in one patient's tumour exome, read from Pindel's output (README.md, "FLT3 tandem duplications"). Written before any
exome had been processed. It shares no code with the app's counter; it does take the same juxtamembrane window (widened by 60) and 6-base minimum.

usage: python3 flt3_truth.py <pindel output prefix> <samtools depth -a file over FLT3 exon 14> <out.json>"""
import json
import os
import sys

WINDOW = (28033840, 28034390)     # the counter's juxtamembrane window, chr13:28033900-28034330, widened by 60 bases on each side
MIN_LENGTH = 6                    # inserted bases
MIN_DEPTH = 20                    # median depth over exon 14
MIN_FRAGMENTS = 5                 # sequenced fragments showing it, each counted once, for a carrier
MAX_FRAGMENTS_NONCARRIER = 1


def records(path):
    """The insertions, tandem duplications and deletions-with-inserted-bases of one Pindel output file, with the fragments that support each."""
    if not os.path.exists(path):
        return
    current = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                if current:
                    yield current
                current = None
            elif len(f) >= 11 and f[0].isdigit() and f[3].startswith("ChrID "):
                if current:
                    yield current
                kind, size = f[1].split()[:2]
                size, extra = int(size), int(f[2].split()[1])                       # "NT n": bases written between the two sides
                if kind == "I":
                    length, net = size, size
                elif kind == "TD":
                    length, net = size + extra, size + extra
                elif kind == "D":                                                   # a duplication beside a deletion comes out as this
                    length, net = extra, extra - size
                else:
                    current = None
                    continue
                current = {"length": length, "net": net, "kind": kind, "bp": sorted((int(f[4].split()[1]), int(f[5]))), "fragments": set()}
            elif current and len(f) >= 5 and f[-1].startswith("@"):
                current["fragments"].add(f[-1][1:].rsplit("/", 1)[0])               # both mates of a pair are one fragment
    if current:
        yield current


def qualifies(r):
    in_window = any(WINDOW[0] <= p <= WINDOW[1] for p in r["bp"])
    return r["length"] >= MIN_LENGTH and r["net"] > 0 and r["net"] % 3 == 0 and in_window


def events(found):
    """One event per duplication: records of one inserted length whose first breakpoints lie within that length of each other, fragments pooled."""
    out = []
    for r in sorted(found, key=lambda r: (r["length"], r["bp"][0])):
        last = out[-1] if out else None
        if last and last["length"] == r["length"] and r["bp"][0] - last["last_start"] <= r["length"]:
            last["fragments"] |= r["fragments"]
            last["records"] += 1
            last["last_start"] = r["bp"][0]
            if len(r["fragments"]) > last["main"]:
                last.update(main=len(r["fragments"]), bp=r["bp"], kind=r["kind"])
        else:
            out.append(dict(r, fragments=set(r["fragments"]), records=1, main=len(r["fragments"]), last_start=r["bp"][0]))
    return out


def call(prefix, depth_path):
    with open(depth_path, encoding="utf-8") as fh:
        depth = sorted(int(line.split("\t")[2]) for line in fh if line.strip())
    median = depth[len(depth) // 2] if depth else 0
    found = [r for suffix in ("_SI", "_TD", "_D") for r in records(prefix + suffix) if qualifies(r)]
    kept = sorted(events(found), key=lambda e: -len(e["fragments"]))
    showing = len(set().union(*(r["fragments"] for r in found)))           # one duplication can be written as two records, so fragments are pooled
    if median < MIN_DEPTH:
        status = "not determined"
    elif showing >= MIN_FRAGMENTS:
        status = "positive"
    else:
        status = "negative" if showing <= MAX_FRAGMENTS_NONCARRIER else "not determined"
    return {"status": status, "median_depth_exon14": median, "fragments_showing": showing,
            "events": [{"length": e["length"], "bp": e["bp"], "kind": e["kind"], "records": e["records"], "reads": len(e["fragments"])} for e in kept]}


if __name__ == "__main__":
    prefix, depth_path, out = sys.argv[1:4]
    if any(not os.path.exists(prefix + s) for s in ("_SI", "_TD", "_D")):
        sys.exit("Pindel did not write all of %s_SI, _TD and _D" % prefix)
    result = call(prefix, depth_path)
    with open(out + ".tmp", "w") as fh:
        json.dump(result, fh, separators=(",", ":"))
    os.replace(out + ".tmp", out)
    print(result["status"], "median depth", result["median_depth_exon14"], "events", result["events"][:3])
