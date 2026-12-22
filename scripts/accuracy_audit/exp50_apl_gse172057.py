"""A second, much larger set of APL patients for the shipped PML::RARA signature. THE RULES BELOW WERE WRITTEN BEFORE ANY PATIENT OF THIS SET WAS SCORED
(committed before the results file).

Why: the plan calls APL unproven. Its only held-out figure is 14 of 15 adults (11 to 14, depending on a choice made after seeing the cohort), no other cohort
had APL patients, and no APL patient outside BeatAML and TCGA-LAML had been looked at.

The set: GSE172057 (Lin et al.; Shanghai; mostly patients of the APL2012 trial, NCT01987297), 323 RNA-seq samples of bone-marrow mononuclear cells, every one
described as acute promyelocytic leukaemia. Nothing in MOSAIC was trained or chosen on it (the APL signature is trained on BeatAML and TCGA-LAML only).

How it is scored: the released APL signature (pipeline/bulk_fusion_caller.pkl; its APL part is the same in version 3 and version 4), through the app's own
reader and caller, on each sample's TPM column exactly as an upload would be. No conversion, no retraining.

What counts, fixed now:
  - found = calibrated probability at or above 0.45, the cut-off the app has always used for APL. Every one of the 323 samples counts; one that cannot be
    scored counts as missed. No sample is left out for any reason.
  - reported: found of 323 with its 95% Wilson interval. The counts at 0.20 and 0.50 are printed for information only and decide nothing.
  - this set has no patient without APL, so it says NOTHING about precision or false alarms ("always say APL" would find all 323 of them). False alarms are
    therefore counted separately, at the same 0.45, on patients the APL signature never trained on: TARGET-AML marrow (children; the study excluded APL),
    AMLCG (adults; the trials excluded APL), Leucegene (adults) and FIMM, in each only patients whose own labels say no PML::RARA (unknown labels are left out
    and counted; a labelled APL patient there is reported as found or missed, not as a false alarm).
  - the plan's 95% rule asks, in one cohort, for at least 100 real cases AND 100 patients without. No set here has both, so APL cannot be called met on these
    numbers whatever they are. What they can show is whether the recall half holds: the lower bound of the 95% interval at 90% or more.

Read with these limits: trial patients aged 18 to 65 at diagnosis, Ficoll-separated marrow cells (rich in blasts, an easier sample than many uploads), one
sequencing protocol.

Usage (from scripts/accuracy_audit, with the audit environment):
    python -I -B -X utf8 exp50_apl_gse172057.py <GSE172057_RNAseq_Expression.tpm.txt.gz>
"""
import io
import json
import os
import pickle
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd

from lib_acc import PIPELINE, wilson_lower, wilson_upper, one_row_per_child, signature_sha

sys.path.insert(0, PIPELINE)
import bulk_fusion_gate_layer as FG
import ingest_patient as IP
import round2_lib as R
from round2_lib import D, NAMES

J = NAMES.index("t15_17")
FOUND, INFO = 0.45, (0.20, 0.50)
N_SAMPLES = 323


def apl_prob(ser):
    """(the APL signature's probability, why it could not be scored, share of the caller's genes that were in the table)."""
    r = FG.predict_bulk_fusions(ser)
    if not r.get("available"):
        return np.nan, r.get("reason"), None
    return {p["fusion"]: p["calibrated_probability"] for p in r["predictions"]}["t15_17"], None, r["gene_overlap"]


def rate(k, n):
    return {"found": k, "of": n, "rate": k / n, "low": float(wilson_lower(k, n)), "high": float(wilson_upper(k, n))}


def main(path):
    head = pd.read_csv(path, sep="\t", nrows=0)
    cols = [c for c in head.columns if c != "ID"]
    assert len(cols) == N_SAMPLES, "expected %d samples, found %d" % (N_SAMPLES, len(cols))
    table = pd.read_csv(path, sep="\t", index_col=0)
    probs, failed, scales, overlaps = [], [], [], []
    with tempfile.TemporaryDirectory() as tmp:       # one two-column file a sample, as a user would upload it
        for c in cols:
            one = os.path.join(tmp, "sample.tsv")
            table[[c]].to_csv(one, sep="\t")
            try:
                ser, _, scale = IP.parse_bulk_expression(one)
                p, why, overlap = apl_prob(ser)
                scales.append(scale)
                overlaps.append(overlap)
            except Exception as e:                   # counted as missed, as fixed above
                p, why = np.nan, repr(e)
            if not np.isfinite(p):
                failed.append([c, why])
            probs.append(p)
    probs = np.array(probs, float)
    with open(os.path.join(PIPELINE, "bulk_fusion_caller.pkl"), "rb") as fh:
        signature = signature_sha(pickle.load(fh), "t15_17")             # added later: make_evidence.py checks the shipped APL signature is still this one
    out = {"cohort": "GSE172057 (323 APL, bone-marrow mononuclear cells, TPM)", "apl_signature_sha256": signature, "cut_off": FOUND, "not_scored": failed,
           "read_as": sorted(set(scales)), "lowest_gene_overlap": min(o for o in overlaps if o is not None),
           "recall": rate(int((probs >= FOUND).sum()), len(probs)),
           "for_information_only": {"at_%.2f" % t: int((probs >= t).sum()) for t in INFO},
           "median_probability": float(np.nanmedian(probs))}
    print("GSE172057: APL found %(found)d of %(of)d (%(rate).1f%%, 95%% interval %(low).1f to %(high).1f)" %
          dict(out["recall"], rate=100 * out["recall"]["rate"], low=100 * out["recall"]["low"], high=100 * out["recall"]["high"]))
    print("   not scored (counted as missed): %d; for information: %s; median probability %.3f"
          % (len(failed), out["for_information_only"], out["median_probability"]))

    # ------------------------------------------------------------------------------------------- false alarms on patients without APL
    cohorts = R.load_all()
    ens = [str(g) for g in np.load(os.path.join(D, "ext_genes.npz"), allow_pickle=True)["genes"]]
    out["patients_without_apl"] = {}

    def add(name, P, labels):
        neg = labels == 0
        pos = labels == 1
        unknown = ~np.isfinite(labels)
        r = {"false_alarms": int((P[neg] >= FOUND).sum()), "of": int(neg.sum()), "not_scored": int(np.isnan(P[neg]).sum()),
             "labelled_apl_in_this_set": int(pos.sum()), "labelled_apl_found": int((P[pos] >= FOUND).sum()), "label_unknown_left_out": int(unknown.sum())}
        out["patients_without_apl"][name] = r
        print("%-28s false alarms %d of %d without APL%s" % (name, r["false_alarms"], r["of"],
              ("; labelled APL there: %d of %d found" % (r["labelled_apl_found"], r["labelled_apl_in_this_set"])) if r["labelled_apl_in_this_set"] else ""))

    kept = {}
    for name in ("TARGET-AML", "FIMM"):
        c = cohorts[name]
        P = kept[name] = np.array([apl_prob(pd.Series(c["X"][i], index=ens))[0] for i in range(len(c["X"]))], float)
        add(name, P, c["fus"][:, J])                  # these two are scored from the counts on the audit's shared genes

    am = np.load(os.path.join(D, "amlcg_fusion_gate_scores.npz"), allow_pickle=True)     # the shipped signature's scores of the 246 AMLCG adults (exp32)
    Pa = am["P"][:, [str(n) for n in am["names"]].index("t15_17")].astype(float)
    add("AMLCG", Pa, np.zeros(len(Pa)))                                                  # the trials excluded APL

    lg = R.load_leucegene()
    Pl = np.array([apl_prob(pd.Series(lg["X"][i], index=ens))[0] for i in range(len(lg["X"]))], float)
    add("Leucegene", Pl, lg["fus"][:, J])

    # ADDED AFTER THE FIRST RUN, so it is not part of what was fixed beforehand: TARGET-AML's labels carry no APL column, so the rule above counted none of its
    # children. The study excluded APL from enrolment, and under that reading every child is a patient without it. Counted once a child (lib_acc.one_row_per_child).
    pt = kept["TARGET-AML"][one_row_per_child(cohorts["TARGET-AML"]["ids"], np.ones(len(kept["TARGET-AML"]), bool))]
    out["added_after_first_run_TARGET_by_design"] = {"false_alarms": int((pt >= FOUND).sum()), "of": int(len(pt)), "not_scored": int(np.isnan(pt).sum())}
    print("TARGET-AML, APL excluded by design (added after the first run): false alarms %(false_alarms)d of %(of)d" % out["added_after_first_run_TARGET_by_design"])
    out["read_with"] = ("No set here has both 100 patients with APL and 100 without, so the plan's 95% rule cannot be met for APL on these numbers; "
                        "recall comes from GSE172057 alone, false alarms from the other sets.")
    res = os.path.join(HERE, "results", "exp50_apl_gse172057.json")
    with io.open(res, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    print("wrote results/exp50_apl_gse172057.json")


if __name__ == "__main__":
    main(sys.argv[1])
