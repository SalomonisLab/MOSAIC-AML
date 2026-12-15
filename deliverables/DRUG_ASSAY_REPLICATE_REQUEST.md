# Request: replicate wells in the ex-vivo drug screen

**For:** the wet lab running or planning ex-vivo inhibitor screens used to train COMPASS-AML.
**Status:** proposal (2026-12-11). No new data exists yet.

## Why

COMPASS-AML predicts ex-vivo drug sensitivity from expression. Its drug-specific accuracy (interaction
AUROC 0.671, 0.682 with the deployed matrix-factorization blend) is limited by the assay, not by the model:

- Repeat wells of the same specimen, drug and dose agree with a median per-drug correlation of 0.529
  (27 drugs with enough repeats). That caps any predictor at a Spearman correlation of about
  sqrt(0.529) = 0.727. Repeat wells differ by a median of 13.7 percentage points of viability.
- Only 15.4% of (specimen x inhibitor x concentration) cells in the BeatAML screen have more than one
  well, so averaging the existing repeats cannot raise that cap (measured: reliability 0.192 vs 0.168
  after averaging; `EXPERIMENT_RESULTS_A3_A5.md`).
- For 40 of 118 inhibitors (38 "unreliable", 2 "unmeasurable"), repeat wells barely agree (median
  reliability 0.03, maximum 0.15). These drugs are no longer ranked in MOSAIC drug reports. They include
  cytarabine and azacitidine, the backbones of intensive and non-intensive AML therapy. Their predicted
  ex-vivo sensitivity does not predict clinical remission (cytarabine AUROC 0.435 in BeatAML and 0.552
  on dataset 32266596; azacitidine 0.455 to 0.540 in non-intensively treated patients).

No modeling change can raise this cap. More repeat wells would.

## What to change

1. **Plate every drug-dose cell in duplicate** for new specimens, at minimum for the 42 approved agents.
   Triplicate is better for the approved agents in the unreliable tier (cytarabine, azacitidine,
   dasatinib, nilotinib, ibrutinib, bortezomib, panobinostat, selinexor, lenalidomide and others).
2. **Keep the full dose series.** Restricting to doses up to 1 uM made the label worse (reliability 0.102
   vs 0.192), because several compounds discriminate only at the top dose decade.
3. **Record the replicate identity** per well, so reliability can be measured per drug rather than
   inferred.

## Expected gain (a projection, not a measurement)

If the per-well reliability stays at 0.529, averaging k wells raises it by the Spearman-Brown formula,
r_k = k r / (1 + (k - 1) r):

| wells per cell | reliability | correlation ceiling |
|---|---|---|
| 1 (now) | 0.529 | 0.727 |
| 2 | 0.692 | 0.832 |
| 3 | 0.771 | 0.878 |

This assumes the duplicate wells are independent and that the released curve-fit AUC is computed from
their average. The gain must be confirmed on the first batch of duplicated plates before it is claimed.

## What it would enable

- Drug rankings for cytarabine, azacitidine and the other non-reproducing approved agents, which are
  currently declined.
- A test of whether a reliably measured ex-vivo response predicts clinical response, which is not
  possible with the current single-well data.
