# Does the NPM1 insertion counter work on a cohort it has never seen? (pre-registered test)

Written and committed **before any sample of this cohort was aligned or counted**. Nothing below may be changed after the results are seen; a change made
for a technical failure is written down here with its reason before the scoring run.

## Question

The app counts the NPM1 exon 12 four-base insertion in a patient's RNA reads. On BeatAML (where the counter was developed and its grades were chosen) it
found 86 of 86 carriers. Does it find NPM1 mutations, checked against DNA sequencing, in a cohort that no part of the app has seen?

## Cohort and truth

GEO **GSE137851** (CALGB/Alliance trials; younger adults with cytogenetically normal AML; Papaioannou et al., Nat Commun 2019), total RNA-seq, open raw
reads in SRA (PRJNA573666). Every patient sample whose series record says NPM1 *mutant* or *wild-type*: **361** (222 mutant, 139 wild-type).
NPM1 status comes from DNA: targeted amplicon sequencing (the same authors' methods, Haematologica 2022, doi:10.3324/haematol.2021.266643).
No model, cut-off or experiment of this app has used the cohort; only its public series record was read before this file was written.

## One thing that differs from how the app runs

The reads are **50 bases** long. The app runs its NPM1 scan only on reads of 75 bases or more, so on these BAMs the app as shipped would skip it.
This test therefore calls the app's own counting function (`rna_reads._npm1_evidence`) directly, unchanged. A pass would justify letting the app run the
scan on 50-base reads; a failure leaves the app as it is. 50 bases is the harder case for finding an insertion.

## Fixed beforehand

* **Alignment:** NCBI's copy of each run -> `fasterq-dump` -> STAR 2.7.5c on the GDC's GRCh38.d1.vd1 + GENCODE v36 index, with the GDC's two-pass
  settings (the command line in the BeatAML BAM headers; `align_one.sh`), sorted and indexed with samtools.
* **Counter:** `pipeline/amlmm/modalities/rna_reads.py` and `bam_reader.py`, catalogue version 4, as released in v0.2.11 (commit d499518), unchanged.
  NPM1 rule: *found* when at least 3 reads with mapping quality 20 or more carry a 4-base insertion at the exon 12 anchors and they are at least 1% of the
  reads there. *Strong*: at least 10 such reads and 15%.
* **Primary endpoint:** recall and precision of *found* against DNA *mutant*, with 95% Wilson intervals. **Pass** (the plan's rule, ACCURACY_PLAN.md
  section 6): the lower bound of both is 0.90 or more. Always answering "mutant" is shown beside it (precision 61.5%), as is always "wild-type".
* **Secondary:** the same table for *strong* findings only; the number of samples with fewer than 20 reads at the site; what the app as shipped does with
  these BAMs.
* **Samples that fail** to download or align twice are listed and left out. If more than 5% fail, the failures are examined before anything is scored.
* **One analysis**, by `score.py`, after every sample has been processed. The cluster jobs read a list without the labels (`jobs.tsv`), in random order;
  labels are joined only by `score.py`. Checks of the pipeline on the first samples use the alignment logs only.

## What a pass would not show

One cohort from one trial group, adults under 60 with a normal karyotype, one library type. BeatAML agrees (86 of 86) but is the cohort the counter was
developed on, so it is not a second untouched cohort.

## Amended 2026-12-22 after a design review, while the jobs were running (no result file had been opened)

* **Prevalence.** 61.5% of this cohort is NPM1-mutant, which flatters precision. `score.py` also gives the precision the same recall and false-alarm rate
  would give at 30%, roughly unselected adult AML (keeping 90% there needs 6 or fewer false alarms among the 139). Any claim is limited to cytogenetically
  normal AML of younger adults.
* **What is tested.** The counter called directly on 50-base reads, which the app as shipped skips, and the **read finding**, not the likelihood the report
  shows. The shipped path on longer reads is tested only in the second cohort (`../leucegene/`).
* **The verdict** is renamed `meets_first_cohort_condition` and also checks 100 or more carriers and 100 or more without (here 222 and 139). If it is met and
  the second cohort agrees, the NPM1 read finding meets the plan's rule. If it is not met, the rule is not met on this test; that would not show the counter
  is below 90% (with a true recall of 93%, 209 of 222 must be found, which happens 31% of the time).
* **Enforced.** The scorer stops on a missing result that is not listed as examined, above 5% missing without `--examined`, and if a counting step failed.
  A failure is a sample with no result file (the worker's second pass can overlap a first try still running).

## Result (2026-12-23, scored once; `result.json`)

All 361 samples were processed and none left out. **Recall 206 of 222 (92.8%, 95% interval 88.6 to 95.5); precision 206 of 217 (94.9%, 91.2 to 97.2)** at
this cohort's 61.5% prevalence, 83.4% at 30% (73.6% at the unfavourable ends). Always answering "mutant" is right in 61.5% of its findings. **The
first-cohort condition is not met** (the lower bound of recall is under 90%), so the NPM1 read finding does not meet the plan's rule, whatever the second
cohort shows.

Strong findings: none of 222 (on these 50-base reads the inserted share never reached 15%: median 5.7%, highest 13%). One sample had under 20 reads at the
site. The app as shipped ran no NPM1 scan on any of them. The 11 findings in wild-type patients show the insertion in 7 to 42 reads (1.5 to 10% of the
reads there); whether DNA testing missed those or the alignment produced them is not established.

**A check of the disagreements after the scoring** (independent audit; not part of the test and it changes no verdict) suggests some DNA statuses may be
wrong: 9 of the 11 wild-type patients with a finding have the HOX gene expression typical of NPM1-mutant AML (28 of the other 128 wild-types do), and 3 of
the 16 missed patients look wild-type by expression and show no inserted read at 310 to 443 reads. So this test does not show that the counter finds less
than 90%, nor that it finds more. The labels in `samples.tsv` match the GEO record for all 361, and the scorer as first committed gives the same table and
verdict (54 result files existed when it was amended).

## Files

`sample_sheet.py` (public metadata -> `samples.tsv`, `jobs.tsv`), `align_one.sh`, `extract_one.py`, `worker.sh` (cluster), `score.py`.
