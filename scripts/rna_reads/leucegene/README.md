# A second untouched cohort for the NPM1 insertion counter, with DNA truth (pre-registered)

Written and committed **before any read of these patients was processed by us**. Nothing below may be changed after the results are seen; a change made
for a technical failure is written down here with its reason before the scoring run.

## Question

The app counts the NPM1 exon 12 four-base insertion in a patient's RNA reads, on reads of 75 bases or more. The test on the Alliance cohort
(`../alliance/`) uses 50-base reads, which the app as shipped skips. Does the counter, run as shipped on longer reads, find NPM1 mutations checked against
DNA in a second cohort that no part of the app has seen?

## Cohort

Leucegene (Quebec Leukemia Cell Bank, AML specimens). **Every patient with both a public tumour exome** (SRA PRJNA358716) **and public RNA-seq reads**
(GEO GSE49642, GSE52656, GSE62190 or GSE66917): **110 patients**, each with one exome run and one RNA library (`patients.tsv`). The RNA reads are paired,
mostly 100 bases. No model, cut-off or experiment of this app has used these reads; the fusion signatures and the July 2026 mutation-model check used
Leucegene's published gene counts, not its reads.

## Truth: the patient's own tumour DNA

Computed by `truth.py`, written independently of the app's counter, from the exome reads alone (`exome_one.sh`): read pairs that share a 31-base word with
the NPM1 gene (bbduk) are aligned with BWA-MEM 0.7.17 to the whole GRCh38 genome, and primary, non-duplicate alignments of mapping quality 20 or more that span
chr5:171,410,530-171,410,560 are counted. A read **carries** the mutation when the bases it inserts minus those it deletes, between 171,410,520 and
171,410,570, equal **+4**.

* **mutant**: 5 or more carrying reads, and 5% or more of the spanning reads;
* **wild-type**: 1 or fewer carrying reads, and 20 or more spanning reads;
* **not determined** otherwise: left out of the scoring and listed.

## Counter

Identical to the Alliance test: `align_one.sh` (STAR 2.7.5c, GRCh38.d1.vd1 + GENCODE v36, the GDC's two-pass settings) and `extract_one.py`, with
`rna_reads.py`, `bam_reader.py` and catalogue version 4 as released in v0.2.11 (unchanged in v0.2.12). *Found*: 3 or more reads of mapping quality 20 or
more carry the insertion, at 1% or more of the reads there. *Strong*: 10 or more and 15%.

## What counts as agreeing

The plan's rule (ACCURACY_PLAN.md section 6) asks of a second cohort point estimates of **90% or more for both the share of carriers found (recall) and
the share of findings that are right (precision)**, *found* against DNA. 95% Wilson intervals are shown, with the answers "everyone is mutant" and "no one
is". Also reported: the strong grade alone; whether the app as shipped runs its NPM1 scan on these BAMs; how the DNA truth compares with the NPM1 status
published for these patients (descriptive). This cohort cannot meet the rule's first condition by itself: it has far fewer than 100 carriers.

* Patients whose exome or RNA fails to download or process twice are left out and listed. If more than 5% fail, the failures are examined before anything
  is scored.
* **One analysis**, by `score.py`, after every job has finished. `jobs.tsv` holds only patient ids and run accessions, in a random order; no job reads a
  label or another job's output.

## What was known before this was written

* The published NPM1 status of these patients (Metois et al., Biomark Res 2025, supplement table 4) had been read for counting: 35 mutant, 65 wild-type,
  10 not given. The paper does not say whether a status came from clinical testing or from RNA reads, which is why it is not the truth here.
* Audemard et al. (Life Sci Alliance 2019, doi:10.26508/lsa.201900336) detect NPM1 insertions in Leucegene's RNA reads with a k-mer method and report
  117 of 118 clinically positive specimens found. A high recall is therefore to be expected; the truth here is the DNA, not their calls.
* No read of these patients had been downloaded or counted by us.

## Limits

One centre. The patients are those Leucegene chose to sequence by exome (a third have a KMT2A rearrangement, which rarely goes with NPM1 mutations).
Exome and RNA come from the same specimen.

## Added 2026-12-22, before any read was processed

A pilot exome job had been submitted and was cancelled while still waiting in the queue, so nothing had been processed. Added: duplicates are marked in the
exome step and left out of both DNA counts, and a secondary analysis of the hotspot mutations.

### Secondary: the hotspot sites and the FLT3 D835/I836 deletion

The same exomes give DNA truth at the 107 catalogued hotspot sites (23 categories). `hotspot_truth.py` counts, at each site, reads (primary, not
duplicate, mapping quality 20 or more) showing the alternative base at base quality 20 or more; for the deletion hotspot, a deletion of the catalogued
length starting at the site. A site is **mutant** with 5 or more such reads at 5% or more, **clear** with 1 or fewer among 20 or more reads. A category is
mutant if any of its sites is, wild-type only if all are clear, and otherwise not determined (left out). U2AF1 has a second copy in GRCh38, so its reads map
ambiguously and its categories may come out not determined.

The RNA side is the app's own result on these BAMs (`shipped` in the RNA output), over every patient and category with DNA truth: the share of DNA-mutant
rows the reads find and the share of read findings the DNA confirms, with 95% Wilson intervals, on all rows (too few RNA reads counts as not found) and on
rows with enough RNA reads; counts per category. The mark for a second cohort is again 90% or more for both.

## Files

`sample_sheet.py` (public metadata -> `patients.tsv`, `jobs.tsv`), `targets.py` (regions for the exome step), `exome_one.sh` + `truth.py` +
`hotspot_truth.py` (DNA), `../alliance/align_one.sh` + `extract_one.py` (RNA, unchanged), `worker.sh` (cluster), `score.py`.
