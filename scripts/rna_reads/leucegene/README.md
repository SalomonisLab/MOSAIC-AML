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

With **20 or more spanning reads**:

* **mutant**: 5 or more carrying reads, and 5% or more of the spanning reads;
* **wild-type**: 1 or fewer carrying reads;
* **not determined** otherwise, or with fewer than 20 spanning reads: left out of the scoring and listed.

## Counter

Identical to the Alliance test: `align_one.sh` (STAR 2.7.5c, GRCh38.d1.vd1 + GENCODE v36, the GDC's two-pass settings; the copy here adds only a step
that keeps some reads) and `extract_one.py`, with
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
length starting at the site. With 20 or more reads a site is **mutant** (5 or more such reads, 5% or more) or **clear** (1 or fewer). A category counts only
when **every** one of its sites is mutant or clear: mutant if any is mutant, otherwise wild-type. U2AF1 has a second copy in GRCh38, so its reads map
ambiguously and its categories may come out not determined.

The RNA side is the app's own result on these BAMs (`shipped` in the RNA output), over every patient and category with DNA truth: the share of DNA-mutant
rows the reads find and the share of read findings the DNA confirms, with 95% Wilson intervals, on all rows (too few RNA reads counts as not found) and on
rows with enough RNA reads, with "no mutation for everyone" beside them; counts per category. **These are catalogued alleles found**, not a mutation's full
recall: a change of the same gene at another position is missed by both sides and counts on neither. No pass mark is attached: the plan's rule is per
mutation, and no hotspot category has passed a first cohort.

## Added 2026-12-22 after a design review, still before any read was processed

The queued jobs were held while these were made.

* Truth: *mutant* also needs 20 spanning reads, and a hotspot category counts only when every site is determined, so thinly covered patients cannot stay in
  only when positive. Per-site counts are saved; DNA read counts are listed with each disagreement.
* The public records do not say outright that the exomes are leukaemia DNA (tissue "blood" or "bone marrow", a "Tumor: no" field; the project is "AML exome
  sequencing" and each run is titled "acute myeloid leukemia"). Checked before any verdict: **at least 80% of the patients published as NPM1-mutant must be
  mutant in their exome**, or there is no verdict.
* The scorer stops on a missing result that is not listed as examined, above 5% missing without `--examined`, and if a counting step failed.
* A second try now happens only after a first try has failed.
* No pass mark for the pooled hotspot rows; they are reported as catalogued alleles found.

## Technical change, 2026-12-23, before any result was read

The first pilot job failed after 27 seconds: the temporary disk of the node it landed on was full, and nothing had been downloaded. Its lock was removed,
the pilot was resubmitted with the workers' check of free space, and it and the queued workers were limited to nodes with more than 170 GB free in `/tmp`.
No data, counter, truth definition or scoring rule changed.

## Kept for later

The small alignment of each exome's target reads (which now include FLT3 exons 13-15) is kept on the cluster, and so are the RNA reads over the genes the
app's counters look at (`rna_slice.bed`; `align_one.sh` here is the Alliance script plus that one step). Later checks, such as FLT3 tandem duplications
against DNA or a changed read counter against the same exomes, can then be written with their rules fixed before anyone reads their results. None of that
is part of this test.

## FLT3 tandem duplications, added 2026-12-22, before any exome or read of these patients had been processed

Rewritten the same day after a design review, still before any.

**Why.** On BeatAML, against the clinical FLT3-ITD field, the app's duplication counter finds 93 of 105 carriers (recall 88.6%) and 93 of its 111 findings
are recorded positive (precision 83.8%): both under 90%, over 450 specimens. The reads suggest the field is often wrong or about another sample: 17 of the
18 "false alarms" carry an in-frame duplication of the juxtamembrane domain on 1% or more of the read pairs there, and 9 of the 12 "misses" carry none
(`why_beataml.py`). Those are the same reads the counter counts, so this proves nothing: BeatAML stays unresolved. An independent check needs DNA.

**Question.** Does the counter, unchanged, find the FLT3 duplications that the patient's own tumour DNA shows?

**Truth** (`flt3_truth.sh`: PCR duplicates are removed from the exome alignment `exome_one.sh` keeps, then Pindel 0.2.5b9; `flt3_truth.py` reads its
insertions, tandem duplications and deletions with inserted bases):

* *covered*: the median depth over FLT3 exon 14 (chr13:28,034,082-28,034,214), mapping quality 20 or more and no duplicates, is 20 or more;
* *qualifying record*: 6 or more inserted bases, a net gain that is a multiple of 3, and a breakpoint in chr13:28,033,840-28,034,390;
* **carrier**: covered, and 5 or more sequenced fragments show a qualifying record (each fragment once, both mates together); **non-carrier**: covered,
  and 1 or none; otherwise not determined.

The truth shares no code with the counter, but takes its window (widened by 60 bases) and its 6-base minimum from it. Checked on made-up reads: planted
duplications of 30, 60, 90 and 150 bases are found, one beside a deletion is found, and one molecule copied ten times counts once.

**Counter.** `itd` in `extract_one.py`'s output: the app's `_itd_evidence` as released in v0.2.11, catalogue 4 (*found*: 3 or more reads with one length,
0.5% or more of the reads there).

**Checked before any verdict**, or there is none: at least 70% of the patients published as FLT3-ITD positive (Metois et al.) whose exome was processed
are carriers by this truth (not determined counts as not seen), and 20 or more scored patients are carriers.

**What is reported.** Recall and precision, both 90% or more or not (point estimates; 95% Wilson intervals shown), with "everyone carries it" and "no one
does" beside them; the same for exomes of median depth 60 or more; every disagreement with its DNA depth and fragments; the counter's result for the
patients the DNA cannot determine. `score_flt3.py`, once, after every job.

**What it can mean.** There is no first cohort for FLT3 duplications (BeatAML is unresolved), so no outcome here makes the FLT3 duplication finding meet
the plan's rule. With about 37 carriers at most, one or two patients can decide whether a figure is over 90%. The exome is the less sensitive side:
recall covers only duplications that 5 or more exome fragments show, and a small clone present in RNA but below that reach is counted as a false alarm, so
low precision alone would not show that the counter is wrong.

**What was known before this was written.** The published FLT3-ITD statuses had been counted over all 691 specimens (220 positive); during the design
review also over these 110 patients (37 positive, 73 negative). Audemard et al. 2019 report finding FLT3 duplications in Leucegene's RNA reads with their
k-mer method. No exome alignment, RNA result or truth file of this cohort existed on the cluster.

## What each outcome would mean

This cohort can only be the *second* one (about 35 carriers). If the Alliance test meets the first condition **and** this one agrees, the NPM1 **read finding**
meets the plan's rule; in any other case it does not. Either way this says nothing about the likelihood the report shows for NPM1.

## Files

`sample_sheet.py` (public metadata -> `patients.tsv`, `jobs.tsv`), `targets.py` (regions), `exome_one.sh` + `truth.py` + `hotspot_truth.py` (DNA),
`align_one.sh` + `../alliance/extract_one.py` (RNA), `worker.sh` (cluster), `score.py`.
