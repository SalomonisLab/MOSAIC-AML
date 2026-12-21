# RNA-read evidence

What the patient's own RNA reads add to the mutation likelihoods. The app (`pipeline/amlmm/modalities/rna_reads.py`, with the BAM reader
`bam_reader.py`, standard library only) counts, in a coordinate-sorted, indexed BAM:

- the hotspot substitutions of 23 mutation categories (94 sites; 18 of them are also rated by the expression model), at the sites of `pipeline/rna_reads_catalogue.json`;
- the NPM1 exon 12 four-base insertion;
- an FLT3 internal tandem duplication (soft-clipped reads that repeat the transcript);
- truncating changes (nonsense, frameshift, splice site) in 25 loss-of-function genes that no population database lists (gnomAD v4 allele
  frequency 0.001 or more is excluded, and so is any change seen in 1% or more of the BeatAML specimens, which is an alignment artefact);
- missense and in-frame changes (v0.2.8): every missense substitution, in-frame insertion or deletion and stop-lost change in the coding sequence of the same 25 genes, with the same
  filters, and a missense change in the DNA-binding domain of TP53 (26 categories; see "Missense and in-frame changes" below);
- reads across the exon junctions of the fusions the screen rates (v0.2.7): soft-clipped reads at the exons of 20 genes (CBFB, MYH11, RUNX1, RUNX1T1, PML, RARA and
  KMT2A with 13 partners) that continue into an exon of the partner gene (GRCh38 only; see "Fusion junctions" below).

Each category with a measured likelihood ratio (`pipeline/rna_reads_rates.json`) has its expression likelihood moved by the evidence. A positive
finding is graded by its read support: *strong* when at least 10 reads show the change and they are at least 15% of the reads at the site (2% for
an FLT3 duplication, which is a share of all reads over the region), *weak* otherwise. A strong finding multiplies the odds by `lr_positive_strong`
(22 to 321), a weak one by `lr_positive_weak` (2 to 71); a covered position with no finding multiplies them by `lr_negative`, on the profile the
ratios were measured on only (hg38, STAR, reads of 75 bases or more, paired). On any other profile only a finding changes a likelihood (TopHat does
not align the NPM1 insertion at all). A likelihood the reads raise is shown as at most 95% (the findings raised to the ceiling were right 94% of the
time against the exome labels in BeatAML and 93% in TCGA-LAML). The reads refine a likelihood the expression model gives: a category it abstains on
(CBL, SMC1A, FLT3 other TKD/JM) stays not rated. A category with the missense scan uses one ratio for each of six states instead of these three (see "Missense and in-frame changes"). Nothing is fitted at run time. The BAM must be from the same specimen as the expression file; the
app asks the person to confirm that and cannot check it.

Fusion junctions are used differently, because the fusion screen already has a likelihood from expression and a read that crosses a junction can only
show a fusion, not rule one out: a found junction multiplies the odds by the category's `lr_found` (252 to 316), up to the same 95% ceiling, and finding
none changes nothing.

## What was measured (numbers: `deliverables/rna_reads_evidence.json`)

BeatAML, 450 specimens from 410 donors that have an RNA BAM and an exome-based label, donor-grouped 5-fold cross-fitting of the ratios. Reads are
used for the 41 categories that have a read source, an expression rating and at least 3 carriers; no category was chosen or dropped by its
cross-validated score (an earlier version did that and was optimistic, as an independent audit showed). The grade limits were picked among five pairs
on this cohort (they move the count of real mutations rated likely by about 2% at most), and the donor folds move the counts by a few rows
(`donor_fold_seeds`, `grade_sensitivity` in the record). The hotspot catalogue was read off the same exome table, so a carrier of a site no other donor
has counts as not found.

| 17,994 rows, 962 real mutations | expression alone | with RNA reads |
|---|---|---|
| real mutations rated likely | 368 (38%) | 755 (78%) |
| rated likely that are real | 77% | 89% |
| real mutations rated unlikely | 440 (46%) | 147 (15%) |
| rated likely that are not mutated | 108 | 92 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.3% |
| log-loss | 0.1305 | 0.0608 |
| per-category AUROC, mean (median), 41 categories | 0.820 (0.829) | 0.954 (0.976) |

Over all 50 categories of the panel on the same specimens (6 have no read source): likely holds 75% of the real mutations (38% from expression alone),
19% are rated unlikely (46%), 88% of the likely ratings are real (77%). On the 18 hotspot categories alone: 91% (29%), 8% (52%), 93% (72%).
The two categories the expression model abstains on that have the scan (CBL and SMC1A, 7 real mutations each) are counted as rated unlikely in these figures; the app shows them as not rated.

TCGA-LAML (137 patients, TopHat, hg19, 50-base reads; the 18 hotspot categories; positive findings only; truth from cBioPortal and the GDC MAFs):
real mutations rated likely 14% to 78%, rated unlikely 47% to 7%, rated likely that are real 60% to 76%, rated likely that are not mutated 8 to 22.
Part of those 22 are probably reads that show a mutation the exome calls missed: 7 are SRSF2 findings at 38-58% of reads with the P95H/L/R
spectrum, and exome capture covers the first exon of SRSF2 poorly.

What each kind of evidence finds, against the exome labels (BeatAML, rows with enough coverage; `findings_by_source` in the record):

| evidence | real mutations found (strong, weak) | false findings (strong, weak) |
|---|---|---|
| hotspot sites (18 categories rated by the expression model) | 337 of 370 (91%; 312, 25) | 34 in 6,926 (0.5%; 6, 28) |
| NPM1 four-base insertion | 86 of 86 (85, 1) | 9 in 322 (2.8%; 7, 2) |
| FLT3 tandem duplication | 93 of 105 (89%; 86, 7) | 18 in 338 (5.3%; 10, 8) |
| truncating changes in 25 genes | 246 of 367 (67%; 213, 33; missense changes are scanned for separately, next row) | 72 in 7,705 (0.9%; 32, 40) |
| missense or in-frame changes in 22 categories (v0.2.8) | 135 of 394 (34%); 71 of them (18%) in a category where nothing else was found | 196 in 8,072 (2.4%); 189 with nothing else found |

A strong finding was a real mutation 93% of the time (696 of 751), a weak one 46% (66 of 144); in TCGA-LAML 89% (59 of 66) and 60% (15 of 25).
Some false findings are real mutations the exome missed: all 9 NPM1 and all 18 FLT3 false findings are insertions or duplications when the reads are
read one by one, and in an earlier check of the hotspot findings against the clinical panel as a second truth (269 specimens, 4,751 rows) 10 were wrong
(precision 96.7%). The BAM reader gives the same base counts as `samtools mpileup -q20 -Q20 -B` at all but 1 of 4,477 positions on 60 BeatAML BAMs
(`cluster/validate_reader.py`); an independent check of 44,220 positions in 6 BAMs found 30 that differ by one read.

## Fusion junctions (v0.2.7)

The fusion screen's four categories (inv(16), t(8;21), t(15;17) and the KMT2A rearrangements) have a likelihood from expression, the signature. A BAM adds a second,
independent look: reads that cross the junction of the fusion. The scan uses `data/fusion_exons_hg38.tsv` (361 exons of the GENCODE v44 canonical transcripts of
CBFB, MYH11, RUNX1, RUNX1T1, PML, RARA and KMT2A with MLLT3, AFF1, MLLT10, MLLT1, ELL, AFDN, MLLT6, SEPTIN9, MLLT11, TET1, ARHGEF12, GAS7 and EPS15; made by
`make_fusion_exons.py`) and the rule in the catalogue (`rule.fusion`). A read counts for a junction (exon i of one gene joined to exon j of another) when it is
soft-clipped by at least 8 bases at either end, overlaps an exon of one of the genes (or lies within 5 bases of one), contains the 20 bases centred on the joined junction (the alignment may sit 2 bases either side
of it, so at least 8 bases lie on each side; either strand) and then agrees with the joined transcript over 150 bases with at most 2 mismatches. Reads are counted by
fragment (distinct read names); a category is *found* when its best junction has at least 5 fragments. A finding multiplies the odds of the signature's likelihood
by `lr_found` (`pipeline/rna_reads_rates.json`, `fusions`), up to the 95% ceiling (or the signature's own likelihood where that was higher). Reads that show no junction
change nothing: the reads of a real fusion often do not cross the junction in the alignment, and the urgent PML::RARA call must never be lowered by missing reads. The
same finding rates the mutation table's KMT2A fusion row, which has the label of the screen's KMT2A rearrangement.

Numbers: `deliverables/rna_reads_evidence.json`, `fusions` (BeatAML, the 451 specimens with a label, a scan and the shipped recipe's own out-of-fold signature score; ratios
cross-fitted by donor, 5 folds and 5 seeds; each category at the screen's own cut-off, 45% for PML::RARA and 50% for the others; always answering no scores 96.2%, 94.0%,
97.1% and 94.2%):

| | cases | signature alone: found, false alarms | with reads: found, false alarms | reads alone: found of cases, found in specimens without | log-loss, alone to with reads |
|---|---|---|---|---|---|
| PML::RARA | 17 | 15, 1 | 15, 1 | 15 of 17, 1 of 434 | 0.0342 to 0.0378 |
| CBFB::MYH11 | 27 | 25, 0 | 25, 0 | 25 of 27, 0 of 424 | 0.0326 to 0.0293 |
| RUNX1::RUNX1T1 | 13 | 9, 0 | 9, 0 | 9 of 13, 0 of 438 | 0.0567 to 0.0566 |
| KMT2A | 26 | 24, 0 | 25, 0 | 25 of 26, 0 of 425 | 0.0362 to 0.0298 |

The only count that moves is KMT2A (24 to 25 found). On the mutation table's KMT2A fusion row, found goes from 23 to 25 of 26, real mutations rated unlikely from 3 to 1,
false alarms stay at 2, log-loss 0.0499 to 0.0325. The PML::RARA log-loss rises because one specimen the label does not call has a PML exon 6 to RARA exon 3 junction in
25 fragments (the usual PML::RARA transcript) and a signature of 58%: probably a real APL the label lacks, counted as a false alarm for the signature and for the reads.
The reads' value here is less accuracy than evidence: they name the junction and the partner, and they are a second look that does not depend on expression.

Two checks decided the rule, before the ratios were fitted. (1) A first version (shifts of 3 bases, no whole-read check) made two false KMT2A findings, in specimens with no
KMT2A rearrangement; one (108 fragments) was a PICALM::MLLT10 patient (karyotype t(10;11)(p13;q14)) whose reads at the start of MLLT10 exon 9 carry 9 to 67 clipped bases
of PICALM sequence that share 7 bases with a KMT2A::MLLT10 junction. Shifts of 2 bases, and the whole-read check, each remove both. (2) With the whole-read check no junction
is seen in 2 or more fragments in more than 1% of the 383 specimens whose clinical table lists no fusion (without it, 8 junctions with shifts of 2 and 13 with shifts of 3
were, such as AFF1 exon 6 joined to KMT2A exon 12, in 78 to 79% of them), so the list of background junctions to ignore (`data/fusion_excluded_pairs.tsv`) is empty. Real junctions
keep a median 94% of their fragments under the check (lowest 74%), and the four variants of the rule (shift 0 only; shifts of 2, with and without the check; shifts of 3 with
it) find the same carriers: the rule was chosen on the false findings, not on the carriers found.

Not established: one cohort, one aligner and read length (BeatAML, hg38, STAR, 100-base paired reads); TopHat alignments (TCGA-LAML) carry no soft-clipped reads at these
junctions and the scan is not run on an hg19 BAM (the report says so). 13 to 27 carriers per category, so the 95% lower bounds of recall (Wilson) are 66%, 77%, 42% and
81%. Of the 9 carriers the reads miss, 6 are in specimens that hold no leukaemia (remission marrow or under 20% blasts, a specimen with no blast percentage counting as leukaemia; the label is the diagnosis's, the RNA the specimen's):
in the 398 specimens that hold leukaemia the reads find 15 of 15 PML::RARA, 25 of 25 CBFB::MYH11, 8 of 10 RUNX1::RUNX1T1 and 25 of 26 KMT2A. Only these four categories and the
listed KMT2A partners are searched. An RNA read is not a clinical confirmation: a call the reads support still asks for FISH / RT-PCR, and the urgent APL alert is the same one the
signature sets.

Found by an independent audit (it reproduced every count, and the scan itself on all 510 BAMs) and left as they are: (1) reads do not start an APL alert on their own: a finding multiplies the odds by 295, so the PML::RARA likelihood reaches
the 45% cut-off only when the signature is at least about 0.3% (a row under about 0.1% stays hidden), and the 15 carriers the reads found all had a signature of 74% or more. (2) Six junction pairs of KMT2A with AFDN, AFF1, MLLT10 and MLLT1 (13 junction ids) have 20-mers that also occur in normal
transcripts, so a normal read clipped at an exon edge can pass the whole-read check; in BeatAML they reach 2 fragments at most and the threshold of 5 does not scale with depth, so a deeper library or another aligner could put normal specimens at it. (3) In all four categories the share of specimens without
the fusion that are found is below the floor of 0.3%, so each ratio is the share of carriers found divided by 0.003; at the 95% upper bound of that share the ratios would be about 69, 102, 87 and 105 instead of 252 to 316. The choices of the rule that limit false findings were made on the same 510 BAMs.
(4) Intra-exonic breakpoints, KMT2A partial tandem duplications and reads with an indel across the junction are not seen by design. (5) A BAM with almost no soft-clipped reads (fewer than 50 in these genes) shows nothing and the report says so. (6) The labels are the clinical table's: two of the carriers the reads miss are one donor whose karyotype and FISH are not a classic t(8;21),
and one has a complex karyotype with no 11q23 change, so the recall of the reads may be understated.

## Missense and in-frame changes (v0.2.8)

Most mutations of DNMT3A outside R882, EZH2, GATA2, WT1, SMC3 and TET2, and of the DNA-binding domain of TP53, are single amino-acid changes, which the truncating scan does not see.
The same pass over the coding sequence of the 25 genes now also keeps every missense substitution, in-frame insertion or deletion and stop-lost change, with the filters of the
truncating candidates: at least 3 reads and 10% of the reads, depth 10 or more, both strands (substitutions), not listed in gnomAD v4 at 0.001 or more, and not seen in 1% or more of
the BeatAML specimens at 10% of the reads or more. The last filter has no exception for a known hotspot (the hotspot categories read their own sites): six keys join the 33 of the
truncating filter, DNMT3A R882H and R882C, an in-frame deletion in CBL and three changes in ZRSR2. `denovo.missense` in the catalogue says, for each of 26 categories, which gene,
which kinds and which codons count: DNMT3A outside R882 leaves out codon 882, the TP53 hotspot category counts a missense change in codons 94 to 312, and the TP53 loss-of-function category
takes only in-frame and stop-lost changes. 22 of the 26 have ratios; CBL and SMC1A (the expression model abstains, so they stay not rated), KMT2D (no expression model) and SETBP1 (fewer than 3 carriers) do not.

A category with the scan is in one of six states: no finding (N), a weak or strong truncating or hotspot finding (Tw, Ts), a missense or in-frame change only (M), or both (TwM, TsM).
Each state has its own ratio, fitted like the others (donor-grouped, shrunk toward the pooled ratio of the same state with a prior of 6, a floor of 0.003 on the share of rows without
the mutation in a state and a cap of 0.97 on the share of carriers found). A finding never lowers a likelihood, no finding never raises one (and lowers it on the validated profile only, as before),
and two findings are worth at least as much as either alone: without that last rule the floor, which is the same for a rare pair as for a common single finding, put 38 of the 44 pair ratios
below one of their parts. A missense or in-frame change alone was right for 71 of 260 findings (27%, about 6 times the 4.7% of rows that are real mutations), so a likelihood it raises is shown
as at most 49%, under the 50% where the word *likely* starts; where expression alone already gave more it is not lowered. The ceiling is a choice, not a fit: at 0.30, 0.45 or 0.49 the BeatAML
counts are the same, and at 0.65 or more 19 more real mutations and 26 more non-mutated rows are rated likely (`ceiling_sensitivity` in the record).

BeatAML, the same 450 specimens, 17,994 rows and 962 real mutations, donor-grouped cross-fit (a row's ratios never saw its donor):

| | expression alone | reads without the scan (v0.2.7) | reads with the scan (v0.2.8) |
|---|---|---|---|
| real mutations rated likely | 368 (38%) | 747 (78%) | 755 (78%) |
| rated likely that are real | 77% | 89.0% | 89.1% |
| real mutations rated unlikely | 440 (46%) | 182 (19%) | 147 (15%) |
| real mutations rated possible or likely | 54% | 81% | 85% |
| rated likely that are not mutated | 108 | 92 | 92 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.3% | 98.3% |
| log-loss | 0.1305 | 0.0667 | 0.0608 |
| per-category AUROC, mean (median), 41 categories | 0.820 (0.829) | 0.933 (0.952) | 0.954 (0.976) |

Over five donor-fold seeds the real mutations rated likely are 750 to 757 with the scan (742 to 747 without it), those rated unlikely 143 to 147 (179 to 182) and the non-mutated rows rated likely 89 to 97
(88 to 96). The largest gains are in the categories that are mostly missense: DNMT3A outside R882 has 7 of 38 rated unlikely (expression alone 31, without the scan 20) and AUROC 0.91 (0.66, 0.83), the TP53 hotspot category 1 of 29 (9, 5) and
0.98 (0.87, 0.94), SMC3 3 of 8 (8, 8) and AUROC 0.93 (0.78 without the scan). Of the 21 scanned categories whose AUROC can be computed it is higher than without the scan in 11, by up to 0.18, and lower in 8, by 0.009 at most
(NF1, 0.916 to 0.907); two are the same. The non-mutated rows rated likely rise by one in some categories and fall by one or two in others, and add up to the same 92.

Not established. (1) One cohort, one aligner and one read length (BeatAML, hg38, STAR, 100-base paired reads); the scan is not run on an hg19 BAM (TopHat alignments) and TCGA-LAML has no scan numbers. (2) RNA cannot tell a harmful
change from a harmless one or a somatic change from a germline one: a rare germline variant that gnomAD does not list at 0.001 or more reads as a finding. Rare germline variants are the main source of the 189 findings in rows without the mutation, and
the allele fraction does not separate them from somatic ones (an idea round found medians of 0.49 and 0.47). That is why a missense change alone never reaches *likely*. An AlphaMissense score added nothing as a filter in cross-validation
(and its licence, CC BY-NC-SA 4.0, does not fit this repository). (3) The two abstained categories and KMT2D are not rated from reads: reads refine a likelihood the model gives, they do not create one. (4) 22 categories with 3 to 51
carriers each: the ratios of a category with few carriers are mostly the pooled ones.

## Rebuilding it

1. `python build_catalogue.py ../../pipeline/rna_reads_catalogue.json` (inputs in `data/`: the hotspot sites of the BeatAML exome table, GENCODE
   canonical transcripts of the 25 genes and their sequence, gnomAD v4 allele frequencies inside those exons).
2. Count the evidence in every BAM of a cohort: `python ../../pipeline/amlmm/modalities/rna_reads.py <bam> out.json`, or on a cluster
   `cluster/run_extract.sh` (5 BAMs per task; `--candidates` keeps every truncating, missense and in-frame candidate so the cohort filter can be built; hotspots only for an
   hg19 cohort, which is all the app does for it).
3. `python build_cohort_filter.py <folder of json>` writes `data/recurrent_candidates.tsv`; run step 1 again so the catalogue carries it.
4. `python collect_evidence.py <folder of json> <id map | identity> ../../pipeline/rna_reads_catalogue.json out/beataml_evidence.tsv.gz`
   (the loss-of-function and missense calls are recomputed from the stored candidates with the filter, so no BAM is read again; the table has the columns `ms_*` for the scan).
5. `python build_tcga_truth.py <folder of the GDC masked MAFs>` once; `python fit_rates.py --evidence out/beataml_evidence.tsv.gz --data
   ../accuracy_audit/data --tcga-evidence out/tcga_evidence.tsv.gz --tcga-truth data/tcga_truth.tsv --out-rates ../../pipeline/rna_reads_rates.json
   --out-evidence ../../deliverables/rna_reads_evidence.json`, then `python make_evidence.py` (the numbers the report quotes).
   `desktop/test/reads-evidence.test.mjs` fails when the catalogue or the rates change without these being run again.
6. Fusion junctions: `python make_fusion_exons.py gencode.v44.basic.annotation.gtf.gz GRCh38.fa` (once; public inputs), `python ../accuracy_audit/exp31_fusion_oof_beataml.py`
   (the signature's out-of-fold scores, once the audit data exist), the extraction of step 2 with all sources and `--candidates`, `python build_fusion_background.py <folder of json>
   <id map | identity> <clinical.xlsx>` (rewrites `data/fusion_excluded_pairs.tsv`; run step 1 again if it changed), step 4, `fit_rates.py` and then
   `python fit_fusion_rates.py --evidence <folder of json> --idmap <id map> --data ../accuracy_audit/data` (it adds the `fusions` section to the rates file and the record,
   so it comes after `fit_rates.py`), and `make_evidence.py`.

`out/` (the per-specimen evidence tables) is not committed.
