# RNA-read evidence

What the patient's own RNA reads add to the mutation likelihoods. The app (`pipeline/amlmm/modalities/rna_reads.py`, with the BAM reader
`bam_reader.py`, standard library only) counts, in a coordinate-sorted, indexed BAM:

- the hotspot substitutions of 23 mutation categories and one in-frame deletion, FLT3 I836del (107 sites: 94 that BeatAML's exome table carries, 12 more that two or more patients of public cohorts carry, and the deletion;
  18 of the 23 categories are also rated by the expression model), at the sites of `pipeline/rna_reads_catalogue.json` (v0.2.9; see "Public alleles, the FLT3 I836 deletion and the carrier gate" below);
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
time against the exome labels in BeatAML and 93% in TCGA-LAML). The reads refine a likelihood the expression model gives. A category it cannot rate (cross-validated AUROC below 0.65) is rated by the reads alone when at least 3 patients carry it (CBL and SMC1A, v0.2.10: shown as at most 49%, see "Categories the expression model cannot rate" below);
FLT3 other TKD/JM, with no read evidence counted for it, stays not rated. A category with the missense scan uses one ratio for each of six states instead of these three (see "Missense and in-frame changes"). Nothing is fitted at run time. The BAM must be from the same specimen as the expression file; the
app asks the person to confirm that and cannot check it.

Fusion junctions are used differently, because the fusion screen already has a likelihood from expression and a read that crosses a junction can only
show a fusion, not rule one out: a found junction multiplies the odds by the category's `lr_found` (252 to 316), up to the same 95% ceiling, and finding
none changes nothing.

## What was measured (numbers: `deliverables/rna_reads_evidence.json`)

BeatAML, 450 specimens from 410 donors that have an RNA BAM and an exome-based label, donor-grouped 5-fold cross-fitting of the ratios. Reads are
used for the 43 categories that have a read source and at least 3 carriers (41 that the expression model rates and, since v0.2.10, CBL and SMC1A, which it cannot and the reads rate alone); no category was chosen or dropped by its
cross-validated score (an earlier version did that and was optimistic, as an independent audit showed). The grade limits were picked among five pairs
on this cohort (they move the count of real mutations rated likely by about 2% at most), and the donor folds move the counts by a few rows
(`donor_fold_seeds`, `grade_sensitivity` in the record). The hotspot catalogue was read off the same exome table, so a carrier of a site no other donor
has counts as not found, unless two or more patients of public cohorts carry it too (27 of the 39 sites that only one BeatAML donor carries are hidden from that donor, the other 12 are not; counted by donor, not by specimen).

| 17,994 rows, 962 real mutations | expression alone | with RNA reads |
|---|---|---|
| real mutations rated likely | 368 (38%) | 767 (80%) |
| rated likely that are real | 77% | 89% |
| real mutations rated unlikely | 440 (46%) | 126 (13%) |
| rated likely that are not mutated | 108 | 93 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.4% |
| log-loss | 0.1305 | 0.0560 |
| per-category AUROC, mean (median), 39 categories | 0.820 (0.829) | 0.960 (0.988) |

Over all 50 categories of the panel on the same specimens (6 have no read source): likely holds 76% of the real mutations (38% from expression alone),
17% are rated unlikely (46%), 88% of the likely ratings are real (77%). On the 18 hotspot categories alone: 93% (29%), 5% (52%), 93.5% (72%). The AUROC is computed
for the 39 of the 41 categories the expression model rates that have at least 5 carriers and 5 non-carriers.
CBL and SMC1A (7 real mutations each), which the expression model cannot rate, are rated by the reads alone in these figures, as the app does since v0.2.10 (before, the figures counted them as rated unlikely and the app showed them as not rated; see "Categories the expression model cannot rate" below).

TCGA-LAML (137 patients, TopHat, hg19, 50-base reads; the 18 hotspot categories; positive findings only; truth from cBioPortal and the GDC MAFs):
real mutations rated likely 14% to 78%, rated unlikely 47% to 7%, rated likely that are real 60% to 76%, rated likely that are not mutated 8 to 22.
Part of those 22 are probably reads that show a mutation the exome calls missed: 7 are SRSF2 findings at 38-58% of reads with the P95H/L/R
spectrum, and exome capture covers the first exon of SRSF2 poorly.

What each kind of evidence finds, against the exome labels (BeatAML, rows with enough coverage; `findings_by_source` in the record):

| evidence | real mutations found (strong, weak) | false findings (strong, weak) |
|---|---|---|
| hotspot sites (18 categories rated by the expression model) | 343 of 370 (93%; 317, 26) | 37 in 6,926 (0.5%; 8, 29) |
| NPM1 four-base insertion | 86 of 86 (85, 1) | 9 in 322 (2.8%; 7, 2) |
| FLT3 tandem duplication | 93 of 105 (89%; 86, 7) | 18 in 338 (5.3%; 10, 8) |
| truncating changes in 25 genes | 247 of 381 (65%; 214, 33; missense changes are scanned for separately, next row) | 78 in 8,499 (0.9%; 34, 44) |
| missense or in-frame changes in 24 categories (v0.2.8; CBL and SMC1A v0.2.10) | 121 of 408 (30%); 85 of them (21%) in a category where nothing else was found | 208 in 8,866 (2.3%); 203 with nothing else found |

A strong finding was a real mutation 92% of the time (702 of 761), a weak one 45% (67 of 150); in TCGA-LAML 89% (59 of 66) and 60% (15 of 25).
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
truncating candidates: at least 3 reads and 10% of the reads, depth 10 or more, both strands (substitutions), not listed in gnomAD v4 at 0.001 or more (that table holds substitutions only, so an in-frame insertion or deletion is not looked up in it), and not seen in 1% or more of
the BeatAML specimens at 10% of the reads or more. The last filter has no exception for a known hotspot (the hotspot categories read their own sites): six keys join the 33 of the
truncating filter, DNMT3A R882H and R882C, an in-frame deletion in CBL and three changes in ZRSR2. `denovo.missense` in the catalogue says, for each of 26 categories, which gene,
which kinds and which codons count: DNMT3A outside R882 leaves out codon 882, the TP53 hotspot category counts a missense change in codons 94 to 312, and the TP53 loss-of-function category
takes only in-frame and stop-lost changes. 24 of the 26 have ratios (CBL and SMC1A, which the expression model cannot rate, are rated by the reads alone since v0.2.10); KMT2D (no expression model) and SETBP1 (fewer than 3 carriers) do not.
The counts in the audit notes of this section (74 of 263 findings, 189 and so on) are those of v0.2.8, in the 22 categories that had ratios then; with CBL and SMC1A the scan's record is 121 of 408 real mutations with a missense finding (85 found only by the scan) and 208 not-mutated rows with one (203 found only by it), `missense_scan` in the record.
Each scan entry carries its `scope` in words, so the report says only what was searched: for the truncating category of TP53 it says no in-frame or stop-lost change, never no missense change. A codon limit applies to substitutions only (an in-frame insertion or deletion has
no amino-acid position here), so TP53's DNA-binding category searches, and says it searches, missense changes in codons 94 to 312; the exclusion of codon 882 in DNMT3A does not reach an in-frame deletion, which counts wherever it sits.

A category with the scan is in one of six states: no finding (N), a weak or strong truncating or hotspot finding (Tw, Ts), a missense or in-frame change only (M), or both (TwM, TsM).
A missense finding at the place of the category's own finding (the same chromosome, at most 3 bases apart, which is one codon: `rna_reads.same_event`) is that finding seen twice and not a second one, and leaves the state at Tw or Ts:
a hotspot substitution is reported by the hotspot counter and again by the scan, and a frameshift leaves substitutions beside it where its reads are misaligned. In the 510 BeatAML BAMs that is all 31 rows of the TP53 DNA-binding category that have both findings
and 15 truncating-plus-missense rows in other categories (29 and 11 in the 450 specimens the fit uses). The app and the fit use the same function, in the state of a row and in its scored likelihood,
and a test puts random rows through both. The window of 3 bases is a choice: windows of 0 to 30 bases give the same counts within about one row (audit), and 6 rows with a substitution 4 to 10 bases from an indel count as two findings.
Each state has its own ratio, fitted like the others (donor-grouped, shrunk toward the pooled ratio of the same state with a prior of 6, a floor of 0.003 on the share of rows without
the mutation in a state and a cap of 0.97 on the share of carriers found). A finding never lowers a likelihood, no finding never raises one (and lowers it on the validated profile only, as before),
and two findings are worth at least as much as either alone: without that last rule the floor, which is the same for a rare pair as for a common single finding, put 40 of the 44 pair ratios
below one of their parts. A missense or in-frame change alone was right for 74 of 263 findings (28%, about 6 times the 4.7% of rows that are real mutations and 17 times the 1.7% of rows with no truncating finding), so a likelihood it raises is shown
as at most 39%: under the 50% where the word *likely* starts, and under the 40% at which a treatment suggestion starts (`MIN_THERAPY_CAL_PROB` in `amlmm/therapy.py`; a test keeps the ceiling below it). Where expression alone already gave more it is not lowered.
The ceiling is a choice, not a fit. The first version had 49%, and the audit found that above the treatment gate (61 rows reached it at the first fit, 69 with the final rules). A cap understates the rows held at it: the 67 rows at 39% were right 51% of the time, and the 264 rows raised by a missense change alone were right 29% of the time against a stated mean of 26% (audit). At 0.30, 0.39, 0.45 and 0.49 the BeatAML counts of real mutations rated
likely, possible and unlikely are the same, and at 0.65 or more 21 more real mutations and 27 more non-mutated rows are rated likely (`ceiling_sensitivity` in the record).

BeatAML, the same 450 specimens, 17,994 rows and 962 real mutations, donor-grouped cross-fit (a row's ratios never saw its donor):

| | expression alone | reads without the scan | reads with the scan |
|---|---|---|---|
| real mutations rated likely | 368 (38%) | 758 (79%) | 767 (80%) |
| rated likely that are real | 77% | 89.2% | 89.2% |
| real mutations rated unlikely | 440 (46%) | 173 (18%) | 126 (13%) |
| real mutations rated possible or likely | 54% | 82% | 87% |
| rated likely that are not mutated | 108 | 92 | 93 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.4% | 98.4% |
| log-loss | 0.1305 | 0.0644 | 0.0560 |
| per-category AUROC, mean (median), 39 categories | 0.820 (0.829) | 0.938 (0.975) | 0.960 (0.988) |

The reads without the scan are 758 and 173 here, with the sites and the cross-validation of v0.2.9 (next section). They were 747 and 182 when v0.2.6 and v0.2.7 first reported them and 743 and 186 once the audit of v0.2.8 had found that four hotspot sites carried by several specimens of one donor were not hidden from that donor (see below). Counting donors also moved the pooled hotspot ratios that every hotspot category is shrunk toward: 17 categories without a scan moved, the negative ratio of 13 of them by +1% to +18% (IDH2_R172 0.045 to 0.054), their positive ratios by 1.4% at most and their AUROC by 0.002 at most, and TP53's DNA-binding category went from a strong ratio of 121 to 87 and a negative ratio of 0.33 to 0.51 (audit).
Over five donor-fold seeds the real mutations rated likely are 760 to 767 with the scan (753 to 758 without it), those rated unlikely 118 to 126 (170 to 173) and the non-mutated rows rated likely 92 to 101
(91 to 99). How sure is the difference the scan makes? A donor bootstrap (2,000 draws of whole donors, the same draws for both fits) and 30 donor-fold seeds, `scan_effect` in the record:

| scan minus no scan | seed 0 (95% range over donors) | 30 seeds: mean (range) |
|---|---|---|
| real mutations rated likely | +9 (+2 to +17) | +9.5 (+6 to +12) |
| real mutations rated unlikely | -47 (-62 to -33) | -49 (-52 to -44) |
| rated likely that are not mutated | +1 (-6 to +8) | +2.0 (0 to +4) |
| log-loss | -0.0084 (-0.0111 to -0.0058) | -0.0086 (lower in all 30 seeds) |

With the scan the share of real mutations rated likely is 79.7% (95% range 76.7 to 82.5), the share of likely ratings that are real 89.2% (87.1 to 91.2) and the share of real mutations rated unlikely 13.1% (10.7 to 15.7).
So the scan clearly lowers the real mutations rated unlikely and the log-loss; it moves the real mutations rated likely up by a few rows (mostly it moves real mutations from unlikely to possible: possible or better 82% to 87%, likely 79% to 80%),
and the extra non-mutated row rated likely cannot be told from no change. Precision does not move.
The largest gains are in the categories that are mostly missense: DNMT3A outside R882 has 7 of 38 rated unlikely (expression alone 31, without the scan 20) and AUROC 0.91 (0.66, 0.83), the TP53 hotspot category 1 of 29 (9, 8) and
0.98 (0.87, 0.91), SMC3 3 of 8 (8, 8) and AUROC 0.93 (0.80, 0.78). Of the 23 scanned categories whose AUROC can be computed it is higher than without the scan in 15 (by up to 0.18 in the 13 the expression model rates; CBL and SMC1A, which the reads rate alone, go from 0.24 and 0.26 to 0.84 and 0.98: without the scan nothing in the reads ranks their carriers), lower in 7 (NF1 0.957 to 0.931, the other six by 0.004 or less: ASXL1, BCORL1, PHF6, STAG2,
SUZ12 and the truncating category of TP53) and the same in 1 (BCOR). The non-mutated rows rated likely rise by one in five categories and fall by one or two in three others, for one more in all (93 against 92).

Not established. (1) One cohort, one aligner and one read length (BeatAML, hg38, STAR, 100-base paired reads); the scan is not run on an hg19 BAM (TopHat alignments) and TCGA-LAML has no scan numbers. The catalogue of hotspot sites, the cohort filter (the changes seen in 1% or more of the 510 BeatAML specimens, which include the 450 measured)
and the labels all come from the same cohort, and the filter is BeatAML-specific (it counts specimens, not donors: counting donors would drop 1 of its 39 keys and admit 3 others, a few rows at most, audit): a filter rebuilt inside each fold added 1 to 3 non-mutated rows rated likely and 0.0002 to the log-loss (audit), but a cohort with another aligner or ancestry mix may need its own. gnomAD's allele frequencies are the all-ancestry ones, not stratified, so a variant common in one population and rare overall reads as a finding.
(2) RNA cannot tell a harmful change from a harmless one or a somatic change from a germline one: a rare germline variant that gnomAD does not list at 0.001 or more reads as a finding. Rare germline variants are the main source of the 189 findings in rows without the mutation, and
the allele fraction does not separate them from somatic ones (medians of 0.50 in carriers and 0.48 in non-carriers for a missense change alone, AUROC 0.57 in the audit). That is why a missense change alone never reaches *likely*. AlphaMissense scores are not used: their licence (CC BY-NC-SA 4.0) does not fit this repository. (3) The two abstained categories and KMT2D are not rated from reads: reads refine a likelihood the model gives, they do not create one. (4) 22 categories with 3 to 51
carriers each: the ratios of a category with few carriers are mostly the pooled ones. (5) The reads miss some real mutations by design: of the carriers whose exome call is a frameshift 117 of 144 show some read finding (ASXL1 only 8 of 23), and of those with a splice-site change 14 of 33 (audit, first fit).
(6) The false findings are counted against the exome labels, and some are probably real mutations the exome missed: of the 92 non-mutated rows rated likely in the first fit 46 were already likely from expression alone, 12 have another specimen of the same donor and in 5 of those another specimen is labelled mutated for the category (audit). The labels were not changed, so the precision is a lower bound.
(7) The scan was checked against a second implementation written for an idea round (530 findings equal, specimen by specimen); it imports the app's gene models, pileup reader and thresholds, so it checks the filtering and the orchestration, not the reader or the consequence calls (samtools counts at 16 positions and the exome calls cover part of that).
The missense ceiling was set by a rule fixed before the fit (below *likely*) and then lowered to 39% after the audit; an idea round had swept it from 0.30 to 0.65 on this cohort.

Found by the independent audit of v0.2.8 and fixed (it reproduced every headline number and found no critical or high problem): (1) the rule that hides a hotspot site only one donor carries counted RNA specimens, so 4 sites (KRAS G13 and three TP53 sites) carried by two or three specimens of one donor were not hidden from it: it counts donors now
(`provenance/build_hotspot_sites.py`; 747 became 743 for the reads without the scan, 755 became 751 with it). (2) One change could count as two findings (above). (3) The ceiling of 49% was above the treatment gate (above). (4) The wording of the first draft (12 higher, 8 lower, 1 equal AUROC, not 11, 8 and 2; the mean AUROC is over 39 categories; the likely count and the non-mutated count are not
distinguishable from no change). (5) No test protected the leak-freeness of the cross-fit: tests now check that a donor's own labels never reach its own ratios, that a donor is never split over folds, and that the cap on the share of carriers found holds in both fits, and a mutation check breaks the code 14 ways to show that each is caught.
Also: a ceiling that left a likelihood where it was still counted as a change, and the evidence collector now says how many files it left out.
Then a second independent audit of the fixed version (head 23df6fe) reproduced every number again (the shipped files rebuilt byte for byte, 31 substitution counts and 6 indel counts recounted with samtools) and found no critical or high problem. Fixed after it: the cross-validation scored each row without its site, so 24 rows counted one change seen twice as two (no printed figure moves; the 30-seed mean of the likely gain goes from +9.13 to +9.10); TP53's DNA-binding category said it searched in-frame changes and searches missense changes only; tests now cover the hiding rule as the fit applies it, the donor folds, the bootstrap and the seed loop of `scan_effect`, the direction of the AUROC, the message of the evidence collector, chromosome X in `same_event` and the ceiling against the treatment gate (of the audit's 53 extra changes to the code 26 passed the earlier tests, 2 (one of them cannot change any result) pass these); the text now says what counting donors did to the other categories, that the window of 3 bases and the cohort filter are choices and that the rows held at the cap were right more often than stated, and no longer claims an AlphaMissense result that the repository cannot show.

## Public alleles, the FLT3 I836 deletion and the carrier gate (v0.2.9)

The catalogue of hotspot sites was read off BeatAML's exome table, so it held only the alleles BeatAML's patients happen to carry: it lacked NRAS G12V and G13C, IDH2 R140G and TP53 C141Y, and alleles of five categories that the expression model has no row for
(PTPN11 E76K, the commonest, with 14 public patients, and E76A, E76G, A72P, A72D and D61V; KRAS Q61H; FLT3 N676K). Three changes; none changes how a finding is graded or shown.

1. **Public alleles.** `provenance/build_public_alleles.py` counts, in the public mutation calls of four cohorts that did not use BeatAML (TARGET-AML in two releases, St. Jude paediatric AML 2024 and WashU myeloid neoplasms 2016, through cBioPortal),
   the patients who carry each substitution or in-frame change of the hotspot categories (`data/public_alleles.tsv`: coordinates and counts, no identifier). A substitution that 2 or more of them share and that BeatAML's table does not have joins the catalogue:
   12 substitutions carried by 2 to 14 patients each (PTPN11 E76K, E76A, E76G, A72P, A72D and D61V; KRAS Q61H; FLT3 N676K; NRAS G12V and G13C; IDH2 R140G; TP53 C141Y).
   **Only 4 of the 12 can change a likelihood** (NRAS G12V and G13C, IDH2 R140G and TP53 C141Y, 2 or 3 patients each). The other 8 are in the five categories that the expression model has no row for (PTPN11 E76, D61 and A72, KRAS Q61, FLT3 N676), which have no ratios
   (the reads refine a rating and do not create one), so a finding there is counted and stored in the evidence file but no row of the report carries it; the 10 BeatAML sites of those categories were already in that position. In the 510 BeatAML specimens 26 have a positive finding in these
   five categories, 3 of them at one of the new alleles (PTPN11 E76K in 2, FLT3 N676K in 1). Showing such a finding as a plain sentence of the report is not built. TCGA-LAML is left out on purpose: it is the one other cohort with RNA alignments and labels,
   so its patients must not choose the sites it is then checked on.
2. **The FLT3 I836 deletion.** I836del (CATG to C at chr13:28018497) is the commonest in-frame deletion of a hotspot category (7 BeatAML donors, 9 public patients) and the first hotspot that is not a substitution (`provenance/build_hotspot_deletions.py`, `data/hotspot_deletions.tsv`).
   A read counts when it carries a deletion of 3 bases that starts at most 3 bases either side of the catalogued place (an aligner may put the same deletion a few bases either way; `rule.hotspot_deletion`), against the reads that span the place, with the thresholds and the grade of the substitutions
   (3 reads and 5% of the reads; strong from 10 reads and 15%). It is searched in hg38 alignments only (a TopHat alignment cannot carry a deletion of 3 bases). The other deletion that was tried, SRSF2 P95_R102del, leaves no deletion event in any of the 510 BAMs although BeatAML specimens carry it
   (STAR probably writes it as a shifted splice junction), so it is not scanned. **The thresholds are the substitutions', not calibrated for a deletion**: a 3-base deletion has almost no sequencing noise, so a strong finding could start lower (a specimen with the deletion in
   235 of 2,782 reads, 8.5%, is graded weak), and the share of 5% sits in the only gap that matters in BeatAML (a non-carrier at 4.8%, 98 of 2,054 reads, and a carrier at 8.5%; any cut-off from 4.8% to 8.5% gives the same table). Of the 3,299 deletion fragments in the window in the 510 BAMs,
   99.5% start at the anchor itself (STAR left-aligns the deletion), so the window of 3 bases changes no call; recurrent 3-base deletions just outside it (21 fragments 8 bases before the anchor, in a TKD carrier, and 16 fragments 5 before) are not counted.
   A positive finding counts in any hg38 alignment whatever the aligner (only the absence of a finding needs the validated STAR profile), so a deletion read in the BAM of another aligner would move a likelihood on a representation of the deletion that nobody has looked at.
3. **The carrier gate and public support: mostly the measurement.** The cross-validation needed 2 training carriers of a category in a fold to rate the category there, which left NF1 (5 carriers) and KRAS G13 unrated in some folds; the final fit, which the app uses, rates every category with 3 or more carriers
   (SETBP1 stays unrated: 4 of its carriers are labelled and the reads cover the gene in 1 of them). The cross-validation now rates it in every fold, with the pooled ratios where its own are not available, as the app does (NF1's AUROC without the scan 0.916 before, 0.957 now). And a site that only one BeatAML donor carries was hidden from that donor, because the catalogue
   could have been built from that donor alone; if 2 or more public patients carry the same allele the catalogue would hold it without that donor, so it is not hidden any more (12 of the 39 such sites; 27 stay hidden). The ratios the app uses are fitted the same way, so they move too: of the +7.3 and -3.8 that public support gives in the table below, the ratios account for +0.3 and +0.2 (ratios fitted with the sites visible, rows counted as before) and the rows counted as found for +7.0 and -4.0.
   Not a little in every category: the shipped ratios of 39 of the 41 categories differ from v0.2.8's in some figure (the six-state ratios of the 22 categories with the scan by 0.3 to 22%), and the negative-read ratio (what a covered site with no finding does to the odds,
   on the validated profile) changed in 14 categories and **fell by 1.4 to 6 times in nine hotspot categories** (carriers in brackets): FLT3 TKD 0.182 to 0.0305 (6.0 times; 31), KRAS G12 0.103 to 0.0302 (3.4 times; 10), NRAS G13 0.0716 to 0.0302 (2.4 times; 17), NRAS G12 0.0593 to 0.0305 (1.9 times; 22),
   and by 1.4 times IDH2 R172 0.0535 to 0.0372 (6), KIT D816 0.046 to 0.032 (8), SF3B1 K700 and U2AF1 Q157/R156 0.0494 to 0.0344 (7 each) and KRAS G13 0.0716 to 0.0499 (3). More of their carriers show a finding than before (strong findings in FLT3 TKD 73% to 85% of the carriers, in KRAS G12 68% to 76%).
   A specimen with 30% from expression and no finding at KRAS G12 has 1.3% now (4.2% before). In FLT3 TKD all 31 carriers show a finding, which puts the share found at the cap of 97% (the lower 95% bound of 31 of 31 is about 89%): 0.0305 is the optimistic end,
   and an allele of that category that the catalogue does not hold is judged by it.

What each step does to the BeatAML cross-validation (450 specimens, 962 real mutations, scan on, shipped grade; seed 0, in brackets the mean of 30 donor-fold seeds; `ablation_v029.py`; the first row is v0.2.8 as shipped, its code read from a checkout of it):

| | real mutations rated likely | real mutations rated unlikely | not-mutated rows rated likely | log-loss |
|---|---|---|---|---|
| v0.2.8 as shipped | 751 (747.8) | 147 (142.8) | 93 (93.5) | 0.0611 |
| + the carrier gate | 753 (749.2) | 144 (140.7) | 93 (93.7) | 0.0606 |
| + public support of single-donor sites | 760 (756.4) | 139 (136.9) | 93 (93.7) | 0.0590 |
| + the 12 alleles and I836del (v0.2.9) | 767 (762.0) | 134 (131.9) | 93 (95.3) | 0.0579 |

Paired over the 30 seeds (mean; range): the carrier gate +1.3 (0 to +5) real mutations rated likely, -2.1 (-6 to 0) rated unlikely, log-loss -0.0003 (lower in 24 seeds); public support +7.3 (+6 to +8), -3.8 (-5 to -2), -0.0016 (lower in all 30);
the new evidence +5.5 (+4 to +8), -5.0 (-6 to -3), non-mutated rows rated likely +1.7 (0 to +3), log-loss -0.0010 (lower in all 30); the three together +14.1 (+11 to +19), -10.8 (-15 to -7), +1.8 (0 to +3), -0.0030 (lower in all 30).
A donor bootstrap (2,000 draws of whole donors, seed 0) puts the three together at +16 (+8 to +24) real mutations rated likely, -13 (-20 to -7) rated unlikely, 0 (-4 to +4) non-mutated rows rated likely and -0.0032 (-0.0049 to -0.0015) in log-loss, the new evidence alone at +7 (+2 to +12), -5 (-10 to -1), 0 (-4 to +4) and -0.0011 (-0.0022 to 0).

**Only the third step adds evidence, and all of it is the deletion.** The first two make the cross-validation closer to what the app does, and move the measured numbers by about +8.6 and -5.9 without changing one finding; they do change the ratios that weigh the findings (item 3 above). The change in the evidence is the last row: about 5 more real mutations rated likely, 5 fewer rated unlikely,
and 1 or 2 more non-mutated rows rated likely. Where it sits: FLT3 TKD 24 to 31 real mutations rated likely and 6 to 0 rated unlikely (seed 0, with the two other steps), with 2 more non-mutated rows rated likely, which are 2 rows that the exome calls not mutated and whose reads show I836del in 33 reads (31%) and 43 reads (17%):
possibly exome gaps, counted as false alarms here. The new evidence turns 8 rows from no finding into a positive one, 5 real mutations (all I836del) and 3 rows the exome calls not mutated (2 I836del, 1 NRAS G12V of 9 reads at 13%).
The 12 public alleles themselves are not measured by BeatAML: by construction no BeatAML exome call carries them, so BeatAML can show their cost (1 extra finding, the NRAS one) and not their benefit, which is for patients whose alleles BeatAML did not happen to carry.
TCGA-LAML, which did not choose the alleles, has the same status in every row of the 18 scored categories (PTPN11 D61 gains one finding and is not scored there) and the same counts as before (68 of 90 rated likely, 6 real mutations rated unlikely, 22 false likely): nothing is lost there and nothing is found. The 18 hotspot categories in BeatAML:
real mutations rated likely 93% (89% before), rated unlikely 5% (8%), precision 93.5% (93%), non-mutated rows rated likely 24 (24).

Not established. (1) The gain of the alleles is not measured in any cohort that has RNA alignments and labels. (2) The public cohorts are mostly children (TARGET-AML, St. Jude), and their calls are those the studies publish, not recalled; the minimum of 2 patients is a choice, not a fit. (3) The deletion is searched in hg38 alignments only, and it was chosen from BeatAML's exome table (7 donors) like every hotspot site that two or more donors carry, so its gain in BeatAML is in-sample for the choice of the site; the 9 public patients are the independent support.
(4) The 3 rows with a new finding that the exome calls not mutated are counted as false alarms; if some are real, the precision is higher than stated: of the 8 specimens with a clear deletion signal 3 are labelled not mutated, and only 5 of the 7 donors that carry I836del in the exome table have a BAM,
so the exome labels probably miss some carriers (then the strong false-positive rate of FLT3 TKD is partly label misses; if the labels were swapped, the reverse; the data do not say which).
(5) The 12 alleles add nothing that BeatAML can show and 8 of them cannot change a likelihood (item 1); what the cross-validation shows as new evidence is the deletion alone, 5 labelled carriers, chosen from BeatAML's own exome table. (6) The deletion's thresholds are the substitutions' (item 2), and no aligner or cohort other than BeatAML's STAR run has been looked at.
(7) Two choices of the measurement move the result by about 4 real mutations each. The minimum of 2 public patients: at 3 the mean of the 30 seeds is 757.5 real mutations rated likely instead of 762.0, at 5 it is 755.6, at 1 it is 763.3 (5 of the 12 sites un-hidden by public support have exactly 2 patients).
The carrier gate counts the carriers of a category over all its rows, the held-out fold included, as the app does (the ratios of a row never saw its own label, so it is not leakage): with a strict gate of 3 carriers in the training rows of the fold the mean is 757.8, the gate's own +1.3 and -2.1 disappear,
and ETV6, KRAS G13, NF1 and SUZ12 are unrated in some folds. (8) The nine categories whose negative-read ratio fell (item 3) rest on 3 to 31 carriers each; a less extreme floor for the categories with fewer than about 40 carriers was not tried.

## Categories the expression model cannot rate (v0.2.10)

The expression model gives no likelihood for three categories whose cross-validated AUROC is under 0.65: CBL (0.33), SMC1A (0.64) and FLT3 other TKD/JM (0.62). Until v0.2.9 the reads, which refine a likelihood the model gives, had nothing to refine,
so the app showed all three as *not rated*, although the missense scan finds changes in CBL and SMC1A (7 real mutations each among 408 rows of the BeatAML cross-validation: CBL's 7 specimens from 5 donors, SMC1A's 7 specimens from 7 donors). Since v0.2.10 a category the model cannot rate is rated by the reads alone when the final fit has ratios for it,
that is when at least 3 patients with read evidence carry it (a patient with several specimens counts once): CBL and SMC1A. FLT3 other TKD/JM has no read evidence counted, so it stays *not rated*.

- The likelihood starts from the share of the 566 BeatAML patients (615 specimens) the caller was trained on who carry the mutation, counted in patients (10 of 566, 1.8%, for CBL and for SMC1A; CBL's 13 carrier specimens are 10 patients; `reads_only.prior` in `pipeline/rna_reads_rates.json`) instead of the model's likelihood, and the category's own ratios move it as they move any other category's
  (strong 115, weak 14 and no finding 0.62 for CBL; 89, 5.6 and 0.70 for SMC1A; fitted with the same shrinkage toward the pooled shares). These two categories are left out of the pooled shares, so no other category's ratios moved: all 41 are identical to v0.2.9's.
- The likelihood is shown as at most 49% (`READS_ONLY_CEILING`; the missense ceiling of 39% still applies where it is the lower limit). That is under *likely* by a choice, not a fit: a *likely* for a category would rest on 7 real cases here. The row's call is always *absent* and its confidence stays "abstain: weak", so the treatment, drug-response and survival sections go on ignoring it
  (`pipeline/test_rna_reads.py` runs each of those layers on a row like this, and the report check refuses a reads-only row at 50% or more or called present). The report says `calibration_scope: "reads_only"`; the app's Model accuracy column says "reads only", and the note above the table names the genes rated this way.
- Only the shipped caller's weak rows are rated this way (source "bulk_rna (BeatAML-trained", not re-referenced to a cohort, confidence "abstain: weak"). Reads that say nothing (too few reads cover the gene) leave the row as the weak model left it, *not rated*.
- What the report shows. The likelihood is printed as a percentage, and as "under 1%" where it is below 1% (a clean CBL or SMC1A reads under 1%, which 7 carriers cannot resolve any finer). The Mutations table lists a row from 20% (*possible*) up; the rows below it are under "Show all" and in the printed report, which shows every row. The accuracy chip on these rows is "reads alone CV 0.84 (0.44 to 0.99)", the cross-validated AUROC of the reads alone with its range and the carrier specimens behind it (the chip "with reads CV" is for rows that have an expression model). The Summary counts a reads-only row of 20% or more as one "possible mutation" (a count, not a gene: the row names the gene, and the Summary tells the reader to treat it as a lead for sequencing). A mutation typed in as sequenced keeps its "sequenced" mark beside the likelihood the reads give, as for every category the model rates; a typed SMC1A is recorded only, as before, because the engine has no anchor category to carry it.

What it does (BeatAML, 450 specimens, 962 real mutations, the ratios cross-fitted by donor; seed 0 with 2,000 donor-bootstrap draws, and 30 donor-fold seeds; `reads_alone_effect` in the record):

| | CBL and SMC1A not rated (v0.2.9) | rated by the reads alone | rated minus not rated: seed 0 (95% range over donors) | 30 seeds: mean (range) |
|---|---|---|---|---|
| real mutations rated likely | 767 | 767 | 0 (0 to 0) | 0 in all 30 |
| rated likely that are not mutated | 93 | 93 | 0 (0 to 0) | 0 in all 30 |
| real mutations rated unlikely | 134 (13.9%) | 126 (13.1%) | -8 (-14 to -3) | -9.3 (-12 to -8), lower in all 30 |
| log-loss | 0.0579 | 0.0560 | -0.0019 (-0.0032 to -0.0007) | -0.0019, lower in all 30 |

Per category: CBL (7 real mutations in 408 rows, from 5 patients) has an AUROC of 0.84 (0.44 to 0.99 over donor-bootstrap resamples; the expression model: 0.33). At seed 0, 7 rows are rated *possible* and 1 of them is real (the carrier with a truncating finding, at the 49% ceiling); the other 6 real mutations stay *unlikely*: 4 of them have a missense or in-frame finding and are rated 16%, just under the 20% line (those 4 specimens are from 2 patients: 3 specimens of one at Y371H, 1 of the other at R420Q), and 2 show no finding in the reads that cover the gene (0.3% and 0.5%). Seed 0 is at the low end: over the 30 seeds 2.3 of the 7 (1 to 5) are *possible*, beside 7.3 (6 to 9) rows that are not mutated, because the 4 missense carriers sit at 16% at seed 0, just under the line, and cross it in some seeds. SMC1A (7 real mutations in 408 rows, from 7 patients) has 0.98 (0.97 to 0.99); 15 rows are *possible* in every seed and all 7 real mutations are among them (7 of 7, lower 95% Wilson bound 65%), beside 8 rows that are not mutated.
So at seed 0 the two categories put 22 rows at *possible* and 8 of them are real mutations (36%): 8 of the 14 real mutations of the two move from *unlikely* to *possible* (7 of SMC1A's, 1 of CBL's), 9.3 on average (8 to 12) over the 30 seeds, with 14 rows that are not mutated rated *possible* beside them (15.3 on average over the 30 seeds). The gain is 8 to 12 of 962 real mutations, mostly SMC1A's, bought with more false leads than real ones; none can reach *likely*. Without the ceiling, 863 rows would be rated *likely* instead of 860, 768 real and 95 not mutated against 767 and 93: the cap costs one real mutation and saves two false ones (`reads_alone_without_ceiling`).

The likelihood starts from the carrier rate of the caller's training cohort, counted in patients: 10 of 566 for both categories (CBL's 13 carrier specimens are 10 patients; SMC1A's 10 are 10 patients; of 615 specimens), 1.8%. The cohort holds the held-out fold's own carriers, and the cross-validation above starts from it too, as the app does. How far the result depends on the start (`reads_alone_start` in the record, five donor-fold seeds, the same rate on both sides of each comparison):

| start rate of CBL and SMC1A | real mutations rated *unlikely*, rated minus not rated: mean (range) over 5 seeds | log-loss, mean |
|---|---|---|
| shipped: the training cohort's patients (1.77% for both) | -9.4 (-12 to -8) | -0.00194 |
| the same, with the held-out fold's own patients taken out first | -8.8 (-9 to -8) | -0.00197 |
| half the shipped rate (0.88%) | -6.0 (-7 to -4) | -0.00189 |
| twice the shipped rate (3.53%) | -12.0 (-12 to -12) | -0.00222 |
| 1% for both | -7.4 (-9 to -4) | -0.00189 |
| 3% for both | -12.0 (-12 to -12) | -0.00212 |

The rows rated *likely* and the false alarms among them do not change in any seed under any start (the ceiling keeps both categories under 50%), and the log-loss falls in all five seeds under every start. The size of the move depends on the start (-6.0 at half the rate, -12.0 at twice the rate); its direction does not. The ranges of the two AUROCs are donor-bootstrap ranges over 2,000 draws (`reads_alone_auroc`); CBL's reaches below 0.5, so for CBL the reads may rank no better than chance.

Not established. (1) 7 carrier specimens in each category (CBL's from 5 patients, SMC1A's from 7), in one cohort, one aligner and one read length: the AUROCs of 0.84 and 0.98 rest on 7 cases each, CBL's range includes chance, and the carrier rate the likelihood starts from is BeatAML's. (2) CBL's likelihoods rest on very few patients: its missense and in-frame findings among carriers are 4 specimens of 2 patients (3 specimens of one at Y371H, 1 of the other at R420Q), its truncating finding is 1 carrier (and 2 non-carriers), and "no finding" is 2 carriers. SMC1A's strong-truncating ratio (76) comes entirely from the pooled shares of the other categories, because none of its carriers is in that state, yet a truncating finding in SMC1A may print up to 49%. (3) The ceiling of 49% is a choice; what the row shows is *possible*, a lead for sequencing and not a finding, and nothing in the treatment, drug or survival sections uses it. (4) The start counts patients and the size of the gain depends on it (table above: -6.0 to -12.0 in the real mutations rated *unlikely*); the direction, a lower log-loss in every seed under every start, does not. (5) The labels are the exome calls: of CBL's non-carriers that show a finding in their own reads, one has a stop-gain at R206 in 33 reads (97%) and one a 3-base in-frame deletion in 42 of 64 reads (66%) (changes the exome table may have missed), four have missense changes on about half of their reads (49% to 58%), which may be germline, and one has the same Y371H change as a carrier patient, in 6 of 45 reads (13%); each counts as a false alarm here, so the false alarms of these two categories may be overstated. (6) The rating does not tell a hotspot from a private change: SMC1A's 7 carriers share 4 changes (R96H in 3 specimens, R790Q in 2 specimens, R1123W, Y973C) and its 7 false missense or in-frame findings are at 7 positions seen once each; every missense or in-frame change gets the same ratio, and 4 of those 7 findings fill 78% to 100% of the reads at their position, which is what a germline variant on the X chromosome looks like: the rating does not tell a germline change from a tumour mutation. (7) A finding raises the likelihood on any read profile; the lowering from "nothing found" is applied only on the profile it was measured on (hg38, STAR, 100-base paired reads), so the false-finding rate of another aligner or read length is untested for these rows. (8) TCGA-LAML (TopHat, hg19) is not scanned for missense changes, so there is no second cohort to repeat this on.

## Rebuilding it

0. Once, from public inputs: `python provenance/build_hotspot_sites.py --chain hg19ToHg38.over.chain.gz` writes `data/hotspot_sites.tsv`, the substitutions of the hotspot categories in the BeatAML exome table lifted to hg38,
   with the number of donors and the number of RNA specimens that carry each (the fit hides a site only one donor carries from that donor, so it needs the donor count: `fit_rates.py` refuses a table without the `specimens` column).
   `python provenance/build_public_alleles.py --chain hg19ToHg38.over.chain.gz --cache <folder>` writes `data/public_alleles.tsv` (the public cBioPortal calls; counts and coordinates only) and `python provenance/build_hotspot_deletions.py --chain hg19ToHg38.over.chain.gz`
   writes `data/hotspot_deletions.tsv`; `build_catalogue.py` and `fit_rates.py` read both.
1. `python build_catalogue.py ../../pipeline/rna_reads_catalogue.json` (inputs in `data/`: the hotspot sites of the BeatAML exome table, GENCODE
   canonical transcripts of the 25 genes and their sequence, gnomAD v4 allele frequencies inside those exons).
2. Count the evidence in every BAM of a cohort: `python ../../pipeline/amlmm/modalities/rna_reads.py <bam> out.json`, or on a cluster
   `cluster/run_extract.sh` (5 BAMs per task; `--candidates` keeps every truncating, missense and in-frame candidate so the cohort filter can be built; hotspots only for an
   hg19 cohort, which is all the app does for it).
3. `python build_cohort_filter.py <folder of json>` writes `data/recurrent_candidates.tsv`; run step 1 again so the catalogue carries it.
4. `python collect_evidence.py <folder of json> <id map | identity> ../../pipeline/rna_reads_catalogue.json out/beataml_evidence.tsv.gz`
   (the loss-of-function and missense calls are recomputed from the stored candidates with the filter, so no BAM is read again; the table has the columns `ms_*` for the scan; it says how many json files the id map had no specimen for and left out).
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
