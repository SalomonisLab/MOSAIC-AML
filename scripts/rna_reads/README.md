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
has (39 of the 94 sites; counted by donor, not by specimen) counts as not found.

| 17,994 rows, 962 real mutations | expression alone | with RNA reads |
|---|---|---|
| real mutations rated likely | 368 (38%) | 751 (78%) |
| rated likely that are real | 77% | 89% |
| real mutations rated unlikely | 440 (46%) | 147 (15%) |
| rated likely that are not mutated | 108 | 93 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.3% |
| log-loss | 0.1305 | 0.0611 |
| per-category AUROC, mean (median), 39 categories | 0.820 (0.829) | 0.954 (0.976) |

Over all 50 categories of the panel on the same specimens (6 have no read source): likely holds 74% of the real mutations (38% from expression alone),
19% are rated unlikely (46%), 88% of the likely ratings are real (77%). On the 18 hotspot categories alone: 89% (29%), 8% (52%), 93% (72%). The AUROC is computed
for the 39 of the 41 categories with reads that have at least 5 carriers and 5 non-carriers.
The two categories the expression model abstains on that have the scan (CBL and SMC1A, 7 real mutations each) are counted as rated unlikely in these figures; the app shows them as not rated.

TCGA-LAML (137 patients, TopHat, hg19, 50-base reads; the 18 hotspot categories; positive findings only; truth from cBioPortal and the GDC MAFs):
real mutations rated likely 14% to 78%, rated unlikely 47% to 7%, rated likely that are real 60% to 76%, rated likely that are not mutated 8 to 22.
Part of those 22 are probably reads that show a mutation the exome calls missed: 7 are SRSF2 findings at 38-58% of reads with the P95H/L/R
spectrum, and exome capture covers the first exon of SRSF2 poorly.

What each kind of evidence finds, against the exome labels (BeatAML, rows with enough coverage; `findings_by_source` in the record):

| evidence | real mutations found (strong, weak) | false findings (strong, weak) |
|---|---|---|
| hotspot sites (18 categories rated by the expression model) | 331 of 370 (89%; 306, 25) | 34 in 6,926 (0.5%; 6, 28) |
| NPM1 four-base insertion | 86 of 86 (85, 1) | 9 in 322 (2.8%; 7, 2) |
| FLT3 tandem duplication | 93 of 105 (89%; 86, 7) | 18 in 338 (5.3%; 10, 8) |
| truncating changes in 25 genes | 246 of 367 (67%; 213, 33; missense changes are scanned for separately, next row) | 72 in 7,705 (0.9%; 32, 40) |
| missense or in-frame changes in 22 categories (v0.2.8) | 113 of 394 (29%); 77 of them (20%) in a category where nothing else was found | 194 in 8,072 (2.4%); 189 with nothing else found |

A strong finding was a real mutation 93% of the time (690 of 745), a weak one 46% (66 of 144); in TCGA-LAML 89% (59 of 66) and 60% (15 of 25).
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
takes only in-frame and stop-lost changes. 22 of the 26 have ratios; CBL and SMC1A (the expression model abstains, so they stay not rated), KMT2D (no expression model) and SETBP1 (fewer than 3 carriers) do not.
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
below one of their parts. A missense or in-frame change alone was right for 77 of 266 findings (29%, about 6 times the 4.7% of rows that are real mutations and 17 times the 1.7% of rows with no truncating finding), so a likelihood it raises is shown
as at most 39%: under the 50% where the word *likely* starts, and under the 40% at which a treatment suggestion starts (`MIN_THERAPY_CAL_PROB` in `amlmm/therapy.py`; a test keeps the ceiling below it). Where expression alone already gave more it is not lowered.
The ceiling is a choice, not a fit. The first version had 49%, and the audit found that above the treatment gate (61 rows reached it at the first fit, 69 with the final rules). A cap understates the rows held at it: the 67 rows at 39% were right 51% of the time, and the 264 rows raised by a missense change alone were right 29% of the time against a stated mean of 26% (audit). At 0.30, 0.39, 0.45 and 0.49 the BeatAML counts of real mutations rated
likely, possible and unlikely are the same, and at 0.65 or more 24 more real mutations and 27 more non-mutated rows are rated likely (`ceiling_sensitivity` in the record).

BeatAML, the same 450 specimens, 17,994 rows and 962 real mutations, donor-grouped cross-fit (a row's ratios never saw its donor):

| | expression alone | reads without the scan (v0.2.7) | reads with the scan (v0.2.8) |
|---|---|---|---|
| real mutations rated likely | 368 (38%) | 743 (77%) | 751 (78%) |
| rated likely that are real | 77% | 89.0% | 89.0% |
| real mutations rated unlikely | 440 (46%) | 186 (19%) | 147 (15%) |
| real mutations rated possible or likely | 54% | 81% | 85% |
| rated likely that are not mutated | 108 | 92 | 93 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.3% | 98.3% |
| log-loss | 0.1305 | 0.0676 | 0.0611 |
| per-category AUROC, mean (median), 39 categories | 0.820 (0.829) | 0.931 (0.952) | 0.954 (0.976) |

The reads without the scan are 743 and 186 here, not the 747 and 182 that v0.2.6 and v0.2.7 first reported: the audit of v0.2.8 found that four hotspot sites carried by several specimens of one donor were not hidden from that donor (see below). Counting donors also moved the pooled hotspot ratios that every hotspot category is shrunk toward: 17 categories without a scan moved, the negative ratio of 13 of them by +1% to +18% (IDH2_R172 0.045 to 0.054), their positive ratios by 1.4% at most and their AUROC by 0.002 at most, and TP53's DNA-binding category went from a strong ratio of 121 to 87 and a negative ratio of 0.33 to 0.51 (audit).
Over five donor-fold seeds the real mutations rated likely are 745 to 751 with the scan (739 to 743 without it), those rated unlikely 142 to 147 (182 to 186) and the non-mutated rows rated likely 91 to 98
(88 to 96). How sure is the difference the scan makes? A donor bootstrap (2,000 draws of whole donors, the same draws for both fits) and 30 donor-fold seeds, `scan_effect` in the record:

| scan minus no scan | seed 0 (95% range over donors) | 30 seeds: mean (range) |
|---|---|---|
| real mutations rated likely | +8 (+1 to +16) | +9.1 (+6 to +12) |
| real mutations rated unlikely | -39 (-52 to -26) | -40 (-44 to -36) |
| rated likely that are not mutated | +1 (-6 to +8) | +2.0 (0 to +4) |
| log-loss | -0.0065 (-0.0090 to -0.0042) | -0.0068 (lower in all 30 seeds) |

With the scan the share of real mutations rated likely is 78.1% (95% range 74.9 to 81.0), the share of likely ratings that are real 89.0% (86.8 to 91.1) and the share of real mutations rated unlikely 15.3% (12.8 to 17.9).
So the scan clearly lowers the real mutations rated unlikely and the log-loss; it moves the real mutations rated likely up by a few rows (mostly it moves real mutations from unlikely to possible: possible or better 81% to 85%, likely 77% to 78%),
and the extra non-mutated row rated likely cannot be told from no change. Precision does not move.
The largest gains are in the categories that are mostly missense: DNMT3A outside R882 has 7 of 38 rated unlikely (expression alone 31, without the scan 20) and AUROC 0.91 (0.66, 0.83), the TP53 hotspot category 1 of 29 (9, 9) and
0.98 (0.87, 0.90), SMC3 3 of 8 (8, 8) and AUROC 0.93 (0.80, 0.78). Of the 21 scanned categories whose AUROC can be computed it is higher than without the scan in 13, by up to 0.18, lower in 7 (NF1 0.916 to 0.906, the other six by 0.004 or less: ASXL1, BCORL1, PHF6, STAG2,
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

## Rebuilding it

0. Once, from public inputs: `python provenance/build_hotspot_sites.py --chain hg19ToHg38.over.chain.gz` writes `data/hotspot_sites.tsv`, the substitutions of the hotspot categories in the BeatAML exome table lifted to hg38,
   with the number of donors and the number of RNA specimens that carry each (the fit hides a site only one donor carries from that donor, so it needs the donor count: `fit_rates.py` refuses a table without the `specimens` column).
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
