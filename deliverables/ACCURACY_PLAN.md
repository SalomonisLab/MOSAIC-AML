# MOSAIC-AML accuracy: where 95% holds, where it cannot, and how to get further

Measured 2026-12-20 and 21 (section 9, the patient's RNA reads, section 10, reads across fusion junctions, section 11, missense and in-frame changes in the reads, section 12, public hotspot alleles and the FLT3 I836 deletion, section 13, CBL and SMC1A rated by the reads alone, section 14, a fourth cohort (AMLCG), section 15, healthy bone marrow in RNA-seq, 2026-12-21, section 16, fusion caller version 4 and three corrections, section 17, a test on St. Jude patients that is not counted, and section 18, the fusion signatures on 361 Shanghai patients, 2026-12-22). The mutation model (`pipeline/bulk_mutation_predictor.pkl`) has not changed since v0.2.1; the fusion caller (`pipeline/bulk_fusion_caller.pkl`) is version 4 since v0.2.12: version 3 (adults and children together, since v0.2.5) with Leucegene added to the t(8;21) and KMT2A signatures (section 16).
Every number here can be rebuilt from raw data (`scripts/accuracy_audit/README.md`); the full record is `deliverables/accuracy_evidence.json`.
An independent review of this plan on 2026-12-21 found a mistake in how the complex-karyotype label was built and several statements stronger than the evidence; this version corrects them (section 8).
Every figure is printed beside the share of real cases it finds and beside what a model that gave the same answer every time would score, because most patients do not have any one abnormality and a high percentage can mean nothing more.
Five tests. For the mutation models none of them is on patients a shipped model was built on (they were not run on the Shanghai cohort). The fusion caller was trained on the first three cohorts (and, since version 4, its t(8;21) and KMT2A signatures also on Leucegene, 691 AML specimens of 656 patients, section 16), so its numbers for TCGA-LAML, TARGET-AML and Leucegene come from copies of it built without that cohort; FIMM, which no version of it was trained on, AMLCG (section 14), which no model of the app was fitted, calibrated or given a cut-off on, and the Shanghai cohort (section 18, fusion signatures only), which likewise took part in nothing, are tested without refitting (section 3, section 7, section 14, section 18):

| Test | Who | Size |
|---|---|---|
| **BeatAML 2.0 cross-validation** | adults; each specimen scored by a model that never saw its donor | 671 specimens from 613 donors |
| **TCGA-LAML** | adults, public | 151 patients (the 2-parameter calibration of 8 mutations used it; kept apart below) |
| **TARGET-AML** | children and young adults (median age 10; 106 of the 1,517 with a recorded age are 18 to 30), public, bone marrow | 1,536 children with labels, plus 355 remission marrows (70 of them have no clinical record). Ten children are listed twice in TARGET-AML; each is counted once (section 16) |
| **AMLCG** (section 14) | adults, public (GEO GSE146173), diagnostic RNA-seq of an intensively treated trial population; scored by the shipped models as they are | 246 patients, 149 deaths; 17 mutation flags of 15 genes (480 real mutations, counted once per patient and gene); 7 inv(16), 7 t(8;21), 13 KMT2A, 37 complex karyotype, no APL |
| **Shanghai** (section 18) | newly diagnosed AML, Ruijin Hospital, ages 15 to 80 (median 49), public (Zenodo 14160480, TPM) | 361 patients, fusion signatures only: 51 APL (6 more left out as shared with GSE172057), 33 inv(16), 25 t(8;21), 16 KMT2A, 38 complex karyotype |

## In short

1. **Nothing reaches 95% by the rule in section 6; t(8;21) and inv(16) come closest.** On 1,482 labelled children, scored by a copy of the signature built without any child, t(8;21) found 201 of 211 real
   cases (95.3%) with 10 false alarms in 1,271 patients without it (precision 95.3%), and inv(16) found 154 of 168 (92%) with 4 false alarms in 1,314 (precision 97%). Their balanced accuracy is 97.2% (95% interval
   95.7 to 98.6) and 95.7% (93.4 to 97.6), mostly the many patients correctly left alone. t(8;21) is **not** counted as met: its lower bounds of recall and precision are both 91.5% at the app's 50% cut-off,
   but the cut-off named beforehand as deciding missed on precision, the children were used in developing the signature, and it passes by two children (section 16). inv(16)'s recall has a lower bound of 86.5%.
   In 151 adults they found 7 of 7 and 10 of 10 with none (intervals 65 to 100% and 72 to 100%). An earlier version of this plan called three signatures "met"; that was too strong.
   A later cohort of 361 Shanghai patients that trained nothing (section 18) found t(8;21) 25 of 25, inv(16) 33 of 33 and APL 50 of 51 with no false alarm: they agree with the earlier figures, and none has 100 cases there.
2. **APL misses about one patient in ten; the complex karyotype is weak.** APL: 14 of 15 in adults (11 to 14, depending on a choice made after seeing the cohort, section 7) and 290 of 323 patients of another
   laboratory's APL cohort (89.8%, 95% interval 86.0 to 92.6, section 16); no cases in TARGET-AML (it excluded APL) or in the FIMM cohort.
   KMT2A finds 88% of children's cases (275 of 313, precision 86%) and 8 of 9 adults'. Complex karyotype / -7, as ELN 2022 defines it (section 3), finds 29% of children's cases (34 of 119) with 34 false alarms in 1,365 patients without it
   (precision 50%), and its plain accuracy (92.0%) is the same as saying "no" for every child; in adults it finds 17 of 19 with 14 false alarms in 132 (precision 55%). Since v0.2.4 the report never rates it above *possible* and never lists it as called.
3. **Mutations cannot reach it from expression counts.** When the report says *likely*, the mutation was really there 70% of the time in
   cross-validation (the calibration curve fitted without the row's donor) and 49% in TCGA-LAML (34 of 70). But 58% and 56% of the real mutations are rated *unlikely*, and *likely* holds only 25% and 18% of them. In children, *likely* was right for FLT3-ITD (46 of 46)
   and NPM1 (45 of 48) but caught only 18% and 33% of their carriers. Only 9 of the 47 rated mutations have an AUROC of 0.95 or more; the median is 0.84.
   The reads of the patient's own RNA are the one input that moves this a long way (v0.2.6, optional BAM, section 9; missense changes added in v0.2.8, section 11; public alleles and an FLT3 deletion in v0.2.9, section 12; CBL and SMC1A rated by the reads alone in v0.2.10, section 13): in BeatAML specimens that have a BAM, cross-validated, *likely* was right 89% of the time (77% from expression alone)
   and held 80% of the real mutations (38%); the share of real mutations rated *unlikely* fell from 46% to 13%. On TCGA-LAML's hotspot categories (another aligner, shorter reads, no missense scan) *likely* was right 76% of the time and held 78% (14%). Still short of 95%.
   In a fourth cohort of 246 adults (AMLCG, section 14: gene-level labels for 15 genes, 480 real mutations, shipped models scored as they are) *likely* was right 48 of 53 times (91%, 80 to 96%) and held 10% of the real mutations, *possible* 52% (210 of 406) and *unlikely* 7% (222 of 3,231), which holds 46% of them; none of the 12 genes with 11 or more carriers has a score range whose precision has a lower bound of 95% (that takes at least 73 flagged patients and no error, and only NPM1 and DNMT3A have that many carriers here).
4. **The healthy-vs-AML check cannot tell remission marrow from AML:** it cleared none of 355 remission marrows in children (AUROC 0.85) and 11
   of 20 healthy marrows in the earlier test. It says "AML not ruled out", never "AML".
   On 83 healthy bone marrows of two public RNA-seq cohorts it cleared none (section 15), nor the 8 CD34+ normal cell samples of a third, and 62 of 460 MDS marrows. 325 of 329 AML samples were *AML not excluded*, but so were 78 of those healthy marrows, so on RNA-seq the answer does not separate AML from healthy. Two things were measured: it was trained on gene-length-normalised expression and uploads are counts, and its 19 healthy training samples score higher than these marrows on the B-cell and T/NK signatures it relies on (why is not established). Retraining it with those marrows cleared more than half of a held-out cohort only by also clearing 2% to 20% of AMLCG, so it is unchanged and the report says so.
5. **Plain accuracy hides all of this.** Only 4% of (patient, mutation) rows in TCGA-LAML are mutated, so "no mutation" every time scores
   96.0%; the *likely* cut-off scores 96.4% and finds a quarter of the real mutations. The same holds for the fusion signatures: in children, saying "no" for everyone is right for 92.0% (complex), 78.9% (KMT2A), 85.8% (t(8;21)) and 88.7% (inv(16)).
   No model change reached 95% either: 22 model variants from 10 families (best +0.015 AUROC), stacking (worse), 121 extra labelled patients in training (+0.008), matching the cohorts' gene scales, other cut-offs.

6. **Round 2 (section 7): the signatures are at their ceiling, and some "misses" were never visible.** BeatAML labels the patient's diagnosis, but the RNA
   is the specimen's: 25 specimens were taken in remission and 60 hold under 20% blasts. Of the cases the signatures missed in BeatAML, 2 of 2 inv(16), 3 of 6
   t(8;21) and 2 of 4 APL are such specimens. On specimens that hold leukaemia, inv(16) is found 40 of 40 times with no false alarm (APL 17 of 19,
   t(8;21) 12 of 15, KMT2A 23 of 42). Bigger gene panels, adding RUNX1T1 (the t(8;21) marker, missing from the model's gene list) and chromosome-arm copy events changed nothing that
   matters for discrimination. Training on adults and children together leaves the ranking as it was and moves the cut-off and, above all, the stated likelihoods: that is version 3 of the fusion caller (v0.2.5, section 7).

7. **Reads across fusion junctions (v0.2.7, optional BAM, section 10) add evidence more than accuracy, because the signatures were already close to what BeatAML can show.** In 451 BeatAML specimens the reads alone find 15 of 17 PML::RARA,
   25 of 27 CBFB::MYH11, 9 of 13 RUNX1::RUNX1T1 and 25 of 26 KMT2A carriers, and a junction in 1 of the specimens without the fusion (1 of 434, 0 of 424, 0 of 438 and 0 of 425, depending on the fusion; the one is a PML exon 6 to RARA exon 3 junction the label does not call: probably a real APL, and the signature flags it too).
   With the signature the one count that moves is KMT2A (24 to 25 found; on the mutation table's KMT2A fusion row 23 to 25 found, real-but-unlikely 3 to 1, false alarms 2 and 2). The lower bounds of recall are 66%, 77%, 42% and 81%, and one cohort and one aligner were measured: not 95%.

8. **Missense and in-frame changes in the reads (v0.2.8, optional BAM, section 11) lower the share of real mutations rated *unlikely* and the log-loss; the other counts move by about as much as the donor folds move them.** In the same 450 BeatAML specimens (962 real mutations; counted with the sites of v0.2.9, section 12, and with CBL and SMC1A rated by the reads alone, section 13) the real mutations rated *likely* go from 758 to 767 (79% to 80%; precision 89.2% to 89.2%; +9, 95% range +2 to +17),
   those rated *unlikely* from 173 to 126 (18% to 13%; -47, range -62 to -33), those rated *possible* or better from 82% to 87%, the non-mutated rows rated *likely* from 92 to 93 (108 from expression alone; +1, range -6 to +8), accuracy 98.4% against 94.7% for answering no every time, log-loss 0.0644 to 0.0560 and the mean per-category AUROC 0.938 to 0.960.
   A missense change alone is right 28% of the time (74 of 263 findings in the 22 categories of v0.2.8; 30%, 85 of 288, with CBL and SMC1A), so it is shown as at most 39%: under *likely* and under the 40% a treatment suggestion needs. Of the 23 scanned categories with an AUROC, 15 are higher than without the scan and 7 lower by 0.026 at most. No second cohort has these reads and labels: not 95%.

9. **The FLT3 I836 deletion (v0.2.9, section 12) adds about 5 real mutations rated *likely* and takes about 5 out of *unlikely* (5 labelled carriers, BeatAML only, the site chosen from BeatAML's own exome table); the twelve public alleles add nothing that BeatAML can show and only 4 of them can change a likelihood; the rest of what the cross-validation shows is a fairer measurement, not a better app.**
   BeatAML: real mutations rated *likely* 751 to 767 (78% to 80%), rated *unlikely* 147 to 134 (15% to 14%), non-mutated rows rated *likely* 93 and 93, precision 89.0% to 89.2%, accuracy 98.3% to 98.4%, log-loss 0.0611 to 0.0579 (30-seed means +14.1, -10.8, +1.8 and -0.0030, lower in all 30 seeds; a donor bootstrap puts the three steps together at +16, range +8 to +24).
   Only about +5.5, -5.0, +1.7 and -0.0010 of that is the new evidence, and all of it is the deletion (FLT3 TKD, where 31 of 31 real mutations are now rated *likely*; the 5 real mutations that gain a finding are all I836del, and the 12 alleles turn one row positive, a non-mutated one); the carrier gate and the public support of single-donor sites, which make the cross-validation closer to what the app does, give the other +8.6 and -5.9 (the ratios the app uses account for +0.3 and +0.2 of that, and the negative-read ratio falls by 1.4 to 6 times in nine hotspot categories, section 12).
   BeatAML cannot measure what the 12 alleles add (none of its exome calls carries them; 8 of them are in categories the expression model has no row for, so no row of the report carries a finding there) and TCGA-LAML, which did not choose them, is unchanged. Not 95%.

10. **CBL and SMC1A, which the expression model cannot rate, are rated by the reads alone (v0.2.10, section 13): 8 of their 14 real mutations move from *unlikely* to *possible*, and none can reach *likely*.** BeatAML: real mutations rated *unlikely* 134 to 126 (13.9% to 13.1%; -8, 95% range -14 to -3; -9.3 over 30 seeds, lower in all 30), real mutations and non-mutated rows rated *likely* unchanged (767 and 93), log-loss 0.0579 to 0.0560 (-0.0019, lower in all 30 seeds).
   The likelihood is capped at 49% and no other section uses it. 7 carrier specimens each (CBL's from 5 donors, and its findings from 2 patients with a missense change and 1 with a truncating one; its AUROC of 0.84 ranges from 0.44 to 0.99 over donor-bootstrap resamples), one cohort: not 95%.

11. **A fourth cohort (AMLCG, 246 adults, section 14) and 83 healthy bone marrows (section 15) measured the shipped models once more and changed none of them (v0.2.11).** Fusion signatures, which never saw AMLCG: inv(16) found 7 of 7 with 1 false alarm, t(8;21) 7 of 7 with none, KMT2A 12 of 13 with 1 false alarm (13 of 13 with version 4, section 16; AUROC 0.998, 1.000 and 0.999; lower bounds of recall 65%, 65% and 67% with version 3), complex karyotype 14 of 37 at 20% with 2 false alarms (AUROC 0.903; the 0 of 37 first reported here was a counting error, section 16), no APL in the cohort.
    Survival: C-index 0.662 (0.614 to 0.707) against 0.660 for age and ELN alone, a gain of +0.003 (-0.019 to +0.025). Healthy-vs-AML check: 243 of 246 AMLCG patients and 325 of 329 AML samples in all not excluded, 0 of 83 healthy marrows cleared. No cohort has the 100 real cases the rule of section 6 asks for, and none is 95%.

## 1. What "accurate" has to mean

| For | Use | Because |
|---|---|---|
| a yes/no call on a rare event (a mutation, a fusion) | **precision** (when it says yes, how often it is right) and **recall** (how many real cases it says yes to) | accuracy is dominated by the common "no" |
| the same, one number | **balanced accuracy** (mean of recall and specificity) | 50% means no better than chance |
| a probability | **calibration** (of rows given 80%, how many were really 80%) | the likelihood column is a probability |
| survival, remission, drug response | **C-index**, **AUROC** | there is no "right answer" per patient to be 95% of |

| Rows (patient x mutation), 47 rated mutations | BeatAML cross-validation | TCGA-LAML |
|---|---|---|
| share truly mutated | 5.5% | 4.0% |
| accuracy if the report always said "no mutation" (finds none of the real mutations) | 94.5% | 96.0% |
| accuracy at the *likely* cut-off (50%) | 96.0% | 96.4% |
| share of the real mutations found at the *likely* cut-off | 38% | 25% |
| balanced accuracy at the *likely* cut-off | 69% | 62% |
| accuracy at the *possible-or-better* cut-off (20%) | 94.2% | 94.1% |
| share of the real mutations found at the *possible-or-better* cut-off | 57% | 55% |
| balanced accuracy at the *possible-or-better* cut-off (20%) | 77% | 75% |

At the *likely* cut-off plain accuracy is 1.5 and 0.4 points above "no mutation, every time"; at the possible-or-better cut-off it is below it in both cohorts. What the words add is the share of real mutations found, not plain accuracy.

## 2. Scoreboard

| Output | Measured | Where | 95%? | What limits it |
|---|---|---|---|---|
| inv(16) signature | recall 92% (86-95%), precision 97% (94-99%), balanced accuracy 95.7% (93.4-97.6); adults 10 of 10, no false alarm; AMLCG 7 of 7, 1 false alarm; Leucegene 32 of 32, none; Shanghai 33 of 33, none | TARGET-AML (1,482 labelled), TCGA-LAML, Leucegene; scored by copies built without the cohort; AMLCG (246 adults) and Shanghai (361) by the shipped signature | **no**: recall's lower bound is 86.5%, the rule asks 90% | 14 of 168 real cases missed |
| t(8;21) signature | recall 95% (91-97%), precision 95% (91-97%), balanced accuracy 97.2% (95.7-98.6); adults 7 of 7; AMLCG 7 of 7, no false alarm; Leucegene 20 of 20, 1 false alarm; Shanghai 25 of 25, none | same | **no, borderline**: the lower bounds are 91.5% at the app's cut-off, but not at the cut-off named beforehand, on a cohort used in development (section 16) | a new cohort with 100 or more cases, scored once with the model and cut-off frozen |
| APL signature | found 290 of 323 (89.8%, 86.0-92.6) APL patients of GSE172057, 29 of 30 of Leucegene, 14 of 15 in TCGA-LAML (11 to 14, depending on a choice made after seeing that cohort), 50 of 51 in Shanghai; false alarms on patients without APL: 0 of 304 in Shanghai, 0 of 130 FIMM patients, 0 of 246 AMLCG patients, 0 of 658 Leucegene specimens, 1 of 1,535 children | GSE172057, Leucegene, TCGA-LAML, FIMM, AMLCG, TARGET-AML, Shanghai | **no**: recall's lower bound is 86% | about one APL patient in ten is missed |
| KMT2A rearrangement | recall 88% (84-91%), precision 86% (82-90%); adults 8 of 9; AMLCG 13 of 13, 1 false alarm; Leucegene 43 of 49, 1; Shanghai 14 of 16, 1 | same as inv(16) | no | about one case in eight looks normal in expression |
| Complex karyotype / -7 | children: recall 29% (21-37%), precision 50% (34 false alarms in 1,365), plain accuracy 92.0% against 92.0% for always "no"; adults: found 17 of 19, 14 false alarms in 132; AMLCG: found 14 of 37, 2 false alarms (AUROC 0.90); Leucegene 97 of 120, 40 false alarms; Shanghai 20 of 38, 44 false alarms (82.5% right against 89.3% for always "no") | same as inv(16) | no | complexity is only partly visible in expression; never rated above *possible* since v0.2.4 |
| Healthy-vs-AML check | AML side: 1,533 of 1,536 children and 151 of 151 adults not excluded. Healthy side: 0 of 355 remission marrows cleared (AUROC 0.85); 11 of 20 healthy marrows cleared; in RNA-seq (section 15) 0 of 83 healthy marrows cleared and 325 of 329 AML samples not excluded | TARGET-AML; GSE114868 (`bulk_fusion_and_gate_validation.json`); three RNA-seq marrow cohorts and AMLCG | **no**: AML is called, but healthy and remission marrows mostly are too (RNA-seq: 78 of 83 healthy marrows *not excluded*, none cleared) | 20 healthy marrows to learn from on the array and none cleared in RNA-seq; remission marrow is not healthy marrow (70 of the 355 have no clinical record); 100 healthy marrows per sequencing protocol are needed |
| Mutation rated *unlikely* | really not mutated 97.6% (CV), 98.1% (TCGA-LAML); "no mutation" every time is 96.0% and 96.9%, and 58% and 56% of the real mutations are rated *unlikely*; AMLCG 93.1% (3,009 of 3,231) against 87.0%, 46% of the real mutations | all three | **no**: it mostly repeats how rare mutations are | rare positives |
| Mutation rated *likely* | really there 70% (CV), 49% (TCGA-LAML), 91% (AMLCG, 48 of 53, 80-96%); holds 25%, 18% and 10% of the real mutations | all three | **no** | sections 4 and 14 |
| Mutation rated *likely*, with the patient's RNA reads (optional BAM, v0.2.6; missense changes v0.2.8) | really there 89% (BeatAML cross-validation, 450 specimens that have a BAM), 76% (TCGA-LAML hotspot categories, positive findings only, no missense scan); holds 78% and 78% of the real mutations, against 38% and 14% from expression alone on the same rows; 93 non-mutated rows rated *likely* in BeatAML against 108 | both | **no** | sections 9 and 11: subclones, low-expression genes, rare germline variants |
| Mutation rated *unlikely*, with the patient's RNA reads | 15% (BeatAML) and 7% (TCGA-LAML) of the real mutations rated *unlikely*, against 46% and 47% from expression alone; "no mutation" every time scores 94.7% and 96.5% on those rows | both | **no** | sections 9 and 11 |
| Fusion signature, with the patient's RNA reads across the junctions (optional BAM, v0.2.7) | reads alone find 15 of 17 PML::RARA, 25 of 27 CBFB::MYH11, 9 of 13 RUNX1::RUNX1T1 and 25 of 26 KMT2A carriers, with 1 finding in the 1,721 specimen-and-fusion pairs without the fusion; with the signature: found 15, 25, 9 and 25 (signature alone 15, 25, 9, 24), false alarms 1, 0, 0, 0 | BeatAML, 451 specimens with a BAM | **no**: recall's lower bounds are 66%, 77%, 42% and 81% | one cohort and one aligner; 9 carriers missed, 6 of them in specimens with no leukaemia (remission or under 20% blasts) |
| Cell makeup, 9 lineages | dominant lineage right 86% (n = 192) | `coarse_deconv_validation.json`, not re-measured here | no | megakaryocytic r = 0.40 |
| Remission (intensive) | AUROC 0.71 across 3 cohorts (base rate 67%) | `clinical_response_validation.json`, not re-measured here | not meaningful | biology and treatment variation |
| Survival | C-index 0.73 (95% interval 0.68 to 0.78), 2-year AUC 0.80; age plus ELN risk alone 0.70 | TCGA-LAML, `VALIDATION_TCGA_LAML.md`, not re-measured here; AMLCG (section 14): C-index 0.66 (0.61 to 0.71), age plus ELN alone 0.66, gain +0.003 (-0.019 to +0.025) | not meaningful | same |
| Drug sensitivity | per-drug AUROC 0.81 on the sealed BeatAML hold-out | `NN_BAKEOFF_REPORT.md`, `PERFORMANCE_CIPHER_AND_COMPASS.md`, not re-measured here | not meaningful | assay reproducibility (measured ceiling about 0.73 in the first model generation) |

"Not meaningful" means a per-patient percentage of right answers is not the right measure. A survival C-index of 0.95 would mean ordering nearly
every patient's outcome correctly; here age plus ELN risk reaches 0.70 and the best model 0.73 on TCGA-LAML.

## 3. Fusion signatures

![fusion signatures in adults and children](figures/Acc1_fusion_signatures.png)

Each at its own cut-off, scored by a copy of the signature built without that cohort (versions 3 and 4 were trained on these cohorts; sections 7 and 16). Version 4 changes only the t(8;21) and KMT2A rows. The first panel is the share of real cases found; the third is the part a chart of the real cases alone would hide: the patients without the abnormality; the fourth puts the plain accuracy beside what "no" for everyone would score.

| Signature | Cohort | Real cases | Found (share, 95% interval) | False alarms (of those without it) | Precision | Balanced accuracy | Plain accuracy (always "no") |
|---|---|---|---|---|---|---|---|
| APL, PML::RARA | adults | 15 | 14 (93%, 70-99%) | 0 of 136 | 100% | 96.7% | 99.3% (90.1%) |
| | children | none: TARGET-AML excluded APL | | | | | |
| inv(16), CBFB::MYH11 | adults | 10 | 10 (100%, 72-100%) | 0 of 141 | 100% | 100% | 100% (93.4%) |
| | children | 168 | 154 (92%, 86-95%) | 4 of 1,314 | 97% | 95.7% | 98.8% (88.7%) |
| t(8;21), RUNX1::RUNX1T1 | adults | 7 | 7 (100%, 65-100%) | 0 of 144 | 100% | 100% | 100% (95.4%) |
| | children | 211 | 201 (95%, 91-97%) | 10 of 1,271 | 95% | 97.2% | 98.7% (85.8%) |
| KMT2A rearranged | adults | 9 | 8 (89%, 57-98%) | 2 of 142 | 80% | 93.7% | 98.0% (94.0%) |
| | children | 313 | 275 (88%, 84-91%) | 44 of 1,169 | 86% | 92.0% | 94.5% (78.9%) |
| Complex karyotype / -7 | adults | 19 | 17 (89%, 69-97%) | 14 of 132 | 55% | 89.4% | 89.4% (87.4%) |
| | children | 119 | 34 (29%, 21-37%) | 34 of 1,365 | 50% | 63.0% | 92.0% (92.0%) |

Balanced accuracy has a 95% interval from resampling patients (the method of `exp30`; `exp52`): inv(16) children 93.4 to 97.6%, t(8;21) children 95.7 to 98.6%, KMT2A children 90.1 to 93.9%, complex children 59.1 to 67.2%.
The complex karyotype row is the one to read twice: in children its plain accuracy is no better than "no" for everyone, and it finds under a third of the real cases.

Things to know. Version 2 was built on adult bone marrow only and still worked on children (157 of 168 inv(16), 185 of 211 t(8;21)); versions 3 and 4 add the children to the training, and the table scores them with a copy that has seen no
child, so those counts are what a new cohort would get. A child from a program like TARGET's, scored by a model that has seen other children of it, does better (section 7), and the children's age group and a RNA-seq protocol
that may differ could still shift the cut-offs in another cohort. Labels are the cohorts' own clinical cytogenetics, so a "false alarm" can be an event the karyotype missed: TARGET's *MLL* and 11q23 columns for KMT2A; TCGA-LAML's inferred genomic rearrangement, then its karyotype, for KMT2A
(a breakpoint in 11q22 to q23; the review found three patients whose label disagreed with TCGA's own inferred genomic rearrangement, which now decides). The complex label follows ELN 2022: three or more unrelated chromosome abnormalities in the absence of a class-defining
rearrangement (t(15;17), t(8;21), inv(16), t(6;9), inv(3), t(9;22), t(1;22), t(8;16), t(5;11), 11q23), a karyotype of gains only is hyperdiploid and not complex, and -7 or del(7q), read by `pipeline/karyotype_labels.py`
(section 8 says why that reader replaced the first one; its counts agree with TARGET's own curated abnormality counts for 96.2% of 1,951 children, `exp28`). The APL cut-off is set sensitive on purpose
(from 45%, for same-day FISH). In version 2's cross-validation on BeatAML alone the signatures looked weaker than in the external cohorts, notably t(8;21) (AUROC 0.81,
average precision 0.70, 19 cases) and APL (0.90, 21 cases). Round 2 explains most of it: BeatAML labels the patient's diagnosis, and remission or low-blast
specimens carry the label without the leukaemia (section 7).

## 4. Mutations

![what the words were worth](figures/Acc2_mutation_words.png)

**What each word was worth** (47 rated mutations; the 8 calibrated on TCGA-LAML are listed separately because TCGA-LAML is not a fair test of them). In cross-validation each row's probability comes from a calibration curve fitted without that row's donor; the first version of this table fitted the curve on the same rows and read 74% for *likely*:

| Rated | 39 mutations, BeatAML cross-validation | 39 mutations, TCGA-LAML | 8 calibrated on TCGA-LAML, cross-validation | the same 8, TCGA-LAML (not independent) |
|---|---|---|---|---|
| *likely* (50% or more) | 70% (238 of 339) | 49% (34 of 70) | 85% (367 of 430) | 84% (37 of 44) |
| *possible* (20% to 50%) | 32% (165 of 519) | 19% (48 of 252) | 24% (149 of 626) | 45% (38 of 84) |
| *unlikely* (under 20%) | 2.4% (556 of 23,183) | 1.9% (103 of 5,567) | 3.2% (125 of 3,918) | 2.3% (25 of 1,080) |

Share of rows truly mutated, so for *unlikely* lower is better. The 8 are FLT3-ITD, NPM1, IDH1, SRSF2, TET2, ASXL1, STAG2 and BCOR.

**What each word catches**: the share of all the real mutations that got the word (the second panel of the figure). A model that always said "no mutation" would be right for 96.0%, 96.9%, 87.1% and 91.7% of the rows of those four columns and would catch none:

| Rated | 39, cross-validation (959 real mutations) | 39, TCGA-LAML (185) | 8, cross-validation (641) | the same 8, TCGA-LAML (100) |
|---|---|---|---|---|
| *likely* | 25% (238) | 18% (34) | 57% (367) | 37% (37) |
| *possible* | 17% (165) | 26% (48) | 23% (149) | 38% (38) |
| *unlikely* | 58% (556) | 56% (103) | 20% (125) | 25% (25) |

More than half of the real mutations in the 39 are rated *unlikely*, and that word is right 97.6% of the time only because it is given to almost every row.

**The strongest mutations** (by cross-validation AUROC; * = calibrated on TCGA-LAML). The report rates 47 mutations; the median AUROC is 0.84, 17
reach 0.90, 16 are under 0.80, and 3 are too weak to rate from expression (FLT3 other, CBL, SMC1A; the reads rate the last two alone since v0.2.10, section 13).

| Mutation | Carriers (CV) | AUROC (CV) | Rated likely, really there (CV) | Carriers (TCGA) | AUROC (TCGA) | Rated likely, really there (TCGA) |
|---|---|---|---|---|---|---|
| U2AF1 S34 | 23 | 0.99 | 15 of 19 | 6 | 1.00 | 4 of 4 |
| SRSF2 * | 72 | 0.99 | 51 of 55 | 0 | n/a | 0 of 1 |
| NPM1 * | 140 | 0.98 | 136 of 155 | 36 | 0.98 | 19 of 20 |
| KMT2A fusion | 43 | 0.97 | 36 of 38 | 9 | 0.91 | 5 of 6 |
| CEBPA N-terminal | 32 | 0.96 | 18 of 23 | 6 | 0.85 | 2 of 3 |
| RUNX1 loss of function | 75 | 0.96 | 51 of 66 | 13 | 0.94 | 12 of 26 |
| IDH1 R132 * | 49 | 0.92 | 16 of 24 | 14 | 0.96 | 1 of 1 |

Where TCGA-LAML has no or few carriers, every *likely* row is a false alarm by construction (SRSF2: 0 carriers). RUNX1 is the largest source of
TCGA-LAML false alarms.

**In children (TARGET-AML),** for the genes its clinical testing reports (gene level; the variant is not given, so the closest model category is used):

| TARGET gene | Carriers | AUROC | Rated likely, really there | Carriers reaching likely | Rated unlikely, really mutated |
|---|---|---|---|---|---|
| FLT3-ITD | 249 of 1,515 | 0.91 | 46 of 46 | 18% | 132 of 1,386 (9.5%) |
| NPM1 | 138 of 1,505 | 0.97 | 45 of 48 | 33% | 6 of 1,232 (0.5%) |
| WT1 | 44 of 580 | 0.76 | 11 of 26 | 25% | 22 of 505 (4.4%) |
| CEBPA, any | 95 of 1,510 | 0.99 (highest of the three CEBPA scores) | | | |
| KIT exon 17 | 18 of 148 | 0.63 | none rated likely | 0% | |
| FLT3 point mutation (TKD) | 44 of 589 | 0.61 | 0 of 1 | 0% | |

FLT3-ITD and NPM1 are precise when rated *likely* in a different cohort and age group, and incomplete: most carriers never reach it.

**Why a mutation with 5% prevalence needs AUROC 0.98 for 95%** (precision at 50% recall, equal-variance binormal model; a reference, not a measurement):

| AUROC | prevalence 2% | 5% | 10% | 25% |
|---|---|---|---|---|
| 0.84 (median here) | 11% | 25% | 41% | 68% |
| 0.90 | 23% | 43% | 61% | 83% |
| 0.95 | 50% | 72% | 85% | 94% |
| 0.98 | 85% | 93% | 97% | 99% |

At 25% recall the AUROC needed for 95% precision is 0.96 (5% prevalence) and 0.92 (25%).

**Measured, in cross-validation:** 10 of the 50 mutations have any score range where observed precision reaches 95% (at least 3 calls), and they
hold 174 of the 1,650 carriers (10.5%). The largest zones: KMT2A fusion 84% of its carriers (36 of 37 calls right), SRSF2 67%, BCORL1 38%, TET2
34%, U2AF1 S34 30%, WT1 28%, CEBPA N-terminal 25%, NPM1 16% (22 of 23 right; 69% of carriers at 90%). With the interval taken into account (lower
bound 95%) none has one: it needs about 73 perfect calls. In TCGA-LAML the cut-offs chosen this way gave 7 right calls of 13.

## 5. What was tried (outputs in `scripts/accuracy_audit/results/`)

| Idea | Result | Verdict |
|---|---|---|
| Rebuild the shipped cross-validation from raw data | mean AUROC 0.8230 vs 0.8230 shipped, largest difference 0.0005 | the numbers are real |
| A third, larger cohort: 1,546 children (TARGET-AML), untouched by version 2 (BeatAML only; version 3 has since trained on them) | version 2: inv(16) and t(8;21) hold up (precision 98%, 95%); KMT2A recall 69%; complex karyotype over-flagged (94 of 119 found, 593 false alarms, precision 14%, on the corrected labels); the healthy-vs-AML check cleared none of 355 remission marrows | the test that matters |
| 22 variants of 10 model families: ridge, SVM, L1, PCA, nearest-centroid, extra-trees, logistic (3 gene choices); two-model and three-model ensembles | best ridge / SVM 0.838 vs 0.823 (+0.015); average precision 0.42 vs 0.37; no ensemble reached 0.84; on TCGA-LAML 0.869 vs 0.863. Gradient boosting and shrinkage LDA were started and dropped as too slow | small, not 95% |
| Stack all 47 scores into one model | mean AUROC 0.841 to 0.811; better for 10 of 47 | worse |
| Neural networks, foundation models | see `NN_BAKEOFF_REPORT.md`: none passed the promotion gates | no |
| Add 121 labelled TCGA-LAML patients to training, test on the rest | AUROC 0.869 to 0.878 (+0.008); TCGA-only training (121) 0.832 | slow |
| Put TCGA-LAML's genes on their own scale (oracle) | shift of non-carriers vanishes, AUROC unchanged; precision of the 95% zones 0.39 to 0.45 (centre) or 0.55 (centre and scale) | helps cut-offs, not ranking |
| Use only genes that look alike in both cohorts (uses TCGA-LAML expression) | balanced accuracy at the Youden cut-off 0.755 to 0.82; 95% zones 12 of 31 calls right to 22 of 43 | a batch-adaptation route |
| The same, with "alike" measured inside BeatAML (waves 1+2 vs 3+4) | no gain (0.69 to 0.73) | BeatAML wave differences do not predict the shift to another cohort |
| Other cut-offs: F1-max (deployed) vs Youden vs 95% specificity | balanced accuracy 0.73 to 0.80 (CV), 0.67 to 0.74 (TCGA) at Youden; plain accuracy falls 0.92 to 0.80 | a trade, not a fix |
| One global correction for the cohort shift (slope and intercept on the log-odds) | slope 0.75, intercept -0.80 on TCGA-LAML; Brier 0.0329 to 0.0322 in a patient split-half test; rows shown at 75% on average would read 55% | too small a gain to change the numbers; the report quotes measured accuracy instead |
| A 95% precision zone per mutation (cut-off chosen in cross-validation) | 10 of 50 mutations have one; 174 of 1,650 carriers (10.5%) fall in them; tested on TCGA-LAML 7 of 13 calls were right | rare categories cannot support it |
| Train the fusion signatures on adults and children together (BeatAML, TCGA-LAML, TARGET-AML, FIMM), each tested on the cohort left out (`exp20`) | AUROC unchanged (inv(16) 0.99, t(8;21) 0.995 in children). At the cut-off, in held-out children, with FIMM in the training too: t(8;21) recall 88% (version 2) to 95% at 95% precision, inv(16) 93.5% to 95.8% at 97%, KMT2A 69% to 71% at 88%; APL no better; complex karyotype at version 2's 55% cut-off finds 1 of 119 (version 3's own cut-off is 20%, section 7) | operating point, not discrimination. **Shipped as version 3 with FIMM kept out of training as the external test**, which gives 93% at 96% (t(8;21)) and 92% at 97.5% (inv(16)) in children scored by a copy that has seen none (section 7) |
| Bigger gene panels (4,000 or 8,000 top-variance genes) and RUNX1T1 added (`exp20`, `exp21`) | no AUROC gain for any signature (largest change 0.02); RUNX1T1 is missing from the model's 14,237-gene list, and alone it ranks t(8;21) at AUROC 0.99 in children and 1.00 in TCGA-LAML | no |
| Chromosome-arm copy events read from expression, against TARGET-AML's cytogenetic columns (`exp24`) | monosomy 7 AUROC 0.96 (29 cases, 2% of patients: 26% precision at the best cut); trisomy 8 0.81; del(5q) 0.83; del(7q) 0.64; trisomy 21 0.67 | too weak to replace the complex signature |
| Retrain the healthy-vs-AML check with TARGET-AML's remission marrow (`exp22`) | held-out children: remission marrow called control 89% (14% before), AML not excluded 95%, AUROC 0.97 (0.85 before); but AML not excluded in an adult microarray falls from 95% to 63-66%, and no unsorted adult healthy RNA-seq cohort exists here to check | not shipped; needs adult healthy marrow RNA-seq |
| Train and score the mutation models only on specimens that hold leukaemia (`exp23`; not remission, blasts not under 20%: 601 of 671) | mean AUROC over 47 mutations 0.831 (scored there, trained on all) to 0.839 (trained there); better for 20, worse for 27 | +0.008, within noise |
| An upload in another unit: raw counts, TPM, FPKM, or counts per gene length (TCGA-LAML, the same 151 files; `exp25`) | mutation AUROC 0.846, 0.846, 0.846, 0.845 (27 categories); fusion signatures (in-sample for version 3, so only the invariance is shown) and the healthy check unchanged (AUROC within 0.001) | the unit does not change the ranking (both models rank within each sample), but it can move calls at a cut-off: given as TPM, KMT2A finds 266 instead of 275 of the held-out children (section 16) |

## 6. Plan

| # | Step | What it can reach | Evidence it works | Needs | Status |
|---|---|---|---|---|---|
| 1 | Say how sure, and how often right: words on the same bands everywhere, the table in section 4, each fusion signature's record in adults and children | no overclaiming | live-checked on the 8 demo patients (106 checks) | nothing | done |
| 2 | Take measured genotypes as input and let them override the expression guess (typed list, VCF, MAF, fusion table) | mutation and fusion accuracy equal to the assay's | exists; shown as "sequenced". The 151 TCGA-LAML patients' MAFs through the reader (`exp26`): of 252 "sequenced" tags 251 agree with the label rule (99.6%); the tags were 219 of 246 (89.0%) until v0.2.5 stopped tagging every category of a gene for any variant of it. The reader tags 251 of the 326 labelled carriers: the rest are variants of uncertain significance and non-hotspot variants it keeps out on purpose, KMT2A fusions (a karyotype, not a MAF), and genes it does not read (NF1, SETBP1, SUZ12, BCORL1). This checks the reader against the label rule, both built on the same cBioPortal calls, not against the assay | users supply them | exists |
| 3 | Read the variant from the RNA reads: NPM1 insertion, FLT3-ITD, IDH1/2, DNMT3A R882, SRSF2 P95, U2AF1 S34, SF3B1 K700, N/KRAS, TP53 hotspots | the only route to 95% for specific mutations from RNA data | measured, section 9: reads of 510 BeatAML and 179 TCGA-LAML RNA BAMs through the app's own extractor; BeatAML cross-validation and TCGA-LAML | BAM input (an indexed, coordinate-sorted BAM) | **done**: hotspots, NPM1, FLT3-ITD and truncating changes (v0.2.6), missense and in-frame changes in the 25 loss-of-function genes (v0.2.8, section 11) |
| 4 | More cohorts: an APL cohort (none of the three has enough), adult cohorts with 50 or more cases of each signature, variant-level mutation labels; leave-cohort-out as the gate | a 95% claim for t(8;21) and APL; about +0.01 AUROC per 120 patients for mutations | section 5 | data access | TARGET-AML, AMLCG (section 14), Leucegene, a series of APL patients (GSE172057, section 16) and the Shanghai cohort (section 18) done; a cohort with 100 or more t(8;21) cases for the frozen model, and variant-level mutation labels, still missing |
| 5 | Optional cohort mode for uploads of 30 or more patients: put the batch on its own gene scale, drop genes that differ most | balanced accuracy +6 points (0.755 to 0.82) in the oracle test | section 5 | batch size | proposed |
| 6 | Ridge recipe at the next retrain, after checking what consumes mutation calls (the survival layer's mutation block) | small, real: mean cross-validation AUROC 0.8230 to 0.8384 (alpha 3000, better for 41 of 50), TCGA-LAML 0.866 to 0.876 over 21 categories | section 5; `exp27` with the app's own trainer | retrain, refit the external calibration, downstream regression | next release |
| 7 | Healthy-marrow reference set for the healthy-vs-AML check, then a report line when it cannot tell | healthy side above today's 55% (20 healthy marrows) and 0% (355 remission marrows) | round 2 (`exp22`): trained with TARGET-AML's remission marrow, held-out children 89% called control; adult microarray AML not excluded falls to 63-66% | unsorted adult healthy marrow RNA-seq to test it on | tested again on 83 healthy marrows of two RNA-seq cohorts (section 15); not shipped: every version that clears more than half of a held-out cohort also clears 2% to 20% of AMLCG |
| 8 | KMT2A and complex-karyotype signatures: more positives for training and chromosome-arm copy features, checked on a cohort that trained nothing | KMT2A recall above 69%; complex better than "no" for everyone | round 2 (`exp20`, `exp24`): bigger panels and arm events gave no better discrimination; version 3 (pooled training) gives KMT2A recall 79% at 87% precision in held-out children (adults 7 of 9), and complex 29% recall at 49% precision with a likelihood that is no longer inflated | RNA reads (step 3) | tested; KMT2A gained, complex did not |
| 9 | Survival, remission, drug: report intervals and decision value, not accuracy; improvements need treatment-aware data | see `OPTIMIZATION_ROADMAP.md` | existing | treatment-annotated cohorts | existing |
| 10 | A word ceiling from measured precision: a signature whose *likely* rows are right too rarely never reads *likely* | no overclaiming | complex karyotype rated *likely*: right 15 of 23 in adults, 2 of 7 in children (section 7) | nothing | done for complex (v0.2.4); no mutation has enough held-out rows for a rule yet |
| 11 | Retrain the fusion signatures on the pooled cohorts, with the evidence rebuilt from leave-one-cohort-out scores | t(8;21) in children: balanced accuracy 93.4% to 96.1%; complex mean stated likelihood 50% to 15% in adults and 4% in children, where 13% and 8% really had it | round 2 (`exp20`) and `train_fusion_pooled.py`; section 7 | nothing | **done (v0.2.5)** |

**The rule for claiming 95% from now on.** A signature or mutation may be called 95% accurate only when, in a cohort that did not train it with at
least 100 real cases and 100 patients without, the lower bound of the 95% interval is 90% or more for both recall and precision, and a second
independent cohort agrees (point estimates of 90% or more), with the cut-off fixed before looking at the cohort. Today no output passes.
inv(16) is the nearest on precision (94% at the lower bound in children) but its recall is 87% at the lower bound (92% found); t(8;21) reaches 91.5% on both lower bounds in children at the app's cut-off (95% found, 95% precision) and is still not counted, for the reasons in section 16. Both are 10 of 10 and 7 of 7 with no false alarm in adults.
Those children's figures are from copies of the signatures built without them; a copy that has seen other children of the same program does better (section 7), but that is not a cohort that did not train it. What would settle t(8;21): a new cohort with 100 or more cases, scored once with the model and cut-off frozen. One exists: a 1,474-patient Chinese study (PNAS 2024, doi 10.1073/pnas.2319366121) has 106 t(8;21), 112 inv(16) and 123 APL patients, but its expression data needs an access request (section 18).

`desktop/test/validation.test.mjs` keeps the report's quoted numbers tied to this evidence and to the shipped models: retrain a model and the test
fails until the evidence is rebuilt and the wording reviewed.

## 7. Round 2: what limits the fusion signatures

`scripts/accuracy_audit/run_round2.sh`; outputs in `scripts/accuracy_audit/results/exp20` to `exp24`. Every cohort is read again as counts on the 17,912 genes all four
files share (BeatAML's counts file, TCGA-LAML and TARGET-AML STAR counts, FIMM CPM), so a model can be trained on three cohorts and tested on the fourth.

**Some misses were never visible.** BeatAML's labels come from the patient's diagnosis; the RNA comes from the specimen. A specimen is *eligible* when it is not a
remission specimen and its bone-marrow blasts are not known to be under 20% (clinical metadata only, no model output; 601 of 671 specimens). The rule was written down
after the misses were seen to be remission specimens, so the "all specimens" column is the result as planned and the "eligible" column is the explanation. The
model is the one trained on TCGA-LAML, TARGET-AML and FIMM and scored on BeatAML, at the shipped cut-offs:

| Signature | Labelled cases in BeatAML | Found, all specimens | Misses that are remission or under 20% blasts | Found, eligible specimens | False alarms |
|---|---|---|---|---|---|
| inv(16) | 43 | 41 (95%) | 2 of 2 | 40 of 40 (100%) | 0 |
| t(8;21) | 19 | 13 (68%) | 3 of 6 | 12 of 15 (80%) | 0 |
| APL | 21 | 17 (81%) | 2 of 4 | 17 of 19 (89%) | 0 |
| KMT2A | 43 | 26 (60%) | 1 of 17 | 26 of 42 (62%) | 0 |

Two APL specimens with a classic t(15;17) karyotype, at diagnosis with 47% and 60% blasts, score about 0: an atypical APL or a sample problem; nothing in the clinical data says which.

**One marker gene alone** (AUROC for the labelled cases; the gene's rank within the sample; CBFB is *lower* in inv(16), shown as 1 minus its AUROC):

| Signature | Gene | BeatAML | TCGA-LAML | TARGET-AML | FIMM |
|---|---|---|---|---|---|
| t(8;21) | RUNX1T1 | 0.95 | 1.00 | 0.99 | 0.995 |
| inv(16) | MYH11 | 0.98 | 0.98 | 0.75 | 0.99 |
| inv(16) | CBFB (low) | 0.96 | 0.98 | 0.95 | 0.99 |
| KMT2A | HOXA9 | 0.73 | 0.84 | 0.82 | 0.82 |
| APL | CTSG | 0.75 | 0.90 | none | none |

RUNX1T1, the one gene that marks t(8;21), is missing from the model's 14,237-gene list. Adding it changed nothing (the other signature genes carry the same signal), and
one gene ranks t(8;21) as well as the whole 3,700-gene model: that is why more data and more genes cannot lift it. For KMT2A no single gene passes 0.84 in any cohort (HOXA9, 0.73 to 0.84) and the model
reaches 0.96 in children; the remaining errors are cases whose expression looks like other AML.

**Trained on the other cohorts, shipped as version 3 (v0.2.5).** `scripts/accuracy_audit/train_fusion_pooled.py`, output in `results/train_fusion_pooled.txt`. The recipe was fixed
before its evidence was computed: same features, runtime and cut-offs as version 2; trained on BeatAML (eligible specimens), TCGA-LAML and TARGET-AML (2,367 patients);
FIMM kept out of training as the external test; the APL signature on the two adult cohorts only (below); Platt calibration on the pooled out-of-fold scores. Because the shipped
caller has now seen TCGA-LAML and TARGET-AML, each of those two cohorts is scored by a copy built on the other cohorts only (leave-one-cohort-out), on the same
patients version 2 scored, with the labels as corrected in section 8 for both versions (version 2's scores are the cached ones of v0.2.4; `exp30`). Found / false alarms at each signature's own cut-off (version 2's complex cut-off was 55%, version 3's is 20%):

| Signature | Cohort | Version 2 (BeatAML only) | Version 3 (copy built without the cohort) |
|---|---|---|---|
| APL | adults | 14 of 15 / 0 | 14 of 15 / 0 |
| inv(16) | adults | 10 of 10 / 0 | 10 of 10 / 0 |
| | children | 157 of 168 / 4 | 154 of 168 / 4 |
| t(8;21) | adults | 7 of 7 / 0 | 7 of 7 / 0 |
| | children | 185 of 211 / 10 | 196 of 211 / 8 |
| KMT2A | adults | 6 of 9 / 1 | 7 of 9 / 2 |
| | children | 217 of 315 / 27 | 249 of 315 / 36 |
| Complex / -7 | adults | 19 of 19 / 52 | 17 of 19 / 14 |
| | children | 94 of 119 / 593 | 34 of 119 / 36 |

Where it is better: t(8;21) in children (balanced accuracy 93.4% to 96.1%), KMT2A (recall 69% to 79% in children, 6 to 7 of 9 in adults, at 89% and 87% precision), and **the stated likelihood of the complex signature**, which was four to six times what it should
be (mean 50% where 13% of adults and 8% of children really had it) and is now 15% and 4%; the other four signatures were already close (stated against real share, children:
inv(16) 10.8% and 11.3%, t(8;21) 12.7% and 14.1%, KMT2A 19.3% and 21.1%). Where it is not: inv(16) in children finds 3 fewer of 168 (balanced accuracy 96.6% to 95.7%), KMT2A raises 9 more false alarms in children, and the complex signature finds
far fewer cases (94 to 34 of 119 in children) because version 2 flagged nearly everything (593 false alarms in 1,375). KMT2A's children's recall moved from 72% to 79% when three adults' labels were corrected (section 8) while its ranking stayed
(AUROC 0.960): it is the cut-off that is sensitive to a handful of training labels, not the ranking. On FIMM, which neither version trained on, version 3's AUROC per patient (130 patients, a patient's specimens averaged) is inv(16) 1.000 (8 positive patients),
t(8;21) 1.000 (3), KMT2A 1.000 (3), complex 0.809 (17 of 119; Brier 0.088), and APL raises no false positive in 130 patients; counted by specimen the same four are 1.000, 0.9975, 0.998 and 0.810. With 3 positive patients an AUROC of 1.000 has a wide interval.
The ranking barely moves between versions (children AUROC inv(16) 0.992 and 0.989, t(8;21) 0.994 and 0.988): what training on the other cohorts changes is where the cut-off falls, and how honest the stated likelihood is.

**Is the stated likelihood right inside its bands?** The means above hide it. In held-out children, inv(16), t(8;21) and KMT2A pooled: rows stated 20% to 50% (mean 33%) were real 68% of the time (42 of 62), rows stated 50% to 80% (mean 67%) 87% (96 of 110) and rows stated 80% or more (mean 96%) 94% (503 of 537);
the words under-state in the middle and are close at the top. The complex signature over-states: stated 50% to 80% (mean 62%) it was real 29% of the time (2 of 7), stated 20% to 50% (mean 30%) 51% (32 of 63). In adults the counts are too small to say (1, 3 and 23 rows).
The likelihood is conditional on the mix of cohorts the signature was trained on: the mean stated t(8;21) likelihood is 4.9% in adults and 12.7% in children, so a patient from a new site gets the prior of that mix (`exp30`).

**One decision made after seeing a result, and said so.** The first full run used TARGET-AML's children as APL negatives (APL was excluded from that cohort). The adults' ranking was the same
(AUROC 0.969 and 0.970) but recall at the same cut-off fell from 14 of 15 to 11 of 15, because the extra negatives moved the prior. TARGET-AML cannot tell an APL signature anything about APL against other AML,
so the APL signature is trained on the adult cohorts only; the adult result is therefore 11 to 14 of 15, depending on a choice made after seeing the cohort, and the held-out copy that gives it is trained on BeatAML alone (601 specimens, 19 cases), so it says nothing
about the shipped APL signature (BeatAML and TCGA-LAML), whose figures are out-of-fold (31 of 34) and, since section 16, 290 of 323 APL patients of GSE172057 and 29 of 30 of Leucegene. Adding FIMM to the training of the held-out copies (tried afterwards, not shipped) moved children's inv(16) recall from 91.7% to 95.8% and its false alarms from 4 to 11, and
changed nothing else that matters, so FIMM stays the external test.

**What a new child from a program like TARGET's gets** is better than the table, which is built without any child. In 5-fold cross-validation grouped by patient over the pooled training rows, with other children in the training
folds: inv(16) 164 of 168 children found (98%; 94% to 99%) with 5 false alarms (precision 97%), t(8;21) 205 of 211 (97%; 94% to 99%) with 5 false alarms (precision 98%), KMT2A 275 of 315 with 40 false alarms,
complex 77 of 119 with 86. In TCGA-LAML KMT2A is 7 of 9 with none. (These are version 3's; version 4's t(8;21) finds the same 205 with 6 false alarms, and its KMT2A 276 of 315 with 40 and 7 of 9 with 1.) In BeatAML's eligible specimens the same cross-validation finds inv(16) 40 of 40, t(8;21) 12 of 15, KMT2A 37 of 42 (none false), APL 17 of 19 (1 false), complex 70 of 92 (67 false). These are not an independent
test of the shipped caller on a new cohort, which is what the leave-one-cohort-out table is, but they are the numbers for a patient resembling the training cohorts; the plan's rule for claiming 95% asks for the stricter one.

**Two label corrections.** (1) The TCGA-LAML label for KMT2A accepted any t(x;11) and any "(q23)", so a 12q23 deletion (TCGA-AB-2920) and a t(10;11)(q26;q13), which is 11q13 and not KMT2A (TCGA-AB-2885), counted as positives; it then needed a breakpoint on chromosome 11 in q22 to q23.
The review of 2026-12-21 found that three patients' labels still disagreed with TCGA's own inferred genomic rearrangement (a t(10;11)(p12;q14) counted as KMT2A, a t(10;11)(p12;q23) and a t(11;19)(q23.3;p13.3) counted as not), so the inferred rearrangement now decides:
9 patients are positive. (2) **The complex-karyotype label** (the review's main finding). The first reader counted the sex-chromosome complement and an explicit loss of the Y or X as two abnormalities, so a t(8;21) with loss of the Y read as "complex" with only two; it lost the abnormalities a sideline shares with its stemline (idem),
and read der(7) and i(7) as del(7). It affected 61 of 323 positives in TARGET-AML, 4 of 34 in TCGA-LAML and 6 of 146 in BeatAML, and 59% of TARGET's "complex" positives carried a core-binding-factor or KMT2A label, which ELN 2022 excludes from "complex". `pipeline/karyotype_labels.py` now reads the karyotype (20 tests); the label is
three or more unrelated abnormalities with no class-defining abnormality, or -7 or del(7q); a karyotype of gains only is hyperdiploid. Against TARGET's own curated abnormality counts (1,951 children) the new reader's count is equal for 87.3% (old 73.6%) and agrees on "three or more" for 96.2% (old 89.0%) (`exp28`). The positives became 119 of 1,494 in TARGET-AML (323 before), 19 of 151 in TCGA-LAML (34),
101 of 591 in BeatAML (146) and 17 of 119 patients in FIMM; the complex head was retrained on them (four settings within 0.002 AUROC, `exp29`), and its evidence cut-off is 20%, the lowest word the report gives it, instead of 55%. The evidence record, the figures and `exp18` to `exp30` were rebuilt with the corrected labels;
`exp1` to `exp17` printed their outputs before the corrections, and the only rows they could move are the KMT2A and complex ones.

**Two things that change with the model.** (1) The eight public demo patients are TCGA-LAML patients, so version 3's fusion results on them are no longer an independent test (the mutation results still are): no call changes on any of the eight, and the APL demo's
likelihood rises from 50% to 98% because that patient is now training data. (2) The cross-validated AUROC stored with the caller is now pooled over cohorts that include
children, where the complex signature is hardest, so its floors in `pipeline/check_metric_gates.py` move: cross-validation 0.88 to 0.90 (measured 0.924 on the corrected label, 0.879 on the old one), FIMM 0.84 to 0.78 (measured 0.809 per patient on the corrected label; 0.868 per specimen on the old one).

**What would move the numbers.** Reading the fusion from RNA reads (step 3) and unsorted adult healthy-marrow RNA-seq (step 7). Neither was measured in this version: the reads are on the lab's cluster (step 3 is in progress), and no unsorted adult healthy marrow RNA-seq set is at hand.

## 8. The review of 2026-12-21: what it found and what changed

An independent reviewer rebuilt every number from the raw data and found no leakage (every held-out copy reproduced, the model file reproduced, every count reproduced). It found one mistake in the labels and several statements stronger than the evidence:

| # | Finding | What changed |
|---|---|---|
| Critical | The first karyotype reader double-counted the sex complement and an explicit -Y / -X, lost the abnormalities of a sideline, and read der(7) / i(7) as del(7): 61 of 323 TARGET-AML "complex" positives, 4 of 34 in TCGA-LAML, 6 of 146 in BeatAML | `pipeline/karyotype_labels.py` (20 tests), every cohort relabelled by the ELN definition, validated against TARGET's curated counts (`exp28`); the caller retrained; complex karyotype in children fell from "143 of 323 found, 119 false alarms" to "34 of 119, 36 false alarms" (section 3) |
| High | The plan called three signatures "met" and said "reach 95%" from point estimates | removed; section 6's rule stands (nothing passes); balanced accuracy is printed with intervals and recall's lower bound beside it (`exp30`) |
| Medium | TCGA-LAML KMT2A labels disagreed with TCGA's own inferred rearrangement in three patients | the inferred rearrangement decides (9 positives; adults 7 of 9) |
| Medium | FIMM's 163 specimens are 130 patients (t(8;21): 3 positive patients, not 5; complex 17 of 119, not 23 of 149) | FIMM is scored per patient, a patient's specimens averaged; counts and unit printed |
| Medium | Adult APL 14 of 15 is the better of two choices made after seeing the cohort, from a copy trained on BeatAML only | reported as 11 to 14 of 15 with the limits stated (section 7) |
| Medium | BeatAML "likely 74%" used a calibration curve fitted on the same rows | the cross-validation column calibrates without the row's donor: 70% |
| Medium | "Unlikely 97.6%, met" is mostly prevalence ("no mutation" every time scores 96.0%) and 57% of the real mutations are rated *unlikely* | the scoreboard says no; every table gives the baseline and the share of real cases found; the report shows both |
| Medium | Pooled and mean-only summaries hid weaker cohorts and bands | by band in section 7; the likelihood is described as conditional on the training mix |
| Medium | The scoreboard's children row was version 2 text under a version 3 label | labelled version 2 and rescored on the corrected labels (section 5, section 7) |
| Low | "671 patients" are 671 specimens of 613 donors; 70 of 355 TARGET remission marrows have no clinical record; 7% of TARGET "children" are 18 to 30; 96.365% printed as 96.3% | each stated or corrected |
| Low | `exp4` and `exp15` would now print in-sample numbers under a version 2 title; README wording of the Platt calibration and of the APL qualifier | marked in `scripts/accuracy_audit/README.md`; README reworded |
| Low | The runtime on a whole table differs from the evaluation path by up to 0.017 (0.106 for complex); the BeatAML-only recipe finds more BeatAML KMT2A cases than the pooled copy (84% against 60%); the cut-offs were set before the TCGA-LAML and TARGET-AML analyses | noted, not changed |


## 9. The patient's RNA reads (v0.2.6)

*This section is the v0.2.6 record. Its BeatAML counts are those of the reads without the scan, measured as v0.2.9 does (section 12): 758 real mutations rated *likely* and 173 *unlikely* (174 before CBL and SMC1A were rated by the reads alone, section 13; 747 and 182 as first reported with v0.2.6 and v0.2.7, 743 and 186 once the audit of v0.2.8 had counted donors instead of specimens, section 11); the scan for missense and in-frame changes (v0.2.8) gives 767 and 126 (section 11; 134 before section 13), so "a missense change is not looked for" below describes the version before it.*

**What it adds.** An optional BAM (coordinate-sorted, indexed, the same patient's RNA). The app counts, in the reads themselves, the hotspot substitutions of 23 mutation categories (94 sites; 107 in v0.2.9, section 12), the NPM1 four-base insertion, an FLT3 tandem duplication, and truncating changes
(nonsense, frameshift, splice site) in 25 loss-of-function genes that no population database lists, and moves each mutation's likelihood by what it finds (`pipeline/amlmm/modalities/rna_reads.py`; `scripts/rna_reads/README.md`).
A positive finding is graded by its read support: with at least 10 reads that are at least 15% of the reads at the site (2% for an FLT3 duplication, which is counted as a share of all reads over the region) it is *strong*, otherwise *weak*, and each grade has its own ratio, because they are right at very different rates:
in BeatAML 92% of strong findings were real mutations (702 of 761) and 45% of weak ones (67 of 150); in TCGA-LAML 89% (59 of 66) and 60% (15 of 25). A strong finding multiplies the odds by a ratio measured in BeatAML (22 to 321, median 167), a weak one by a smaller one (2 to 71, median 14); a covered position with no finding lowers them
only on the profile the ratios were measured on (hg38, STAR, 100-base paired reads), and a likelihood the reads raise is shown as at most 95%. The reads refine a likelihood the expression model gives: a category it cannot rate (CBL, SMC1A, FLT3 other TKD/JM) stayed *not rated* in v0.2.6 to v0.2.9, and since v0.2.10 the reads rate CBL and SMC1A alone (section 13). Reads were used for the 41 categories that had a read source, a rating and at least 3 carriers
(43 since v0.2.10; SETBP1 has 4 labelled carriers and the reads cover the gene in 1 of them); no category was chosen or dropped by how it scored. The reader needs only Python's standard library and gives the same base counts as `samtools mpileup -q20 -Q20 -B` at all but 1 of 4,477 positions (60 BeatAML BAMs); an independent check of 44,220 positions in 6 BAMs found 30 (0.07%) that differ by one read.

**How it was measured.** The app's own extractor was run on 510 BeatAML and 179 TCGA-LAML RNA BAMs on the lab's cluster. BeatAML: 450 specimens from 410 donors that have a BAM and an exome-based label, the ratios cross-fitted by donor (a specimen's ratios never saw its donor), the expression likelihood taken out of fold; the
hotspot catalogue was read off the same exome table, so a carrier of a site no other donor has counts as not found (unless 2 or more public patients carry it too, section 12). TCGA-LAML: 137 patients, the BeatAML ratios applied with positive findings only (TopHat, hg19, 50-base reads, no NPM1 insertion in the alignments), truth from cBioPortal and the GDC MAFs.
Three things were checked because they could flatter the BeatAML column. (1) Choosing which categories use the reads by their cross-validated score, as the first version did, is optimistic: that choice is gone. (2) The grade limits (10 reads, 15%) were picked among five pairs on this cohort: the counts of real mutations rated *likely* move by about 2% at most and the log-loss by under 0.001 between them, and changing which donors are held out moves
them by a few rows (*likely* 753 to 758, *unlikely* 171 to 174, false *likely* 91 to 99). (3) The list of changes seen in 1% or more of the specimens (the cohort filter) was built from the same 510 specimens: rebuilding it without each specimen's own entry changes the counts by 1 row.
Grading itself pays: with one ratio for every finding the same cross-validation, with the scan, rates 123 non-mutated rows *likely* (graded: 93; expression alone: 108).

| | BeatAML cross-validation: expression alone | with reads | TCGA-LAML hotspot categories: expression alone | with reads (positive only) |
|---|---|---|---|---|
| rows, real mutations | 17,994 rows, 962 real | same | 2,466 rows, 87 real | same |
| real mutations rated *likely* | 368 (38%) | 758 (79%) | 12 (14%) | 68 (78%) |
| rated *likely* that are real | 77% (368 of 476) | 89% (758 of 850) | 60% (12 of 20) | 76% (68 of 90) |
| real mutations rated *unlikely* | 440 (46%) | 173 (18%) | 41 (47%) | 6 (7%) |
| rated *likely* that are not mutated | 108 | 92 | 8 | 22 |
| accuracy at 50% (always "no": 94.7% and 96.5%) | 96.1% | 98.4% | 96.6% | 98.3% |
| log-loss | 0.1305 | 0.0644 | 0.1083 | 0.0706 |
| per-mutation AUROC, mean (median), the 39 of the 41 categories with reads that have an AUROC | 0.820 (0.829) | 0.938 (0.975) | | |

The two columns are not like for like (TCGA-LAML can only be read at the hotspot sites). On the 18 hotspot categories alone BeatAML gives: *likely* holds 92% of the real mutations (expression alone 29%), 6% are rated *unlikely* (52%), 93% of the *likely* ratings are real (72%), 25 non-mutated rows rated *likely* (42).
Over all 50 categories of the panel on the same specimens (6 have no read source and stay as they were): *likely* holds 75% of the real mutations (38%), 21% are rated *unlikely* (46%), 88% of the *likely* ratings are real (77%), 106 non-mutated rows rated *likely* (122), accuracy 98.2% (always "no": 94.8%).

What the reads find, against the exome labels (BeatAML, rows with enough coverage): hotspot sites 343 of 370 real mutations (93%) with 37 findings in 6,926 patients without (0.5%); the NPM1 insertion 86 of 86 with 9 in 322 (2.8%); an FLT3 duplication 93 of 105 (89%) with 18 in 338 (5.3%);
truncating changes in the 25 genes 247 of 381 (65%, since a missense change is not looked for) with 78 in 8,499 (0.9%). Part of the false findings are real mutations the exome missed: read by read, all 9 of the NPM1 and all 18 of the FLT3 false findings are insertions or duplications, 7 of TCGA-LAML's 22 false *likely* ratings are SRSF2 findings at 38-58% of reads with the P95H/L/R spectrum
(exome capture covers the first exon of SRSF2 poorly), and against the clinical panel as a second truth an earlier count of the hotspot findings (samtools pileups) had 10 wrong in 4,751 rows (precision 96.7%). So the measured precision is conservative.

The mutations with 20 or more real cases (real mutations rated *likely* and *unlikely*, expression alone, then with reads):

| Mutation | Real | *likely*: alone | with reads | *unlikely*: alone | with reads | AUROC alone | with reads |
|---|---|---|---|---|---|---|---|
| FLT3-ITD | 105 | 72 | 90 | 24 | 13 | 0.90 | 0.94 |
| NPM1 exon 12 | 86 | 77 | 85 | 2 | 1 | 0.99 | 0.99 |
| TET2 | 51 | 22 | 43 | 19 | 8 | 0.81 | 0.93 |
| DNMT3A R882 | 51 | 23 | 50 | 12 | 1 | 0.90 | 0.99 |
| RUNX1 loss of function | 49 | 33 | 41 | 6 | 4 | 0.95 | 0.98 |
| SRSF2 | 47 | 39 | 45 | 5 | 2 | 0.98 | 1.00 |
| DNMT3A, not R882 | 38 | 0 | 16 | 31 | 20 | 0.66 | 0.83 |
| IDH2 R140 | 37 | 8 | 37 | 17 | 0 | 0.87 | 1.00 |
| WT1 loss of function | 35 | 11 | 23 | 17 | 11 | 0.85 | 0.89 |
| IDH1 R132 | 35 | 11 | 34 | 12 | 1 | 0.90 | 1.00 |
| ASXL1 | 34 | 8 | 19 | 15 | 12 | 0.83 | 0.88 |
| FLT3 TKD D835/I836 | 31 | 0 | 31 | 29 | 0 | 0.75 | 1.00 |
| TP53 hotspot (DNA-binding) | 29 | 9 | 16 | 9 | 8 | 0.87 | 0.91 |
| BCOR | 26 | 13 | 26 | 6 | 0 | 0.97 | 1.00 |
| STAG2 | 22 | 13 | 18 | 5 | 4 | 0.83 | 0.84 |
| NRAS Q61 | 22 | 0 | 19 | 16 | 3 | 0.81 | 1.00 |
| NRAS G12 | 22 | 0 | 20 | 22 | 2 | 0.63 | 1.00 |

**What it does not reach.** 95% for a mutation needs both recall and precision with a lower bound of 90% in a cohort that did not train it (section 6); 79% of the real mutations rated *likely* and 89% precision do not meet it, and 18% of the real mutations are still rated *unlikely*. They are the ones the reads cannot show:
missense changes in loss-of-function genes (DNMT3A outside R882 20 of 38, WT1, EZH2, GATA2, SMC3 and SMC1A, which are mostly missense), subclones under about 5 to 10% of reads, genes the RNA does not cover well (551 specimen-by-category rows had too few reads), and the FLT3 duplications the scan misses (12 of 105). The next steps are missense changes
in known domains, a coverage-aware rule per gene and a second cohort of RNA BAMs with sequencing-based labels (BeatAML and TCGA-LAML are the two that have been used).

**What is not established.** (1) Findings and expression are not independent (a finding is likelier where the gene is expressed), so the ratios, which multiply, overstate the evidence a little: in BeatAML the stated likelihoods of 95% or more were right 94% of the time (544 of 578) and those of 80 to 95% 86% (144 of 167); in TCGA-LAML 93% (51 of 55) and 75% (12 of 16).
Between 20% and 80% the TCGA-LAML likelihoods are too high (stated 30%, 10% happened; 64% and 26%), partly because the expression-only likelihood of 8 categories there was calibrated on TCGA-LAML itself. (2) Outside BeatAML only the 18 hotspot categories were checked, on one cohort with another aligner and shorter reads; the NPM1, FLT3-duplication and truncating-gene scans have no second cohort.
(3) The BAM must be from the same specimen as the expression file; the app asks the person to confirm it and cannot check it, and a BAM from another patient would move a likelihood up by as much as 320 times or down to a thirtieth. (4) A mutation the reads do not show can still be there: absence lowers a likelihood only on the profile it was measured on, and a missense change in a gene scanned for truncating changes is not looked for
(the report's sentence for such a category says so). (5) The survival, therapy and drug layers read the likelihood the reads produced. The survival model was fitted on the exome labels, so likelihoods closer to them are the intended input, but its accuracy with read-informed likelihoods was not measured separately, and the therapy layer's evidence grade still comes from the expression model's AUROC. (6) For 8 categories the app shows an expression likelihood calibrated on other cohorts, not the BeatAML out-of-fold one the ratios were fitted on; an audit's emulation of that on the first version of this fit moved the real mutations rated *likely* from 755 to 738 and those rated *unlikely* from 172 to 190.

`desktop/test/reads-evidence.test.mjs` ties the numbers the report quotes to `deliverables/rna_reads_evidence.json` and to the shipped catalogue and ratios; change either and it fails until `scripts/rna_reads/fit_rates.py` and `make_evidence.py` have been run again.


## 10. Reads across fusion junctions (v0.2.7)

**What it adds.** The same optional BAM is also searched for reads that cross the junction of a fusion. For 20 genes (CBFB, MYH11, RUNX1, RUNX1T1, PML, RARA, and KMT2A with its 13 usual partners MLLT3, AFF1, MLLT10, MLLT1, ELL, AFDN, MLLT6, SEPTIN9, MLLT11, TET1, ARHGEF12, GAS7 and EPS15; GENCODE v44 canonical transcripts, 361 exons, GRCh38 only)
a read counts for a junction (exon i of one gene joined to exon j of another) when it overlaps an exon of one of these genes (or lies within 5 bases of one), is soft-clipped by at least 8 bases at either end, contains the 20 bases centred on the joined junction (the alignment may sit 2 bases either side of it, so at least 8 bases lie on each side; either strand) and then agrees with the joined transcript over 150 bases with at most 2 mismatches.
Reads are counted by fragment, a category's finding is its best junction, and it is *found* at 5 fragments or more. A finding multiplies the odds of the fusion screen's likelihood by a ratio measured in BeatAML (252 to 316), up to the ceiling of 95% (or the signature's own likelihood where that was higher). Reads that show no junction change nothing, because the reads of a real fusion often do not cross the junction in the alignment and an urgent PML::RARA call must never be lowered by missing reads.
The report names the junction ("165 RNA reads join CBFB exon 5 to MYH11 exon 33") and keeps the signature's own likelihood beside it. The same finding rates the mutation table's "KMT2A fusion" row, which has the label of the screen's KMT2A rearrangement. Reads that join PML and RARA raise the PML::RARA likelihood and so set the same urgent "suspected APL, confirm the same day" alert as the signature; the alert text then says it rests on the signature and on RNA reads and that an RNA read is not a clinical confirmation, and still asks for FISH / RT-PCR. Reads can only raise a likelihood, so they never remove an alert. They do not start one alone either: a finding multiplies the odds by 295, so the PML::RARA likelihood reaches the screen's cut-off of 45% only when the signature itself is at least about 0.3% (a row under about 0.1% stays hidden, with the junction named in the note under the table), and the 15 carriers the reads found all had a signature of 74% or more: a signature that sees nothing is not measured.

**How it was measured.** The app's own extractor ran on the 510 BeatAML BAMs on the lab's cluster (no BAM failed); 451 specimens have a label, a junction scan and the shipped recipe's own out-of-fold signature score (`scripts/accuracy_audit/exp31_fusion_oof_beataml.py`), and 398 of them hold leukaemia (not a remission marrow, blasts not under 20%; a specimen with no blast percentage counts as leukaemia, 85 of the 398). The ratios are cross-fitted by donor (5 folds, 5 fold seeds) and shrunk toward the pooled ratio like the mutation ratios;
each category is scored at the screen's own cut-off (45% for the urgent PML::RARA screen, 50% for the others), the signature alone beside the signature with reads. Two checks decided the rule before the ratios were fitted. (1) The first version (shifts of 3 bases, no whole-read check) made two false KMT2A findings, in specimens with no KMT2A rearrangement; one (108 fragments from only 2 alignment starts) was a PICALM::MLLT10 (CALM::AF10) patient, karyotype t(10;11)(p13;q14), whose reads at the start of MLLT10 exon 9 carry 9 to 67 clipped bases of PICALM sequence that share 7 bases with a KMT2A::MLLT10 junction.
Shifts of 2 bases, and the whole-read check, each remove both. (2) With the whole-read check no junction is seen in 2 or more fragments in more than 1% of the 383 specimens whose clinical table lists no fusion; without it 8 junctions were with shifts of 2 and 13 with shifts of 3 (for example AFF1 exon 6 joined to KMT2A exon 12, in 78 to 79% of them), so the list of background junctions to ignore is empty, and the real junctions keep a median 94% of their fragments under the check (lowest 74%).
The four variants of the rule (shift 0 only; shifts of 2, with and without the check; shifts of 3 with it) find the same carriers, so the rule was chosen on the false findings, not on the carriers found.

| BeatAML, 451 specimens | cases | signature alone: found, false alarms, real rated unlikely | with reads: found, false alarms, real rated unlikely | reads alone: found of cases, in specimens without | plain accuracy: always "no", signature, with reads | log-loss, alone to with reads |
|---|---|---|---|---|---|---|
| PML::RARA | 17 | 15, 1, 2 | 15, 1, 2 | 15 of 17, 1 of 434 | 96.2%, 99.3%, 99.3% | 0.0342 to 0.0378 |
| CBFB::MYH11 | 27 | 25, 0, 2 | 25, 0, 2 | 25 of 27, 0 of 424 | 94.0%, 99.6%, 99.6% | 0.0326 to 0.0293 |
| RUNX1::RUNX1T1 | 13 | 9, 0, 4 | 9, 0, 4 | 9 of 13, 0 of 438 | 97.1%, 99.1%, 99.1% | 0.0472 to 0.0471 |
| KMT2A rearrangement | 26 | 24, 0, 1 | 25, 0, 1 | 25 of 26, 0 of 425 | 94.2%, 99.6%, 99.8% | 0.0357 to 0.0295 |
| mutation table's KMT2A fusion row | 26 | 23, 2, 3 | 25, 2, 1 | | | 0.0499 to 0.0325 |

In the 398 specimens that hold leukaemia the reads find 15 of 15 PML::RARA (1 false alarm), 25 of 25 CBFB::MYH11, 8 of 10 RUNX1::RUNX1T1 and 25 of 26 KMT2A, with no other false alarm. The PML::RARA log-loss rises because the one finding in a specimen without the label is a PML exon 6 to RARA exon 3 junction in 25 fragments (the usual PML::RARA transcript) in a specimen the signature also flags (58%): probably a real APL that the label lacks, and counted here as a false alarm for the signature and for the reads alike.
The reads' value is less accuracy than evidence: they name the junction and the partner and are a second look that does not depend on expression.

**What it does not reach.** 95% for a fusion needs recall and precision with a lower bound of 90% in a cohort that did not train it (section 6). The reads find 15 of 17, 25 of 27, 9 of 13 and 25 of 26, whose 95% lower bounds (Wilson) are 66%, 77%, 42% and 81%. Of the 9 carriers the reads miss, 6 are specimens that hold no leukaemia (the label is the diagnosis's, the RNA the specimen's); the other 3 (2 RUNX1::RUNX1T1 and 1 KMT2A) have no junction found in their reads; the clinical table doubts their labels (the two RUNX1::RUNX1T1 are one donor whose karyotype and FISH are not a classic t(8;21), the KMT2A one has a complex karyotype with no 11q23 change), so the recall of the reads may be understated.

**What is not established.** (1) One cohort, one aligner and one read length: BeatAML, hg38, STAR, 100-base paired reads. TopHat alignments (TCGA-LAML) carry no soft-clipped reads at these junctions, so the scan is not run on an hg19 BAM and the report says so; no second cohort with labels was available, so the ratios (13 to 27 carriers per category) have not been checked outside BeatAML.
(2) The label gap: the one PML::RARA finding in a specimen without the label is read as a probable unlabelled APL, not shown to be one. (3) Only the four categories and the listed KMT2A partners are searched: a KMT2A fusion with another partner, NUP98 and DEK::NUP214 fusions and the other fusions of the Arriba table are not. (4) A read is not a clinical confirmation; the BAM must be from the same specimen as the expression file, and the app cannot check it. (5) The fusion likelihoods the reads raise, like the mutation ones, are conditional on this mix of cohorts:
with 13 to 27 carriers per category their calibration beyond the counts above cannot be checked.

**Found by an independent audit and left as they are.** An audit that rebuilt every count here from the per-BAM files with its own cross-fit, and ran the scan again on all 510 BAMs (identical), found no wrong number and these gaps. (1) Reads do not start an APL alert on their own (see the paragraph above).
(2) Six junction pairs of KMT2A with AFDN, AFF1, MLLT10 and MLLT1 (13 junction ids) have 20-mers that also occur in normal spliced transcripts, so a normal read clipped at an exon edge can pass the whole-read check. In BeatAML they reach 2 fragments at most, the found threshold is 5 and does not scale with depth, and no carrier's best junction is one of them:
a deeper library or another aligner could put normal specimens at the threshold, and a stricter threshold for these ids (for example 10 fragments) has not been measured. (3) In all four categories the share of specimens without the fusion that are found is below the floor of 0.3%, so each ratio is the share of carriers found divided by 0.003 and the observed 1, 0, 0 and 0 false findings do not enter;
at the 95% upper bound of that share (1.3%, 0.9%, 0.9% and 0.9%) the ratios would be about 69, 102, 87 and 105 instead of 252 to 316, which matters for a signature between about 0.3% and 1.2%. The choices of the rule that limit false findings (clip length, shifts of 2, the whole-read check, 5 fragments) were made on the same 510 BAMs; the carriers found do not depend on them.
(4) Intra-exonic breakpoints (the PML bcr2 breakpoint, for example), partial tandem duplications of KMT2A and reads with an insertion or deletion across the junction are not seen by design: a junction found is evidence, none found says little. (5) A BAM with almost no soft-clipped reads (end-to-end or TopHat alignments) shows nothing, and the report says so when fewer than 50 clipped reads are found in these genes (BeatAML BAMs have 96 at the lowest and 8,872 at the median);
three TCGA-LAML TopHat BAMs were checked and have no soft-clipped read among 21,034 to 58,015 reads over KMT2A. (6) A read counts once per fragment (read name), and supplementary alignments are not filtered out, which is safe in BeatAML because of that rule.

`desktop/test/reads-evidence.test.mjs` ties the numbers the report quotes to `deliverables/rna_reads_evidence.json` (`fusions`) and to the shipped catalogue and ratios.


## 11. Missense and in-frame changes in the reads (v0.2.8)

**What it adds.** The truncating scan of section 9 looks for nonsense, frameshift and splice-site changes in 25 loss-of-function genes and cannot see single amino-acid changes, which are most of the mutations of DNMT3A outside R882, EZH2, GATA2, WT1, SMC3 and TET2 and of the DNA-binding domain of TP53.
The same pass over the coding sequence now also keeps every missense substitution, in-frame insertion or deletion and stop-lost change that has at least 3 reads and 10% of the reads at a depth of 10 or more, is seen on both strands (substitutions), is not listed in gnomAD v4 at 0.001 or more (that table holds substitutions only, so an in-frame insertion or deletion is not looked up in it) and is not seen in 1% or more of the BeatAML specimens
(with no exception for a hotspot: the hotspot categories read their own sites). 26 categories have a rule (`denovo.missense` in the catalogue: gene, kinds, codons; DNMT3A outside R882 leaves out codon 882, the TP53 hotspot category counts codons 94 to 312, the TP53 loss-of-function category takes only in-frame and stop-lost changes) and 24 have ratios
(CBL and SMC1A, which the expression model cannot rate, are rated by the reads alone since v0.2.10, section 13; KMT2D has no expression model, SETBP1 has 4 labelled carriers of whom 1 has coverage). A category with the scan is in one of six states: no finding, a weak or strong truncating or hotspot finding, a missense or in-frame change only, or both; each state has its own ratio, fitted like the others (`scripts/rna_reads/README.md`).
A missense finding at the place of the category's own finding (same chromosome, at most 3 bases apart, one codon) is that finding seen twice and leaves the state at weak or strong: the hotspot counter and the scan both report a TP53 hotspot substitution, and a frameshift leaves substitutions beside it where its reads are misaligned (in the 510 BAMs: 31 rows of the TP53 category and 15 truncating-plus-missense rows elsewhere; 29 and 11 in the 450 specimens of the fit).
A finding never lowers a likelihood, no finding never raises one, and two findings are worth at least as much as either alone. A missense or in-frame change alone was right for 74 of 263 findings (28%, against 4.7% of rows that are real mutations and 1.7% of rows with no truncating finding), so a likelihood it raises is shown as at most 39%: below the 50% where *likely* starts and below the 40% at which a treatment suggestion starts
(the audit found the first ceiling, 49%, above that gate: 61 rows reached it at the first fit, 69 with the final rules). A cap understates the rows held at it: the 67 rows at 39% were right 51% of the time, and the 264 rows raised by a missense change alone were right 29% of the time against a stated mean of 26% (audit). With the 95% ceiling instead, 21 more real mutations and 27 more non-mutated rows would be rated *likely* (precision 89.2% to 86.8%); at 30%, 39%, 45% and 49% the counts are the same. The report's row says "reads show a missense change" and the note above the table says the ceiling. The report's sentence for a category with no finding says only what the scan searched
(TP53's truncating category: no in-frame or stop-lost change). A category the expression model cannot rate is rated by the reads alone when 3 or more patients carry it (section 13).

**How it was measured.** As in section 9: the app's own extractor on the 510 BeatAML and 179 TCGA-LAML RNA BAMs on the lab's cluster (no BAM failed), 450 BeatAML specimens from 410 donors with an exome-based label, the ratios cross-fitted by donor, five fold seeds. Three checks. (1) The evidence of every category that is not the scan is identical to v0.2.7's, row by row (25,500 BeatAML rows, 4,117 TCGA-LAML rows), and the tables are reproduced exactly from the stored per-BAM files by the code after the audit's fixes.
(2) The scan's findings equal, specimen by specimen and category by category (530 findings in 26 categories), those of a second implementation written for an idea round from its own extraction of the same BAMs; it imports the app's gene models, pileup reader and thresholds, so it checks the filtering and the orchestration, not the reader or the consequence calls. (3) The recurrence filter was built from the same 510 specimens without labels, as the truncating one was; six keys join its 33 (DNMT3A R882H and R882C, an in-frame deletion in CBL, three changes in ZRSR2).

| BeatAML cross-validation, 17,994 rows, 962 real mutations | expression alone | reads without the scan | reads with the missense scan |
|---|---|---|---|
| real mutations rated *likely* | 368 (38%) | 758 (79%) | 767 (80%) |
| rated *likely* that are real | 77% (368 of 476) | 89.2% (758 of 850) | 89.2% (767 of 860) |
| real mutations rated *unlikely* | 440 (46%) | 173 (18%) | 126 (13%) |
| real mutations rated *possible* or *likely* | 54% | 82% | 87% |
| rated *likely* that are not mutated | 108 | 92 | 93 |
| accuracy at 50% (always "no": 94.7%) | 96.1% | 98.4% | 98.4% |
| log-loss | 0.1305 | 0.0644 | 0.0560 |
| per-mutation AUROC, mean (median), the 39 categories with reads and an AUROC | 0.820 (0.829) | 0.938 (0.975) | 0.960 (0.988) |

The column without the scan is 758 and 173 with the sites and the cross-validation of v0.2.9 (section 12) and CBL and SMC1A rated by the reads alone (section 13). It was 747 and 182 when v0.2.6 and v0.2.7 first reported it and 743 and 186 once the audit of v0.2.8 had found that four hotspot sites carried by two or three specimens of one donor (KRAS G13 and three TP53 sites) were not hidden from that donor, and counting donors instead of specimens corrects it. Counting donors also moved the pooled hotspot ratios that every hotspot category is shrunk toward: 17 categories without a scan moved, the negative ratio of 13 of them by +1% to +18% (IDH2_R172 0.045 to 0.054), their positive ratios by 1.4% at most and their AUROC by 0.002 at most, and TP53's DNA-binding category went from a strong ratio of 121 to 87 and a negative ratio of 0.33 to 0.51 (audit).

**How sure is the difference the scan makes?** A donor bootstrap (2,000 draws of whole donors, the same draws for both fits) and 30 donor-fold seeds (`scan_effect` in the record):

| scan minus no scan | seed 0 (95% range over donors) | 30 seeds: mean (range) |
|---|---|---|
| real mutations rated *likely* | +9 (+2 to +17) | +9.5 (+6 to +12) |
| real mutations rated *unlikely* | -47 (-62 to -33) | -49 (-52 to -44) |
| rated *likely* that are not mutated | +1 (-6 to +8) | +2.0 (0 to +4) |
| log-loss | -0.0084 (-0.0111 to -0.0058) | -0.0086 (lower in all 30) |

With the scan, *likely* holds 79.7% of the real mutations (95% range 76.7 to 82.5), 89.2% of the *likely* ratings are real (87.1 to 91.2) and 13.1% of the real mutations are rated *unlikely* (10.7 to 15.7). The scan clearly lowers the real mutations rated *unlikely* and the log-loss. It raises those rated *likely* by a few rows (the gain is mostly real mutations moving from *unlikely* to *possible*: *possible* or better 82% to 87%, *likely* 79% to 80%), the extra non-mutated row rated *likely* cannot be told from no change, and precision does not move. Across the five fold seeds the real mutations rated *likely* are 760 to 767 with the scan (753 to 758 without it), those rated *unlikely* 118 to 126 (170 to 173) and the non-mutated rows rated *likely* 92 to 101 (91 to 99).
On the 18 hotspot categories alone the scan changes the real mutations rated *likely* from 92% to 93% and those rated *unlikely* from 6% to 5% (the TP53 hotspot category); over all 50 categories on the same specimens *likely* holds 76% of the real mutations (75% without the scan), 17% are rated *unlikely* (21%), 88% of the *likely* ratings are real. TCGA-LAML has no missense scan numbers (hg19 TopHat alignments, hotspot sites only) and its numbers are those of section 9.
The reads-adjusted likelihoods are calibrated about as before: the BeatAML rows stated 50% to 80% were mutated 70% of the time (119 rows), 80% to 95% 86% (168), 95% or more 94% (573), and 20% to 50% 30.5% (200, stated 34%).

The scanned mutations with the largest changes (real mutations rated *likely* and *unlikely*, then AUROC: expression alone / reads without the scan / reads with it):

| Mutation | Real | *likely* | *unlikely* | AUROC |
|---|---|---|---|---|
| DNMT3A, not R882 | 38 | 0 / 16 / 16 | 31 / 20 / 7 | 0.66 / 0.83 / 0.91 |
| TP53 hotspot (DNA-binding) | 29 | 9 / 16 / 21 | 9 / 8 / 1 | 0.87 / 0.91 / 0.98 |
| EZH2 | 16 | 0 / 9 / 9 | 16 / 7 / 6 | 0.72 / 0.80 / 0.93 |
| GATA2 | 15 | 7 / 3 / 7 | 7 / 5 / 1 | 0.78 / 0.95 / 0.99 |
| SMC3 | 8 | 0 / 0 / 0 | 8 / 8 / 3 | 0.80 / 0.78 / 0.93 |
| TET2 | 51 | 22 / 43 / 43 | 19 / 8 / 7 | 0.81 / 0.93 / 0.96 |
| RUNX1 loss of function | 49 | 33 / 41 / 44 | 6 / 4 / 2 | 0.95 / 0.98 / 0.98 |
| WT1 loss of function | 35 | 11 / 23 / 23 | 17 / 11 / 12 | 0.85 / 0.89 / 0.89 |
| ASXL1 | 34 | 8 / 19 / 19 | 15 / 12 / 13 | 0.83 / 0.88 / 0.88 |

Of the 23 scanned categories whose AUROC can be computed it is higher than without the scan in 15 (by up to 0.18 in the 13 the expression model rates; CBL and SMC1A, which the reads rate alone, go from 0.24 and 0.26 to 0.84 and 0.98), lower in 7 (NF1 0.957 to 0.931; ASXL1, BCORL1, PHF6, STAG2, SUZ12 and TP53's truncating category by 0.004 or less) and the same in 1 (BCOR). The non-mutated rows rated *likely* rise by one in five categories and fall by one or two in three others. WT1 and ASXL1 each have one more real mutation rated *unlikely* than without the scan; no category was chosen or dropped by how it scored.

**What it does not reach.** 95% for a mutation needs both recall and precision with a lower bound of 90% in a cohort that did not train it (section 6); 80% of the real mutations rated *likely* and 89% precision do not meet it, and 13% of the real mutations are still rated *unlikely*. The largest remaining shares are ASXL1 (13 of 34),
FLT3-ITD (13 of 105), WT1 (12 of 35) and CBL (6 of 7; SMC1A 0 of 7, section 13); the rest are subclones under about 5 to 10% of reads and genes the RNA covers poorly.

**What is not established.** (1) One cohort, one aligner and one read length: BeatAML, hg38, STAR, 100-base paired reads. The scan is not run on an hg19 BAM, and TCGA-LAML has no missense numbers; no second cohort of RNA BAMs with sequencing-based labels was available. The hotspot catalogue, the recurrence filter and the labels all come from BeatAML, and the filter and the gnomAD cut are BeatAML-specific (the gnomAD frequencies are not stratified by ancestry; the filter counts specimens, not donors, and counting donors would drop 1 of its 39 keys and admit 3 others, audit): a filter rebuilt inside each fold added 1 to 3 non-mutated rows rated *likely* and 0.0002 to the log-loss (audit).
(2) RNA cannot tell a harmful change from a harmless one or a somatic change from a germline one: a rare germline variant that gnomAD does not list at 0.001 or more reads as a finding, and these are the main source of the 189 findings in rows without the mutation (allele fractions do not separate them: medians of 0.50 in carriers and 0.48 in non-carriers for a missense change alone, AUROC 0.57 in the audit). That is why a missense or in-frame change alone never reaches *likely*. AlphaMissense scores are not used: their licence (CC BY-NC-SA 4.0) does not fit this repository.
(3) 24 categories with 3 to 51 carriers each: the ratios of a category with few carriers are mostly the pooled ones. (4) The reads miss some real mutations by design: of the carriers whose exome call is a frameshift 117 of 144 show some read finding (ASXL1 only 8 of 23), and of those with a splice-site change 14 of 33 (audit, first fit).
(5) The false findings are counted against the exome labels and some are probably real mutations the exome missed: of the 92 non-mutated rows rated *likely* in the first fit 46 were already *likely* from expression alone, 12 have another specimen of the same donor and in 5 of those another specimen is labelled mutated for the category (audit); the labels were not changed, so the precision is a lower bound.
(6) The ceiling was set by a rule fixed before the fit (below *likely*) and then lowered to 39% after the audit; an idea round had swept it from 0.30 to 0.65 on this cohort. (7) Points (3), (5) and (6) of section 9 hold as they were: the BAM must be from the same specimen as the expression file, the survival, therapy and drug layers read the likelihood the reads produced (the note above the Mutations table now says so; their accuracy records were measured without reads), and the expression likelihood of 8 categories is calibrated on other cohorts.

**Found by the independent audit of v0.2.8 and fixed.** The audit reproduced every headline number (its own cross-fit, 30 more seeds, the shipped files rebuilt byte for byte, 16 findings recounted from the raw reads with samtools: 15 exact, 1 off by one read) and found no critical or high problem. Five medium findings were fixed: (1) the rule that hides a hotspot site only one donor carries counted RNA specimens, not donors (above);
(2) one change could count as two findings (above); (3) the ceiling of 49% was above the treatment gate (above); (4) the first draft's wording (12 higher, 8 lower and 1 equal AUROC, not 11, 8 and 2; the AUROC mean is over 39 categories; the *likely* count and the non-mutated count are not distinguishable from no change; ranges added); (5) no test protected the leak-freeness of the cross-fit: tests now check that a donor's own labels never reach its own ratios,
that a donor is never split over folds and that the cap on the share of carriers found holds in both fits, and breaking the code 14 ways shows each is caught. Also fixed: a ceiling that left a likelihood where it was still counted as a change, and the evidence collector says how many files it left out.

**Found by the second independent audit and fixed.** The audit (head 23df6fe) reproduced every number again (the shipped files rebuilt byte for byte, 31 substitution counts and 6 indel counts recounted with samtools) and found no critical or high problem. Fixed after it: the cross-validation scored each row without its site, so 24 rows counted one change seen twice as two (no printed figure moves; the 30-seed mean of the likely gain goes from +9.13 to +9.10); TP53's DNA-binding category said it searched in-frame changes and searches missense changes only; tests now cover the hiding rule as the fit applies it, the donor folds, the bootstrap and the seed loop of `scan_effect`, the direction of the AUROC, the message of the evidence collector, chromosome X in `same_event` and the ceiling against the treatment gate (of the audit's 53 extra changes to the code 26 passed the earlier tests, 2 (one of them cannot change any result) pass these); the text now says what counting donors did to the other categories, that the window of 3 bases and the cohort filter are choices and that the rows held at the cap were right more often than stated, and no longer claims an AlphaMissense result that the repository cannot show.

`desktop/test/reads-evidence.test.mjs` ties the numbers the report quotes to `deliverables/rna_reads_evidence.json` and to the shipped catalogue and ratios; `scripts/rna_reads/fit_rates.py` writes the record, including `ceiling_sensitivity`, `scan_effect` and the no-scan run (`reads_without_missense_scan`).


## 12. Public hotspot alleles, the FLT3 I836 deletion and the carrier gate (v0.2.9)

**What it adds.** The hotspot sites of section 9 were read off BeatAML's exome table, so the catalogue held only the alleles BeatAML's patients happen to carry: it lacked NRAS G12V and G13C, IDH2 R140G and TP53 C141Y, and alleles of five categories that the expression model has no row for
(PTPN11 E76K, the commonest, with 14 public patients, and E76A, E76G, A72P, A72D and D61V; KRAS Q61H; FLT3 N676K). Three changes, none of which changes how a finding is graded or shown (`scripts/rna_reads/README.md`):
(1) 12 substitutions that 2 or more patients of four public cohorts that did not use BeatAML (TARGET-AML in two releases, St. Jude paediatric AML 2024, WashU myeloid neoplasms 2016; cBioPortal's public calls) share and BeatAML's table lacks join the catalogue, 2 to 14 patients each
(PTPN11 E76K, E76A, E76G, A72P, A72D and D61V; KRAS Q61H; FLT3 N676K; NRAS G12V and G13C; IDH2 R140G; TP53 C141Y); only 4 of the 12 can change a likelihood (NRAS G12V and G13C, IDH2 R140G, TP53 C141Y): the other 8 are in the five categories that the expression model has no row for
(PTPN11 E76, D61 and A72, KRAS Q61, FLT3 N676), which have no ratios, so a finding there is counted and stored in the evidence file but no row of the report carries it (26 BeatAML specimens have one in those categories, 3 at the new alleles); TCGA-LAML is left out on purpose, because it is the one other cohort with RNA alignments and labels and must not choose the sites it is checked on.
(2) The FLT3 I836 in-frame deletion (CATG to C at chr13:28018497; 7 BeatAML donors, 9 public patients) is counted from the reads that carry a deletion of 3 bases at most 3 bases either side of the catalogued place, against the reads that span it, with the thresholds and the grade of the substitutions; hg38 alignments only.
(3) The measurement: the cross-validation needed 2 training carriers of a category in a fold to rate it there (NF1, with 5 carriers, and KRAS G13 were unrated in some folds), while the final fit and the app rate every category with 3 or more carriers; it now rates it in every fold, with the pooled ratios where its own are missing (SETBP1 stays unrated: 4 of its carriers are labelled and the reads cover the gene in 1 of them).
And a site that only one BeatAML donor carries is no longer hidden from that donor when 2 or more public patients carry the same allele, because the catalogue would hold it without that donor (12 of the 39 such sites; 27 stay hidden). The ratios the app uses are fitted the same way, so they move too: of the +7.3 and -3.8 that public support gives in the table below, the ratios account for +0.3 and +0.2 (ratios fitted with the sites visible, rows counted as before) and the rows counted as found for +7.0 and -4.0.
The shipped ratios of 39 of the 41 categories differ from v0.2.8's in some figure, and the negative-read ratio (what a covered site with no finding does to the odds, on the validated profile) falls by 1.4 to 6 times in nine hotspot categories: FLT3 TKD 0.182 to 0.0305 (31 carriers), KRAS G12 0.103 to 0.0302 (10), NRAS G13 0.0716 to 0.0302 (17), NRAS G12 0.0593 to 0.0305 (22),
IDH2 R172 0.0535 to 0.0372 (6), KIT D816 0.046 to 0.032 (8), SF3B1 K700 and U2AF1 Q157/R156 0.0494 to 0.0344 (7 each), KRAS G13 0.0716 to 0.0499 (3): a specimen with 30% from expression and no finding at KRAS G12 has 1.3% now, 4.2% before. In FLT3 TKD all 31 carriers show a finding, which puts the share found
at the cap of 97% (the lower 95% bound of 31 of 31 is about 89%), so 0.0305 is the optimistic end and a TKD allele that the catalogue does not hold is judged by it.

**What each step does** (BeatAML, 450 specimens, 962 real mutations, scan on, shipped grade; seed 0, in brackets the mean of 30 donor-fold seeds; `scripts/rna_reads/ablation_v029.py`):

| | real mutations rated *likely* | rated *unlikely* | non-mutated rows rated *likely* | log-loss |
|---|---|---|---|---|
| v0.2.8 as shipped | 751 (747.8) | 147 (142.8) | 93 (93.5) | 0.0611 |
| + the carrier gate | 753 (749.2) | 144 (140.7) | 93 (93.7) | 0.0606 |
| + public support of single-donor sites | 760 (756.4) | 139 (136.9) | 93 (93.7) | 0.0590 |
| + the 12 alleles and I836del (v0.2.9) | 767 (762.0) | 134 (131.9) | 93 (95.3) | 0.0579 |

Paired over the 30 seeds (mean; range): the carrier gate +1.3 (0 to +5) and -2.1 (-6 to 0), log-loss -0.0003 (lower in 24 seeds); public support +7.3 (+6 to +8) and -3.8 (-5 to -2), -0.0016 (lower in all 30); the new evidence +5.5 (+4 to +8) and -5.0 (-6 to -3), non-mutated rows rated *likely* +1.7 (0 to +3), -0.0010 (lower in all 30);
the three together +14.1 (+11 to +19), -10.8 (-15 to -7), +1.8 (0 to +3), -0.0030 (lower in all 30). A donor bootstrap (2,000 draws of whole donors, seed 0): the three together +16 (+8 to +24), -13 (-20 to -7), 0 (-4 to +4) and -0.0032 (-0.0049 to -0.0015); the new evidence alone +7 (+2 to +12), -5 (-10 to -1), 0 (-4 to +4) and -0.0011 (-0.0022 to 0).
The share of real mutations rated *likely* is 79.7% (76.7 to 82.5 over donors) and of the *likely* ratings that are real 89.2% (87.1 to 91.2); the 18 hotspot categories alone: *likely* 93% of the real mutations (89% before), *unlikely* 5% (8%), precision 93.5% (93%), 24 non-mutated rows rated *likely* (24).

**Only the third step adds evidence, and all of it is the deletion.** The first two make the cross-validation closer to what the app does and move the measured numbers by about +8.6 and -5.9 without changing one finding; they do change the ratios that weigh the findings (see above). The change in the evidence is the last row: about 5 more real mutations rated *likely*, 5 fewer rated *unlikely*, 1 or 2 more non-mutated rows rated *likely*.
It is mostly FLT3 TKD (seed 0, with the two other steps: 24 to 31 of 31 rated *likely*, 6 to 0 rated *unlikely*, 2 more non-mutated rows rated *likely*, which are rows the exome calls not mutated and whose reads show I836del in 33 reads (31%) and 43 reads (17%): possibly exome gaps, counted as false alarms here).
The new evidence turns 8 rows from no finding into a positive one: 5 real mutations (all I836del) and 3 rows the exome calls not mutated (2 I836del and 1 NRAS G12V of 9 reads at 13%). BeatAML cannot show what the 12 public alleles add: no BeatAML exome call carries them, so it shows their cost (1 extra finding) and not their benefit, which is for patients whose alleles BeatAML did not happen to carry.
TCGA-LAML, which did not choose the alleles, has the same status in every row of its 18 scored categories (PTPN11 D61 gains one finding and is not scored there) and the same counts as before (68 of 90 rated *likely*, 6 real mutations rated *unlikely*, 22 non-mutated rows rated *likely*): nothing is lost there and nothing is found.

**What it does not reach, and is not established.** 95% for a mutation needs recall and precision with a lower bound of 90% in a cohort that did not train it (section 6): 80% of the real mutations rated *likely* at 89% precision does not meet it, and 14% are still rated *unlikely* (the same largest shares as in section 11: ASXL1 13 of 34, FLT3-ITD 13 of 105, WT1 12 of 35, CBL and SMC1A 7 of 7 each).
(1) The gain of the alleles is not measured in any cohort that has RNA alignments and labels. (2) The public cohorts are mostly children and their calls are those the studies publish, not recalled; the minimum of 2 patients is a choice, not a fit. (3) The deletion is searched in hg38 alignments only, and it was chosen from BeatAML's exome table (7 donors) like every hotspot site that two or more donors carry, so its gain in BeatAML is in-sample for the choice of the site; the 9 public patients are the independent support.
(4) The 3 rows with a new finding that the exome calls not mutated are counted as false alarms; if some are real, the precision is higher than stated: of the 8 specimens with a clear deletion signal 3 are labelled not mutated and only 5 of the 7 donors that carry I836del in the exome table have a BAM, so the exome labels probably miss some carriers (the data do not say whether the labels miss them or are swapped).
(5) The 12 alleles add nothing that BeatAML can show and 8 of them cannot change a likelihood; what the cross-validation shows as new evidence is the deletion alone, 5 labelled carriers. The deletion's thresholds are the substitutions' (3 reads and 5%, strong from 10 reads and 15%), not calibrated for a deletion, and no aligner or cohort other than BeatAML's STAR run has been looked at (`scripts/rna_reads/README.md`).
(6) Two choices of the measurement move the result by about 4 real mutations each: the minimum of 2 public patients (at 3 the 30-seed mean of real mutations rated *likely* is 757.5 instead of 762.0, at 5 755.6, at 1 763.3) and the carrier gate, which counts the carriers of a category over all its rows as the app does (a strict gate of 3 carriers in the training rows of the fold gives 757.8 and leaves ETV6, KRAS G13, NF1 and SUZ12 unrated in some folds).
(7) The nine categories whose negative-read ratio fell rest on 3 to 31 carriers each; a less extreme floor for the categories with fewer than about 40 carriers was not tried.


## 13. Categories the expression model cannot rate: CBL and SMC1A rated by the reads alone (v0.2.10)

**What it adds.** The expression model gives no likelihood for three categories whose cross-validated AUROC is under 0.65: CBL (0.33), SMC1A (0.64) and FLT3 other TKD/JM (0.62). Until v0.2.9 the reads refined only a likelihood the model gave, so these three were *not rated*, although the missense scan of section 11 finds changes in CBL and SMC1A (7 real mutations each among 408 rows of the BeatAML cross-validation: CBL's 7 specimens from 5 donors, SMC1A's 7 specimens from 7 donors).
Since v0.2.10 a category the model cannot rate is rated by the reads alone when the final fit has ratios for it (3 or more patients carry it: CBL and SMC1A; FLT3 other TKD/JM has no read evidence counted and stays *not rated*): the likelihood starts from the share of the 566 BeatAML patients the caller was trained on who carry the mutation, counted in patients (10 of 566, 1.8%, for both; CBL's 13 carrier specimens are 10 patients) and the category's own ratios move it, fitted like the others and left out of the pooled shares,
so no other category's ratios moved (all 41 are identical to v0.2.9's). It is shown as at most 49%, under *likely* by a choice and not a fit, because a *likely* would rest on 7 real cases. The row's call stays *absent* and its confidence stays "abstain: weak", so the treatment, drug-response and survival sections go on ignoring it (tests run each of those layers on such a row);
the report says `calibration_scope: "reads_only"`, the Mutations table's accuracy column says "reads only" and the note above it names the genes (`scripts/rna_reads/README.md`).

**What it does** (BeatAML, 450 specimens, 962 real mutations; seed 0 with 2,000 donor-bootstrap draws, and 30 donor-fold seeds; `reads_alone_effect` in `deliverables/rna_reads_evidence.json`):

| | not rated (v0.2.9) | rated by the reads alone | difference, seed 0 (95% range over donors) | 30 seeds: mean (range) |
|---|---|---|---|---|
| real mutations rated *likely* | 767 | 767 | 0 (0 to 0) | 0 in all 30 |
| rated *likely* that are not mutated | 93 | 93 | 0 (0 to 0) | 0 in all 30 |
| real mutations rated *unlikely* | 134 (13.9%) | 126 (13.1%) | -8 (-14 to -3) | -9.3 (-12 to -8), lower in all 30 |
| log-loss | 0.0579 | 0.0560 | -0.0019 (-0.0032 to -0.0007) | -0.0019, lower in all 30 |

CBL (7 real mutations in 408 rows, from 5 patients) has an AUROC of 0.84 (0.44 to 0.99 over donor-bootstrap resamples; the expression model: 0.33). At seed 0, 7 rows are rated *possible* and 1 of them is real (the carrier with a truncating finding, at the 49% ceiling); the other 6 real mutations stay *unlikely*: 4 of them have a missense or in-frame finding and are rated 16%, just under the 20% line (those 4 specimens are from 2 patients: 3 specimens of one at Y371H, 1 of the other at R420Q), and 2 show no finding in the reads that cover the gene (0.3% and 0.5%). Seed 0 is at the low end: over the 30 seeds 2.3 of the 7 (1 to 5) are *possible*, beside 7.3 (6 to 9) rows that are not mutated, because the 4 missense carriers sit at 16% at seed 0, just under the line, and cross it in some seeds. SMC1A (7 real mutations in 408 rows, from 7 patients) has 0.98 (0.97 to 0.99); 15 rows are *possible* in every seed and all 7 real mutations are among them (7 of 7, lower 95% Wilson bound 65%), beside 8 rows that are not mutated.
So at seed 0 the two categories put 22 rows at *possible* and 8 of them are real mutations (36%): 8 of the 14 real mutations of the two move from *unlikely* to *possible* (7 of SMC1A's, 1 of CBL's), 9.3 on average (8 to 12) over the 30 seeds, with 14 rows that are not mutated rated *possible* beside them (15.3 on average over the 30 seeds). The gain is 8 to 12 of 962 real mutations, mostly SMC1A's, bought with more false leads than real ones; none can reach *likely*.
Without the ceiling, 863 rows would be rated *likely* instead of 860, 768 real and 95 not mutated against 767 and 93: the cap costs one real mutation and saves two false ones. The scan's effect in section 11 grows from -40 to -47 rated *unlikely* for the same reason: only with the scan do the reads rank these two categories (AUROC 0.24 and 0.26 without it). The figures of sections 9 and 11 are counted with CBL and SMC1A rated this way.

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

**What it does not reach, and is not established.** 95% for a mutation needs recall and precision with a lower bound of 90% in a cohort that did not train it (section 6): 80% of the real mutations rated *likely* at 89% precision does not meet it, and 13% are still rated *unlikely* (the largest shares remain ASXL1 13 of 34, FLT3-ITD 13 of 105, WT1 12 of 35 and CBL 6 of 7).
(1) 7 carrier specimens in each category (CBL's from 5 patients, SMC1A's from 7), in one cohort, one aligner and one read length: the AUROCs of 0.84 and 0.98 rest on 7 cases each, CBL's range includes chance, and the carrier rate the likelihood starts from is BeatAML's. (2) CBL's likelihoods rest on very few patients: its missense and in-frame findings among carriers are 4 specimens of 2 patients (3 specimens of one at Y371H, 1 of the other at R420Q), its truncating finding is 1 carrier (and 2 non-carriers), and "no finding" is 2 carriers. SMC1A's strong-truncating ratio (76) comes entirely from the pooled shares of the other categories, because none of its carriers is in that state, yet a truncating finding in SMC1A may print up to 49%. (3) The ceiling of 49% is a choice; what the row shows is *possible*, a lead for sequencing and not a finding, and nothing in the treatment, drug or survival sections uses it. (4) The start counts patients and the size of the gain depends on it (table above: -6.0 to -12.0 in the real mutations rated *unlikely*); the direction, a lower log-loss in every seed under every start, does not. (5) The labels are the exome calls: of CBL's non-carriers that show a finding in their own reads, one has a stop-gain at R206 in 33 reads (97%) and one a 3-base in-frame deletion in 42 of 64 reads (66%) (changes the exome table may have missed), four have missense changes on about half of their reads (49% to 58%), which may be germline, and one has the same Y371H change as a carrier patient, in 6 of 45 reads (13%); each counts as a false alarm here, so the false alarms of these two categories may be overstated. (6) The rating does not tell a hotspot from a private change: SMC1A's 7 carriers share 4 changes (R96H in 3 specimens, R790Q in 2 specimens, R1123W, Y973C) and its 7 false missense or in-frame findings are at 7 positions seen once each; every missense or in-frame change gets the same ratio, and 4 of those 7 findings fill 78% to 100% of the reads at their position, which is what a germline variant on the X chromosome looks like: the rating does not tell a germline change from a tumour mutation. (7) A finding raises the likelihood on any read profile; the lowering from "nothing found" is applied only on the profile it was measured on (hg38, STAR, 100-base paired reads), so the false-finding rate of another aligner or read length is untested for these rows. (8) TCGA-LAML (TopHat, hg19) is not scanned for missense changes, so there is no second cohort to repeat this on.


## 14. A fourth cohort: AMLCG, 246 adults (v0.2.11)

**Why.** Every number above comes from BeatAML, TCGA-LAML or TARGET-AML (and the models that learned from them). A cohort that no model of the app was trained, calibrated or given a cut-off on is the test of whether they carry over.
AMLCG (Bamopoulos et al. 2020, PMID 32358566, GEO GSE146173, public) is the RNA-seq of the diagnostic sample (bone marrow or blood mononuclear cells; its submitter does not say which) of 246 adults treated with intensive induction in the AMLCG-2008 trial (205) and, for 41 of them, chosen because the disease was resistant (AMLCG-1999): so it is not a sample of all AML.
Median age 58, 149 deaths, 17 mutation flags (genes, not variants), a cytogenetics class, ELN 2010 and 2017, overall survival. A different laboratory, library kit (stranded, 100-base pairs, 20 million pairs) and pipeline from the other three cohorts. The shipped mutation caller, fusion caller (version 3), healthy-vs-AML check and survival model score every patient as they are, one at a time: nothing is refitted, recalibrated or re-referenced,
and the probability counted is the one the report shows (the caller's calibrated probability after `desktop/engine/calibration.json`). Not used: the remission model and the secondary 3-cohort survival check, whose training sets include GSE106291, the earlier RNA-seq release of the same trials (210 plus 40 patients: 237 of the 246 here match one of them exactly on sex, age, survival days and vital status, where chance would give about 3).
`scripts/accuracy_audit/build_amlcg.py`, `score_amlcg.py`, `exp32_amlcg.py` and `exp33_amlcg_survival.py`; the quoted numbers are tied to the files by `desktop/test/validation.test.mjs`, and the two scripts that score the models were run twice and gave identical numbers.

**Mutations** (15 genes, 3,690 patient-by-gene rows, 480 real mutations; "no mutation" every time is right for 87.0%; a flag is scored by the highest likelihood among its model categories. The cohort also flags two hotspots inside those genes, U2AF1 S34F and SF3B1 K700E: they are shown per flag in `results/exp32_amlcg.json` and left out of the pooled counts, which would otherwise count the same mutations twice):

| Word | really mutated | holds |
|---|---|---|
| *likely* | 91% (48 of 53; 95% interval 80 to 96%) | 10% of the real mutations |
| *possible* | 52% (210 of 406; 47 to 57%) | 44% |
| *unlikely* | 7% (222 of 3,231; 6 to 8%) | 46% |

Pooled AUROC 0.856; per gene NPM1 0.993, SRSF2 0.989, ASXL1 0.916, RUNX1 0.916, TET2 0.879, FLT3-ITD 0.871, TP53 0.853, IDH1 0.852, IDH2 0.837, DNMT3A 0.801, U2AF1 0.787, FLT3 TKD 0.759. The ranking carries over; the words order the rows as they did elsewhere. Probability shown against share really mutated: 1.4% against 3.0%, 10.6% against 13.8%, 31.1% against 51.7%, 59.8% against 88.6%, 88.3% against 100% (9 rows).
The report is under-confident here and was over-confident in TCGA-LAML, so one global correction would be wrong in one of the two (section 5). None of the 12 genes with 11 or more carriers has a score range whose precision has a lower bound of 95%. This cohort cannot show one for most of them: a lower bound of 95% needs at least 73 flagged patients with no error, and only NPM1 (82) and DNMT3A (78) have that many carriers. 6 of the 15 genes have a curve fitted with TCGA-LAML (NPM1, FLT3-ITD, IDH1, SRSF2, TET2, ASXL1); AMLCG took no part in any curve.

**Fusion signatures** (shipped version 3, which never saw AMLCG; the labels are the cohort's cytogenetics classes; 238 patients with a karyotype, no APL because the trials excluded it):

| Signature | found | false alarms | AUROC |
|---|---|---|---|
| inv(16) | 7 of 7 | 1 in 231 (7 of 8 flagged were right) | 0.998 |
| t(8;21) | 7 of 7 | 0 in 231 | 1.000 |
| KMT2A | 12 of 13 (13 of 13 with version 4) | 1 in 225 | 0.999 |
| Complex karyotype / -7 (233 patients) | 14 of 37 at 20% (where the report first rates it), 23 of the 37 rated *unlikely* | 2 in 196 (first reported as 0 found, a counting error, section 16) | 0.903 |

The three signatures that carry a mutation-like marker behave as in the other cohorts, on 7, 7 and 13 cases (the lower bound of 7 of 7 is 65%). The complex-karyotype signature ranks them well (AUROC 0.903) but misses most of them; the report never rates it above *possible*.
**Healthy-vs-AML check, AML side:** 243 of 246 not excluded, 2 indeterminate, 1 called healthy (99%, 96.5 to 99.6%).

**Survival** (the shipped BeatAML-trained model; C-index with 95% intervals from 1,000 resamples of patients; 246 patients, 149 deaths):

| Arm | C-index |
|---|---|
| expression and mutations only (*molecular*) | 0.635 (0.590 to 0.679) |
| the arm the app uses when age and ELN are given | 0.662 (0.614 to 0.707) |
| age and ELN 2017 alone | 0.660 (0.615 to 0.705) |
| age alone | 0.624 (0.573 to 0.671) |
| ELN 2017 alone | 0.613 (0.570 to 0.659) |

The model adds +0.003 (-0.019 to +0.025) to age and ELN alone, and the molecular arm alone is 0.024 below it (-0.063 to +0.016): no measurable gain. In TCGA-LAML, scored the same way (one patient at a time against the BeatAML reference), it added +0.030 (-0.001 to +0.060) and its C-index was 0.73; neither interval excludes zero, and the C-index is lower in AMLCG (0.66 against 0.73). AUROC of dying by 2 years 0.730 against 0.715 for age and ELN. The stated survival is on the cautious side in this intensively treated cohort: the group the app calls low risk is stated at 64% alive at 2 years and was 77% (66 patients), the middle group 42% and 48% (113), the high group 19% and 24% (67).
The 41 AMLCG-1999 patients are in the set because their disease was resistant. Without them (205 patients, 114 deaths) the C-index is 0.64 for the arm the app uses, 0.64 for age and ELN, 0.61 for *molecular*, 0.60 for age alone and 0.61 for ELN alone (`results/exp33_amlcg_survival.txt`).
Survival, remission and drug response have no right answer per patient to be 95% of (section 2); this says the ordering is modest and the stated probabilities are not sharper than a table of age and ELN.

**What it changed.** No model. The report quotes AMLCG as a third column of the table of words, a third line under each fusion signature, beside TCGA-LAML in the survival line, and in the healthy-vs-AML card (`deliverables/validation_amlcg.json`, read by the engine).
**What it does not reach.** The rule of section 6 asks for 100 real cases and 100 without: no gene or signature has 100 real cases in AMLCG (NPM1, the most frequent, has 82). One cohort of one trial group, treated alike, with 17% resistant disease, flags for genes and not variants, cytogenetic classes for fusions (a cohort-level label, not an assay of the fusion). The comparison of what each word was worth is the strongest new piece of evidence: *likely* is right 91% of the time here (80% at the lower bound) and holds 10% of the real mutations. Not 95%.

## 15. Healthy bone marrow in RNA-seq: the check does not clear it, and why (v0.2.11)

**Why.** The healthy side of the healthy-vs-AML check rested on 20 healthy marrows on a microarray (GSE114868, whose settings were chosen while looking at them) and 355 remission marrows of children (section 5). Two public RNA-seq cohorts add 83 healthy bone marrows, scored as they are by the shipped check (control below p 0.35, called AML from 0.65; protein-coding genes by Ensembl ID or symbol, `build_healthy.py` and `score_healthy.py`):
GSE249547 (64 healthy marrow aspirates, 226 CMML) and GSE264117 (19 healthy donors, bone marrow mononuclear cells, 460 MDS). GSE327386 adds 38 AML marrows at diagnosis and 45 at relapse (pairs from the same patients; its blood samples are left out) and 8 "normal bone marrow controls", which its series summary says derive from CD34+ normal bone marrow cells: sorted progenitors, not whole marrow, so they are read on their own and never counted as healthy marrow. AMLCG's 246 AML samples (bone marrow or blood) are the fourth AML cohort.
**A correction made before release.** The first draft of this section counted those 8 CD34+ samples as healthy marrow (91 in all). Their series summary says what they are and their profile agrees (stem-cell and blast signatures high, mature neutrophil low): they are now kept apart and every figure here is for 83 whole healthy marrows. The headline did not change.

| Cohort and label | n | called healthy | indeterminate | AML not excluded |
|---|---|---|---|---|
| GSE249547 healthy | 64 | 0 | 2 | 62 |
| GSE264117 healthy | 19 | 0 | 3 | 16 |
| **all healthy marrow** | **83** | **0** | **5** | **78** |
| GSE327386 CD34+ normal cells (not whole marrow) | 8 | 0 | 0 | 8 |
| AMLCG AML | 246 | 1 | 2 | 243 |
| GSE327386 AML, diagnosis | 38 | 0 | 0 | 38 |
| GSE327386 AML, relapse | 45 | 1 | 0 | 44 |
| **all AML samples** | **329** | **2** | **2** | **325** (98.8%) |
| GSE249547 CMML | 226 | 0 | 1 | 225 |
| GSE264117 MDS | 460 | 62 | 49 | 349 |

On RNA-seq marrow the check never said "healthy" for a healthy marrow (0 of 83; the median stated probability of AML was 0.88 and 0.77 in the two cohorts), so "AML not excluded" there means only that no healthy pattern was found, not that the marrow is leukaemic: the 55% of 20 healthy marrows of the microarray test does not carry over. The AML samples get the same answer (325 of 329), but so do 78 of the 83 healthy marrows, 225 of the 226 CMML marrows and all 8 CD34+ normal cell samples: on RNA-seq the check does not separate AML from non-AML. The report's healthy-vs-AML card says so, with these counts (`data-gate-rnaseq`).

**It is not a scoring slip** (`exp37_gate_features.py`, `results/exp37_gate_features.txt`). The count matrices hold 98.0%, 94.3% and 91.9% of the check's 14,237 genes (AMLCG: all of them are in the table, 14,140 of 14,237 with a count in at least one sample); the only signature genes missing are 4 of the 17 LSC17 genes, which the check's own gene list does not hold (the same in every cohort), and 1 or 2 of the 10 T/NK genes. On the check's own signatures the healthy marrows look like its healthy training samples (medians of the within-sample rank-probit): mature neutrophil 1.28 and 1.68 against 1.27 in the 19 BeatAML healthy samples and 0.09 to 0.73 in the five AML sets; primitive blast -0.21 and -0.47 against -0.05, and -0.05 to 0.54 in AML; blast-minus-neutrophil contrast -1.38 and -2.17 against -1.29, and -0.31 to 0.47 in AML.
**What it leans on.** The check is a logistic regression on 18 features. Its largest single weight is on the B-cell signature (-1.13 per standard deviation); the T/NK signature (-0.54) also counts toward healthy, behind the erythroid (-0.77), secondary-granule (-0.64) and proliferation (-0.56) features. The 19 healthy BeatAML samples it learned from score higher on B cells and on T/NK than the healthy marrows here. As counts, which is how an upload arrives: B 0.54 and T/NK 0.94 against B -0.39 and -0.11, T/NK 0.02 and 0.33 (GSE249547, GSE264117). After dividing counts by gene length: B 0.99 and T/NK 1.39 against -0.14 and 0.20, 0.38 and 0.69. (On the training file itself the 19 read B 0.90 and T/NK 1.59.) On the B-cell axis the healthy aspirates sit with AML (AMLCG -0.40 as counts, -0.17 by length). Why the two groups of healthy samples differ is not established: the donors of GSE264117 are also marrow mononuclear cells. What the two features decide was measured: giving every sample the BeatAML healthy median for just those two (the values as counts) would put 86% of GSE249547 and 100% of GSE264117 in the control zone, and 0% to 2.5% of the AML of BeatAML, TCGA-LAML, TARGET-AML and FIMM (19% of AMLCG).
**Part of it is units** (`exp38_gate_units.py`, `results/exp38_gate_units.txt`; fixed beforehand, nothing tuned). The check was trained on BeatAML's normalised expression file, whose values carry a gene-specific offset that fits a gene-length normalisation (FPKM or TPM); the cohorts here are raw counts and the engine does not convert an upload. Ranks inside a sample ignore a per-sample factor but not a per-gene one. With counts divided by gene length and the shipped check otherwise unchanged: the 18 feature means of the 690 BeatAML training samples are 0.10 standard deviations from the stored means on average (largest 0.27) instead of 0.38 (largest 0.98); 30% of GSE249547 and 84% of GSE264117 healthy marrows reach the control zone instead of 0%; and the AML side gives some back: AML in the control zone rises from 0 to 2.2% to 0 to 4.4% (AMLCG 0.4% to 4.1%, TARGET-AML 0.0% to 2.1%, GSE327386 relapse 2.2% to 4.4%), and AML called with confidence (p of 0.65 or more) falls from 99.7%, 99.5%, 98.2% and 98.8% to 97.9%, 94.8%, 93.9% and 78.9% in BeatAML (in sample), TARGET-AML, FIMM and AMLCG. The mismatch is real and moves the trade-off; it does not remove it. The two causes overlap: dividing by length also raises the B and T/NK scores (the B-cell median of GSE249547's healthy marrows goes from -0.39 to -0.14). It is not shipped: it changes every upload's answer, needs a dependable way to tell counts from TPM or FPKM, and the healthy side has two cohorts to test it on.

**Could it be repaired with the new data? Not in a way that is safe to ship** (`exp34`, `exp35`, `exp36` in `scripts/accuracy_audit/results/`; every healthy cohort was held out in turn, the cut-off was set on the training side only, and the 8 CD34+ cells were read, never trained on):

| Version | healthy marrow cleared in the held-out cohort | AML marrow wrongly cleared |
|---|---|---|
| the shipped recipe refitted on counts with the healthy marrows of the other cohort, cut-offs 0.35 and 0.65 | 64% (64), 100% (19) | AMLCG 2% and 20%, TARGET-AML 2% and 6%, GSE327386 relapse 4% and 16% |
| BeatAML only for the AML side, cut-off clearing 3% of training AML | 97% (64) and 100% (19) | AMLCG 12% and 20%, GSE327386 relapse 13% and 16% |
| four AML cohorts, cut-off clearing 3% of training AML | 56% (64), 100% (19) | AMLCG 4.5% and 14.2%, GSE327386 relapse 4.4% and 6.7%, diagnosis 2.6% and 0% |
| the same with TARGET-AML's 355 remission marrows counted as not AML | 14% (64), 16% (19) | 0 to 2.6% |
| whole transcriptome, 300 to 14,237 genes, two strengths of penalty | 0% in every cell | 0 to 11% |

The cut-off that clears healthy marrow in one cohort is not the one that does in another (p < 0.423 for one held-out cohort and p < 0.141 for the other in the four-cohort version), the whole-transcriptome versions learned the cohort and not the disease (an AUROC of 0.001 against AMLCG in one cell), and every version that clears more than half of a held-out cohort also clears 2% to 20% of AMLCG. The 8 CD34+ cells look like blasts to every version (0% to 25% cleared). Nothing is shipped; the report keeps *AML not excluded* and states the figures above.
The refits of exp34 to exp36 are on raw counts for every cohort, so they do not share the shipped check's unit mismatch; they are not the shipped check, which clears none of the same marrows (exp34 version A shows the difference: 30% and 84% for the plain refit).
**What would settle it:** 100 or more healthy marrows per sequencing protocol, to fit and to test on separate cohorts, and a decision on units (convert counts to the check's training unit, or train it on the unit uploads actually come in).

## 16. Fusion caller version 4, and three corrections (v0.2.12)

**What changed.** Leucegene (691 AML specimens, GEO GSE232130) now also trains the t(8;21) and KMT2A signatures. APL, inv(16) and complex karyotype are bit-identical to version 3. As before, every figure for TCGA-LAML, TARGET-AML
and Leucegene comes from copies built without that cohort, and the children are counted once each (correction 1 below).

| Cohort | t(8;21), version 3 to 4: found; false alarms | KMT2A, version 3 to 4: found; false alarms |
|---|---|---|
| TARGET-AML children | 196 to 201 of 211; 8 to 10 of 1,271 | 248 to 275 of 313; 36 to 44 of 1,169 |
| TCGA-LAML adults | 7 of 7; none, unchanged | 7 to 8 of 9; 2, unchanged |
| AMLCG adults (shipped signature) | 7 of 7; none, unchanged | 12 to 13 of 13; 1, unchanged |
| FIMM (never trained on) | 2 of 3 patients; none, unchanged | 3 of 3; 5 to 6 (AUROC 1.000 to 0.997, Brier 0.031 to 0.040) |

**How it was decided, and why t(8;21) is not counted as met.** The version 4 recipe was written down before it was measured (`exp45`), with the cut-off that would decide: the one set on the training rows. At it, t(8;21) found 206 of the
children's 211 with 16 false alarms, and the lower bound of precision was 88.6%: it failed. At the app's own 50%, fixed long before TARGET-AML was looked at, it found 201 with 10 (lower bounds of recall and precision 91.5%). A follow-up written
with the first results known (`exp46`) made 50% deciding and added blood-only children (34 of 34, 1 false alarm), where version 3 also did well (33 of 34, 2). An independent review on 2026-12-22 found that this is not enough: the margin is two
children (passing needs at least 199 found and at most 12 false alarms); without the added gene RUNX1T1 it finds 198 and fails; TARGET-AML was used in developing this signature (pooled training was chosen for its gain there); and no cohort tests
the shipped model: the only one with 100 cases or more, TARGET-AML, is scored by a copy built without it (and that copy passes only with Leucegene in its training), and Leucegene's 20 of 20 comes from a copy without Leucegene. Confirming it needs the model and cut-off frozen and scored once on new patients with 100 or more t(8;21) cases.

**Left out: the complex karyotype with Leucegene.** It found 65 of the children's 119 instead of 34, but raised 71 false alarms instead of 34 among the 1,365 without it, and its plain accuracy fell to 91.6%, under the 92.0% of answering
"no" every time. It was left out after those results were seen (a choice made on them).

**Corrections** (they hold for any version):
1. **Ten children were counted twice.** TARGET-AML lists them as a TARGET-20 case and again as a TARGET-21 (induction-failure) case, with the same age and karyotype. Every children's figure in sections 1 to 4 now counts each child
   once (1,536 labelled marrows, not 1,546). The largest change: WT1 rated *likely* in children was right 11 of 26 times, not 14 of 29. Sections 5 to 12 record experiments run before this and count those children twice.
2. **AMLCG's complex-karyotype "0 of 37" counted the app's call flag,** which is never set for a signature with a word ceiling. At 20%, where the report first rates it, version 3 finds 14 of 37 with 2 false alarms.
3. The report's hover said every fusion record came from a copy of the signature built without the cohort; AMLCG was scored by the shipped signatures themselves (wording corrected).

**APL on another laboratory's patients** (`exp50`, rules written before any of them was scored). GSE172057: 323 APL, bone-marrow mononuclear cells, TPM values. At the app's 45% the signature found 290 (89.8%, 95% interval 86.0 to 92.6; 306 at 20%
and 288 at 50%, for information), so the recall half of the rule is not met; the set has no patient without APL, so it says nothing of precision. False alarms on patients without APL that never trained it: 0 of 130 FIMM patients (163 specimens), 0 of 246 AMLCG patients, 0 of 658
Leucegene specimens (29 of its 30 APL specimens found) and 1 of 1,535 TARGET-AML children (counted by study design, added after the first run). The series is blast-enriched marrow (over 80% blasts, by its protocol) of adults aged 18 to 65,
so recall on other samples is untested. The missed patients carried more signal of T cells, B cells and red cells (looked at after scoring); why they were missed is not known.

**A limit, not fixed yet.** The signatures learned from read counts. With TPM values simulated from the held-out children's counts (`exp52`), KMT2A finds 266 instead of 275 of 313 (41 false alarms instead of 44); the other signatures change by one case at most. An uploaded TPM table is not converted.

## 17. St. Jude: a test that was run and is not counted (after v0.2.12)

**What was done.** The shipped fusion signatures were scored on the 596 patients of St. Jude's pediatric AML collection (Umeda et al., Nature Genetics 2024; cBioPortal `aml_stjude_2024`) whose source is not TARGET, by rules
committed before the expression file was downloaded (`scripts/accuracy_audit/exp53_stjude_fusions.py`). The figures are in `results/exp53_stjude_fusions.json`; **none of them is quoted here or in the report.**

**Why not.** An independent audit found that the file is not the counts-per-million its name says. The paper's Methods: counts were transformed to log2 CPM with voom, then corrected with ComBat for library strand and for
a batch effect "between the TARGET and the rest of cohorts". So every test patient's values were adjusted together with TARGET-AML's children, whom the signatures trained on. An upload gets no such adjustment, and how much it
changes the results was not measured. The uncorrected reads need an access application (EGA, St. Jude Cloud).

**Also weak, for whoever repeats it.** The duplicate screen as written would have caught only 67 of the 187 TARGET children that are in the collection (ages are given to 0.1 year and it allowed 0.02; allowing 0.05
catches 166). Its expression bar of 0.98 could not work on values processed this way: of 124 children in both collections (matched by their clinical records) none reaches it (highest 0.958). St. Jude's mutation calls are part of the app's public-allele list (section 12), so this collection is not a clean test of
reading mutations either. **The lesson for the next cohort:** read how its values were made, and check them for negative numbers or other signs of correction, before writing the rules.

## 18. A new cohort that trained nothing: 361 patients in Shanghai (after v0.2.12)

**Why.** Apart from the APL-only series, the cohorts with many cases had trained a signature or were used to develop it, the others were small, and St. Jude did not count (section 17). Cheng et al. (Blood 2025, doi 10.1182/blood.2024027692) deposited
the expression of 361 newly diagnosed AML patients of Ruijin Hospital as TPM (Zenodo 14160480, CC BY 4.0), with each patient's gene fusion and karyotype classes. The rules were committed before the file was downloaded
(`exp55_ruijin_fusions.py`), including a check of its form (no negative value, exact zeros, every patient's column adding to a million), which it passed.

**How.** The shipped version 4 caller, through the app's reader, each patient's TPM column as an upload, at the app's cut-offs. The APL counts leave out 6 patients whose clinical records match the GSE172057 series
(section 16 uses that series); their expression matched one of its samples at 0.95 to 0.97 (Spearman), above any other patient's (at most 0.92). The 0.98
correlation screen written beforehand would not have caught them: the clinical records did.

| Signature | found | recall (95% interval) | false alarms | precision (95%) | accuracy, and always "no" | AUROC |
|---|---|---|---|---|---|---|
| APL | 50 of 51 | 98.0% (89.7 to 99.7) | 0 of 304 | 100% (92.9 to 100) | 99.7% and 85.6% | 0.981 |
| inv(16) | 33 of 33 | 100% (89.6 to 100) | 0 of 328 | 100% (89.6 to 100) | 100% and 90.9% | 1.000 |
| t(8;21) | 25 of 25 | 100% (86.7 to 100) | 0 of 336 | 100% (86.7 to 100) | 100% and 93.1% | 1.000 |
| KMT2A | 14 of 16 | 87.5% (64.0 to 96.5) | 1 of 345 | 93.3% (70.2 to 98.8) | 99.2% and 95.6% | 0.996 |
| Complex karyotype / -7 | 20 of 38 | 52.6% (37.3 to 67.5) | 44 of 317 | 31.2% (21.2 to 43.4) | 82.5% and 89.3% | 0.759 |

**What it shows.** Here APL, inv(16) and t(8;21) have found and flags right both 90% or more; none can be decided by the rule of section 6, with fewer than 100 cases each.
APL's much larger series (section 16) found 290 of 323 (89.8%), so 98% here is not APL's catch rate in general: the one patient missed here (APL morphology, 98% blasts) scored 0.001, and a low score does not rule APL out. KMT2A missed one
KMT2A::MYH11 and one KMT2A::AFDN patient. The complex-karyotype signature is less often right than answering "no" for every patient, and under a third of its flags are right.
The APL candidate of exp54 (Leucegene added to its training; on branch `exp/apl-leucegene`, not adopted) found the same 50 of 51 with no false alarm: no difference here, where only one patient was left to gain.

**Limits.** One hospital, newly diagnosed patients only, and blast-rich marrows (median 74% blasts; 5 of 361 under 20%), so this says little about samples with few blasts. The signatures learned from read counts and this was TPM (section 16); fusions and
karyotype classes as the paper reports them. The file also carries gene symbols: scored with them instead of its Ensembl IDs (they match fewer of the caller's genes), complex karyotype flags 58 patients instead of 65 (37 false alarms instead of 44); the other four
signatures' calls are unchanged. An independent audit of this run reproduced every count, with its own reader and through the desktop engine.

**What would decide t(8;21), inv(16) and APL.** A Chinese study of 1,474 patients (PNAS 2024, doi 10.1073/pnas.2319366121: 106 t(8;21), 112 inv(16), 123 APL) publishes its labels; the reads are controlled-access
(GSA-Human HRA002693 and HRA006117) and I found no open expression matrix. An access request is the step that would settle them.
