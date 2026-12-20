# MOSAIC-AML accuracy: where 95% holds, where it cannot, and how to get further

Measured 2026-12-20 and 21 on the models shipped in v0.2.2 to v0.2.4 (`pipeline/bulk_mutation_predictor.pkl`, `pipeline/bulk_fusion_caller.pkl`; no model has changed since v0.2.1).
Every number here can be rebuilt from raw data (`scripts/accuracy_audit/README.md`); the full record is `deliverables/accuracy_evidence.json`.
Three tests, none of them on patients a shipped model was built on:

| Test | Who | Size |
|---|---|---|
| **BeatAML 2.0 cross-validation** | adults; each patient scored by a model that never saw them | 671 patients |
| **TCGA-LAML** | adults, public | 151 patients (the 2-parameter calibration of 8 mutations used it; kept apart below) |
| **TARGET-AML** | children (median age 10), public, bone marrow | 1,546 patients with labels, plus 355 remission marrows |

## In short

1. **inv(16) reaches 95%, t(8;21) is close, and nothing else does.** On 1,493 labelled children the inv(16) signature found 157 of 168 real
   cases (93%) with 4 false alarms in 1,325 patients without it (precision 98%; balanced accuracy 96.6%); in 151 adults it found 10 of 10
   with none. t(8;21): 186 of 212 found (88%), precision 95%. An earlier version of this plan called three signatures "met" from 7 to 15 adult
   cases; that was too few to say, and the larger test is the one to read.
2. **APL is unproven:** 14 of 15 in adults, no cases in TARGET-AML (it excluded APL) or in the FIMM cohort. KMT2A finds 69% of cases (precision
   89%). Complex karyotype / -7 raises 425 false alarms in 1,171 children (precision 38%), so since v0.2.4 the report never rates it above *possible*
   and never lists it as called.
3. **Mutations cannot reach it from expression counts.** When the report says *likely*, the mutation was really there 74% of the time in
   cross-validation and 47% in TCGA-LAML. In children, *likely* was right for FLT3-ITD (47 of 47) and NPM1 (45 of 48) but caught only 19%
   and 33% of their carriers. Only 9 of the 47 rated mutations have an AUROC of 0.95 or more; the median is 0.84.
4. **The healthy-vs-AML check cannot tell remission marrow from AML:** it cleared none of 355 remission marrows in children (AUROC 0.85) and 11
   of 20 healthy marrows in the earlier test. It says "AML not ruled out", never "AML".
5. **Plain accuracy hides all of this.** Only 4% of (patient, mutation) rows in TCGA-LAML are mutated, so "no mutation" every time scores
   96.0%; the *likely* cut-off scores 96.3%. No model change reached 95% either: 22 model variants from 10 families (best +0.015 AUROC),
   stacking (worse), 121 extra labelled patients in training (+0.008), matching the cohorts' gene scales, other cut-offs.

6. **Round 2 (section 7): the signatures are at their ceiling, and some "misses" were never visible.** BeatAML labels the patient's diagnosis, but the RNA
   is the specimen's: 25 specimens were taken in remission and 60 hold under 20% blasts. Of the cases the signatures missed in BeatAML, 2 of 2 inv(16), 3 of 6
   t(8;21) and 2 of 4 APL are such specimens. On specimens that hold leukaemia, inv(16) is found 40 of 40 times with no false alarm (APL 17 of 19,
   t(8;21) 12 of 15, KMT2A 23 of 42). Training on adults and children together, bigger gene panels, adding RUNX1T1 (the t(8;21) marker, missing from the
   model's gene list) and chromosome-arm copy events changed nothing that matters for discrimination.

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
| accuracy if the report always said "no mutation" | 94.5% | 96.0% |
| accuracy at the *likely* cut-off (50%) | 96.1% | 96.3% |
| balanced accuracy at the *likely* cut-off | 69% | 62% |
| balanced accuracy at the *possible-or-better* cut-off (20%) | 77% | 75% |

## 2. Scoreboard

| Output | Measured | Where | 95%? | What limits it |
|---|---|---|---|---|
| inv(16) signature | recall 93% (89-96%), precision 98% (94-99%), balanced accuracy 96.6%; adults 10 of 10, no false alarm | TARGET-AML (1,493 labelled), TCGA-LAML | **met** by balanced accuracy; recall is 93% | 11 of 168 real cases missed |
| t(8;21) signature | recall 88% (83-91%), precision 95% (91-97%), balanced accuracy 93.5%; adults 7 of 7 | same | close | recall |
| APL signature | adults: found 14 of 15, 0 false alarms in 136 | TCGA-LAML only | unproven | no APL cases in TARGET-AML or FIMM |
| KMT2A rearrangement | recall 69% (64-74%), precision 89% (84-92%); adults 5 of 10 | same | no | half to two thirds of cases look normal in expression |
| Complex karyotype / -7 | recall 81%, precision 38% (425 false alarms); adults precision 44% | same | no | complexity is only partly visible in expression; never rated above *possible* since v0.2.4 |
| Healthy-vs-AML check | AML side: 1,543 of 1,546 children and 151 of 151 adults not excluded. Healthy side: 0 of 355 remission marrows cleared (AUROC 0.85); 11 of 20 healthy marrows cleared | TARGET-AML; GSE114868 (`bulk_fusion_and_gate_validation.json`) | AML side yes, healthy side no | 20 healthy marrows to learn from; remission marrow is not healthy marrow |
| Mutation rated *unlikely* | really not mutated 97.6% (CV), 98.1% (TCGA-LAML) | both | met, but see section 1 | rare positives |
| Mutation rated *likely* | really there 74% (CV), 47% (TCGA-LAML) | both | **no** | section 4 |
| Cell makeup, 9 lineages | dominant lineage right 86% (n = 192) | `coarse_deconv_validation.json`, not re-measured here | no | megakaryocytic r = 0.40 |
| Remission (intensive) | AUROC 0.71 across 3 cohorts (base rate 67%) | `clinical_response_validation.json`, not re-measured here | not meaningful | biology and treatment variation |
| Survival | C-index 0.73 (95% interval 0.68 to 0.78), 2-year AUC 0.80; age plus ELN risk alone 0.70 | TCGA-LAML, `VALIDATION_TCGA_LAML.md`, not re-measured here | not meaningful | same |
| Drug sensitivity | per-drug AUROC 0.81 on the sealed BeatAML hold-out | `NN_BAKEOFF_REPORT.md`, `PERFORMANCE_CIPHER_AND_COMPASS.md`, not re-measured here | not meaningful | assay reproducibility (measured ceiling about 0.73 in the first model generation) |

"Not meaningful" means a per-patient percentage of right answers is not the right measure. A survival C-index of 0.95 would mean ordering nearly
every patient's outcome correctly; here age plus ELN risk reaches 0.70 and the best model 0.73 on TCGA-LAML.

## 3. Fusion signatures

![fusion signatures in adults and children](figures/Acc1_fusion_signatures.png)

Each at its own cut-off. The third panel is the part a chart of the real cases alone would hide: the patients without the abnormality.

| Signature | Cohort | Real cases | Found | False alarms (of those without it) | Precision | Balanced accuracy |
|---|---|---|---|---|---|---|
| APL, PML::RARA | adults | 15 | 14 (93%, 70-99%) | 0 of 136 | 100% | 96.7% |
| | children | none: TARGET-AML excluded APL | | | | |
| inv(16), CBFB::MYH11 | adults | 10 | 10 (100%, 72-100%) | 0 of 141 | 100% | 100% |
| | children | 168 | 157 (93%, 89-96%) | 4 of 1,325 | 98% | 96.6% |
| t(8;21), RUNX1::RUNX1T1 | adults | 7 | 7 (100%, 65-100%) | 0 of 144 | 100% | 100% |
| | children | 212 | 186 (88%, 83-91%) | 10 of 1,281 | 95% | 93.5% |
| KMT2A rearranged | adults | 10 | 5 (50%, 24-76%) | 2 of 141 | 71% | 74.3% |
| | children | 315 | 217 (69%, 64-74%) | 27 of 1,178 | 89% | 83.3% |
| Complex karyotype / -7 | adults | 34 | 31 (91%, 77-97%) | 40 of 117 | 44% | 78.5% |
| | children | 324 | 263 (81%, 77-85%) | 425 of 1,171 | 38% | 72.4% |

In children, accuracy against "always no": inv(16) 99.0% vs 88.8%, t(8;21) 97.6% vs 85.8%, KMT2A 91.6% vs 78.9%, complex 67.5% vs 78.3%.

Things to know. The signatures were built on adult bone marrow and still work on children, which is encouraging; the children's age group, and a
RNA-seq protocol that may differ, could still shift the cut-offs. Labels are the cohorts' own clinical cytogenetics (TARGET's *MLL* and 11q23 columns for KMT2A,
the shipped karyotype parser for complex), so a "false alarm" can be an event the karyotype missed. The APL cut-off is set sensitive on purpose
(from 45%, for same-day FISH). In BeatAML's own cross-validation the signatures looked weaker than in the external cohorts, notably t(8;21) (AUROC 0.81,
average precision 0.70, 19 cases) and APL (0.90, 21 cases). Round 2 explains most of it: BeatAML labels the patient's diagnosis, and remission or low-blast
specimens carry the label without the leukaemia (section 7).

## 4. Mutations

![what the words were worth](figures/Acc2_mutation_words.png)

**What each word was worth** (47 rated mutations; the 8 calibrated on TCGA-LAML are listed separately because TCGA-LAML is not a fair test of them):

| Rated | 39 mutations, BeatAML cross-validation | 39 mutations, TCGA-LAML | 8 calibrated on TCGA-LAML, cross-validation | the same 8, TCGA-LAML (not independent) |
|---|---|---|---|---|
| *likely* (50% or more) | 74% (236 of 319) | 47% (33 of 70) | 85% (367 of 430) | 84% (37 of 44) |
| *possible* (20% to 50%) | 33% (175 of 525) | 19% (48 of 252) | 24% (149 of 626) | 45% (38 of 84) |
| *unlikely* (under 20%) | 2.4% (548 of 23,197) | 1.9% (105 of 5,567) | 3.2% (125 of 3,918) | 2.3% (25 of 1,080) |

Share of rows truly mutated, so for *unlikely* lower is better. The 8 are FLT3-ITD, NPM1, IDH1, SRSF2, TET2, ASXL1, STAG2 and BCOR.

**The strongest mutations** (by cross-validation AUROC; * = calibrated on TCGA-LAML). The report rates 47 mutations; the median AUROC is 0.84, 17
reach 0.90, 16 are under 0.80, and 3 are too weak to rate at all (FLT3 other, CBL, SMC1A).

| Mutation | Carriers (CV) | AUROC (CV) | Rated likely, really there (CV) | Carriers (TCGA) | AUROC (TCGA) | Rated likely, really there (TCGA) |
|---|---|---|---|---|---|---|
| U2AF1 S34 | 23 | 0.99 | 15 of 18 | 6 | 1.00 | 4 of 4 |
| SRSF2 * | 72 | 0.99 | 51 of 55 | 0 | n/a | 0 of 1 |
| NPM1 * | 140 | 0.98 | 136 of 155 | 36 | 0.98 | 19 of 20 |
| KMT2A fusion | 43 | 0.97 | 36 of 38 | 10 | 0.88 | 4 of 6 |
| CEBPA N-terminal | 32 | 0.96 | 18 of 23 | 6 | 0.85 | 2 of 3 |
| RUNX1 loss of function | 75 | 0.96 | 50 of 63 | 13 | 0.94 | 12 of 26 |
| IDH1 R132 * | 49 | 0.92 | 16 of 24 | 14 | 0.96 | 1 of 1 |

Where TCGA-LAML has no or few carriers, every *likely* row is a false alarm by construction (SRSF2: 0 carriers). RUNX1 is the largest source of
TCGA-LAML false alarms.

**In children (TARGET-AML),** for the genes its clinical testing reports (gene level; the variant is not given, so the closest model category is used):

| TARGET gene | Carriers | AUROC | Rated likely, really there | Carriers reaching likely | Rated unlikely, really mutated |
|---|---|---|---|---|---|
| FLT3-ITD | 252 of 1,525 | 0.91 | 47 of 47 | 19% | 134 of 1,394 (9.6%) |
| NPM1 | 138 of 1,515 | 0.97 | 45 of 48 | 33% | 6 of 1,242 (0.5%) |
| WT1 | 47 of 590 | 0.77 | 14 of 29 | 30% | 22 of 509 (4.3%) |
| CEBPA, any | 95 of 1,520 | 0.99 (highest of the three CEBPA scores) | | | |
| KIT exon 17 | 18 of 148 | 0.63 | none rated likely | 0% | |
| FLT3 point mutation (TKD) | 45 of 599 | 0.61 | 0 of 1 | 0% | |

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
| A third, larger cohort: 1,546 children (TARGET-AML), untouched by any training | inv(16) and t(8;21) hold up (precision 98%, 95%); KMT2A recall 69%; complex precision 38%; the healthy-vs-AML check cleared none of 355 remission marrows | the test that matters |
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
| Train the fusion signatures on adults and children together (BeatAML, TCGA-LAML, TARGET-AML, FIMM), each tested on the cohort left out (`exp20`) | AUROC unchanged (inv(16) 0.99, t(8;21) 0.995 in children). At the cut-off, in held-out children: t(8;21) recall 88% (shipped) to 95% at 95% precision, inv(16) 93.5% to 95.8% at 97%, KMT2A 69% to 70% at 88%; APL and complex no better | operating point, not discrimination |
| Bigger gene panels (4,000 or 8,000 top-variance genes) and RUNX1T1 added (`exp20`, `exp21`) | no AUROC gain for any signature (largest change 0.02); RUNX1T1 is missing from the model's 14,237-gene list, and alone it ranks t(8;21) at AUROC 0.99 in children and 1.00 in TCGA-LAML | no |
| Chromosome-arm copy events read from expression, against TARGET-AML's cytogenetic columns (`exp24`) | monosomy 7 AUROC 0.96 (29 cases, 2% of patients: 26% precision at the best cut); trisomy 8 0.81; del(5q) 0.83; del(7q) 0.64; trisomy 21 0.67 | too weak to replace the complex signature |
| Retrain the healthy-vs-AML check with TARGET-AML's remission marrow (`exp22`) | held-out children: remission marrow called control 89% (14% before), AML not excluded 95%, AUROC 0.97 (0.85 before); but AML not excluded in an adult microarray falls from 95% to 63-66%, and no unsorted adult healthy RNA-seq cohort exists here to check | not shipped; needs adult healthy marrow RNA-seq |
| Train and score the mutation models only on specimens that hold leukaemia (`exp23`; not remission, blasts not under 20%: 601 of 671) | mean AUROC over 47 mutations 0.831 (scored there, trained on all) to 0.839 (trained there); better for 20, worse for 27 | +0.008, within noise |

## 6. Plan

| # | Step | What it can reach | Evidence it works | Needs | Status |
|---|---|---|---|---|---|
| 1 | Say how sure, and how often right: words on the same bands everywhere, the table in section 4, each fusion signature's record in adults and children | no overclaiming | live-checked on the 8 demo patients (106 checks) | nothing | done |
| 2 | Take measured genotypes as input and let them override the expression guess (typed list, VCF, MAF, fusion table) | mutation and fusion accuracy equal to the assay's | exists; shown as "sequenced" | users supply them | exists |
| 3 | Read the variant from the RNA reads: NPM1 insertion, FLT3-ITD, IDH1/2, DNMT3A R882, SRSF2 P95, U2AF1 S34, SF3B1 K700, N/KRAS, TP53 hotspots | the only route to 95% for specific mutations from RNA data | **not measured here**: no read-level data on disk | BAM/FASTQ input; validate on BeatAML and TCGA reads | proposed |
| 4 | More cohorts: an APL cohort (none of the three has enough), adult cohorts with 50 or more cases of each signature, variant-level mutation labels; leave-cohort-out as the gate | a 95% claim for t(8;21) and APL; about +0.01 AUROC per 120 patients for mutations | section 5 | data access | TARGET-AML done; the rest proposed |
| 5 | Optional cohort mode for uploads of 30 or more patients: put the batch on its own gene scale, drop genes that differ most | balanced accuracy +6 points (0.755 to 0.82) in the oracle test | section 5 | batch size | proposed |
| 6 | Ridge recipe (+0.015 AUROC) at the next retrain, after checking what consumes mutation calls (the survival layer's mutation block) | small | section 5 | retrain and downstream regression | proposed |
| 7 | Healthy-marrow reference set for the healthy-vs-AML check, then a report line when it cannot tell | healthy side above today's 55% (20 healthy marrows) and 0% (355 remission marrows) | round 2 (`exp22`): trained with TARGET-AML's remission marrow, held-out children 89% called control; adult microarray AML not excluded falls to 63-66% | unsorted adult healthy marrow RNA-seq to test it on | tested, not shipped |
| 8 | KMT2A and complex-karyotype signatures: more positives for training and chromosome-arm copy features, checked on a cohort that trained nothing | KMT2A recall above 69%; complex precision above 38% | round 2 (`exp20`, `exp24`): training on the other cohorts, bigger panels and arm events gave no better discrimination | RNA reads (step 3) | tested, no gain |
| 9 | Survival, remission, drug: report intervals and decision value, not accuracy; improvements need treatment-aware data | see `OPTIMIZATION_ROADMAP.md` | existing | treatment-annotated cohorts | existing |
| 10 | A word ceiling from measured precision: a signature whose *likely* rows are right too rarely never reads *likely* | no overclaiming | complex karyotype: 44% in adults, 38% in children (section 3) | nothing | done for complex (v0.2.4); no mutation has enough held-out rows for a rule yet |
| 11 | Retrain the fusion signatures on the pooled cohorts at the next model release | t(8;21) recall in children 88% to about 95% at the same precision (a different cut-off, not better ranking) | round 2 (`exp20`), leave-one-cohort-out | a retrain, and evidence rebuilt from leave-one-cohort-out scores | proposed |

**The rule for claiming 95% from now on.** A signature or mutation may be called 95% accurate only when, in a cohort that did not train it with at
least 100 real cases and 100 patients without, the lower bound of the 95% interval is 90% or more for both recall and precision, and a second
independent cohort agrees (point estimates of 90% or more), with the cut-off fixed before looking at the cohort. Today no output passes.
inv(16) is the nearest: precision 94% and recall 89% at the lower bound in children, 10 of 10 and no false alarm in adults, and 40 of 40 on BeatAML specimens that hold leukaemia. t(8;21) is at 91% and 83%.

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
| KMT2A | 43 | 23 (53%) | 1 of 20 | 23 of 42 (55%) | 0 |

Two APL specimens with a classic t(15;17) karyotype, at diagnosis with 47% and 60% blasts, score about 0: an atypical APL or a sample problem; nothing in the clinical data says which.

**One marker gene alone** (AUROC for the labelled cases; the gene's rank within the sample; CBFB is *lower* in inv(16), shown as 1 minus its AUROC):

| Signature | Gene | BeatAML | TCGA-LAML | TARGET-AML | FIMM |
|---|---|---|---|---|---|
| t(8;21) | RUNX1T1 | 0.95 | 1.00 | 0.99 | 0.995 |
| inv(16) | MYH11 | 0.98 | 0.98 | 0.75 | 0.99 |
| inv(16) | CBFB (low) | 0.96 | 0.98 | 0.95 | 0.99 |
| KMT2A | HOXA9 | 0.73 | 0.79 | 0.82 | 0.82 |
| APL | CTSG | 0.75 | 0.90 | none | none |

RUNX1T1, the one gene that marks t(8;21), is missing from the model's 14,237-gene list. Adding it changed nothing (the other signature genes carry the same signal), and
one gene ranks t(8;21) as well as the whole 3,700-gene model: that is why more data and more genes cannot lift it. For KMT2A no single gene passes 0.82 and the model
reaches 0.97 in children; the remaining errors are cases whose expression looks like other AML.

**Trained on the other cohorts** (section 5): inv(16) and t(8;21) reach 95% recall and precision at their cut-off in held-out children (95.8% and 97.0%; 95.3% and
94.8%), against 93.5% and 98% (inv(16)) and 88% and 95% (t(8;21)) for the shipped models. The ranking does not change (AUROC 0.992 and 0.995 both ways), so the gain is where the
cut-off sits for a cohort with more cases, not a better model, and KMT2A gains nothing (recall in children 70%, shipped 69%). A model retrained this way would need
its evidence rebuilt from leave-one-cohort-out scores, because it would no longer be independent of any cohort here (step 11).

**What would move the numbers.** Reading the fusion from RNA reads (step 3) and unsorted adult healthy-marrow RNA-seq (step 7). Neither is on this machine.
