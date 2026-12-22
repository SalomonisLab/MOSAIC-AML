# Accuracy audit

Reproduces every number in [`deliverables/ACCURACY_PLAN.md`](../../deliverables/ACCURACY_PLAN.md) and
[`deliverables/accuracy_evidence.json`](../../deliverables/accuracy_evidence.json) from raw data and the shipped models.

## What you need

| | |
|---|---|
| Python | the one the shipped models were pickled with: scikit-learn 1.9.1, plus numpy, pandas, scipy, joblib, openpyxl, matplotlib |
| BeatAML 2.0 | `data/external/beataml/` as for the rest of the repo (or set `MOSAIC_BEATAML_DIR`) |
| TARGET-AML | nothing to prepare: `./run_all.sh` downloads about 1,900 open-access files (8 GB) from the GDC and keeps only a 57 KB vector per file (cache in `target_aml/` next to the repo, or `MOSAIC_TARGET_DIR`); the fusion caller is trained on it |
| FIMM, GSE114868 | a folder `mosaic-external-data/` next to the repo (or set `MOSAIC_EXTERNAL_DIR`) with `fimm_aml/` (the FIMM AML tumour-board files, Malani et al. 2022) and `healthy_bulk/` (GSE114868 series matrix and the GPL17586 table), as `pipeline/train_bulk_fusion_and_gate.py` expects; `build_ext.py` also downloads the UCSC Xena copy of TARGET-AML's counts (320 MB) |
| Leucegene | nothing to prepare: `build_leucegene.py` downloads the per-specimen counts of GEO GSE232130 and two publications' label supplements (about 0.4 GB) into `leucegene_gse232130/` next to the repo, or `MOSAIC_LEUCEGENE_DIR` |
| AMLCG | nothing to prepare: `build_amlcg.py` downloads the two public GEO files (`GSE146173_GEO_raw_gene_counts.txt.gz` and the series matrix; Bamopoulos et al. 2020, PMID 32358566) into `amlcg_gse146173/` next to the repo, or `MOSAIC_AMLCG_DIR`; the SHA-256 of the files used are in `inputs.sha256` |
| healthy bone marrow | nothing to prepare: `build_healthy.py` downloads the count files of GSE249547, GSE264117 and GSE327386 (about 63 MB) into `healthy_marrow_geo/` next to the repo, or `MOSAIC_HEALTHY_DIR`; SHA-256 in `inputs.sha256` |
| TCGA-LAML | a folder `tcga_laml/` next to the repo (or set `MOSAIC_TCGA_DIR`), public downloads: `star/*.tsv` and `manifest_star.json` (GDC open-access *RNA-Seq STAR - Counts*, 151 primary-tumour files), and `clinical/` with the cBioPortal `laml_tcga_pub` patient, sample and mutation JSON plus `nationwidechildrens.org_clinical_patient_laml.txt` |

## Run

```
./run_all.sh            # about an hour on 16 cores, most of it TARGET-AML: rebuilds the fusion caller (version 4), deliverables/accuracy_evidence.json, desktop/src/lib/validation.js and the figures
./run_experiments.sh    # the experiments behind the plan; printed outputs go to results/
./run_round2.sh         # round 2 (needs ./run_all.sh first): more cohorts, bigger panels, a retrained healthy check, what limits the signatures; about 20 minutes
```

Every script reads and writes the intermediate arrays in one folder: `data/` beside the scripts, or the folder `MOSAIC_AUDIT_DATA` names.

`run_all.sh` prints its own checks as it goes: the carrier counts it rebuilds next to the shipped ones, and the cross-validation AUROCs
next to the shipped ones (mean 0.8230 on both, largest difference 0.0005). Look at them before trusting what follows.

## Files

| file | what it does |
|---|---|
| `dump_model.py` | the shipped mutation model's gene list, thresholds and calibration, to `data/shipped_model.json` |
| `build_ba.py` | BeatAML training matrix and labels, in the shipped 14,237-gene space, AML samples only |
| `exp0_reproduce.py` | out-of-fold scores with the shipped recipe (donor-grouped 5-fold, rank-probit, L2 logistic, C = 0.02) |
| `build_tcga.py` | TCGA-LAML counts, mutation labels (cBioPortal, FLT3-ITD from long juxtamembrane insertions) and fusion labels (cytogenetics text) |
| `score_tcga_shipped.py`, `score_tcga_fusion_gate.py` | TCGA scored by the shipped mutation model, fusion signatures and healthy-vs-AML check |
| `build_target.py`, `score_target.py`, `exp18_target.py` | TARGET-AML (children, 1,546 primary marrows with clinical labels, 355 normal marrows): download, score with the shipped models, evaluate |
| `train_fusion_pooled.py` | the shipped fusion caller, version 4: trained on BeatAML (specimens that hold leukaemia), TCGA-LAML, TARGET-AML and, for t(8;21) and KMT2A, Leucegene; tested on FIMM with no refit; also scores TCGA-LAML, TARGET-AML and Leucegene with copies built without them (`data/fusion_v4_scores.npz`), which is what the evidence uses; checks the runtime reproduces its scores |
| `make_evidence.py` | counts how often each word was right, using the app's own calibration step (fusion signatures: the held-out scores above); writes the evidence record and the module the report reads |
| `make_figure.py` | the two figures in the plan |
| `build_ext.py`, `round2_lib.py`, `panel_v2_genes.txt` | round 2: every cohort as counts on the 17,912 shared genes (BeatAML counts file, TCGA-LAML and TARGET-AML STAR counts, FIMM CPM); the cohort loaders and the fusion caller's features for any gene panel; the version 2 caller's 4,013-gene panel, kept in a file so the round 2 experiments keep their meaning now that the shipped caller is version 3 |
| `exp20_fusion_loco.py` | fusion signatures trained on the other cohorts and tested on the one left out (four gene panels), beside the shipped BeatAML-only recipe |
| `exp21_markers_specimens.py` | one marker gene alone, per cohort; BeatAML cases the signatures miss that are remission or low-blast specimens |
| `exp22_gate_retrain.py` | the healthy-vs-AML check trained with TARGET-AML's remission marrow, tested on held-out patients and on cohorts it never saw |
| `exp23_label_hygiene.py` | mutation models trained and scored on BeatAML specimens that hold leukaemia only |
| `exp24_cnv_events.py` | chromosome-arm copy events from expression against TARGET-AML's cytogenetic columns |
| `exp25_input_units.py` | the same patients as counts, TPM, FPKM and counts per gene length, scored by the shipped models |
| `exp26_reader_agreement.py` | the 151 TCGA-LAML patients' MAFs through the app's sequencing reader and its "sequenced" tag, against the label rule; run with the tag rule before and after v0.2.5 |
| `exp28_karyotype_counter.py` | the ISCN reader behind the complex-karyotype label (`pipeline/karyotype_labels.py`, 20 tests in `pipeline/test_karyotype_labels.py`) against TARGET-AML's own curated abnormality counts for 1,951 children, old reader and new |
| `exp29_complex_config.py` | four settings of the complex head (C, class weights) in pooled out-of-fold scores and in the held-out copies |
| `exp30_fusion_record_checks.py` | balanced accuracy with patient-bootstrap intervals and the recall and precision lower bounds the plan's rule uses; version 2 against version 3 on the corrected labels (reads the cached version 2 scores, below); the stated likelihood by band |
| `exp31_fusion_oof_beataml.py` | the shipped fusion recipe (version 4) refitted in donor-grouped folds, so every one of the 671 BeatAML specimens gets a score from a model that never saw its donor -> `data/fusion_v4_beataml_oof.npz`; the baseline the RNA-read junction evidence is measured on top of (`scripts/rna_reads/fit_fusion_rates.py`) |
| `build_amlcg.py`, `score_amlcg.py`, `exp32_amlcg.py`, `exp33_amlcg_survival.py` | AMLCG (246 adults, section 14 of the plan): counts and labels from GEO; the shipped mutation caller, fusion caller and healthy-vs-AML check scored as they are (`exp32` counts the probability the report shows, after `desktop/engine/calibration.json`); the shipped survival model scored one patient at a time against the BeatAML reference (`exp33`, with the hashes of the two models it used). Run `exp32` and `exp33` twice and the numbers are identical |
| `build_healthy.py`, `score_healthy.py` | 83 healthy and 686 CMML or MDS bone marrows from three public RNA-seq cohorts, and the 83 AML marrows and 8 CD34+ normal cell samples (not whole marrow, so not counted as healthy) of one of them, scored by the shipped healthy-vs-AML check (section 15 of the plan); writes `results/score_healthy.json`, which `make_evidence.py` copies into `deliverables/validation_amlcg.json` |
| `exp37_gate_features.py`, `exp38_gate_units.py` | diagnostics of the shipped healthy-vs-AML check on those marrows, nothing fitted: whether it is a scoring slip (gene coverage, feature medians), which features it leans on, and what dividing counts by gene length (the check's training unit) changes; section 15 of the plan; `exp38` needs `MOSAIC_TCGA_DIR` for the gene lengths |
| `lib_gate.py`, `exp34_gate_healthy.py`, `exp35_gate_nested.py`, `exp36_gate_genome.py` | the attempts to retrain the healthy-vs-AML check with those marrows (the recipe unchanged, a cut-off set on the training side, whole-transcriptome versions), each healthy cohort held out in turn; nothing from them is shipped (section 15) |
| `build_leucegene.py`, `build_leucegene_ext.py`, `score_leucegene.py` | Leucegene (691 AML specimens of 656 patients, GEO GSE232130): counts and labels, the matrix on the shared genes, and the shipped models scored as they are |
| `exp39_leucegene.py`, `exp40` to `exp44` | the shipped models on Leucegene (rules written first), and whether a mutation's yes/no cut-off or a batch reference carries over to a new cohort (section 16 of the plan) |
| `build_target_pb.py`, `exp45_fusion_v4.py`, `exp46_blood_children.py`, `exp47_v4_changes.py`, `exp45_fusion_v4_lib.py` | version 4 of the fusion caller: the pre-registered test with Leucegene added, the pre-registered test on 282 children with blood-only TARGET RNA-seq, and the side-by-side with version 3 on every cohort (section 16) |
| `exp50_apl_gse172057.py` | the APL signature on 323 APL patients of another laboratory (GEO GSE172057), with its false alarms on patients without APL; rules written before scoring (section 16). Takes the series' TPM file as its argument. `make_evidence.py` quotes its count on the report's APL row and refuses it if the shipped APL signature is no longer the one it measured |
| `exp53_stjude_fusions.py` | the shipped fusion signatures on 596 St. Jude pediatric AML patients (cBioPortal `aml_stjude_2024`), rules committed before the expression file was downloaded. **Not counted:** that file holds log2 counts-per-million corrected with ComBat together with TARGET-AML, which the signatures trained on (section 17) |
| `exp55_ruijin_fusions.py` | the shipped fusion signatures on 361 AML patients of a Shanghai hospital none of them was built on (Cheng et al., *Blood* 2025: TPM from Zenodo 14160480, labels from the paper's Dataset S1; the APL counts leave out patients also in GSE172057, matched with the table of Cheng et al., *PNAS* 2022), rules committed before the expression file was downloaded (section 18). `make_evidence.py` quotes its counts under each fusion signature and refuses them if the shipped signatures are no longer the ones it measured |
| `exp52_v4_record_checks.py` | the balanced accuracy of the children with patient-bootstrap intervals (version 4), and the same held-out copies given the children's counts as TPM, with GENCODE v36 gene lengths (section 16); downloads the GENCODE annotation (about 40 MB) |
| `exp1`..`exp12` | the experiments in the plan (`run_experiments.sh` lists them in order); `models_acc.py` holds the model families, `lib_acc.py` the shared helpers |
| `results/` | what each experiment printed, kept so the plan's numbers can be checked without rerunning |

## What was run with which version

`exp1` to `exp17` printed their outputs against the version 2 fusion caller and before the labels were corrected: TCGA-LAML KMT2A (a 12q23 deletion and a t(10;11)(q26;q13) counted as positives; then three
patients that disagreed with TCGA's inferred genomic rearrangement, which `build_tcga.py` now follows) and the complex karyotype (the first reader double-counted the sex complement, lost the abnormalities of a sideline and read
der(7) as del(7); `pipeline/karyotype_labels.py` replaces it, section 8 of the plan). Only the KMT2A and complex rows of those can differ if they are run again. `exp4_fusion_tcga.py` and `exp15_fusion_tiers.py` read the cached scores of the
version 2 caller: their files in `results/` are version 2 outputs, and run against version 3 they would print in-sample numbers under that title. `exp18` to `exp30`, the evidence record and the figures were rebuilt for version 3 and the corrected
labels. Scoring TCGA-LAML or TARGET-AML with the shipped caller itself is in-sample for version 3: use `data/fusion_v3_scores.npz` (`lib_acc.fusion_heldout()`). Version 2's scores (`data/target_scores.npz`, `data/tcga_fusion_gate_scores.npz`) were written by
`score_target.py` and `score_tcga_fusion_gate.py` when `pipeline/` was at tag v0.2.4; `exp30` needs them (to make them again, run those two scripts against the pipeline folder as it is at that tag).
Version 4 (section 16) adds Leucegene to the t(8;21) and KMT2A signatures: its held-out scores are `data/fusion_v4_scores.npz`; `exp29` and `exp30` print version 3 numbers (`exp30` reads `data/fusion_v3_scores.npz`, made by the version 3 trainer at tag v0.2.11).

## When a model changes

`desktop/test/validation.test.mjs` compares the hashes of `pipeline/bulk_mutation_predictor.pkl`, `pipeline/bulk_fusion_caller.pkl` and
`desktop/engine/calibration.json` with the ones the evidence was measured on, and fails if they differ; it does the same for `pipeline/bulk_control_gate.pkl` and `pipeline/survival_model.pkl`, which the AMLCG and healthy-marrow numbers (`deliverables/validation_amlcg.json`) were measured on. Run `./run_all.sh`, read the new
`deliverables/accuracy_evidence.json`, check the words in the report still say no more than the numbers do, and commit the regenerated files.

## Limits to keep in mind

* TCGA-LAML has 151 patients. A signature that finds 10 of 10 has a 95% interval of 72% to 100%; the figures draw it. TARGET-AML (children and young adults, 1,536 patients, each counted once, 7% of them 18 to 30) is the larger test, but it is a different age group and its RNA-seq protocol may differ. BeatAML's 671 rows are specimens from 613 donors.
* Every figure is printed beside the share of real cases it finds and beside what answering the same every time would score; read the two together.
* BeatAML labels belong to the patient's diagnosis, but the RNA belongs to the specimen: a remission specimen carries the label and not the leukaemia. Round 2 reports both all specimens and "eligible" ones (not remission, bone-marrow blasts not known to be under 20%; clinical metadata only, no model output).
* TCGA labels are the cohort's own calls: mutations from older exome calling, fusions from cytogenetics text. Some "false alarms" may be
  real events the labels missed; the numbers are what the labels say.
* AMLCG's 246 samples are bone marrow or blood (its submitter does not say which), its mutation labels are gene flags and not variants, its fusion labels are cytogenetic classes, 41 of its patients were chosen for resistant disease, and it holds no APL. The remission model and the secondary survival check are not tested on it (GSE106291, which trained them, is an earlier release of the same trials).
* Eight mutations (FLT3-ITD, NPM1, IDH1, SRSF2, TET2, ASXL1, STAG2, BCOR) have a likelihood calibrated on TCGA-LAML and a second cohort, so
  TCGA-LAML is not an independent test for them; the evidence keeps them apart.
