# AML multimodal — local working copy

A curated local copy of the Salomonis-lab AML multimodal atlas, pulled for building
and testing an agent / modeling framework on top of it.

## The three names

| name | what it is |
|---|---|
| **MOSAIC-AML** | the platform — *Multimodal Omics and State-Aware Inference of Cancer Drivers in Acute Myeloid Leukemia*. The atlas, the ingest path, the witness panel, the arbiter, the desktop app. |
| **CIPHER-AML** | the **mutation predictor** — *Cell-state Inference of Pathogenic Hits from Expression and Regulation*. Infers driver lesions from expression, cell state and regulon activity, without sequencing. |
| **COMPASS-AML** | the **drug predictor** — *Cell-state Oriented Modeling of Pharmacologic Assay Sensitivity*. Predicts ex-vivo inhibitor sensitivity from the BeatAML2 functional screen, resolved by cell state. |

CIPHER-AML and COMPASS-AML are deliberately **parallel** layers, not a chain: a mutation call enters the
drug layer as one piece of evidence among several, never as a look-up key for a therapy.


## Provenance
- **Data + scripts** copied from the cluster: `bmiclusterp-head:/data/salomonis-archive/LabFiles/Nicholas/AML-multimodal`
  (that folder is a *deposit* — outputs + deploy/eval scripts + reports, not the live engine).
- **Engine code** = `engine-code/altanalyze3/`, a fresh clone of
  https://github.com/SalomonisLab/altanalyze3 (current; UDON lives in `altanalyze3/components/udon/`).
- The deposit scripts have hardcoded macOS paths (`/Users/saljh8/Dropbox/Collaborations/Grimes/UDON/...`)
  — the original working tree is on Nathan's machine, not here.

## Layout
```
AML-multimodal/
├─ engine-code/altanalyze3/   UDON normalize+cluster engine (components/udon/, ~37 modules)
├─ data/                      curated multimodal pseudobulk matrices (.h5ad), ~1.5 GB
│   ├─ RNA/pseudobulk_counts_hashed.h5ad            12,255 × 35,702   MEASURED
│   ├─ GRN/imputed_grn_all_pseudobulks.h5ad         12,255 × 7,486    imputed from RNA
│   ├─ Metabolite/pseudobulk_imputed_metabolite_aml.h5ad  12,255 × 2,486   imputed from RNA
│   ├─ Lipid/pseudobulk_imputed_lipid_aml.h5ad      12,255 × 1,009    imputed from RNA
│   ├─ ADT/pseudobulk_adt_imputed.h5ad              12,255 × 129      imputed from RNA
│   └─ cell-communication/combined_sample_by_interaction.h5ad   383 × 141,101  (fastComm)
├─ labels/                    everything small you cluster / predict on
│   ├─ AML_clinical_metadata_CLEAN.tsv              405 rows (SPARSE — see caveats)
│   ├─ sample_cellstate_counts.tsv                  397 × 90 cell-type composition (= cell frequency)
│   ├─ RNA_UDON_final_program_assignments.tsv       UDON program per pseudobulk
│   ├─ {ADT,GRN,Lipid,Metabolite}_udon_clusters.txt UDON clusters per modality
│   ├─ LSC_prediction_subtype_RF.tsv                deployed LSC subtype calls
│   ├─ cellstate_signatures.json                   10 lineage signatures learned from the atlas
│                                                  (used by the COMPASS-AML `state` feature block)
│   └─ cellcomm_sample_manifest.tsv
└─ scripts/                   deposit deploy/eval code + imputation reports
    ├─ LSC-prediction/algorithm/   honest_model_bakeoff.py (CV template), RF model .joblib
    ├─ cell-communication/algorithm/
    └─ {GRN,Lipid,Metabolite}/algorithm/   rna2*_report.docx (imputation validation)
```

In this working tree `data/` is git-ignored and holds only `data/external/` (427,101,769 bytes on disk, with hard-linked
copies counted once); the `.h5ad` matrices listed above are not present here and are described from the original deposit.

## Key facts
- 383 specimens (45 healthy-marrow controls + 338 disease), 12,255 cell-state pseudobulks
  (median 30 states/sample, range 2–88). The 5 modality matrices are **row-aligned** on the
  same 12,255-pseudobulk index with identical `.obs`.
- The per-pseudobulk genetic label is `adata.obs['Annotation']` (28 classes: NPM1c, Inv16,
  TP53, FLT3-ITD, SF3B1, …) — richer than the clinical TSV, but only ~120–130 samples carry a
  *specific* driver; the rest are generic "AML"/"Pediatric-AML"/"Control".

## Caveats (carried over from the assessment — read before modeling)
1. **Imputed ≠ independent.** GRN/Metabolite/Lipid/ADT are deterministic regressions on RNA,
   trained on external bulk CPTAC (n≈85) then applied to scRNA pseudobulks. Honest held-out
   fidelity is modest (lipid median Spearman 0.36; metabolite 0.27, R² negative). Each `.h5ad`
   `var` carries `heldout_spearman` — filter on it. Treat them as interpretability layers, not
   extra evidence beyond RNA.
2. **Deployed & validated models (all cross-platform `rank_z` / `rank_probit`, donor-grouped CV)**:
   - **Mutation caller** (`pipeline/bulk_mutation_predictor.pkl`): 50 mutation categories; BeatAML2 (671 specimens from 613 donors) donor-grouped 5-fold CV, mean of the per-category AUROCs **0.823** (`pipeline/bulk_model_card.json`). 27 categories carry a Platt calibration fitted on TCGA-LAML (`n=151`) and 32266596 (`n=184`) (`desktop/engine/calibration.json`); the other 23 have internal CV results only. Only 8 of the 27 are applied to the probability the report displays (FLT3-ITD, NPM1, IDH1 R132, SRSF2, TET2, ASXL1, STAG2, BCOR); the other 39 categories display a probability that uses BeatAML-fitted parameters only, so TCGA-LAML is an independent test of them. For the 8, the calibration cohorts are also the external cohorts, so their calibrated probabilities are not independently validated (see *Known limitations*). Measured on those 39: a mutation rated *likely* was really there 70% of the time in cross-validation (the calibration curve fitted without the row's donor) and 49% in TCGA-LAML, but 58% and 56% of the real mutations were rated *unlikely*, and "no mutation" for every row would be right 96.0% and 96.9% of the time (`deliverables/ACCURACY_PLAN.md`, section 4).
   - **Bulk Cytogenetic Fusion-Signature Caller** (`pipeline/bulk_fusion_caller.pkl`, 460,961 bytes; version 4): predicts five categories (`inv(16)`, `t(8;21)`, `KMT2Ar`, complex karyotype or -7/del(7q), `t(15;17)` APL) from bulk RNA with a per-sample `rank_probit` transform. It is trained on adults and children together (BeatAML 2.0 specimens that hold leukaemia, TCGA-LAML and TARGET-AML; the t(8;21) and KMT2A signatures also on Leucegene, 691 AML specimens of GEO GSE232130; the APL signature on the two adult cohorts only, because TARGET-AML excluded APL). Every call is labeled *predicted; confirm by FISH or RT-PCR*. The labels follow ELN 2022 (`pipeline/karyotype_labels.py`): a complex karyotype is three or more unrelated abnormalities with no class-defining rearrangement, and -7 or del(7q) is counted with it. AUROC on the external Institute for Molecular Medicine Finland (FIMM) AML cohort (Malani et al. 2022), which was never used in training and is scored without refitting, per patient (`n=130` patients from 163 specimens, a patient's specimens averaged; `n=119` patients for complex/-7): `inv(16)` **1.000** (8 positive patients), `t(8;21)` **1.000** (3 positive patients), `KMT2Ar` **0.997** (3 positive patients), complex/-7 **0.809** (17 positive patients). With so few positive patients these AUROCs have wide intervals. `t(15;17)` APL: cross-validated AUROC **0.958** (34 positives of 752 adults, BeatAML2 and TCGA-LAML); FIMM has no APL case, so APL has no external positive (0 of 130 patients falsely flagged). A positive APL call triggers the urgent same-day FISH or RT-PCR screen. The counts of cases found and false alarms in TCGA-LAML adults, TARGET-AML children and Leucegene specimens (`deliverables/accuracy_evidence.json`) come from copies of the caller built without the cohort that is scored; AMLCG adults and St. Jude patients, which no signature was built on, are scored by the shipped signatures. In children (each counted once), inv(16) found 154 of 168 (4 false alarms in 1,314 without it), t(8;21) 201 of 211 (10 in 1,271) and the KMT2A signature 275 of 313 (44 in 1,169). On 596 St. Jude pediatric AML patients (children and young adults) that no signature ever saw (cBioPortal `aml_stjude_2024`, Umeda et al. 2024; rules committed before the expression data was downloaded, `scripts/accuracy_audit/exp53_stjude_fusions.py`, section 17), inv(16) found 60 of 60 (0 false alarms in 534 without it), t(8;21) 72 of 74 (1 in 520), KMT2A 113 of 120 (1 in 476), APL 3 of 3 (1 in 593) and the complex karyotype 35 of 56 (44 in 492; 88.1% right against 89.8% for always answering "no"). **No signature is called 95% accurate** under the rule in `deliverables/ACCURACY_PLAN.md` (section 6): t(8;21) comes closest, reaching the numbers in children at the app's 50% cut-off but not at the cut-off that had been named beforehand as deciding, on a cohort used to develop it (section 16). Complex karyotype / -7 is only partly visible in expression: in children it found 34 of 119 with 34 false alarms in 1,365, and its plain accuracy (92.0%) is the same as answering "no" for every child; in adults it found 17 of 19 with 14 false alarms in 132 (TCGA-LAML). So the report never rates it above *possible* and never lists it as called. Source: `deliverables/bulk_fusion_and_gate_validation.json`; accuracy audit: `deliverables/ACCURACY_PLAN.md`.
   - **COMPASS-AML 2.5** (`pipeline/drug_response_model.pkl`, 10,896,337 bytes). Pure-NumPy 50/50 hybrid of a Ridge+SVD model and a 3-seed Two-Tower network, trained on BeatAML2 plus 80% of the FIMM subjects. No deep-learning framework or RDKit is needed at inference. Numbers below come from `deliverables/drug_model_card.json` unless stated. "Interaction" scores the response after removing the patient and drug main effects. "Within-patient" is the mean Spearman correlation between predicted and measured sensitivity across the drugs tested in one patient, which is the quantity that matters when ranking drugs for one patient.
      - BeatAML2 sealed 15% hold-out (`72` subjects, `118` drugs, `6,648` drug-specimen pairs): mean per-drug Spearman **0.404**; mean AUROC **0.8093** (117 drugs; the AUROC compares the most and least sensitive 20% tails); AUPRC **0.849**. Interaction Spearman **0.326**; interaction AUROC **0.746**; within-patient Spearman **0.354** (71 specimens, `drug_model_validation.json`). Venetoclax hold-out AUROC **0.944** (`n=50`, 9 sensitive); Dasatinib **0.994** (`n=67`).
      - FIMM sealed 20% subject hold-out (`22` unseen subjects, `26` specimens, `77` drugs), frozen FIMM training reference (zero refit): Spearman **0.384**, AUROC **0.7765**, interaction Spearman **0.301**, within-patient Spearman **0.267**. With the test cohort's per-gene reference refit (transductive), the same four values are 0.393, 0.7792, 0.306 and 0.280.
      - Lee et al. 2018 (*Nature Communications*), a third primary-AML cohort not used in training, frozen BeatAML reference (zero refit). Discovery microarray (`n=29`, 46 drugs): Spearman **0.232**, AUROC **0.665**, interaction Spearman **0.302**, within-patient Spearman **0.141**; per-drug AUROC 0.891 for Dasatinib, Sorafenib and Trametinib. Validation RNA-seq (`n=12`, 48 drugs): Spearman **0.145**, AUROC **0.604**, interaction Spearman **0.194**, within-patient Spearman **0.097**; per-drug AUROC Venetoclax 1.000, Sorafenib 0.889, Dasatinib 0.778, each on 12 patients.
      - Model C is excluded from numeric ranking (`weight = 0.0`) and appears only as mechanistic and contraindication badges.
   - **Survival** (`pipeline/survival_model.pkl`, 9,401,322 bytes): Cox proportional-hazards model on BeatAML2 initial-diagnosis specimens, arm `deployed_no_tx` (RNA, cell-state, mutation and clinical blocks plus an age spline; no induction-type covariate). Metric is the C-index (concordance of predicted risk with observed survival time). Source: `deliverables/survival_model_card.json`, `survival_time_validation.json`, `validation_tcga_laml.json`.
      - BeatAML2: donor-grouped 5-fold CV C-index **0.735** (`n=355`, 194 events); sealed hold-out **0.7705** (`n=89`, 51 events). Hold-out mean absolute gap between predicted and Kaplan-Meier survival in risk quartiles: **0.070** at 1 y, **0.067** at 2 y, 0.097 at 5 y.
      - External TCGA-LAML (`n=142`, 89 deaths), model frozen. With the BeatAML2 reference frozen (zero refit, the regime the desktop app uses) the C-index is **0.7331** (95% CI 0.677 to 0.783). When the per-gene reference is refit on TCGA (transductive) it is **0.7246** (0.667 to 0.777).
      - Gain over an age + ELN baseline (C-index 0.7032) in TCGA-LAML, zero refit: **+0.0295** (95% CI **-0.0010 to +0.0595**, one-sided p 0.029). The interval includes zero, so a gain over age + ELN is not established in this cohort. The transductive arm gives +0.0211 (-0.0092 to +0.0512).
      - The low-versus-high risk-tertile log-rank p of 1.4e-9 (chi-square 36.6) was computed on the transductive arm; it is not saved for the zero-refit arm.
      - A stratum quality floor (CV C-index below 0.58) blocks the BeatAML non-intensive stratum (`n=80` train, CV C-index 0.439, hold-out 0.5055), so non-intensive patients use the pooled model. A separate 3-cohort non-intensive OS audit (`n=128`, `nonintensive_multicohort_validation.json`) gave per-cohort leave-one-cohort-out C-indices of 0.510 (FIMM), 0.514 (32266596) and 0.590 (BeatAML2), mean 0.5378. It was not promoted.
   - **Universal Clinical Regimen Response** (`pipeline/clinical_response_model.pkl`, 1,788,112 bytes): trained on BeatAML2, 32266596 and GSE106291. Source: `deliverables/clinical_response_validation.json`, `nonintensive_multicohort_validation.json`.
      - Intensive-induction complete response (CR) (`n=572`, 383 CR): leave-one-cohort-out (LOCO) mean AUROC **0.7085** (32266596 0.7655, BeatAML2 0.7282, GSE106291 0.6317). The expression-plus-age variant scores 0.6734.
      - Multi-cohort overall survival (`n=878`, 491 events): LOCO mean C-index 0.637 (expression only) and 0.683 (expression plus age).
      - Non-intensive CR abstains (`available: False`). The shipped model's LOCO AUROC is 0.5295 over 2 cohorts (`n=62`). A later 3-cohort audit (`n=91`) gave mean LOCO AUROC 0.5426 and pooled out-of-fold AUROC 0.3841, and was not promoted.
      - No FIMM AML result for this layer is stored in a result file, so none is reported.
   - **Coarse 9-Lineage Bulk Deconvolution** (`pipeline/coarse_deconv.pkl`, 908,438 bytes): 5-fold CV on 192 scRNA-derived pseudobulk patients (`deliverables/coarse_deconv_validation.json`). Median per-sample Pearson r **0.969**; dominant-lineage accuracy **85.9%**; Megakaryocytic lineage r **0.398**, flagged low-reliability. No external-cohort result is stored for this layer.
   - **Control Gates (Both Single-Cell & Bulk RNA)**:
     - *Bulk RNA healthy-marrow gate* (`pipeline/bulk_control_gate.pkl`, 380,102 bytes): three-zone (`control`, `indeterminate`, `not_excluded`) cross-platform `rank_probit` gate. A `control` call suppresses the bulk AML models. Source: `deliverables/bulk_fusion_and_gate_validation.json`.
        - BeatAML2 CV (671 AML, 19 unsorted healthy marrow samples): AUROC **0.9992**.
        - External GSE114868 (Affymetrix HTA 2.0 microarray, 194 AML, 20 healthy marrow; zero refit): AUROC **0.933**. At the deployed control threshold (P(AML) 0.35) AML sensitivity, meaning not called `control`, is **98.5%**. Healthy specificity is **55%** (11 of 20 called `control`), 25% are `indeterminate`, and **20%** are called AML (P(AML) of 0.65 or more). At a threshold of 0.50 healthy specificity is 70%.
        - FACS-sorted healthy CD34+ marrow (4 FIMM samples) is not separated from AML (AUROC 0.328, mean P(AML) 0.9997).
        - RNA-seq bone marrow from three public cohorts (GSE249547, GSE264117, GSE327386) and AMLCG (GSE146173), none of which took part in fitting or tuning the gate (`deliverables/validation_amlcg.json`, `scripts/accuracy_audit/results/score_healthy.txt`): 0 of 83 healthy marrows called `control` (5 `indeterminate`, 78 `not_excluded`), 325 of 329 AML samples `not_excluded` (AMLCG's 246 are bone marrow or blood), 62 of 460 MDS marrows called `control` and 0 of 226 CMML marrows called `control`. GSE327386's 8 "normal bone marrow controls" are left out of the healthy count: its series summary says they derive from CD34+ normal bone marrow cells, which are sorted progenitors and not whole marrow, and 8 of 8 CD34+ normal cell samples were called `not_excluded`. On RNA-seq a `not_excluded` call therefore means that no healthy pattern was found, not that the marrow is leukaemic: AML and non-AML marrows are called alike. Two things were measured (`exp37_gate_features.txt` and `exp38_gate_units.txt` in the same folder): the gate was trained on gene-length-normalised expression while these cohorts are raw counts (dividing counts by gene length moves 30% and 84% of the two healthy cohorts into the control zone, at the price of more AML in the control or indeterminate zone), and its 19 healthy training samples score higher than these healthy marrows on the B-cell and T/NK signatures it relies on (why is not established). Retraining the gate with those marrows (`exp34_gate_healthy.txt`, `exp35_gate_nested.txt` and `exp36_gate_genome.txt`) cleared more than half of a held-out cohort only by also clearing 2% to 20% of AMLCG, so it is not shipped.
     - *Single-cell centroid gate and multi-platform attention-MIL gate* (`pipeline/control_gate.pkl`, 9,794 bytes; `pipeline/sc_multiplatform_mil_weights.npz`, 78,257 bytes; pure NumPy).
        - Centroid gate on the 89-state cell-composition vector (`n=324`: 40 control, 284 disease): CV AUC **0.970**. At the stored threshold (0.337) disease sensitivity is 0.951 and control specificity 0.85.
        - Attention-MIL gate, version `5.0-bio-hybrid-mil-d0` (`deliverables/b6000_multiplatform_10x_mil_v5.json`): 109 diagnosis or healthy donors from four cohorts (GSE185381, GSE235857, GSE120221, GSE116256) after removing 19 GSE116256 follow-up specimens. Advisory only; `gate3_pass` is `false`.
        - Donor-grouped CV: AUROC **0.9576**, accuracy 84.4%. 10x healthy specificity 97.6%, 10x AML sensitivity 77.1%, Seq-Well healthy specificity **0.0%**, Seq-Well AML sensitivity 93.8%.
        - Zero-shot on unseen 10x cohorts: GSE235857 AUROC 0.7778 with AML sensitivity **16.7%** (1 of 6); Oetjen GSE120221 healthy specificity 100% at a threshold of 0.50; 10% blast spike-in sensitivity 0.0%.
3. **Three nested leakage traps:** 12,255 pseudobulks from 383 donors → group CV by donor;
   10 datasets → leave-one-cohort-out; don't CV imputed features alongside parent RNA.
   `scripts/LSC-prediction/algorithm/honest_model_bakeoff.py` is the reference harness
   (it caught a 0.85→0.59 selection-bias inflation; RF honest balanced acc ~0.59, 148/397 low-conf).

## Known limitations of the validation

Each item states what the saved files show. None of them is fixed by this README.

- **The control-gate operating point was chosen after viewing the external set.** A comment in `pipeline/train_bulk_fusion_and_gate.py` records that a second Platt step was removed because it "crushed zero-refit microarray specificity from 45% to 20%" on GSE114868. The 0.35 and 0.65 thresholds are fixed in the same file. GSE114868 therefore informed the operating point and is not a blind test of it. The gate trains on 19 healthy samples. At the deployed thresholds on that set (20 healthy, 194 AML) healthy specificity is 0.55, the false-AML rate is 0.20 and AML sensitivity is 0.985 (`deliverables/bulk_fusion_and_gate_validation.json`). The floors in `pipeline/check_metric_gates.py` sit close to these values, so that script detects regression and does not establish validity. On RNA-seq bone marrow the gate cleared none of 83 healthy marrows (see Control Gates above), so the 55% of this microarray set is not a figure to expect there.
- **The APL RNA screen misses about one APL patient in ten.** The `t(15;17)` threshold is 0.45 (`pipeline/bulk_fusion_gate_layer.py`). At that threshold it found 290 of 323 APL patients of another laboratory's cohort (GEO GSE172057, bone-marrow mononuclear cells; 89.8%, 95% interval 86.0% to 92.6%; the rules were written before scoring, `scripts/accuracy_audit/exp50_apl_gse172057.py`), 29 of 30 Leucegene APL specimens, and 14 of 15 TCGA-LAML adults (from a copy trained on BeatAML alone; 11 to 14 of 15 depending on a choice made after seeing that cohort); in cross-validation on BeatAML2 specimens that hold leukaemia it finds 17 of 19 with 1 false alarm (`deliverables/accuracy_evidence.json`, `scripts/accuracy_audit/results/train_fusion_pooled.txt`). False alarms on patients without APL that never trained it: 0 of 130 FIMM patients, 0 of 246 AMLCG patients, 0 of 658 Leucegene specimens and 1 of 1,535 children (TARGET-AML excluded APL). The GSE172057 series is blast-enriched marrow (over 80% blasts, by its protocol) of adults aged 18 to 65, so recall on other samples is untested; the patients it missed carried more signal from normal blood cells (looked at after scoring), and why they were missed is not known. A screen that does not flag APL does not rule it out.
- **The survival arm was selected on the same hold-out that reports it.** Eleven arms (`ARMS` in `pipeline/train_survival_model.py`) were compared on one 20% hold-out (`n=89`, 51 events). The deployed arm has the highest hold-out C-index of the eleven (0.7705, against 0.7647, 0.7576 and 0.7446 for the next three; age + ELN 0.7247). The maximum over eleven arms on 51 events is biased upward, so the hold-out gain over age + ELN (+0.046) is optimistic. The CV gain of +0.043 (95% CI 0.016 to 0.069, `n=355`) is the less biased figure. In TCGA-LAML the gain over age + ELN includes zero (see Survival above).
- **Calibration and the external AUROC use the same cohorts.** The mutation-caller Platt calibration was fitted on TCGA-LAML and 32266596, and a category was kept only if its AUROC on those cohorts was at least 0.60 (`desktop/engine/calibration.json`, `meta.method`). The external AUROCs for those categories are therefore not independent of the calibrated probabilities.
- **The drug tier label `primary` is a data-eligibility label, not a performance label.** It is set from specimen counts, dynamic range and class sizes (`tier` in `pipeline/amlmm/drug/data.py`). Azacytidine and Midostaurin are `primary` in `deliverables/drug_model_card.json`. Azacytidine hold-out interaction Spearman is -0.2001 and interaction AUROC is 0.31 (`n=49`); its out-of-fold interaction AUROC is 0.5843, below the 0.60 floor `MIN_OOF_INTERACTION_AUROC` in `pipeline/predict_drugs.py`. That script abstains on Azacytidine at report time, both because it is in `EXVIVO_CLINICAL_DISCORDANT` and because of the floor, so the label does not reach a ranked recommendation. Midostaurin hold-out interaction Spearman is 0.1661 and interaction AUROC is 0.5444 (`n=63`). Its out-of-fold interaction AUROC of 0.7808 passes the floor, and the floors use out-of-fold values only, so Midostaurin is ranked despite the weak hold-out interaction result.
- **Known ceilings.** Non-intensive CR and OS are near chance in every saved analysis (CR LOCO AUROC 0.5295 and 0.5426, pooled out-of-fold AUROC 0.3841; OS hold-out C-index 0.5055). Within-patient drug ranking on the Lee 2018 cohort is weak (Spearman 0.141 and 0.097, zero refit). The mutation caller is blind to low-VAF clones: sensitivity is 0.29 below VAF 0.10 (9 of 31 called), 0.44 at 0.10 to 0.25 and 0.69 at 0.40 or above (`deliverables/vaf_stratified.json`).

- **The shipped survival model file is older than the code that trains it.** `pipeline/survival_model.pkl` was last committed on 2026-12-15 (commit 0b3451b). `coxph.py`, `train_survival_model.py` and `survival_layer.py` changed on 2026-12-16 (commit 14487ac: age clip at 85, Breslow ties, IPCW). A retrain to a scratch path gave out-of-fold C 0.7356 against 0.7348 shipped and hold-out C 0.7699 against 0.7705, but hold-out Brier scores were lower (1, 2, 5 years: 0.1728, 0.1489, 0.1288 against 0.1749, 0.1523, 0.1302) and risk at ages 85 to 120 differed by about 0.053 on the log-hazard scale. The shipped file was not regenerated.
- **Some documents in `deliverables/` describe earlier model generations.** `MOSAIC-AML_manuscript.md` and `OPTIMIZATION_ROADMAP.md` quote the August 2026 survival results (sealed hold-out C-index 0.787; TCGA-LAML `n=149`, C-index 0.706) and Phase 1 drug-model values. They were not updated and do not match the shipped models. `MOSAIC-AML_survival_results.md` and `PERFORMANCE_CIPHER_AND_COMPASS.md` carry a status note that says the same. Current values are in the JSON files named in this README.

## Deliberately NOT downloaded (get from the cluster / Nathan if needed)
- `RNA/pseudobulk_scaled_log2_hashed.h5ad` (~1.0 GB) — redundant with counts; normalize yourself.
- Per-modality `clusters/udon_result.h5ad` intermediates (~1.1 GB total) — final labels are in
  the small `labels/*udon*` files instead.
- `cell-frequency/combined_annotations.txt` (224 MB raw per-cell) — already summarized in
  `labels/sample_cellstate_counts.tsv`.
- `scALABLE` imputation training code (rna2grn/lipid/metabolite/adt) — not on the cluster; on
  Nathan's machine. `cellHarmony-web` (fastComm engine) — likewise not on the cluster.

## Loading
Needs Python with `anndata`/`scanpy` (e.g. an AltAnalyze/scanpy conda env). Large matrices:
`ad.read_h5ad(path, backed='r')` to avoid loading fully into RAM.

## COMPASS-AML (the drug-response layer)

`pipeline/amlmm/drug/` predicts ex-vivo inhibitor sensitivity from the transcriptome, trained on the
BeatAML2 functional screen (`data/external/beataml/beataml_probit_curve_fits_v4_dbgap.txt`, fetched
from the public BeatAML2 repo). Three separate models — patient-level response (A), the same model
re-applied per cell state (B), and independent mechanistic target evidence (C) — combined into a
per-tier prioritization. See `deliverables/METHODS_COMPASS-AML.md` for methods and validation; the per-patient
view is the Treatment section of the desktop app (`desktop/`).

**Ex-vivo sensitivity is a prioritization signal for trial matching or laboratory validation, not an
estimate of clinical benefit.**
