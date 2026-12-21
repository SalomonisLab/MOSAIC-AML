# MOSAIC-AML Phase 2: Neural Network & Foundation Model R&D Bake-Off Report

**Branch**: `exp/nn-foundation-bakeoff`  
**Compute**: Local GPU (NVIDIA T1200 4 GB, isolated `mosaic-nn-venv`, PyTorch `2.6.0+cu124`, `scikit-learn==1.9.1`) + **CCHMC HPC Blackwell RTX PRO 6000 (102 GB VRAM)** (`PyTorch 2.11.0+cu128`, `scvi-tools`, `DeepChem/ChemBERTa-77M-MTR`) — base desktop Python 3.12 untouched.  
**Machine-readable results**: `deliverables/nn_bakeoff_results.json`, `deliverables/b6000_scvi_mil.json`, `deliverables/b6000_chemberta_compass.json`, `deliverables/track2a_multiplatform_mil.json`, `deliverables/tabicl_cr_distillation.json`, `deliverables/drug_model_card.json`, `deliverables/drug_model_validation.json`.

---

## Executive Summary & Promotion Gate Verdicts

Every neural network, GBDT, autoencoder, and foundation model was benchmarked on the **exact same donor-grouped sealed holdouts, strict Leave-One-Cohort-Out (LOCO) splits, and independent zero-refit external cohorts** (`TCGA-LAML n=142`, Institute for Molecular Medicine Finland (FIMM) AML (`n=132 x 68 drugs`), `Van Galen GSE116256 28,604 cells`, `Oetjen GSE120221 25 healthy 10x BM donors = 39,859 cells`).

**Promotion Gates** (all 4 required to ship directly into the Electron desktop app):
1. **Gate 1 — External / Holdout Gain**: Statistically significant improvement (bootstrap 95% CI > 0) on sealed holdout or external cohort.
2. **Gate 2 — Calibration Parity**: Equal or better Brier score / RMSE / calibration MAE.
3. **Gate 3 — Domain-Shift Stability**: Zero regression across platforms or cohorts (`BeatAML -> FIMM`, `BeatAML -> TCGA`, `Seq-Well -> 10x Chromium`, `bulk <-> scRNA`).
4. **Gate 4 — Desktop Feasibility**: Pure-NumPy / ONNX export `< 50 MB`, CPU inference `< 10s/patient`, zero PyTorch runtime required in `bundle-python.mjs`.

| Track | Task | True Shipped Phase 1 Baseline | Best Phase 2 Model | Key External / Holdout Result | Promotion Gate Verdict |
|---|---|---|---|---|---|
| **2B** | **COMPASS-AML Drug Sensitivity** (`48,998` pairs + FIMM co-train + Lee 2018) | Ridge+SVD (`BeatAML HO AUROC 0.7768`, `PatSp 0.3047`; `FIMM AUROC 0.6996`, `PatSp 0.1615`) | **COMPASS-AML 2.5 Hybrid (Ridge+SVD + Pure-NumPy Two-Tower NN, BeatAML+80% FIMM)** | BeatAML Sealed HO **`AUROC 0.8093`**, **`PatSp 0.3541`**; Sealed FIMM Holdout (true `n=1`) **`AUROC 0.7765`** (`r=0.3840`); Unseen Lee 2018 (true `n=1`) Disc `AUROC 0.6651` (`PatSp 0.1407`), Val RNA-seq `AUROC 0.6036` (`PatSp 0.0972`); B6000 `ChemBERTa` raised zero-shot Venetoclax AUROC from `0.44` to `0.89` (one drug, one run) | **PROMOTED (SHIPPED AS COMPASS 2.5)** — pure-NumPy pickle (`scikit-learn 1.9.1`, zero `torch`/`rdkit` at inference; Model B `sc_state` explicitly abstained locally) |
| **2A** | **Single-Cell Control Gate & Rare-Subclone Detection** (`GSE116256 + GSE120221`, `68,463` cells) | Pseudobulk L2-Logistic (`Seq-Well CV 0.7095`; `5%` blasts `0.6007`) | **Cell-Level Gated Attention-MIL + B6000 `scVI`** | Within-platform rare-blast AUROC gain (`5%` blasts `0.8299`, `10%` `0.9045`), **BUT FAILS ZERO-SHOT CROSS-PLATFORM**: `Seq-Well -> 25 unseen 10x Healthy BM` specificity is **`0.0%`** (raw/rank-probit) and **`4.0%`** (68k-cell `scVI` on B6000)! | **DO NOT PROMOTE (RESEARCH ONLY — FAILS GATE 3 CROSS-PLATFORM)** — requires multi-platform AML + Healthy training (both 10x AML and 10x Healthy) |
| **2C (CR)** | **Intensive Clinical Remission (CR)** (Strict 3-Cohort LOCO, `n=572`) | **Deployed `expr`-only Linear: `Mean LOCO 0.7085`, Brier `0.2051`** *(note: `expr+age` linear was `0.6734`)* | **TabICLv2 teacher (`expr+age`) / Distilled `51.6 KB` Pure-NumPy Student blend (`expr+age`)** | `TabICLv2(expr+age)=0.7113` beats `expr+age` linear by `+0.0379` **but beats deployed `expr`-only linear (`0.7085`) by only `+0.0028`**; the distilled `expr+age` blend reaches `0.7108` (`+0.0023`, `Brier 0.2027`). An `expr`-only distilled blend (`0.7152` in an earlier draft) has no saved result file and is not reported | **RESEARCH / OPTIONAL CANDIDATE** — gains of `+0.0023` to `+0.0028` over the deployed `expr`-only linear model, with no confidence interval computed; keep Phase 1 linear until larger 4th-cohort CR validation |
| **2C (OS)** | **Overall Survival** (BeatAML `n=355/89` + External TCGA `n=142`) | **Stacked Ridge-CoxPH (`deployed_no_tx`)** (`BeatAML C 0.7705`, `2y quartile-bin calibration gap 0.067`; `TCGA zero-refit C 0.7331`) | DeepSurv (`TCGA 0.7268` vs Phase 1 linear `0.7236`, `+0.0039`, `p=0.411`; `2y cal MAE 0.1420` vs `0.0203`) / TabICLv2 (`BeatAML 0.7702`, `TCGA 0.7060`) (`track2c_results.json`) | No neural-network, gradient-boosted-tree, denoising-autoencoder (DAE) or TabICLv2 arm had a bootstrap CI above zero for the C-index gain over the Phase 1 linear arm on the BeatAML holdout or TCGA; DeepSurv's TCGA C-index was higher by `+0.0039`, CI `[-0.0325, +0.0371]` | **DO NOT PROMOTE — KEEP LINEAR COXPH** |
| **2D** | **Direct DNA/RNA Sequencing + Morphology/Flow Witnesses** | Manual `--mutations` string only | Pure-Python/NumPy Witness Suite (`amlmm/modalities/`) | **VCF/MAF/Fusions WIRED INTO CLI + ELECTRON UI** (`--vcf`, `--maf`, `--fusions`, VAF/clonality, ELN-2022 hint, `PML::RARA` APL emergency banner); **Morphology & Flow witnesses remain standalone prototype modules (not yet wired into CLI/UI)** | **VCF/MAF/FUSIONS SHIPPED; MORPHOLOGY/FLOW PROTOTYPE ONLY** |

---

## Track 2A — Single-Cell Gated Attention-MIL & B6000 `scVI` Cross-Platform Stress Test

### 1. Within-Platform Seq-Well Benchmark (`GSE116256`: 41 aspirates, 28,604 cells, 21 donors)
Trained strictly on donor-grouped 5-fold CV with patient-level AML vs Healthy labels only (zero cell labels):
- **Donor-grouped CV (all 41 aspirates)**: Cell-level Gated Attention-MIL `AUROC 0.7762` vs Pseudobulk linear `0.7095` (`+0.0667`, `AUPRC 0.9560` vs `0.9166`; Brier `0.1573` vs `0.1454`).
- **Weakly-supervised biological attention**: `3.54x` mean blast vs lymphoid bystander attention ratio (`0.6246` malignant-cell AUROC with zero cell labels).
- **In-silico MRD dilution stress test** (`n=52` bags/level, held-out AML blasts spiked into held-out healthy BM):
  - `5%` blasts: Pseudobulk `0.6007` -> Attention-MIL **`0.8299 (+0.2292)`**
  - `10%` blasts: Pseudobulk `0.6424` -> Attention-MIL **`0.9045 (+0.2621)`**
  - `20%` blasts: Pseudobulk `0.7812` -> Attention-MIL **`0.9531 (+0.1719)`**
  *(Methodological caveats noted in Peer Review Round 2: HVG selection on GSE116256 was unsupervised across the cohort, and the dilution pseudobulk averaged cell-level log-normalized profiles rather than raw UMI sums; B6000 job below re-verified raw-count cross-platform MRD ranking cleanly.)*

### 2. CRITICAL GATE 3 FAILURE: Zero-Shot Cross-Platform Transfer (`Seq-Well -> 10x Chromium`, B6000 `68,463` Cells)
Testing models trained on Seq-Well (`GSE116256`: 35 AML + 6 Healthy) zero-shot on **25 unseen healthy adult 10x Chromium bone marrow donors** (`Oetjen et al. 2018, GSE120221`, `39,859` cells) on the **Blackwell RTX PRO 6000 (102 GB VRAM)** (`deliverables/b6000_scvi_mil.json`, `180.1s`, `2,000` HVGs):

| Feature Representation (B6000, `68,463` cells) | Seq-Well Donor CV AUROC | Zero-Cell-Label Malignant AUROC | Blast/Bystander Attn Ratio | **Zero-Shot 10x Healthy Specificity (@0.5)** | **Zero-Shot 10x Healthy Mean P(AML)** | Cross-Platform 10% MRD Spike-In AUROC |
|---|---:|---:|---:|---:|---:|---:|
| `log1p(CP10k)` + Attention-MIL | 0.8429 | 0.5924 | **4.56x** | **0.00% (0/25)** | `0.9615` | **0.9080** |
| Within-cell `rank_probit` + Attention-MIL | 0.8476 | 0.5528 | 2.72x | **0.00% (0/25)** | `0.9896` | 0.8698 |
| **`scVI` 32D (`batch_key="platform"`, 60 ep)** | **0.8571** | **0.6334** | 3.30x | **4.00% (1/25)** | `0.9058` | 0.6319 |

**Honest Scientific Conclusion (DO NOT PROMOTE)**:
1. Even full 68k-cell `scVI` batch integration on a Blackwell B6000 GPU achieves only **`4.0%` specificity** (`mean P(AML) = 0.906`) on unseen 10x healthy marrows when trained exclusively on Seq-Well (`35 AML / 6 Healthy`, 85% AML prior) — whereas pooling 10x healthy donors with Seq-Well AML confounds platform with disease (`10x = 100% healthy, Seq-Well = 85% AML`).
2. Notably, cross-platform **ranking** of 10% AML blasts spiked into 10x healthy marrow remains strong (`AUROC 0.9080` for `log1p(CP10k)`), proving the failure is **decision-threshold calibration & platform-label confounding**, not absence of blast signal.
3. Track 2A stays **Research Only** until paired **10x Chromium AML + 10x Healthy** cohorts are co-trained with balanced class priors. The shipped cellHarmony 89-state composition `control_gate.pkl` (`CV AUC 0.970`) remains active.

---

## Track 2B — COMPASS-AML 2.5 (Pure-NumPy Hybrid Ridge + Two-Tower NN + B6000 `ChemBERTa-77M-MTR`)

### 1. Shipped Pure-NumPy COMPASS-AML 2.5 (`pipeline/drug_response_model.pkl`, `VERSION = "2.5-hybrid-fimm-cotrain"`)
Integrated directly into `pipeline/amlmm/drug/twotower_numpy.py` + `model.py`, co-trained on BeatAML2 + 80% FIMM AML under `scikit-learn==1.9.1` (zero version warnings in base desktop Python, train-only BeatAML clinical medians, content-hashed Two-Tower latent cache, symmetric `|percentile - 0.5|` abstention & uncertainty, full-transcriptome CP10k Model C normalization, and Model B `sc_state` explicitly abstained locally):
- **BeatAML2 Sealed Holdout (`72` unseen subjects)**: `AUROC 0.8093`, `Spearman 0.4040`, `PatSp 0.3541` (`drug_model_card.json`, `drug_model_validation.json`).
- **Sealed 20% FIMM Holdout (`n=26`, true `n=1` zero-refit)**: `AUROC 0.7765` (`r=0.3840`).
- **Unseen 3rd Cohort Lee et al. 2018 (true `n=1` zero-refit)**: Discovery microarray (`n=29`) `AUROC 0.6651` (`PatSp 0.1407`); Validation RNA-seq (`n=12`) `AUROC 0.6036` (`PatSp 0.0972`).
- *(Historical COMPASS 2.0 BeatAML-only card, commit `0e97226`, superseded and no longer in the working tree: BeatAML holdout `AUROC 0.797`; external FIMM `AUROC 0.7052` [95% subject-bootstrap CI `0.6628–0.7404`]. The FIMM value used the per-gene `rank_z` reference refit on FIMM (`zero_model_refit_cohort_rank_z_only`). It is therefore a transductive result and is not comparable to the frozen-reference zero-refit rows above. The same BeatAML-only arm re-run in `compass_multicohort_validation.json` gives BeatAML holdout `AUROC 0.7897` and FIMM sealed-holdout `AUROC 0.6912`.)*

### 2. CCHMC Blackwell B6000 Experiment: `DeepChem/ChemBERTa-77M-MTR` vs `RDKit Morgan` (`deliverables/b6000_chemberta_compass.json`, `184.5s`)
Tested whether replacing RDKit 1024-bit Morgan fingerprints with a pretrained 77M-molecule chemical foundation transformer (**`DeepChem/ChemBERTa-77M-MTR`**, 384D pooled embeddings, `124/125` drugs resolved) improves seen-drug or zero-shot Leave-Drug-Out accuracy (standalone Two-Tower NN before linear hybridization):

| Drug Encoder (B6000 Standalone Two-Tower) | BeatAML HO AUROC | BeatAML HO IntAUROC | BeatAML HO PatSp | FIMM Ext AUROC | FIMM Ext IntAUROC | FIMM Ext PatSp |
|---|---:|---:|---:|---:|---:|---:|
| **`RDKit Morgan (1024-bit)`** | **0.7911** | **0.7367** | 0.3334 | 0.6540 | 0.6261 | 0.1546 |
| `ChemBERTa-77M-MTR (384D)` | 0.7676 | 0.7162 | 0.3325 | 0.6483 | **0.6286** | **0.1589** |
| `ChemBERTa + RDKit Combined` | 0.7754 | 0.7306 | **0.3340** | **0.6546** | 0.6264 | 0.1568 |

**Zero-Shot Leave-Drug-Out (Completely Withheld Unseen AML Drugs — No Drug ID Embedding)**:

| Withheld Unseen Drug | `RDKit Morgan` AUROC (`r`) | `ChemBERTa-77M-MTR` AUROC (`r`) | `ChemBERTa + RDKit` AUROC (`r`) | Finding |
|---|---|---|---|---|
| **Venetoclax** | 0.4400 (`-0.058`) | **0.8900 (`+0.602`)** | 0.4800 (`+0.043`) | **+0.45 AUROC** with ChemBERTa; one withheld drug, one run, no attribution analysis saved, so the reason is untested |
| **Sorafenib** | **0.8010 (`+0.537`)** | 0.7857 (`+0.473`) | **0.8010 (`+0.489`)** | Strong multi-kinase transfer |
| **Quizartinib (AC220)** | 0.7396 (`+0.262`) | 0.6627 (`+0.182`) | **0.7633 (`+0.299`)** | Combined improves FLT3-ITD transfer |
| **Dasatinib** | **0.7092 (`+0.311`)** | 0.6531 (`+0.209`) | 0.6786 (`+0.281`) | RDKit Morgan stronger |
| **Gilteritinib** | **0.6875 (`+0.267`)** | 0.5781 (`+0.110`) | 0.5781 (`+0.152`) | Weak/moderate; not clinical-grade zero-shot |
| **Midostaurin** | **0.6568 (`+0.273`)** | 0.4734 (`+0.042`) | 0.6331 (`+0.277`) | Weak/moderate; not clinical-grade zero-shot |

**Verdict**: On seen drugs, the standalone `RDKit Morgan` Two-Tower scores above the standalone `ChemBERTa-77M-MTR` Two-Tower (`0.7911` vs `0.7676` hold-out AUROC), so desktop COMPASS 2.5 keeps RDKit-trained pure-NumPy latents. On unseen drugs, `ChemBERTa-77M-MTR` raised the Venetoclax AUROC from `0.44` to `0.89`, but multi-kinase zero-shot transfer (`0.47–0.76`) is uneven, so general zero-shot drug prediction is not supported.

---

## Track 2C — Small-$n$ Survival & Strict 3-Cohort LOCO Intensive CR

### 1. Overall Survival (BeatAML2 Train `n=355` / Sealed Holdout `n=89` + External TCGA-LAML `n=142`)
- **No NN, GBDT, DAE or TabICLv2 arm improved on the Phase 1 linear Stacked Ridge-CoxPH (`deployed_no_tx`)**: every bootstrap CI for the C-index difference on the BeatAML holdout and on TCGA-LAML includes zero or lies below it (`track2c_results.json`). Shipped model: BeatAML holdout `C=0.7705`, quartile-bin calibration gap `1y/2y/5y = 0.070 / 0.067 / 0.097` (`survival_time_validation.json`); external TCGA-LAML `C=0.7331` true `n=1` zero-refit, `0.7246` transductive (`validation_tcga_laml.json`). In `track2c_results.json` the Phase 1 linear arm scores `0.7763` (holdout) and `0.7236` (TCGA). DeepSurv had a larger holdout calibration error (2y cal MAE `0.1420` vs `0.0203`) and a TCGA C-index higher by `+0.0039` (CI `[-0.0325, +0.0371]`, `p=0.411`); TabICLv2 (`0.7060` on TCGA) used unweighted IPCW binary labels (`y_b`) and scored below CoxPH. **Verdict: Keep Linear CoxPH.**
- *Leakage audit note (`H5`)*: The original Pan-Cohort DAE script pooled unlabeled `TCGA` / held-out expression during unsupervised pretraining; `track2c_survival_cr_foundation.py` has been patched to strictly exclude `RP_tcga` and the held-out LOCO cohort. The DAE was already rejected (`0.7142` TCGA vs `0.7236` linear).

### 2. Intensive Induction CR — Honest Comparison Against True Deployed `expr`-Only Baseline (`n=572` LOCO)
Peer Review Round 2 caught that the initial Track 2C table compared `TabICLv2(expr+age)=0.7113` only against the *rejected* `expr+age` linear baseline (`0.6734`) instead of the **actual deployed `expr`-only linear baseline (`0.7085`)**. Full honest comparison:

| Model (Strict 3-Cohort LOCO, `n=572`) | Features | Mean LOCO AUROC | BeatAML2 | 32266596 (BD scRNA) | GSE106291 | Pooled Brier | Size |
|---|---|---:|---:|---:|---:|---:|---|
| Rejected `expr+age` Linear | `expr+age` | 0.6734 | 0.7224 | 0.6377 | 0.6600 | 0.2061 | not recorded |
| **Shipped Phase 1 `expr`-only Linear** | **`expr`-only** | **0.7085** | **0.7282** | **0.7655** | 0.6317 | 0.2051 | `clinical_response_model.pkl` is 1,788,112 bytes and also holds the non-intensive and OS models |
| TabICLv2 Foundation Teacher (`expr+age`) | `expr+age` | 0.7113 | 0.7177 | 0.7315 | **0.6846** | 0.2039 | not recorded |
| Distilled `51.6 KB` Pure-NumPy Blend (`expr+age`) | `expr+age` | 0.7108 | 0.7278 | 0.7216 | 0.6829 | **0.2027** | `51.6 KB` (`student_mlp_5seed_kb`) |

Sources: `clinical_response_validation.json` (shipped linear rows), `track2c_results.json` and `tabicl_cr_distillation.json` (other rows). The `0.2051` pooled Brier for the shipped model is the sample-size-weighted mean of its three per-cohort Brier scores (`0.2121`, `0.1934`, `0.2112`); the other pooled values are stored. An `expr`-only distilled blend row that appeared in an earlier draft (`0.7152`) has no saved result file and was removed.

**Verdict**: Against the shipped `expr`-only linear model (`0.7085`), the distilled `51.6 KB` pure-NumPy blend (`expr+age`) is `+0.0023` in mean LOCO AUROC (`0.7108`) with a lower pooled Brier (`0.2027` vs `0.2051`) and is `-0.0004` on `BeatAML2`; `TabICLv2` is `+0.0028`. No confidence interval was computed for these differences. Keeping Phase 1 linear shipped until validated on an independent 4th CR cohort is the cautious choice.

---

## Track 2D — Direct Sequencing (`.vcf`/`.maf`/Fusions) & Non-Tabular Witnesses (SHIPPED)

Wired end-to-end across `pipeline/amlmm/modalities/vcf_fusion_ingest.py`, `pipeline/ingest_patient.py`, `desktop/engine/mosaic_engine.py`, `desktop/electron/{jobs,main}.js`, `desktop/src/views/{AddPatient,PatientPage,PrintReport}.jsx`, and `desktop/src/sections/Sections.jsx` (`pipeline/amlmm/modalities/test_modalities.py` now holds 17 test functions, counted but not run for this edit; the JS tests are in `desktop/test/*.test.mjs` and run with `npm test`; the earlier `5/5` and `23/23` pass counts are out of date):
- Dynamic VEP `CSQ` / SnpEff `ANN` header parsing across all transcripts, rejecting synonymous/intronic/UTR variants.
- Paired tumor-normal VCF sample column selection, multi-allelic `ALT` splitting, `FORMAT/AF`/`FORMAT/AD` priority (never treating gnomAD `INFO/AF` as somatic VAF), boundary-aware codon matching (`G120 != G12`).
- ELN-2022 hierarchy honoring `PML::RARA` APL emergency (retained even on low-support reads for STAT confirmation), non-MLLT3 `KMT2A` Adverse risk, adverse cytogenetics/`TP53` overriding `NPM1`, `CEBPA_bZIP`, and `definite=False` when karyotype is absent (never fabricating Intermediate ELN).
- Rendered prominently in both the Electron desktop UI and exported PDF report, including a high-visibility red **CLINICAL EMERGENCY: PML::RARA (APL)** banner.

---

## Round 3 & Round 4 Hardening, External Validation & Honest Failure Audits

### Improvement #1 — Bulk Healthy-Marrow Gate + Bulk Cytogenetic Fusion-Signature + eCNV Caller (v2, SHIPPED)
- *Version 3 of the fusion caller (2026-12-21) replaced the one described here with a caller trained on BeatAML, TCGA-LAML and TARGET-AML together; its numbers are in `README.md` and `deliverables/bulk_fusion_and_gate_validation.json`. The fusion figures below are version 2's, kept as the record of this round. The gate is unchanged.*
- **Files**: `pipeline/train_bulk_fusion_and_gate.py`, `pipeline/bulk_fusion_gate_layer.py`, `pipeline/bulk_fusion_caller.pkl` (as of version 2; `458,859` bytes = `448.1 KiB`), `pipeline/bulk_control_gate.pkl` (`380,102` bytes = `371.2 KiB`, universe-locked to 14,237 protein-coding genes), `deliverables/bulk_fusion_and_gate_validation.json`, wired into both `main_bulk` and `main` (scRNA pseudobulk) in `pipeline/ingest_patient.py`.
- **Bulk Fusion-Signature + Positional eCNV Caller v2** (38 autosomal eCNV arms + orthogonal KMT2A-vs-HOXB contrast; strict inner-fold top-4,000 variance selection on BeatAML2 5-fold donor CV → **Zero-Refit External FIMM AML** `n=163`):
  - `inv16` (`CBFB::MYH11`): BeatAML CV `0.9715` (`AUPRC 0.9576`) → **External FIMM AUROC `1.0000` (`AUPRC 1.0000`, Brier `0.0057`)**
  - `t8_21` (`RUNX1::RUNX1T1`): BeatAML CV `0.8081` (`AUPRC 0.6973`) → **External FIMM AUROC `0.9975` (`AUPRC 0.9267`, Brier `0.0120`)**
  - `kmt2a` (`KMT2Ar`): BeatAML CV `0.9638` (`AUPRC 0.9070`) → **External FIMM AUROC `0.9833` (`AUPRC 0.5873`, `n_pos=3`, Brier `0.0207`)**
  - `t15_17` (`PML::RARA` APL): BeatAML CV **`0.9029`** (`AUPRC 0.8227`); External FIMM (`n=163`, **`0` positive APL cases**): `0/163` false positives (`100.0%` specificity, max prob `0.0165`). *Limitation: APL sensitivity has not yet been externally validated (`n_pos=0` in FIMM).*
  - `complex_or_del7`: BeatAML CV `0.9027` (`AUPRC 0.8192`, Brier `0.0939`) → **External FIMM AUROC `0.8651` (`AUPRC 0.7792`, Brier `0.1735`; `n=149`, `n_pos=23`, not 163)**
- **3-Zone Bulk Healthy-Marrow Gate** (`1.3-bio-rank-probit-universe-locked`, native balanced `LogisticRegression` probability `a=1.0, b=0.0` with bit-for-bit matched-only 14,237-gene training universe parity so 60k GENCODE lncRNA tables do not shift `rank_probit`):
  - BeatAML2 CV (`671` AML vs `19` unsorted Healthy BM MNC): **AUROC `0.9992`** (`Brier 0.0125`, `100%` spec@0.35, `99.0%` sens@0.35).
  - **Zero-Refit External `GSE114868` (Affymetrix HTA 2.0 Microarray, `194` AML vs `20` unseen Healthy BM MNCs)**: **AUROC `0.9330`**, `98.5%` AML sensitivity (`>=0.35`), **`55.0%` healthy spec@0.35 (`70.0%` spec@0.50, `80.0%` flagged `<0.65`, `20.0%` false AML `>=0.65`)**.
  - **Known failure mode**: Cannot separate FACS-sorted healthy CD34+ HSPCs from AML blasts (`FIMM AUROC = 0.3282`, mean `P(AML) = 1.000`).

### Improvement #2 — Multi-Cohort COMPASS-AML 2.5 (`BeatAML2 + FIMM` Co-Training) + True `n=1` Zero-Refit External Validation (`Lee et al. 2018`) (PROMOTED)
- **Files**: `pipeline/train_drug_model.py`, `pipeline/nn_bakeoff/compass_multicohort_bakeoff.py`, `pipeline/drug_response_model.pkl` (`scikit-learn 1.9.1`, pure-NumPy Two-Tower + Ridge hybrid), `deliverables/drug_model_card.json`, `deliverables/drug_model_validation.json`.
- **Leak-free training**: FIMM clinical medians imputed strictly from BeatAML training subjects (never including the 15% sealed BeatAML holdout).
- **BeatAML2 Sealed Holdout (`72` unseen subjects, `118` drugs, `6,648` pairs)**: Spearman **`0.4040`**, Tail AUROC **`0.8093`** (`117/118`), Interaction Spearman **`0.3263`**, Interaction AUROC **`0.7464`**, Patient Spearman **`0.3541`** (note: full-cohort continuous-vs-binary AUROC is ~10 pp lower than tail-only AUROC).
- **FIMM AML Sealed Subject Holdout (`26` specimens / `22` unseen subjects, `77` drugs)**:
  - **TRUE `n=1` zero-refit** (strictly frozen FIMM training reference, zero test-cohort refitting): Spearman **`0.3840`**, **AUROC `0.7765`**, Interaction `r = 0.3009`.
- **TRUE UNSEEN 3rd Primary AML External Screen — Lee et al. 2018 (*Nature Communications*)**:
  - *Discovery Microarray (`n=29` primary AML, `46` drugs) — **TRUE `n=1` frozen BeatAML ref***: Spearman **`0.2317`**, **AUROC `0.6651`**, Interaction **`r = 0.3015`** (note: under transductive cohort-z refitting in earlier bakeoff, COMPASS 2.5 had regressed `-0.0315` vs 2.0 on Lee Disc; true `n=1` frozen `rank_z` avoids small-`n` test-cohort variance).
  - *Validation RNA-seq (`n=12` refractory AML, `48` drugs) — **TRUE `n=1` frozen BeatAML ref***: Spearman **`0.1452`**, **AUROC `0.6036`**, Interaction `r = 0.1935`.
  - *Cross-assay quarantine*: `Panobinostat` (Lee discovery `r = -0.538` zero-refit, `-0.545` transductive; the CTG versus MTS assay difference is the cited reason in `pipeline/predict_drugs.py` and was not tested separately), `Cytarabine`, and `Azacytidine` (BeatAML holdout `r = 0.089`, hold-out interaction `AUROC 0.310`) are abstained at report time by `EXVIVO_CLINICAL_DISCORDANT` and `CROSS_ASSAY_DISCORDANT` in `pipeline/predict_drugs.py`. Their model-card tier is still `primary`, which records data eligibility only.
  - *Model B (`sc_state`) honesty*: Because `pseudobulk_counts_hashed.h5ad` is not built into the local pickle, `statemodel.py` explicitly sets `state_ref_calibrated=False` and abstains per-state blast/LSC coverage rather than silently substituting whole-sample `sc_sample` percentiles.

### Improvement #3 — Non-Intensive Clinical CR & OS Audit + True `n=1` TCGA-LAML Survival Validation
- **Files**: `pipeline/train_nonintensive_multicohort.py`, `deliverables/nonintensive_multicohort_validation.json`, `pipeline/clinical_response_layer.py`, `pipeline/validate_tcga_laml.py`, `deliverables/validation_tcga_laml.json`.
- **Mandatory Sex-Chromosome ID-Integrity QC**: `RJAML GSE289786` (`n=142` VEN/AZA) failed `XIST`/`RPS4Y1` sex alignment (`AUROC = 0.4856 / 0.5184`) and was excluded (`nonintensive_multicohort_validation.json`, `excluded_cohort_qc`). The sex-QC result for FIMM AML is not stored in a result file, so no value is reported here.
- **Verified 3-Cohort Non-Intensive CR (`BeatAML2 + FIMM + 32266596`, `n=91`)**: Mean LOCO AUROC = **`0.5426`**, **pooled OOF AUROC = `0.3841`**, **Brier = `0.2803`** (pooled out-of-fold AUROC below 0.5). Regimen heterogeneity between HMA monotherapy and VEN+AZA was not tested as an explanation. `clinical_response_layer.py` **explicitly abstains (`available: False`)** whenever LOCO `< 0.60`, and a previously unbacked FIMM intensive CR fallback value has been removed from the layer (`desktop/engine/test_engine.py` checks that it is not reintroduced).
- **Non-Intensive Overall Survival (`n=128`, `93` deaths)**: Dedicated BeatAML non-intensive stratum failed CV (`C = 0.4386`, holdout `0.5055`; 3-cohort LOCO `0.5378`, `FIMM_NI 0.5097`, `32266596_NI 0.5138`) and is blocked by the `< 0.58` stratum gate.
- **External TCGA-LAML Survival (`n=142`, `89` deaths, CALGB cytogenetics baseline) — True `n=1` Zero-Refit vs Transductive Cohort-Z**:
  - *Transductive cohort-z-matched*: `deployed_no_tx C = 0.7246` (`ΔC = +0.0211` vs Age+Cyto `0.703`, `95% CI [-0.009, +0.051]`, **`p_one_sided = 0.085`**; the CI includes zero), `molecular C = 0.6811` (`ΔC = -0.0218`).
  - ***TRUE `n=1` zero-refit (strictly frozen BeatAML `rank_z` reference — exact desktop deployment)***: `deployed_no_tx C = 0.7331` (`2y AUC = 0.8003`, `5y AUC = 0.8700` vs Age+Cyto `0.8901`, **`ΔC = +0.0295`, `95% CI [-0.0010, +0.0595]`, `p_one_sided = 0.029`**). The two-sided `p` is about 0.058 (twice the one-sided value; not stored), and the CI includes zero at two-sided α = 0.05; `molecular C = 0.704` (`+0.023` higher than transductive cohort-z refitting).

### Improvement #4 — Multi-Platform 10x + Seq-Well Cell-Level Bio-Hybrid MIL v5 on CCHMC Blackwell RTX PRO 6000 (ADVISORY ONLY — `gate3_pass = False`)
- **Files**: `pipeline/nn_bakeoff/b6000_multiplatform_10x_mil_v5.py`, `deliverables/b6000_multiplatform_10x_mil_v5.json`, `pipeline/sc_multiplatform_mil_weights.npz` (`78,257` bytes = `76.4 KiB`, pure NumPy, no per-gene input weights: the network input is 34 module and contrast features), `pipeline/sc_mil_gate.py`.
- **Clean Diagnosis-Only Corpus (`109` clean donors; `19` post-chemo remission/follow-up aspirates removed from `GSE116256` after Round 3 audit discovered remission-label poisoning)**: `GSE185381` (10x), `GSE235857` (10x), `GSE120221` (10x Healthy), `GSE116256` (`-D0` Diagnosis + Healthy Seq-Well only).
- **Honest Results (`gate3_pass = False` — ADVISORY ONLY; NEVER hard-suppresses AML models or mutates validated `control_gate.pkl` calls)**:
  - **4-Cohort Donor CV (`n=109`)**: `AUROC 0.9576`, `Acc 84.4%`, `Brier 0.0955`; 10x spec **`97.6%`**, 10x sens `77.1%`, **Seq-Well D0 healthy spec `0.0%`**, Seq-Well D0 sens `93.8%`; cell-level malignant AUROC `0.8262` (`GSE185381`) / `0.6886` (`GSE116256_D0`).
  - **Zero-Shot Unseen 10x (`GSE235857 + Oetjen GSE120221`)**: Oetjen 10x Healthy spec **`100.0%` (@0.5) / `96.0%` (@0.35)**, `GSE235857` Healthy spec `100.0%`, **but unseen `GSE235857` AML sensitivity collapsed to `16.7%` (`1/6`, `Acc 58.3%`)** and **10%/20% MRD spike-in sensitivity = `0.0%` (`AUROC 0.600 / 0.642`)**.
  - **Zero-Shot 10x → Seq-Well D0**: **`AUROC 0.9062`**, `100%` AML sens, **`0.0%` healthy spec**.
  - **Verdict**: Kept strictly as an advisory metadata field (`gate3_pass: false`) alongside the shipped 89-state cellHarmony `control_gate.pkl`; cannot hard-suppress AML models or downgrade validated AML calls.
