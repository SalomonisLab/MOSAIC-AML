# MOSAIC-AML Phase 2: Neural Network & Foundation Model R&D Bake-Off Report

**Branch**: `exp/nn-foundation-bakeoff`  
**Compute**: Local GPU (NVIDIA T1200 4 GB, isolated `mosaic-nn-venv`, PyTorch `2.6.0+cu124`, `scikit-learn==1.9.1`) + **CCHMC HPC Blackwell RTX PRO 6000 (102 GB VRAM)** (`PyTorch 2.11.0+cu128`, `scvi-tools`, `DeepChem/ChemBERTa-77M-MTR`) — base desktop Python 3.12 untouched.  
**Machine-readable results**: `deliverables/nn_bakeoff_results.json`, `deliverables/b6000_scvi_mil.json`, `deliverables/b6000_chemberta_compass.json`, `deliverables/track2a_multiplatform_mil.json`, `deliverables/tabicl_cr_distillation.json`, `deliverables/drug_model_card.json`, `deliverables/drug_model_validation.json`.

---

## Executive Summary & Promotion Gate Verdicts

Every neural network, GBDT, autoencoder, and foundation model was benchmarked on the **exact same donor-grouped sealed holdouts, strict Leave-One-Cohort-Out (LOCO) splits, and independent zero-refit external cohorts** (`TCGA-LAML n=142`, `FIMM AML n=132 x 68 drugs`, `Van Galen GSE116256 28,604 cells`, `Oetjen GSE120221 25 healthy 10x BM donors = 39,859 cells`).

**Promotion Gates** (all 4 required to ship directly into the Electron desktop app):
1. **Gate 1 — External / Holdout Gain**: Statistically significant improvement (bootstrap 95% CI > 0) on sealed holdout or external cohort.
2. **Gate 2 — Calibration Parity**: Equal or better Brier score / RMSE / calibration MAE.
3. **Gate 3 — Domain-Shift Stability**: Zero regression across platforms or cohorts (`BeatAML -> FIMM`, `BeatAML -> TCGA`, `Seq-Well -> 10x Chromium`, `bulk <-> scRNA`).
4. **Gate 4 — Desktop Feasibility**: Pure-NumPy / ONNX export `< 50 MB`, CPU inference `< 10s/patient`, zero PyTorch runtime required in `bundle-python.mjs`.

| Track | Task | True Shipped Phase 1 Baseline | Best Phase 2 Model | Key External / Holdout Result | Promotion Gate Verdict |
|---|---|---|---|---|---|
| **2B** | **COMPASS-AML Drug Sensitivity** (`48,998` pairs + FIMM external) | Ridge+SVD (`BeatAML HO AUROC 0.7768`, `PatSp 0.3047`; `FIMM AUROC 0.6996`, `PatSp 0.1615`) | **50/50 Hybrid (Ridge+SVD + Pure-NumPy Two-Tower NN)** | BeatAML OOF **`0.7950`**, Sealed HO **`AUROC 0.7970`**, **`IntAUROC 0.7463`**, **`PatSp 0.3477`**; External FIMM (`n=132/109 subj, 68 drugs`, zero refit) **`AUROC 0.7052 [0.663, 0.740]`**, **`PatSp 0.1728 [0.130, 0.217]`**; B6000 `ChemBERTa-77M-MTR` rescues zero-shot Venetoclax (`0.44 -> 0.89`) | **PROMOTED (SHIPPED AS COMPASS 2.0)** — `10.07 MB` pure-NumPy pickle (`scikit-learn 1.9.1`, zero `torch`/`rdkit` at inference) |
| **2A** | **Single-Cell Control Gate & Rare-Subclone Detection** (`GSE116256 + GSE120221`, `68,463` cells) | Pseudobulk L2-Logistic (`Seq-Well CV 0.7095`; `5%` blasts `0.6007`) | **Cell-Level Gated Attention-MIL + B6000 `scVI`** | Huge within-platform rare-blast gain (`5%` blasts `0.8299`, `10%` `0.9045`), **BUT FAILS ZERO-SHOT CROSS-PLATFORM**: `Seq-Well -> 25 unseen 10x Healthy BM` specificity is **`0.0%`** (raw/rank-probit) and **`4.0%`** (68k-cell `scVI` on B6000)! | **DO NOT PROMOTE (RESEARCH ONLY — FAILS GATE 3 CROSS-PLATFORM)** — requires multi-platform AML + Healthy training (both 10x AML and 10x Healthy) |
| **2C (CR)** | **Intensive Clinical Remission (CR)** (Strict 3-Cohort LOCO, `n=572`) | **Deployed `expr`-only Linear: `Mean LOCO 0.7085`, Brier `0.2051`** *(note: `expr+age` linear was `0.6734`)* | **TabICLv2 / Distilled `51.6 KB` Pure-NumPy Student (`expr`-only 50/50 blend)** | `TabICLv2(expr+age)=0.7113` beats `expr+age` linear by `+0.0379` **but beats deployed `expr`-only linear (`0.7085`) by only `+0.0028`**; `expr`-only distilled 50/50 blend reaches **`0.7152`** (`Brier 0.2036`, `GSE106291 +0.0310`) | **RESEARCH / OPTIONAL CANDIDATE** — modest `+0.0067` gain over true deployed `expr`-only linear; keep Phase 1 linear until larger 4th-cohort CR validation |
| **2C (OS)** | **Overall Survival** (BeatAML `n=355/89` + External TCGA `n=142`) | **Stacked Ridge-CoxPH (`deployed_no_tx`)** (`BeatAML C 0.7763`, `2y MAE 0.0203`; `TCGA C 0.7236`) | DeepSurv (`TCGA 0.7268`, `p=0.411`, `2y MAE 0.1420`) / TabICLv2 (`0.7702 / 0.7060`) | **Phase 1 Linear CoxPH beat EVERY NN, GBDT, DAE, and TabICLv2** on combined BeatAML holdout, TCGA generalization, and calibration | **DO NOT PROMOTE — KEEP LINEAR COXPH** |
| **2D** | **Direct DNA/RNA Sequencing + Morphology/Flow Witnesses** | Manual `--mutations` string only | Pure-Python/NumPy Witness Suite (`amlmm/modalities/`) | **WIRED INTO CLI + ELECTRON UI** (`--vcf`, `--maf`, `--fusions`, VAF/clonality, ELN-2022 hint, `PML::RARA` APL emergency banner, `5/5` unit tests) | **SHIPPED & INTEGRATED** (zero heavy dependencies) |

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

## Track 2B — COMPASS-AML 2.0 (Pure-NumPy 50/50 Hybrid Two-Tower NN + B6000 `ChemBERTa-77M-MTR`)

### 1. Shipped Pure-NumPy COMPASS-AML 2.0 (`pipeline/drug_response_model.pkl`, `10.07 MB`)
Integrated directly into `pipeline/amlmm/drug/twotower_numpy.py` + `model.py` (`VERSION = "2.0-hybrid-twotower"`) and retrained under `scikit-learn==1.9.1` (zero version warnings in base desktop Python, dead `drug_chem_tower`/`X_drug` stripped via `__getstate__`, cached per-patient latents, symmetric `|percentile - 0.5|` abstention & uncertainty, full-transcriptome CP10k Model C normalization):
- **BeatAML2 5-Fold OOF (`3-seed` matching deployed)**: `AUROC 0.7950`, `Spearman 0.3953`, `IntAUROC 0.7477`, `IntSpearman 0.3275`, `PatSp 0.3491` (`Venetoclax OOF AUROC 0.9718`, `Dasatinib 0.9441`).
- **BeatAML2 Sealed Holdout (`72` unseen subjects, `6,648` pairs)**: `AUROC 0.7970` (`117/118`), `Spearman 0.3864`, `IntAUROC 0.7463`, `IntSpearman 0.3192`, `PatSp 0.3477`.
- **Sealed-Holdout Symmetric Abstention (`|predicted_percentile - 0.50|`)**: Tail error drops **`27.5%` (100% cov) → `18.5%` (50% cov) → `12.0%` (20% cov)**; tail AUROC rises **`0.7914 → 0.8475 → 0.8952`**.
- **External Zero-Refit FIMM AML (`n=132` samples / `109` unique subjects, `68` drugs, `8,043` pairs, no mutually exclusive allele broadcast)**: `AUROC 0.7052` (subject-clustered 95% CI `[0.6628, 0.7404]`), `IntAUROC 0.6349`, `PatSp 0.1728` (`[0.1300, 0.2167]`) — **Quizartinib `0.9333`**, **Midostaurin `0.8656`**, **Venetoclax `0.8325`** (`IntAUROC 0.8125`), **Dasatinib (`approved_other`) `0.8669`** (`IntAUROC 0.9177`).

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
| **Venetoclax** | 0.4400 (`-0.058`) | **0.8900 (`+0.602`)** | 0.4800 (`+0.043`) | **+0.45 AUROC leap**: ChemBERTa recognizes BH3-mimetic macrocycle similarity to Navitoclax |
| **Sorafenib** | **0.8010 (`+0.537`)** | 0.7857 (`+0.473`) | **0.8010 (`+0.489`)** | Strong multi-kinase transfer |
| **Quizartinib (AC220)** | 0.7396 (`+0.262`) | 0.6627 (`+0.182`) | **0.7633 (`+0.299`)** | Combined improves FLT3-ITD transfer |
| **Dasatinib** | **0.7092 (`+0.311`)** | 0.6531 (`+0.209`) | 0.6786 (`+0.281`) | RDKit Morgan stronger |
| **Gilteritinib** | **0.6875 (`+0.267`)** | 0.5781 (`+0.110`) | 0.5781 (`+0.152`) | Weak/moderate; not clinical-grade zero-shot |
| **Midostaurin** | **0.6568 (`+0.273`)** | 0.4734 (`+0.042`) | 0.6331 (`+0.277`) | Weak/moderate; not clinical-grade zero-shot |

**Honest Verdict**: On seen drugs, **RDKit Morgan + Linear Hybrid** already matches or beats `ChemBERTa-77M-MTR` (`0.7911` vs `0.7676`), so desktop COMPASS 2.0 stays lightweight with RDKit-trained pure-NumPy latents. On unseen drugs, `ChemBERTa-77M-MTR` dramatically rescues macrocyclic scaffold-hopping (`Venetoclax: 0.44 -> 0.89`), but multi-kinase zero-shot transfer (`0.47–0.76`) remains too uneven to claim general zero-shot clinical drug discovery.

---

## Track 2C — Small-$n$ Survival & Strict 3-Cohort LOCO Intensive CR

### 1. Overall Survival (BeatAML2 Train `n=355` / Sealed Holdout `n=89` + External TCGA-LAML `n=142`)
- **Phase 1 Linear Stacked Ridge-CoxPH (`deployed_no_tx`) beat every NN, GBDT, DAE, and TabICLv2** on combined BeatAML holdout (`C=0.7763`, 2y Cal MAE `0.0203`), external TCGA-LAML (`C=0.7236`), and calibration. DeepSurv had 7× worse holdout calibration error (`0.1420`) with no significant TCGA gain (`+0.0039, p=0.411`); TabICLv2 (`0.7060`) used unweighted IPCW binary labels (`y_b`) and underperformed CoxPH. **Verdict: Keep Linear CoxPH.**
- *Leakage audit note (`H5`)*: The original Pan-Cohort DAE script pooled unlabeled `TCGA` / held-out expression during unsupervised pretraining; `track2c_survival_cr_foundation.py` has been patched to strictly exclude `RP_tcga` and the held-out LOCO cohort. The DAE was already rejected (`0.7142` TCGA vs `0.7236` linear).

### 2. Intensive Induction CR — Honest Comparison Against True Deployed `expr`-Only Baseline (`n=572` LOCO)
Peer Review Round 2 caught that the initial Track 2C table compared `TabICLv2(expr+age)=0.7113` only against the *rejected* `expr+age` linear baseline (`0.6734`) instead of the **actual deployed `expr`-only linear baseline (`0.7085`)**. Full honest comparison:

| Model (Strict 3-Cohort LOCO, `n=572`) | Features | Mean LOCO AUROC | BeatAML2 | 32266596 (BD scRNA) | GSE106291 | Pooled Brier | Desktop Size |
|---|---|---:|---:|---:|---:|---:|---|
| Rejected `expr+age` Linear | `expr+age` | 0.6734 | 0.7224 | 0.6377 | 0.6600 | 0.2061 | `< 20 KB` |
| **Shipped Phase 1 `expr`-only Linear** | **`expr`-only** | **0.7085** | **0.7280** | **0.7660** | 0.6317 | 0.2051 | `< 20 KB` |
| TabICLv2 Foundation Teacher (`expr+age`) | `expr+age` | 0.7113 | 0.7177 | 0.7315 | **0.6846** | 0.2039 | `~110 MB` + PyTorch |
| Distilled `51.6 KB` Pure-NumPy Blend (`expr+age`) | `expr+age` | 0.7108 | 0.7278 | 0.7216 | 0.6829 | **0.2027** | `51.6 KB` pure-NumPy |
| **Distilled `51.6 KB` Pure-NumPy Blend (`expr`-only)** | **`expr`-only** | **0.7152 (+0.0067)** | 0.7129 | **0.7699** | 0.6627 (`+0.0310`) | 0.2036 | `51.6 KB` pure-NumPy |

**Honest Verdict**: Against the *actual* shipped `expr`-only linear model (`0.7085`), the distilled `51.6 KB` pure-NumPy blend adds a real but modest **`+0.0067` Mean LOCO AUROC (`0.7152`)** and improves `GSE106291` by `+0.0310` with slightly better Brier (`0.2036` vs `0.2051`), but trades `-0.0151` on `BeatAML2`. Keeping Phase 1 linear shipped until validated on an independent 4th CR cohort is the disciplined choice.

---

## Track 2D — Direct Sequencing (`.vcf`/`.maf`/Fusions) & Non-Tabular Witnesses (SHIPPED)

Wired end-to-end across `pipeline/amlmm/modalities/vcf_fusion_ingest.py`, `pipeline/ingest_patient.py`, `desktop/engine/mosaic_engine.py`, `desktop/electron/{jobs,main}.js`, `desktop/src/views/{AddPatient,PatientPage,PrintReport}.jsx`, and `desktop/src/sections/Sections.jsx` (`5/5` Python modality unit tests + `23/23` JS tests passing):
- Dynamic VEP `CSQ` / SnpEff `ANN` header parsing across all transcripts, rejecting synonymous/intronic/UTR variants.
- Paired tumor-normal VCF sample column selection, multi-allelic `ALT` splitting, `FORMAT/AF`/`FORMAT/AD` priority (never treating gnomAD `INFO/AF` as somatic VAF), boundary-aware codon matching (`G120 != G12`).
- ELN-2022 hierarchy honoring `PML::RARA` APL emergency (retained even on low-support reads for STAT confirmation), non-MLLT3 `KMT2A` Adverse risk, adverse cytogenetics/`TP53` overriding `NPM1`, `CEBPA_bZIP`, and `definite=False` when karyotype is absent (never fabricating Intermediate ELN).
- Rendered prominently in both the Electron desktop UI and exported PDF report, including a high-visibility red **CLINICAL EMERGENCY: PML::RARA (APL)** banner.
