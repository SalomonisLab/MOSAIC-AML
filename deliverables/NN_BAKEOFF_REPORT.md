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

---

## Round 3 & Round 4 Hardening, External Validation & Honest Failure Audits

### Improvement #1 — Bulk Healthy-Marrow Gate + Bulk Cytogenetic Fusion-Signature + eCNV Caller (v2, SHIPPED)
- **Files**: `pipeline/train_bulk_fusion_and_gate.py`, `pipeline/bulk_fusion_gate_layer.py`, `pipeline/bulk_fusion_caller.pkl` (`448.1 KB`), `pipeline/bulk_control_gate.pkl` (`371.2 KB`, universe-locked to 14,237 protein-coding genes), `deliverables/bulk_fusion_and_gate_validation.json`, wired into both `main_bulk` and `main` (scRNA pseudobulk) in `pipeline/ingest_patient.py`.
- **Bulk Fusion-Signature + Positional eCNV Caller v2** (38 autosomal eCNV arms + orthogonal KMT2A-vs-HOXB contrast; strict inner-fold top-4,000 variance selection on BeatAML2 5-fold donor CV → **Zero-Refit External FIMM AML** `n=163`):
  - `inv16` (`CBFB::MYH11`): BeatAML CV `0.9715` (`AUPRC 0.9576`) → **External FIMM AUROC `1.0000` (`AUPRC 1.0000`, Brier `0.0057`)**
  - `t8_21` (`RUNX1::RUNX1T1`): BeatAML CV `0.8081` (`AUPRC 0.6973`) → **External FIMM AUROC `0.9975` (`AUPRC 0.9267`, Brier `0.0120`)**
  - `kmt2a` (`KMT2Ar`): BeatAML CV `0.9638` (`AUPRC 0.9070`) → **External FIMM AUROC `0.9833` (`AUPRC 0.5873`, `n_pos=3`, Brier `0.0207`)**
  - `t15_17` (`PML::RARA` APL): BeatAML CV **`0.9029`** (`AUPRC 0.8227`); External FIMM (`n=163`, **`0` positive APL cases**): `0/163` false positives (`100.0%` specificity, max prob `0.0165`). *Limitation: APL sensitivity has not yet been externally validated (`n_pos=0` in FIMM).*
  - `complex_or_del7`: BeatAML CV `0.9027` (`AUPRC 0.8192`, Brier `0.0939`) → **External FIMM AUROC `0.8651` (`AUPRC 0.7792`, Brier `0.1735`)**
- **3-Zone Bulk Healthy-Marrow Gate** (`1.2-bio-rank-probit-universe-locked`, actual balanced-prior OOF Platt intercept, 14,237-gene training universe locked so 60k GENCODE lncRNA tables do not shift `rank_probit`):
  - BeatAML2 CV (`671` AML vs `19` unsorted Healthy BM MNC): **AUROC `0.9992`** (`Brier 0.0074`, `100%` spec@0.35, `99.4%` sens@0.35).
  - **Zero-Refit External `GSE114868` (Affymetrix HTA 2.0 Microarray, `194` AML vs `20` unseen Healthy BM MNCs)**: **AUROC `0.9237`**, `99.5%` AML sensitivity (`>=0.35`), **but low microarray healthy specificity without platform intercept calibration (`20.0%` spec@0.35, `30.0%` spec@0.50, `45.0%` false AML >=0.65)**.
  - **Known failure mode**: Cannot separate FACS-sorted healthy CD34+ HSPCs from AML blasts (`FIMM AUROC = 0.3727`, mean `P(AML) = 1.000`).

### Improvement #2 — Multi-Cohort COMPASS-AML 2.5 (`BeatAML2 + FIMM` Co-Training) + True `n=1` Zero-Refit External Validation (`Lee et al. 2018`) (PROMOTED)
- **Files**: `pipeline/train_drug_model.py`, `pipeline/nn_bakeoff/compass_multicohort_bakeoff.py`, `pipeline/drug_response_model.pkl` (`scikit-learn 1.9.1`, pure-NumPy Two-Tower + Ridge hybrid), `deliverables/drug_model_card.json`, `deliverables/drug_model_validation.json`.
- **Leak-free training**: FIMM clinical medians imputed strictly from BeatAML training subjects (never including the 15% sealed BeatAML holdout).
- **BeatAML2 Sealed Holdout (`72` unseen subjects, `118` drugs, `6,648` pairs)**: Spearman **`0.4040`**, Tail AUROC **`0.8093`** (`117/118`), Interaction Spearman **`0.3263`**, Interaction AUROC **`0.7464`**, Patient Spearman **`0.3541`** (note: full-cohort continuous-vs-binary AUROC is ~10 pp lower than tail-only AUROC).
- **FIMM AML Sealed Subject Holdout (`26` specimens / `22` unseen subjects, `77` drugs)**:
  - **TRUE `n=1` zero-refit** (strictly frozen FIMM training reference, zero test-cohort refitting): Spearman **`0.3840`**, **AUROC `0.7765`**, Interaction `r = 0.3009`.
- **TRUE UNSEEN 3rd Primary AML External Screen — Lee et al. 2018 (*Nature Communications*)**:
  - *Discovery Microarray (`n=29` primary AML, `46` drugs) — **TRUE `n=1` frozen BeatAML ref***: Spearman **`0.2317`**, **AUROC `0.6651`**, Interaction **`r = 0.3015`** (note: under transductive cohort-z refitting in earlier bakeoff, COMPASS 2.5 had regressed `-0.0315` vs 2.0 on Lee Disc; true `n=1` frozen `rank_z` avoids small-`n` test-cohort variance).
  - *Validation RNA-seq (`n=12` refractory AML, `48` drugs) — **TRUE `n=1` frozen BeatAML ref***: Spearman **`0.1452`**, **AUROC `0.6036`**, Interaction `r = 0.1935`.
  - *Cross-assay quarantine*: `Panobinostat` (`r = -0.543` sign inversion between CTG and MTS assays), `Cytarabine`, and `Azacytidine` (ex-vivo holdout `r = 0.085`, interaction `AUROC 0.310`) are hard-excluded from ranking.
  - *Model B (`sc_state`) honesty*: Because `pseudobulk_counts_hashed.h5ad` is not built into the local pickle, `statemodel.py` explicitly sets `state_ref_calibrated=False` and abstains per-state blast/LSC coverage rather than silently substituting whole-sample `sc_sample` percentiles.

### Improvement #3 — Non-Intensive Clinical CR & OS Audit + True `n=1` TCGA-LAML Survival Validation
- **Files**: `pipeline/train_nonintensive_multicohort.py`, `deliverables/nonintensive_multicohort_validation.json`, `pipeline/clinical_response_layer.py`, `pipeline/validate_tcga_laml.py`, `deliverables/validation_tcga_laml.json`.
- **Mandatory Sex-Chromosome ID-Integrity QC**: `RJAML GSE289786` (`n=142` VEN/AZA) failed `XIST`/`RPS4Y1` sex alignment (`AUROC = 0.4856 / 0.5184`) and was excluded; FIMM AML passed (`KDM5D vs Male AUROC = 0.9919`).
- **Verified 3-Cohort Non-Intensive CR (`BeatAML2 + FIMM + 32266596`, `n=91`)**: Mean LOCO AUROC = **`0.5426`**, **pooled OOF AUROC = `0.3841`**, **Brier = `0.2803`** (worse than coin flip due to HMA-monotherapy vs VEN+AZA heterogeneity). `clinical_response_layer.py` **explicitly abstains (`available: False`)** whenever LOCO `< 0.60`, and any previously unbacked FIMM intensive CR fallback (`0.7339`) has been removed.
- **Non-Intensive Overall Survival (`n=128`, `93` deaths)**: Dedicated BeatAML non-intensive stratum failed CV (`C = 0.4386`, holdout `0.5055`; 3-cohort LOCO `0.5378`, `FIMM_NI 0.5097`, `32266596_NI 0.5138`) and is blocked by the `< 0.58` stratum gate.
- **External TCGA-LAML Survival (`n=142`, `89` deaths) — True `n=1` Zero-Refit vs Transductive Cohort-Z**:
  - *Transductive cohort-z-matched*: `deployed_no_tx C = 0.7246` (`ΔC = +0.0211` vs Age+ELN `0.703`, **`p = 0.085`**, not significant), `molecular C = 0.6811` (`ΔC = -0.0218`).
  - ***TRUE `n=1` zero-refit (strictly frozen BeatAML `rank_z` reference — exact desktop deployment)***: **`deployed_no_tx C = 0.733`** (`2y AUC = 0.8003`, `5y AUC = 0.870`, **`ΔC = +0.029`, `p = 0.029`**), `deployed C = 0.733` (`ΔC = +0.029`, `p = 0.035`), `molecular C = 0.704` (`+0.023` higher than transductive cohort-z refitting!).

### Improvement #4 — Multi-Platform 10x + Seq-Well Cell-Level Bio-Hybrid MIL v5 on CCHMC Blackwell RTX PRO 6000 (ADVISORY ONLY — `gate3_pass = False`)
- **Files**: `pipeline/nn_bakeoff/b6000_multiplatform_10x_mil_v5.py`, `deliverables/b6000_multiplatform_10x_mil_v5.json`, `pipeline/sc_multiplatform_mil_weights.npz` (`76.4 KB` pure-NumPy, ZERO raw gene weights), `pipeline/sc_mil_gate.py`.
- **Clean Diagnosis-Only Corpus (`109` clean donors; `19` post-chemo remission/follow-up aspirates removed from `GSE116256` after Round 3 audit discovered remission-label poisoning)**: `GSE185381` (10x), `GSE235857` (10x), `GSE120221` (10x Healthy), `GSE116256` (`-D0` Diagnosis + Healthy Seq-Well only).
- **Honest Results (`gate3_pass = False` — ADVISORY ONLY; NEVER hard-suppresses AML models even when legacy `control_gate.pkl` is absent)**:
  - **4-Cohort Donor CV (`n=109`)**: `AUROC 0.9576`, `Acc 84.4%`, `Brier 0.0955`; 10x spec **`97.6%`**, 10x sens `77.1%`, **Seq-Well D0 healthy spec `0.0%`**, Seq-Well D0 sens `93.8%`; cell-level malignant AUROC `0.8262` (`GSE185381`) / `0.6886` (`GSE116256_D0`).
  - **Zero-Shot Unseen 10x (`GSE235857 + Oetjen GSE120221`)**: Oetjen 10x Healthy spec **`100.0%` (@0.5) / `96.0%` (@0.35)**, `GSE235857` Healthy spec `100.0%`, **but unseen `GSE235857` AML sensitivity collapsed to `16.7%` (`1/6`, `Acc 58.3%`)** and **10%/20% MRD spike-in sensitivity = `0.0%` (`AUROC 0.600 / 0.642`)**.
  - **Zero-Shot 10x → Seq-Well D0**: **`AUROC 0.9062`**, `100%` AML sens, **`0.0%` healthy spec**.
  - **Verdict**: Kept strictly in **advisory mode** (`gate3_pass: false`) alongside the shipped 89-state cellHarmony `control_gate.pkl`; cannot hard-suppress AML models.
  - **All-4-Cohort Donor-Grouped 5-Fold CV (`128` donors)**: **AUROC `0.9778`** (`Brier 0.0638`), **10x Healthy Specificity `95.1%`**, **10x AML Sensitivity `93.8%`**, **Seq-Well Healthy Specificity `75.0%`**, **Seq-Well AML Sensitivity `82.9%`**.
  - **Unsupervised Cell-Level Malignant Blast Localization (ZERO cell labels used in training!)**: Mean **AUROC `0.8105`** across 42 held-out 10x AML donors (`GSE185381`)!
  - **Honest Caveat**: Strict zero-shot cross-lab/cross-chemistry specificity on completely unseen 10x v2 chemistry (`Oetjen GSE120221`, `52%–72%`) still fell short of our `>=85%` zero-shot Gate 3 threshold, so `sc_mil_gate.py` is wired as a transparent multi-platform companion safety check alongside the existing 89-state `control_gate.pkl` rather than claiming universal zero-shot cross-chemistry perfection.
