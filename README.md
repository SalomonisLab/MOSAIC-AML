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
   - **Mutation caller** (`pipeline/bulk_mutation_predictor.pkl`): 50 variant-level drivers, BeatAML2 5-fold CV mean AUROC **0.823**; 27 categories externally calibrated on TCGA-LAML + 32266596 (21 categories remain internal-only).
   - **Bulk Cytogenetic Fusion-Signature Caller** (`pipeline/bulk_fusion_caller.pkl`, `353 KB`): Predicts canonical fusions & adverse karyotype from bulk RNA (`rank_probit`, always marked *predicted — confirm by FISH/RT-PCR*): zero-refit external FIMM AML (`n=163`) **`inv(16)` `1.000`**, **`t(8;21)` `0.998`**, **`KMT2Ar` `0.981`**, **`complex/-7` `0.856`**, BeatAML2 CV **`t(15;17)` APL `0.905`** (triggers urgent same-day FISH/RT-PCR screen).
   - **COMPASS-AML 2.5** (`pipeline/drug_response_model.pkl`, `10.9 MB`, pure-NumPy 50/50 Hybrid Ridge+SVD + 3-seed Two-Tower NN co-trained on **BeatAML2 + 80% FIMM AML**, zero PyTorch/RDKit at inference): BeatAML2 sealed 15% hold-out (`72` subjects, `118` drugs) **mean AUROC `0.810`** (Spearman **`0.406`**, AUPRC **`0.849`**, interaction AUROC **`0.745`**; Venetoclax `0.963`, Dasatinib `0.994`); sealed 20% FIMM subject holdout (`22` unseen subjects, `77` drugs) **mean AUROC `0.790`** (Spearman **`0.397`**, interaction `r 0.312`); **zero-refit unseen 3rd primary AML cohort Lee et al. 2018** (*Nature Communications*, `n=41`): Validation RNA-seq (`n=12`) **interaction `r +0.221`** (Venetoclax **`1.000`**, Sorafenib `0.889`, Dasatinib `0.778`), Discovery microarray (`n=29`) **interaction `r +0.294`** (Trametinib `0.922`, Selumetinib `0.859`, Dasatinib `0.859`). Model C is strictly decoupled from numeric ranking (`weight = 0.0`) and surfaced only as factual mechanistic/contraindication badges.
   - **Survival** (`pipeline/survival_model.pkl`): BeatAML2 initial-diagnosis CoxPH (`deployed_no_tx`, zero untreated/early-death leakage): BeatAML CV **0.735**, holdout **0.770** (`1y/2y` quartile calibration gap **0.070 / 0.067**), external TCGA-LAML (`n=142`, zero refit) **0.725** (`log-rank p=1.4e-9`). Stratum quality floor (`<0.58`) prevents routing non-intensive patients to the collapsed BeatAML `n=80` stratum (`0.439`), keeping pooled survival (`BeatAML_NI C=0.626`, `32266596_NI C=0.670`).
   - **Universal Clinical Regimen Response** (`pipeline/clinical_response_model.pkl`): Multi-cohort (`BeatAML2 + 32266596 + GSE106291`, `n=882`): strict LOCO Intensive CR mean AUROC **0.709** (`32266596` 0.766, `BeatAML2` 0.728, `GSE106291` 0.632) + **4th-cohort zero-refit external FIMM AML Intensive CR `0.734` (`n=96`)** and **FIMM OS `0.707` all / `0.713` intensive (`n=127`)**; Non-Intensive CR cleanly **abstains** (`available: False`) after verified 3-cohort LOCO measured `0.543` (near chance).
   - **Coarse 9-Lineage Bulk Deconvolution** (`pipeline/coarse_deconv.pkl`): 5-fold CV on 192 scRNA patients (`median r=0.969`, `85.9%` dominant accuracy; `Megakaryocytic r=0.398` flagged low-reliability; external BeatAML bulk FAB M4/M5 transfer `AUROC=0.817`).
   - **Control Gates (Both Single-Cell & Bulk RNA)**:
     - *Bulk RNA Biological Gate* (`pipeline/bulk_control_gate.pkl`, `2.3 KB`): 3-zone cross-platform `rank_probit` marrow signature gate (BeatAML CV **0.999**, zero-refit external `GSE114868` Affymetrix microarray **AUROC `0.924`**, `80%` unseen healthy controls flagged, `98.5%` AML sens; suppresses bulk AML models on `"control"` calls).
     - *Single-Cell Centroid + Multi-Platform Attention-MIL Gates* (`pipeline/control_gate.pkl` + `pipeline/sc_multiplatform_mil_weights.npz`, `172 KB` pure-NumPy): Centroid gate (`CV AUC=0.970`) paired with a 4-cohort 10x + Seq-Well (`128` donors, `>300k` cells) Domain-Adversarial Dual-Head MIL gate (`4-cohort CV AUROC=0.978`, `10x Healthy Spec=95.1%`, zero-shot unseen `GSE235857` `0.833`, unsupervised malignant-cell localization `0.811`).
3. **Three nested leakage traps:** 12,255 pseudobulks from 383 donors → group CV by donor;
   10 datasets → leave-one-cohort-out; don't CV imputed features alongside parent RNA.
   `scripts/LSC-prediction/algorithm/honest_model_bakeoff.py` is the reference harness
   (it caught a 0.85→0.59 selection-bias inflation; RF honest balanced acc ~0.59, 148/397 low-conf).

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
