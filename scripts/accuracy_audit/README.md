# Accuracy audit

Reproduces every number in [`deliverables/ACCURACY_PLAN.md`](../../deliverables/ACCURACY_PLAN.md) and
[`deliverables/accuracy_evidence.json`](../../deliverables/accuracy_evidence.json) from raw data and the shipped models.

## What you need

| | |
|---|---|
| Python | the one the shipped models were pickled with: scikit-learn 1.9.1, plus numpy, pandas, scipy, joblib, openpyxl, matplotlib |
| BeatAML 2.0 | `data/external/beataml/` as for the rest of the repo (or set `MOSAIC_BEATAML_DIR`) |
| TARGET-AML (optional) | nothing to prepare: `TARGET=1 ./run_all.sh` downloads about 1,900 open-access files (8 GB) from the GDC and keeps only a 57 KB vector per file (cache in `target_aml/` next to the repo, or `MOSAIC_TARGET_DIR`) |
| TCGA-LAML | a folder `tcga_laml/` next to the repo (or set `MOSAIC_TCGA_DIR`), public downloads: `star/*.tsv` and `manifest_star.json` (GDC open-access *RNA-Seq STAR - Counts*, 151 primary-tumour files), and `clinical/` with the cBioPortal `laml_tcga_pub` patient, sample and mutation JSON plus `nationwidechildrens.org_clinical_patient_laml.txt` |

## Run

```
./run_all.sh            # about 15 minutes on 16 cores: rebuilds deliverables/accuracy_evidence.json and desktop/src/lib/validation.js
TARGET=1 ./run_all.sh  # the same, plus the children's cohort (TARGET-AML; about 40 minutes)
python make_figure.py   # deliverables/figures/Acc1_fusion_signatures.png and Acc2_mutation_words.png
./run_experiments.sh    # the experiments behind the plan; printed outputs go to results/
```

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
| `make_evidence.py` | counts how often each word was right, using the app's own calibration step; writes the evidence record and the module the report reads |
| `make_figure.py` | the two figures in the plan |
| `exp1`..`exp12` | the experiments in the plan (`run_experiments.sh` lists them in order); `models_acc.py` holds the model families, `lib_acc.py` the shared helpers |
| `results/` | what each experiment printed, kept so the plan's numbers can be checked without rerunning |

## When a model changes

`desktop/test/validation.test.mjs` compares the hashes of `pipeline/bulk_mutation_predictor.pkl`, `pipeline/bulk_fusion_caller.pkl` and
`desktop/engine/calibration.json` with the ones the evidence was measured on, and fails if they differ. Run `./run_all.sh`, read the new
`deliverables/accuracy_evidence.json`, check the words in the report still say no more than the numbers do, and commit the regenerated files.

## Limits to keep in mind

* TCGA-LAML has 151 patients. A signature that finds 10 of 10 has a 95% interval of 72% to 100%; the figures draw it. TARGET-AML (children, 1,546 patients) is the larger test, but it is a different age group and its RNA-seq protocol may differ.
* TCGA labels are the cohort's own calls: mutations from older exome calling, fusions from cytogenetics text. Some "false alarms" may be
  real events the labels missed; the numbers are what the labels say.
* Eight mutations (FLT3-ITD, NPM1, IDH1, SRSF2, TET2, ASXL1, STAG2, BCOR) have a likelihood calibrated on TCGA-LAML and a second cohort, so
  TCGA-LAML is not an independent test for them; the evidence keeps them apart.
