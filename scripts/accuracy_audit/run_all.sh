#!/usr/bin/env bash
# Rebuild every number in deliverables/accuracy_evidence.json from the raw data, and the shipped fusion caller (version 3) with it.
# About 45 minutes on 16 cores, most of it downloading and parsing TARGET-AML. The fusion caller is trained on BeatAML, TCGA-LAML and
# TARGET-AML together and tested on FIMM, so the children's cohort and the FIMM files are needed (the evidence for the two cohorts it
# was trained on comes from copies built without them).
#   MOSAIC_BEATAML_DIR   folder with the BeatAML 2.0 files (default: <repo>/data/external/beataml)
#   MOSAIC_TCGA_DIR      folder with the TCGA-LAML download described in README.md (default: <repo>/../tcga_laml)
#   MOSAIC_TARGET_DIR    where the cache of parsed TARGET-AML files is kept (default: <repo>/../target_aml)
#   MOSAIC_EXTERNAL_DIR  folder with the FIMM files (fimm_aml/) and the GSE114868 healthy-marrow files (healthy_bulk/)
#                        (default: <repo>/../mosaic-external-data)
# Needs the Python that matches the shipped models (scikit-learn 1.9.1) with numpy, pandas, scipy, joblib, openpyxl.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data
PY="${PYTHON:-python}"
"$PY" -I dump_model.py          # the shipped mutation model's gene list, thresholds and calibration -> data/shipped_model.json
"$PY" -I build_ba.py            # BeatAML training matrix and labels (reproduces the shipped carrier counts exactly)
"$PY" -I exp0_reproduce.py      # out-of-fold scores with the shipped recipe (reproduces the shipped AUROCs)
"$PY" -I build_tcga.py          # TCGA-LAML counts, mutation labels and fusion labels
"$PY" -I score_tcga_shipped.py  # TCGA scored by the shipped mutation model
"$PY" -I score_tcga_fusion_gate.py  # TCGA scored by the shipped fusion signatures and healthy-vs-AML check
# the children's cohort: about 1,900 files (8 GB) from the GDC, parsed on arrival, about 25 minutes
"$PY" -I build_target.py        # TARGET-AML primary marrow + normal marrow, with the clinical labels -> data/target.npz
"$PY" -I build_ext.py           # all four cohorts as counts on the 17,912 genes they share (TARGET counts from the Xena copy of the GDC files) -> data/ext_*.npz
"$PY" -I train_fusion_pooled.py # the shipped fusion caller, version 3 -> pipeline/bulk_fusion_caller.pkl, deliverables/bulk_fusion_and_gate_validation.json,
                                #   and the scores of TCGA-LAML and TARGET-AML from copies built without them -> data/fusion_v3_scores.npz
"$PY" -I score_target.py        # TARGET-AML scored by the shipped mutation models and healthy-vs-AML check -> data/target_scores.npz
"$PY" -I exp18_target.py        # -> data/target_eval.json (also printed): fusion signatures from the held-out scores
"$PY" -I exp31_fusion_oof_beataml.py  # out-of-fold fusion scores of every BeatAML specimen -> data/fusion_v3_beataml_oof.npz (the baseline of the RNA-read junction evidence)
"$PY" -I make_evidence.py       # -> deliverables/accuracy_evidence.json and desktop/src/lib/validation.js
"$PY" -I make_figure.py         # -> deliverables/figures/Acc1_fusion_signatures.* and Acc2_mutation_words.*
