#!/usr/bin/env bash
# Rebuild every number in deliverables/accuracy_evidence.json from the raw data. About 15 minutes on 16 cores (about 40 with TARGET=1).
#   MOSAIC_BEATAML_DIR  folder with the BeatAML 2.0 files (default: <repo>/data/external/beataml)
#   MOSAIC_TCGA_DIR     folder with the TCGA-LAML download described in README.md (default: <repo>/../tcga_laml)
#   MOSAIC_TARGET_DIR   where TARGET=1 keeps its cache of parsed files (default: <repo>/../target_aml)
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
if [ "${TARGET:-0}" = "1" ]; then   # the children's cohort: about 1,900 files (8 GB) from the GDC, parsed on arrival, about 25 minutes
  "$PY" -I build_target.py        # TARGET-AML primary marrow + normal marrow, with the clinical labels -> data/target.npz
  "$PY" -I score_target.py        # scored by the shipped models -> data/target_scores.npz
  "$PY" -I exp18_target.py        # -> data/target_eval.json (also printed)
fi
"$PY" -I make_evidence.py       # -> deliverables/accuracy_evidence.json and desktop/src/lib/validation.js (includes TARGET when data/target_eval.json exists)
