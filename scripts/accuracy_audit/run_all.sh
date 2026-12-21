#!/usr/bin/env bash
# Rebuild every number in deliverables/accuracy_evidence.json from the raw data, and the shipped fusion caller (version 4) with it.
# About an hour on 16 cores, most of it downloading and parsing TARGET-AML. The fusion caller is trained on BeatAML, TCGA-LAML, TARGET-AML
# and (t(8;21), KMT2A, complex) Leucegene, and tested on FIMM, so those cohorts and the FIMM files are needed (the evidence for the cohorts
# it was trained on comes from copies built without them).
#   MOSAIC_BEATAML_DIR   folder with the BeatAML 2.0 files (default: <repo>/data/external/beataml)
#   MOSAIC_TCGA_DIR      folder with the TCGA-LAML download described in README.md (default: <repo>/../tcga_laml)
#   MOSAIC_TARGET_DIR    where the cache of parsed TARGET-AML files is kept (default: <repo>/../target_aml)
#   MOSAIC_LEUCEGENE_DIR where build_leucegene.py puts Leucegene's GEO files and label supplements (default: <repo>/../leucegene_gse232130; about 0.4 GB, downloaded)
#   MOSAIC_EXTERNAL_DIR  folder with the FIMM files (fimm_aml/) and the GSE114868 healthy-marrow files (healthy_bulk/)
#                        (default: <repo>/../mosaic-external-data)
#   MOSAIC_AMLCG_DIR     where build_amlcg.py puts the two GEO files of AMLCG (default: <repo>/../amlcg_gse146173; about 16 MB, downloaded)
#   MOSAIC_HEALTHY_DIR   where build_healthy.py puts the count files of three healthy-marrow cohorts (default: <repo>/../healthy_marrow_geo; about 63 MB, downloaded)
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
"$PY" -I build_leucegene.py     # Leucegene (691 AML specimens, GEO GSE232130): counts, cytogenetic groups and mutation labels -> data/leucegene.npz, data/leucegene_clin.csv
"$PY" -I build_leucegene_ext.py # its counts on the 17,912 genes the other cohorts share -> data/ext_leucegene.npz
"$PY" -I train_fusion_pooled.py > results/train_fusion_pooled.txt 2>&1
                                # the shipped fusion caller, version 4 -> pipeline/bulk_fusion_caller.pkl, deliverables/bulk_fusion_and_gate_validation.json,
                                #   and the scores of TCGA-LAML, TARGET-AML and Leucegene from copies built without them -> data/fusion_v4_scores.npz
"$PY" -I score_target.py        # TARGET-AML scored by the shipped mutation models and healthy-vs-AML check -> data/target_scores.npz
"$PY" -I exp18_target.py        # -> data/target_eval.json (also printed): fusion signatures from the held-out scores
"$PY" -I exp31_fusion_oof_beataml.py  # out-of-fold fusion scores of every BeatAML specimen -> data/fusion_v4_beataml_oof.npz (the baseline of the RNA-read junction evidence)
"$PY" -I build_amlcg.py         # AMLCG (246 adults, GEO GSE146173): counts and labels -> data/amlcg.npz
"$PY" -I score_amlcg.py         # AMLCG scored by the shipped mutation caller, fusion caller and healthy-vs-AML check -> data/amlcg_shipped_scores.npz, data/amlcg_fusion_gate_scores.npz
"$PY" -I exp32_amlcg.py > results/exp32_amlcg.txt 2>&1   # the fourth cohort: the words, the fusion signatures, the healthy-vs-AML check (-> results/exp32_amlcg.json)
"$PY" -I exp33_amlcg_survival.py > /dev/null            # the shipped survival model on AMLCG, about 3 minutes (-> results/exp33_amlcg_survival.json and .txt)
"$PY" -I build_healthy.py       # healthy, CMML, MDS and AML bone marrows of three GEO cohorts -> data/healthy_marrow.npz
"$PY" -I score_healthy.py > /dev/null                   # the shipped healthy-vs-AML check on them, about 5 minutes (-> results/score_healthy.json and .txt)
"$PY" -I make_evidence.py       # -> deliverables/accuracy_evidence.json, deliverables/validation_amlcg.json and desktop/src/lib/validation.js
"$PY" -I make_figure.py         # -> deliverables/figures/Acc1_fusion_signatures.* and Acc2_mutation_words.*
