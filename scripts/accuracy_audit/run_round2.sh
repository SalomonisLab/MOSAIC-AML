#!/usr/bin/env bash
# Round 2 of the accuracy audit (see deliverables/ACCURACY_PLAN.md, sections 3 and 5): does training on more cohorts, a bigger gene panel or a retrained
# healthy-vs-AML check change the answer, and what limits the fusion signatures? Run `TARGET=1 ./run_all.sh` first (it builds data/ba.npz, tcga.npz and target.npz).
#   MOSAIC_EXTERNAL_DIR  folder with fimm_aml/ (the FIMM AML tumour-board files) and healthy_bulk/ (GSE114868 series matrix and GPL17586 table);
#                        default: <repo>/../mosaic-external-data. build_ext.py also downloads the Xena copy of TARGET-AML's counts (320 MB) into data/.
# About 20 minutes on 16 cores. Each experiment prints a table; the printed output is kept in results/.
set -uo pipefail
cd "$(dirname "$0")"; mkdir -p results data
PY="${PYTHON:-python}"
run() { echo "== $1"; "$PY" -I "$1.py" > "results/$1.txt" 2>&1 || echo "   (failed, see results/$1.txt)"; }
echo "== build_ext"; "$PY" -I build_ext.py                     # every cohort as counts on the 17,912 genes all four files share -> data/ext_*.npz
run exp20_fusion_loco          # train on the other cohorts, test on the one left out; four gene panels; shipped recipe beside it
run exp21_markers_specimens    # one marker gene alone; and the BeatAML 'misses' that are remission or low-blast specimens
run exp22_gate_retrain         # healthy-vs-AML check trained with TARGET-AML's remission marrow
run exp23_label_hygiene        # mutation models trained and scored on specimens that hold leukaemia
run exp24_cnv_events           # chromosome-arm copy events read from expression, against TARGET-AML's cytogenetic columns
run exp25_input_units          # the same patients as counts, TPM, FPKM and counts per gene length
