#!/usr/bin/env bash
# The experiments behind deliverables/ACCURACY_PLAN.md. Each prints a table; the printed output is kept in results/.
# Needs the cache built by run_all.sh. Two steps are slow and write caches the later ones read:
#   exp3_sweep.py (every model family, out-of-fold, about 25 minutes)    -> data/oof_sweep.npz
#   exp7_external.py (the same families trained on all BeatAML, scored on TCGA, about 10 minutes) -> data/ext_*.npz
# Set SLOW=1 to run them; otherwise the cached files are used if present.
set -uo pipefail
cd "$(dirname "$0")"; mkdir -p results data
PY="${PYTHON:-python}"
run() { echo "== $1"; "$PY" -I "$1.py" > "results/$1.txt" 2>&1 || echo "   (failed, see results/$1.txt)"; }
if [ "${SLOW:-0}" = "1" ]; then run exp3_sweep; run exp7_external; fi
run exp1_baseline_profile      # what the shipped recipe can commit to, in BeatAML cross-validation
run exp1b_pointprofile
run exp2_tcga_external         # the shipped model on TCGA-LAML
run exp2b_topband
run exp3b_summarize            # model families: AUROC, average precision, recall at 95% and 90% precision
run exp4_fusion_tcga           # fusion signatures and the healthy-vs-AML check on TCGA-LAML
run exp5_stack_screen          # does stacking the 50 scores help?
run exp8_adapt                 # re-centring TCGA on its own distribution
run exp9_operating_points      # F1-max vs Youden vs 95% specificity, chosen on BeatAML, tested on TCGA
run exp10_stable_genes         # restricting to genes that look alike in both cohorts (uses TCGA expression)
run exp11_wave_stable          # the same, with stability measured only inside BeatAML (waves 1+2 vs 3+4)
run exp12_multicohort          # what adding labelled TCGA patients to the training set buys
