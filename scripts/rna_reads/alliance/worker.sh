#!/bin/bash
# A cluster job that works through jobs.tsv: it claims the next unclaimed sample (a lock folder), runs align_one.sh on it, and goes on until none are left.
# Several workers can run at once. A sample is tried at most twice; a failure is written to logs/failed.tsv.
# usage (submit from $ROOT): bsub -q normal -n 8 -M 45000 -R "span[hosts=1] rusage[mem=45000]" -W 9000 -o logs/worker.%J.out bash code/worker.sh
source /etc/profile                     # before set -u: the system profile reads variables that are not set
module load sratoolkit/3.2.1 samtools/1.18.0 STAR/2.7.5c python3/3.12.3
set -uo pipefail
ROOT=${ROOT:-/scratch/krog5w/npm1_alliance}
export ROOT THREADS=${LSB_DJOB_NUMPROC:-8}
mkdir -p "$ROOT/out" "$ROOT/locks" "$ROOT/logs"
for attempt in 1 2; do
  while IFS=$'\t' read -r gsm runs; do
    [ -s "$ROOT/out/$gsm.json" ] && continue
    mkdir "$ROOT/locks/$gsm.$attempt" 2>/dev/null || continue
    echo "$(date '+%F %T') $gsm $runs attempt $attempt start"
    if bash "$ROOT/code/align_one.sh" "$gsm" "$runs" > "$ROOT/logs/$gsm.$attempt.log" 2>&1; then
      echo "$(date '+%F %T') $gsm done"
    else
      printf '%s\t%s\t%s\n' "$gsm" "$attempt" "$(tail -n 2 "$ROOT/logs/$gsm.$attempt.log" | tr '\n\t' '  ')" >> "$ROOT/logs/failed.tsv"
      echo "$(date '+%F %T') $gsm FAILED (attempt $attempt)"
    fi
  done < "$ROOT/jobs.tsv"
done
echo "$(date '+%F %T') worker finished"
