#!/bin/bash
# A cluster job that works through jobs.tsv (kind, patient, runs): it claims the next unclaimed job (a lock folder), runs the exome or the RNA
# script on it, and goes on until none are left. Several workers can run at once. A job is tried at most twice; a failure goes to logs/failed.tsv.
# A second try happens only after a first try has failed, never beside one that is still running.
# usage (submit from $ROOT): bsub -q normal -n 8 -M 45000 -R "span[hosts=1] rusage[mem=45000]" -W 9000 -o logs/worker.%J.out bash code/worker.sh
source /etc/profile                     # before set -u: the system profile reads variables that are not set
module load sratoolkit/3.2.1 samtools/1.18.0 STAR/2.7.5c python3/3.12.3 bbmap/38.96.0 bwa/0.7.17
set -uo pipefail
ROOT=${ROOT:-/scratch/krog5w/npm1_leucegene}
export ROOT THREADS=${LSB_DJOB_NUMPROC:-8}
mkdir -p "$ROOT/out" "$ROOT/truth" "$ROOT/locks" "$ROOT/logs"
for attempt in 1 2; do
  while IFS=$'\t' read -r kind id runs; do
    case "$kind" in
      exome) result="$ROOT/truth/$id.json"; script=exome_one.sh ;;
      rna) result="$ROOT/out/$id.json"; script=align_one.sh ;;
      *) continue ;;
    esac
    [ -s "$result" ] && continue
    [ "$attempt" -eq 2 ] && [ ! -e "$ROOT/locks/$kind.$id.failed" ] && continue
    free=$(df --output=avail -BG /tmp | tail -1 | tr -dc '0-9')
    if [ "$free" -lt 150 ]; then echo "only ${free} GB free in /tmp on $(hostname): this worker stops"; exit 3; fi
    mkdir "$ROOT/locks/$kind.$id.$attempt" 2>/dev/null || continue
    echo "$(date '+%F %T') $kind $id $runs attempt $attempt start"
    if bash "$ROOT/code/$script" "$id" "$runs" > "$ROOT/logs/$kind.$id.$attempt.log" 2>&1; then
      echo "$(date '+%F %T') $kind $id done"
    else
      touch "$ROOT/locks/$kind.$id.failed"
      printf '%s\t%s\t%s\t%s\n' "$kind" "$id" "$attempt" "$(tail -n 2 "$ROOT/logs/$kind.$id.$attempt.log" | tr '\n\t' '  ')" >> "$ROOT/logs/failed.tsv"
      echo "$(date '+%F %T') $kind $id FAILED (attempt $attempt)"
    fi
  done < "$ROOT/jobs.tsv"
done
echo "$(date '+%F %T') worker finished"
