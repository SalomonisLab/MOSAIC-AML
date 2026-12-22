#!/bin/bash
# FLT3 duplications in the tumour exomes, for the analysis in README.md ("FLT3 tandem duplications"): Pindel, a caller this app does not use, on the small
# alignment that exome_one.sh kept for each patient; flt3_truth.py reads its output. Writes $ROOT/truth/<patient>.flt3.json. Run after the exome jobs.
# usage (submit from $ROOT): bsub -q normal -n 4 -M 16000 -R "span[hosts=1] rusage[mem=16000]" -W 600 -o logs/flt3.%J.out bash code/flt3_truth.sh
source /etc/profile                     # before set -u: the system profile reads variables that are not set
module load samtools/1.18.0 python3/3.12.3
set -uo pipefail
ROOT=${ROOT:-/scratch/krog5w/npm1_leucegene}
PINDEL=${PINDEL:-/scratch/krog5w/envs/pindel/bin/pindel}
REF=${REF:-/database/igenome/human/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa}
failed=0
for bam in "$ROOT"/bam/*.bam; do
  id=$(basename "$bam" .bam)
  out="$ROOT/truth/$id.flt3.json"
  [ -s "$out" ] && continue
  tmp=$(mktemp -d /tmp/flt3_${id}_XXXXXX)
  # Pindel counts copies of one molecule as separate reads, so the marked PCR duplicates are taken out first
  if samtools view -b -F 0x400 "$bam" -o "$tmp/nodup.bam" && samtools index "$tmp/nodup.bam" \
     && printf '%s\t250\t%s\n' "$tmp/nodup.bam" "$id" > "$tmp/config.txt" \
     && "$PINDEL" -f "$REF" -i "$tmp/config.txt" -c chr13:28032000-28038000 -w 0.1 -o "$tmp/p" -T "${LSB_DJOB_NUMPROC:-4}" > "$tmp/pindel.log" 2>&1 \
     && samtools depth -a -Q 20 -r chr13:28034082-28034214 "$bam" > "$tmp/depth.txt" \
     && python3 "$ROOT/code/flt3_truth.py" "$tmp/p" "$tmp/depth.txt" "$out"; then
    echo "$id done"
  else
    echo "$id FAILED"; tail -n 3 "$tmp/pindel.log"; failed=$((failed + 1))
  fi
  rm -rf "$tmp"
done
echo "finished, $failed failed"
