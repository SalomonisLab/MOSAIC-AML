#!/bin/bash
# samtools' own allele counts at a list of positions, one array task = 10 BAMs of the list (id, path), for the reader check below. Submit with
#   bsub -q normal -J "pile[1-N]" bash pile.sh <list.tsv> <regions.bed> <out folder> <prefix>
# `samtools mpileup -l` alone reads the whole BAM; `view -M -L` fetches only the regions through the index.
module load samtools/1.18.0
HERE="$(cd "$(dirname "$0")" && pwd)"
LIST=$1; BED=$2; OUTDIR=$3; PFX=$4
I=${LSB_JOBINDEX:-1}
PER=10
START=$(( (I-1)*PER + 1 )); END=$(( I*PER ))
mkdir -p "$OUTDIR"
OUT=$OUTDIR/${PFX}_${I}.tsv
: > "$OUT"
sed -n "${START},${END}p" "$LIST" | while IFS=$'\t' read -r id path; do
  samtools view -u -M -L "$BED" "$path" 2>/dev/null | samtools mpileup -l "$BED" -a -Q 20 -q 20 -B -d 100000 - 2>/dev/null | python3 "$HERE/pile_parse.py" "$id" >> "$OUT"
done
echo done > "${OUT}.done"
