#!/bin/bash
# One patient's tumour exome: fetch its runs, keep the read pairs that touch the NPM1 gene or a hotspot site, align them to the whole genome with
# BWA-MEM, mark duplicates, and write the DNA truth (hotspot_truth.py, then truth.py). Temporary files stay on the node's own disk.
# usage: exome_one.sh <patient> <run[,run...]>    (environment: ROOT, THREADS)
set -eo pipefail
ID=$1
RUNS=$2
: "${ROOT:=/scratch/krog5w/npm1_leucegene}"
: "${THREADS:=8}"
: "${BWA_INDEX:=/database/igenome/human/Homo_sapiens/NCBI/GRCh38/Sequence/BWAIndex/version0.6.0/genome.fa}"
OUT=$ROOT/truth
[ -s "$OUT/$ID.json" ] && exit 0
TMP=$(mktemp -d /tmp/npm1x_${ID}_XXXXXX)
trap 'rm -rf "$TMP"' EXIT
cd "$TMP"

for r in ${RUNS//,/ }; do
  curl -sS --fail --retry 5 --retry-delay 20 -o "$r.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r"
  fasterq-dump --split-files -e "$THREADS" -t "$TMP/fq" -O "$TMP" --seq-defline '@$ac.$si' --qual-defline '+' "./$r.sra"
  rm -f "$r.sra"
  bbduk.sh -Xmx8g in1="${r}_1.fastq" in2="${r}_2.fastq" outm1="$r.hit_1.fastq" outm2="$r.hit_2.fastq" ref="$ROOT/ref/dna_targets.fa" k=31 rcomp=t threads="$THREADS"
  rm -f "${r}_1.fastq" "${r}_2.fastq"
done
cat ./*.hit_1.fastq > r1.fastq
cat ./*.hit_2.fastq > r2.fastq
bwa mem -t "$THREADS" "$BWA_INDEX" r1.fastq r2.fastq > aln.sam
samtools fixmate -m aln.sam fix.bam
samtools sort -@ "$THREADS" -o sorted.bam fix.bam
samtools markdup -@ "$THREADS" sorted.bam aln.bam
samtools index aln.bam
echo "read pairs kept: $(($(wc -l < r1.fastq) / 4))"
mkdir -p "$ROOT/bam" && cp aln.bam "$ROOT/bam/$ID.bam" && cp aln.bam.bai "$ROOT/bam/$ID.bam.bai"     # the small target-region alignment is kept
samtools view -F 0xD04 -q 20 -L "$ROOT/ref/sites.bed" aln.bam | python3 "$ROOT/code/hotspot_truth.py" "$ROOT/code/rna_reads_catalogue.json" "$OUT/$ID.hotspots.json"
samtools view -F 0xD04 aln.bam chr5:171410500-171410580 | python3 "$ROOT/code/truth.py" "$OUT/$ID.json"     # written last: marks the patient done
