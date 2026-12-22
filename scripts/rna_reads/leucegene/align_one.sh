#!/bin/bash
# The Leucegene copy of ../alliance/align_one.sh: identical processing, plus one step that keeps the reads of the counters' genes (rna_slice.bed).
# One sample: fetch its runs (NCBI's public copy on AWS), make FASTQ, align with STAR as the GDC does, sort, index, count the reads evidence,
# keep the small outputs and delete everything else. Temporary files stay on the node's own disk.
# usage: align_one.sh <GSM> <run[,run...]>    (environment: ROOT, THREADS)
set -eo pipefail
GSM=$1
RUNS=$2
: "${ROOT:=/scratch/krog5w/npm1_leucegene}"
: "${THREADS:=8}"
OUT=$ROOT/out
[ -s "$OUT/$GSM.json" ] && exit 0
TMP=$(mktemp -d /tmp/npm1_${GSM}_XXXXXX)
trap 'rm -rf "$TMP"' EXIT
cd "$TMP"

for r in ${RUNS//,/ }; do
  curl -sS --fail --retry 5 --retry-delay 20 -o "$r.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r"
  fasterq-dump --split-files -e "$THREADS" -t "$TMP/fq" -O "$TMP" --seq-defline '@$ac.$si' --qual-defline '+' "./$r.sra"
  rm -f "$r.sra"
done
R1=$(for r in ${RUNS//,/ }; do printf '%s,' "$TMP/${r}_1.fastq"; done); R1=${R1%,}
R2=$(for r in ${RUNS//,/ }; do printf '%s,' "$TMP/${r}_2.fastq"; done); R2=${R2%,}

# the GDC's RNA-seq alignment (the command line in the BeatAML BAM headers), without the outputs not used here
STAR --runThreadN "$THREADS" --genomeDir "$ROOT/ref/index" --genomeLoad NoSharedMemory --readFilesIn "$R1" "$R2" \
  --limitSjdbInsertNsj 1200000 --outFileNamePrefix "$TMP/star." --outTmpDir "$TMP/startmp" --outSAMtype BAM Unsorted \
  --outSAMstrandField intronMotif --outSAMattributes NH HI AS nM NM --outSAMunmapped Within --outFilterType BySJout \
  --outFilterMultimapNmax 20 --outFilterScoreMinOverLread 0.33 --outFilterMatchNminOverLread 0.33 --outFilterMismatchNmax 999 \
  --outFilterMismatchNoverLmax 0.1 --outFilterIntronMotifs None --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
  --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --alignSoftClipAtReferenceEnds Yes --chimSegmentMin 15 --chimMainSegmentMultNmax 1 \
  --chimJunctionOverhangMin 15 --chimOutType WithinBAM SoftClip --quantMode GeneCounts --twopassMode Basic
rm -f "$TMP"/*.fastq

samtools sort -@ "$THREADS" -m 2G -T "$TMP/sort" -o "$TMP/sorted.bam" "$TMP/star.Aligned.out.bam"
rm -f "$TMP/star.Aligned.out.bam"
samtools index -@ "$THREADS" "$TMP/sorted.bam"

python3 "$ROOT/code/extract_one.py" "$TMP/sorted.bam" "$TMP/evidence.json" "$ROOT/code/rna_reads_catalogue.json"
mkdir -p "$ROOT/slices" && samtools view -@ "$THREADS" -b -L "$ROOT/ref/rna_slice.bed" -o "$ROOT/slices/$GSM.bam" "$TMP/sorted.bam" && samtools index "$ROOT/slices/$GSM.bam"
cp "$TMP/star.Log.final.out" "$OUT/$GSM.Log.final.out"
gzip -c "$TMP/star.ReadsPerGene.out.tab" > "$OUT/$GSM.counts.tab.gz"
cp "$TMP/evidence.json" "$OUT/$GSM.json.tmp" && mv "$OUT/$GSM.json.tmp" "$OUT/$GSM.json"
