#!/bin/bash
# One array task of the RNA-read extraction: 5 BAMs of the list. Submit with
#   bsub -q normal -J "rna_reads[1-N]" -o logs/rna_%I.log bash run_extract.sh <list.tsv> <out_dir> <catalogue.json> [--candidates] [--sources a,b]
# where N = ceil(number of BAMs / 5). The folder holds extract_cohort.py, rna_reads.py and bam_reader.py.
HERE="$(cd "$(dirname "$0")" && pwd)"
I=${LSB_JOBINDEX:-1}; PER=5
python3 "$HERE/extract_cohort.py" "$1" $(( (I-1)*PER + 1 )) $PER "$2" "$3" "${@:4}"
