# RNA-read evidence

What the patient's own RNA reads add to the mutation likelihoods. The app (`pipeline/amlmm/modalities/rna_reads.py`, with the BAM reader
`bam_reader.py`, standard library only) counts, in a coordinate-sorted, indexed BAM:

- the hotspot substitutions of 23 mutation categories (94 sites; 18 of them are also rated by the expression model), at the sites of `pipeline/rna_reads_catalogue.json`;
- the NPM1 exon 12 four-base insertion;
- an FLT3 internal tandem duplication (soft-clipped reads that repeat the transcript);
- truncating changes (nonsense, frameshift, splice site) in 25 loss-of-function genes that no population database lists (gnomAD v4 allele
  frequency 0.001 or more is excluded, and so is any change seen in 1% or more of the BeatAML specimens, which is an alignment artefact).

Each category with a measured likelihood ratio (`pipeline/rna_reads_rates.json`) has its expression likelihood moved by the evidence: a finding
multiplies the odds by `lr_positive`; a covered position with no finding multiplies them by `lr_negative`, on the profile the ratios were measured
on only (hg38, STAR, reads of 75 bases or more, paired). On any other profile only a finding changes a likelihood (TopHat does not align the NPM1
insertion at all). A likelihood the reads raise is shown as at most 95% (the strongest read evidence was right 93-95% of the time against the
exome labels, and 81-94% in TCGA-LAML). Nothing is fitted at run time.

## What was measured (numbers: `deliverables/rna_reads_evidence.json`)

BeatAML, 450 specimens from 410 donors that have an RNA BAM and an exome-based label, donor-grouped 5-fold cross-fitting of the ratios. Reads are
used for 36 of the 44 categories checked: those where, in cross-validation, no measured stat of the category got worse
(`fit_rates.passes`; the rule was applied to the same cross-validation that is reported, so the TCGA-LAML line below is the independent one).
The hotspot catalogue was read off the same exome table, so a carrier of a site no other donor has counts as not found.

| 17,994 rows, 962 real mutations | expression alone | with RNA reads |
|---|---|---|
| real mutations rated likely | 368 (38%) | 755 (78%) |
| rated likely that are real | 77% | 88% |
| real mutations rated unlikely | 440 (46%) | 172 (18%) |
| rated likely that are not mutated | 108 | 104 |
| accuracy at 50% (always answering no: 94.7%) | 96.1% | 98.3% |
| log-loss | 0.1305 | 0.0686 |
| per-category AUROC, mean (median) | 0.804 (0.818) | 0.902 (0.950) |

TCGA-LAML (137 patients, TopHat, hg19, 50-base reads; positive findings only; truth from cBioPortal and the GDC MAFs): real mutations rated
likely 14% to 87%, rated unlikely 46% to 5%, rated likely that are real 60% to 76%, rated likely that are not mutated 8 to 24. Part of those
24 are probably reads that show a mutation the exome calls missed: 6 of the 16 extra ones are SRSF2 findings at 38-58% of reads with the P95H/L/R
spectrum, and exome capture covers the first exon of SRSF2 poorly.

What each kind of evidence finds, against the exome labels (BeatAML, rows with enough coverage; `findings_by_source` in the record):

| evidence | real mutations found | false findings |
|---|---|---|
| hotspot sites (18 categories rated by the expression model) | 337 of 370 (91%) | 34 in 6,926 (0.5%) |
| NPM1 four-base insertion | 86 of 86 | 9 in 322 (2.8%) |
| FLT3 tandem duplication | 93 of 105 (89%) | 18 in 338 (5.3%) |
| truncating changes in 25 genes | 247 of 382 (65%; a missense change is not looked for) | 79 in 8,583 (0.9%) |

Some false findings are real mutations the exome missed: in an earlier check of the hotspot findings against the clinical panel as a second truth
(269 specimens, 4,751 rows), 10 were wrong (precision 96.7%). The BAM reader gives the same base counts as `samtools mpileup -q20 -Q20 -B` at 4,476 of 4,477 positions on
60 BeatAML BAMs (one read in 600,000 differs; `cluster/validate_reader.py`).

## Rebuilding it

1. `python build_catalogue.py ../../pipeline/rna_reads_catalogue.json` (inputs in `data/`: the hotspot sites of the BeatAML exome table, GENCODE
   canonical transcripts of the 25 genes and their sequence, gnomAD v4 allele frequencies inside those exons).
2. Count the evidence in every BAM of a cohort: `python ../../pipeline/amlmm/modalities/rna_reads.py <bam> out.json`, or on a cluster
   `cluster/run_extract.sh` (5 BAMs per task; `--candidates` keeps every truncating candidate so the cohort filter can be built; hotspots only for an
   hg19 cohort, which is all the app does for it).
3. `python build_cohort_filter.py <folder of json>` writes `data/recurrent_candidates.tsv`; run step 1 again so the catalogue carries it.
4. `python collect_evidence.py <folder of json> <id map | identity> ../../pipeline/rna_reads_catalogue.json out/beataml_evidence.tsv.gz`
   (the loss-of-function calls are recomputed from the stored candidates with the filter, so no BAM is read again).
5. `python build_tcga_truth.py <folder of the GDC masked MAFs>` once; `python fit_rates.py --evidence out/beataml_evidence.tsv.gz --data
   ../accuracy_audit/data --tcga-evidence out/tcga_evidence.tsv.gz --tcga-truth data/tcga_truth.tsv --out-rates ../../pipeline/rna_reads_rates.json
   --out-evidence ../../deliverables/rna_reads_evidence.json`, then `python make_evidence.py` (the numbers the report quotes).
   `desktop/test/reads-evidence.test.mjs` fails when the catalogue or the rates change without these being run again.

`out/` (the per-specimen evidence tables) is not committed.
