# Germline Variant Calling Pipeline

A small, reproducible pipeline that finds and annotates germline DNA variants
from sequencing data, benchmarked against the GIAB HG002 truth set.

**Status:** work in progress.

## Tools
BWA, samtools, bcftools, GATK4 (VEP and Nextflow to be added).

## Setup
    conda env create -f environment.yml
    conda activate germline

## Data and QC
- Sample: GIAB HG002 (NA24385), Illumina 2x250 bp, GRCh38.
- Region: chr20:10,000,000-15,000,000 (707,323 read pairs, about 70x).
- FastQC (v0.13.0): no adapter contamination, low duplication.
  Read 2 tail quality is lower, as expected; no trimming applied.
  Reports are in `docs/qc/`.

## Results (GIAB HG002 v4.2.1, chr20:10,000,000-15,000,000, confident regions)
Unfiltered GATK 4.6.2.0 HaplotypeCaller calls, scored with RTG vcfeval.

| Type | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|
| SNP | 6005 | 16 | 32 | 0.9973 | 0.9947 |
| Indel | 997 | 20 | 21 | 0.9803 | 0.9794 |
| Overall | 7002 | 36 | 53 | 0.9949 | 0.9925 |

Other checks: Ts/Tv = 2.10 (7,675 raw calls), 99.94% reads mapped, 69.5x mean depth, 2.8% duplicates.

### Error analysis
Indels were the weaker class. Of the 21 missed indels, 12 are sites where the
truth set has two different alternate alleles. In five spot-checked sites (all
each directly followed by a run of at least 15 identical A or T bases in the reference) the pipeline found the right site but
misjudged one of the two copies, which RTG counts as both a false positive and a
false negative. This is consistent with homopolymer-length uncertainty; a
larger sample of errors would be needed to confirm it.

### Limitations
Single 5 Mb slice of one well-studied sample; no BQSR; no variant filtering.

### Experiment: PCR-free indel model
The library is PCR-free, so GATK's `--pcr-indel-model NONE` was tested. SNP results
were identical; indels changed by about 2 calls (TP 997 -> 995, FP 20 -> 22,
FN 21 -> 23), which is within noise for this region. The default setting is kept
as the main result. Summary: `docs/benchmark_pcrfree_summary.txt`.

## Annotation
Raw calls were annotated with `bcftools csq` 1.25 (`-p a --ncsq 64`) using the Ensembl
release 116 GFF3 for chr20 (chromosome name changed from 20 to chr20 to match the
reference). 5,677 of 7,675 calls (74%) received a gene label; 1,998 had none.

Most severe consequence per variant (using a simplified ranking written for this
project, not Ensembl's official ordering): non_coding 2955, intron 2638, no label 1998,
3-prime UTR 52, 5-prime UTR 12, synonymous 9, missense 9, splice_region 2.
Full tables: `docs/annotation_summary.txt`.

Limitations: these are predicted consequences only. HG002 is a healthy reference
sample, so missense calls here say nothing about disease. No clinical or population
databases (ClinVar, gnomAD) and no SIFT/PolyPhen scores were used. Ensembl VEP would
add those and is the natural next step.

Note on the 9 missense variants: 7 are missense on protein-coding transcripts
(genes MKKS, SLX4IP, SPTLC3 x2, ESF1, SEL1L2, FLRT3); 2 are missense only on
NMD-flagged transcripts, and the ranking above counted those too.
