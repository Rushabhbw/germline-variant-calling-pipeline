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
