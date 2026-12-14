# Germline Variant Calling Pipeline

A small, reproducible pipeline that finds and annotates germline DNA variants
from sequencing data, benchmarked against the GIAB HG002 truth set.

**Status:** work in progress.

## Tools
BWA, samtools, bcftools, GATK4 (VEP and Nextflow to be added).

## Setup
    conda env create -f environment.yml
    conda activate germline
