# Germline Variant Calling Pipeline (GIAB HG002, chr20)

A small, reproducible Nextflow pipeline that calls germline variants from Illumina reads, scores them against the GIAB truth set, and annotates them with genes.

Built as a learning and portfolio project on a 5 Mb slice (chr20:10,000,000-15,000,000) of the well-characterised sample HG002 (NA24385), GRCh38.

## Workflow

```mermaid
flowchart LR
    A[FASTQ reads] --> B[ALIGN: BWA-MEM + sort]
    B --> C[MARKDUP: GATK MarkDuplicates]
    C --> D[CALL: GATK HaplotypeCaller]
    D --> E[BENCH: RTG vcfeval vs GIAB v4.2.1]
    D --> F[ANNOTATE: bcftools csq, Ensembl 116]
```

## How to run

Requires conda/mamba on Linux (developed on WSL2, Ubuntu 24.04) and about 5 GB free disk.

```bash
git clone https://github.com/Rushabhbw/germline-variant-calling-pipeline.git
cd germline-variant-calling-pipeline

mamba env create -f environment.yml
# Or use environment.lock.yml for exact versions

conda activate germline

./scripts/download_data.sh

nextflow run main.nf
```

The download script retrieves the reference, truth set, gene map and reads (approximately 1 GB download).

Outputs appear in `results_nf/` (BAMs, VCFs, duplicate metrics, `*_vcfeval/summary.txt`, annotated VCF).

## Data

- **Reads:** GIAB HG002 Illumina 2x250 PCR-free, taken from the published GRCh38 BAM for the region and converted back to FASTQ, then re-aligned here. Reads that did not align in that BAM are therefore absent.
- **Reference:** GRCh38 no-alt analysis set (GCA_000001405.15), chr20 only.
- **Truth:** GIAB v4.2.1 benchmark VCF and confident regions, cut to the region.
- **Genes:** Ensembl release 116 GFF3, chr20.
- **Sequencing statistics:** 707,323 read pairs, mean depth 69.5x, 99.94% reads mapped, 99.73% properly paired, 2.8% duplicate pairs.
- **FastQC reports:** `docs/qc/` (no adapters; read-2 tail quality lower; no trimming applied).

## Results

Raw GATK calls, scored with RTG vcfeval inside GIAB confident regions (7,675 raw calls: 6,297 SNPs, 1,386 indels; Ts/Tv 2.10; no BQSR, no filtering):

| Type | TP | FP | FN | Precision | Recall |
|---|---:|---:|---:|---:|---:|
| SNP | 6005 | 16 | 32 | 0.9973 | 0.9947 |
| Indel | 997 | 20 | 21 | 0.9803 | 0.9794 |
| Overall | 7002 | 36 | 53 | 0.9949 | 0.9925 |

The Nextflow run reproduced the manual run exactly (identical BAM flagstat, VCF records, benchmark summary and annotation records).

Supporting file: `docs/benchmark_by_type.txt`.

### Error analysis

Indels were the weaker class. Of 21 missed indels, 12 are sites where the truth set has two different alternate alleles.

In five spot-checked sites, each directly followed by a run of at least 15 identical A or T bases in the reference, the pipeline found the right site but misjudged one of the two copies, which RTG counts as both a false positive and a false negative.

This is consistent with homopolymer-length uncertainty; a larger sample of errors would be needed to confirm it.

### Experiment: PCR-free indel model

`--pcr-indel-model NONE` (the library is PCR-free) left SNPs identical and changed indels by about 2 calls (TP 997 -> 995, FP 20 -> 22, FN 21 -> 23), within noise for this region.

The default is kept.

Supporting file: `docs/benchmark_pcrfree_summary.txt`.

## Annotation

`bcftools csq -p a --ncsq 64` with the Ensembl 116 GFF3 (chromosome renamed 20 -> chr20).

5,677 of 7,675 calls (74%) received a gene label.

Most severe consequence per variant, using a simplified ranking written for this project (not Ensembl's official order):

- Non-coding: 2,955
- Intron: 2,638
- No label: 1,998
- 3' UTR: 52
- 5' UTR: 12
- Synonymous: 9
- Missense: 9
- Splice region: 2

Of the 9 missense variants, 7 are missense on protein-coding transcripts (MKKS, SLX4IP, SPTLC3 x2, ESF1, SEL1L2, FLRT3) and 2 only on NMD-flagged transcripts.

Supporting file: `docs/annotation_summary.txt`.

## Tool versions

| Tool | Version |
|---|---|
| BWA | 0.7.19 |
| Samtools | 1.25 |
| BCFtools | 1.25 |
| GATK | 4.6.2.0 |
| FastQC | 0.13.0 |
| RTG Tools | 3.13 |
| Nextflow | 26.10.8 |

Exact pins: `environment.lock.yml`.

## Limitations

- One 5 Mb slice of one well-studied sample; results do not prove whole-genome accuracy.
- No base-quality recalibration and no variant filtering.
- Annotation is predicted consequence only.
- HG002 is a healthy reference sample, so these calls say nothing about disease.
- No ClinVar/gnomAD or SIFT/PolyPhen scores were used; Ensembl VEP would add them and is the natural next step.

## Reproducibility check
On 15 Dec 2026 the repository was cloned into a new folder and a new conda environment
was built from `environment.yml` (the packages came from the local conda cache). Then
`scripts/download_data.sh` (about 9 min) and `nextflow run main.nf` (2 min 52 s,
5 of 5 processes succeeded) were run from scratch. The RTG vcfeval summary was identical
to the one in `docs/benchmark_raw_summary.txt`. Tested only on one machine
(WSL2, Ubuntu 24.04); package downloads from the internet were not part of the test.

License: MIT
