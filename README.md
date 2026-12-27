# Germline Variant Calling Pipeline (GIAB HG002, chr20)

A small, reproducible Nextflow pipeline that calls germline variants from Illumina reads, scores them against the GIAB truth set, and annotates them with genes.

It is a **worked example for learning**: built on a 5 Mb slice (chr20:10,000,000-15,000,000) of the well-characterised reference sample HG002 (NA24385), GRCh38. It is not a production tool (see [Limitations](#limitations)).

## Who is this for

- Beginners who want to see a complete germline variant calling workflow, from reads to a benchmarked and annotated VCF.
- Anyone learning Nextflow who wants a small, real pipeline with checked outputs.
- Anyone who wants practice ideas for measuring a variant caller (see [Practice ideas](#practice-ideas)).

**What you can learn here:** read alignment, duplicate marking, variant calling, benchmarking with precision and recall, error analysis, gene annotation, and how to make an analysis reproducible.

## Workflow

```mermaid
flowchart LR
    A["FASTQ reads"] --> B["ALIGN: BWA-MEM + samtools sort"]
    B --> C["MARKDUP: GATK MarkDuplicates"]
    C --> D["CALL: GATK HaplotypeCaller"]
    D --> E["BENCH: RTG vcfeval vs GIAB v4.2.1"]
    D --> F["ANNOTATE: bcftools csq, Ensembl 116"]
    T["GIAB truth set + confident regions"] --> E
```

| Process | Tool | What it does | Main output (in `results_nf/`) |
|---|---|---|---|
| ALIGN | BWA-MEM, samtools | Places reads on the reference, sorts and indexes | `HG002_chr20.sorted.bam` |
| MARKDUP | GATK MarkDuplicates | Flags duplicate reads (does not delete them) | `HG002_chr20.dedup.bam`, `HG002_chr20.dup_metrics.txt` |
| CALL | GATK HaplotypeCaller | Calls SNPs and indels in the region | `HG002_chr20.raw.vcf.gz` |
| BENCH | RTG Tools vcfeval | Scores calls against the GIAB truth set inside confident regions | `HG002_chr20_vcfeval/summary.txt` |
| ANNOTATE | bcftools csq | Adds gene and consequence labels (Ensembl 116) | `HG002_chr20.csq.vcf.gz` |

## Quick start

Requirements: Linux (developed on WSL2, Ubuntu 24.04), conda or mamba, and about 5 GB of free disk space. The download is about 1 GB.

```bash
git clone https://github.com/Rushabhbw/germline-variant-calling-pipeline.git
cd germline-variant-calling-pipeline

# use environment.lock.yml instead for exact versions (Linux x86_64 only)
mamba env create -f environment.yml
conda activate germline

./scripts/download_data.sh             # reference, truth set, gene map, reads
nextflow run main.nf
```

**Time on the author's machine:** data download about 9 minutes, pipeline about 3 minutes. Yours will differ.

**How to know it worked:** the last two rows of `results_nf/HG002_chr20_vcfeval/summary.txt` should read:

```
    9.000               7002           7002         33         53     0.9953       0.9925     0.9939
     None               7002           7002         36         53     0.9949       0.9925     0.9937
```

Use `nextflow run main.nf -resume` to skip steps that already finished.

### Settings you can change

Set these on the command line, for example `nextflow run main.nf --outdir my_results`. Put patterns in quotes, for example `--reads 'data/raw/HG002_chr20_R{1,2}.fastq.gz'`. If you change `--region`, also cut the truth VCF and BED to the same region, or the benchmark will count truth variants outside your region as missed.

| Parameter | Default | Meaning |
|---|---|---|
| `--reads` | `data/raw/HG002_chr20_R{1,2}.fastq.gz` | Paired FASTQ files |
| `--refdir` | `data/reference` | Folder with `chr20.fa`, its BWA index and `.dict` |
| `--truthdir` | `data/truth` | Truth VCF and confident-regions BED |
| `--gff` | `data/reference/chr20.ensembl116.gff3.gz` | Gene map for annotation |
| `--sample` | `HG002_chr20` | Name used for output files |
| `--region` | `chr20:10000000-15000000` | Region for variant calling |
| `--outdir` | `results_nf` | Output folder |

The sample name in the read group (`HG002`) and the reference file name (`chr20.fa`) are written into `main.nf`, so using other data needs small edits.

## Repository contents

```
main.nf                     Nextflow workflow (5 processes)
scripts/download_data.sh    Rebuilds all inputs; safe to re-run
environment.yml             Tool list (conda)
environment.lock.yml        Exact versions used (Linux x86_64)
docs/                       QC reports and benchmark summaries
LICENSE                     MIT
```

The `data/` and `results/` folders in Git hold only empty placeholders; the real files are created when you run the scripts, and `results_nf/` appears when you run the pipeline.

## Data

- **Reads:** GIAB HG002, Illumina 2x250, PCR-free. Taken from GIAB's published GRCh38 BAM for the region (streamed with samtools) and converted back to FASTQ, then re-aligned here. Reads that did not align in that BAM are therefore absent.
- **Reference:** GRCh38 no-alt analysis set (GCA_000001405.15), chromosome 20 only.
- **Truth set:** GIAB v4.2.1 benchmark VCF and confident regions, cut to the region (7,248 variants; 621 regions).
- **Genes:** Ensembl release 116 GFF3, chromosome 20 (chromosome name changed from `20` to `chr20`).

**Read quality and alignment** (FastQC reports in `docs/qc/`):

| Check | Result |
|---|---|
| Read pairs | 707,323 |
| Mean depth in region | 69.5x |
| Reads mapped | 99.94% |
| Properly paired | 99.73% |
| Mean mapping quality | 59.9 (maximum 60) |
| Duplicate pairs | 2.8% (19,651 of 706,416) |
| Adapters | None found |

Read 2 has lower quality towards its end, as is usual on Illumina. No trimming was applied, because there were no adapters and BWA-MEM soft-clips poorly matching ends.

## Results

Raw GATK calls (7,675 in total: 6,297 SNPs and 1,386 indels; Ts/Tv 2.10), scored with RTG vcfeval inside GIAB confident regions. No base-quality recalibration and no filtering.

| Type | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|
| SNP | 6005 | 16 | 32 | 0.9973 | 0.9947 |
| Indel | 997 | 20 | 21 | 0.9803 | 0.9794 |
| **Overall** | **7002** | **36** | **53** | **0.9949** | **0.9925** |

Overall F-measure is 0.9937. Of the 7,675 calls, 7,038 fall inside confident regions and are scored; the other 637 cannot be judged. Details are in `docs/benchmark_by_type.txt`.

The Nextflow run reproduced the manual run exactly: the BAM `flagstat`, VCF records, benchmark summary and annotation records were all identical.

### Error analysis

Indels were the weaker class. Of the 21 missed indels, 12 are sites where the truth set has two different alternate alleles. In five spot-checked sites, each directly followed by a run of at least 15 identical A or T bases in the reference, the pipeline found the right site but misjudged one of the two copies. RTG counts that as both a false positive and a false negative. This is consistent with homopolymer-length uncertainty; a larger sample of errors would be needed to confirm it.

### Experiment: PCR-free indel model

The library is PCR-free, so `--pcr-indel-model NONE` was tested. SNP results were identical and indels changed by about 2 calls (TP 997 to 995, FP 20 to 22, FN 21 to 23), within noise for this region. The default setting is kept. See `docs/benchmark_pcrfree_summary.txt`.

## Annotation

`bcftools csq -p a --ncsq 64` with the Ensembl 116 GFF3. 5,677 of 7,675 calls (74%) received a gene label; 1,998 lie between genes.

Most severe consequence per variant, using a simplified ranking written for this project (not Ensembl's official order):

| Consequence | Variants |
|---|---|
| non_coding | 2,955 |
| intron | 2,638 |
| no label (between genes) | 1,998 |
| 3' UTR | 52 |
| 5' UTR | 12 |
| synonymous | 9 |
| missense | 9 |
| splice_region | 2 |

Of the 9 missense variants, 7 are missense on protein-coding transcripts (MKKS, SLX4IP, SPTLC3 x2, ESF1, SEL1L2, FLRT3) and 2 only on transcripts flagged for nonsense-mediated decay. Tables are in `docs/annotation_summary.txt`.

## Tool versions

BWA 0.7.19, samtools 1.25, bcftools 1.25, GATK 4.6.2.0, FastQC 0.13.0, RTG Tools 3.13, Nextflow 26.10.8, Ensembl release 116. Exact pins: `environment.lock.yml`.

## Reproducibility check

On 15 December 2026 the repository was cloned into a new folder and a new conda environment was built from `environment.yml` (the packages came from the local conda cache). Then `scripts/download_data.sh` and `nextflow run main.nf` were run from scratch: 5 of 5 processes succeeded in 2 min 52 s, and the RTG vcfeval summary was identical to the one in `docs/benchmark_raw_summary.txt`. Tested on one machine only (WSL2, Ubuntu 24.04). Package downloads from the internet were not part of that test.

## Limitations

- One 5 Mb slice of one well-studied sample; results do not show whole-genome accuracy.
- Scores are measured only in GIAB confident regions, which leave out the hardest sequence, so they are optimistic.
- Calls are unfiltered, and no base-quality recalibration was tested.
- Reads came from a BAM, so reads that never aligned there are absent.
- Other aligners, callers and annotators were not benchmarked; tool choices were made by reasoning, not by comparison.
- The homopolymer explanation of indel errors rests on five inspected sites.
- Annotation is predicted consequence only. HG002 is a healthy reference sample, so these calls say nothing about disease. No ClinVar, gnomAD, SIFT or PolyPhen data were used.
- Tested on one machine; no containers; one sample.

## Practice ideas

- Call a smaller region (and cut the truth files to match), then compare the benchmark.
- Open `results_nf/HG002_chr20_vcfeval/fn.vcf.gz` and look at what the missed variants have in common.
- Add a quality filter to the calls and see how precision and recall change.
- Compare the Ts/Tv ratio before and after filtering with `bcftools stats`.
- Replace the annotation step with Ensembl VEP and compare the labels.

## Data sources and credits

- Reads and truth set: Genome in a Bottle (GIAB), sample HG002, https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/ . Please check GIAB's own page for how to cite it.
- Reference: GRCh38 no-alt analysis set, NCBI (GCA_000001405.15).
- Gene annotation: Ensembl release 116, https://ftp.ensembl.org/pub/release-116/
- Tools: BWA, samtools, bcftools, GATK/Picard, RTG Tools, FastQC and Nextflow, each under its own licence.

## Author and license

Rushabh Wakade, MSc Bioinformatics. [GitHub](https://github.com/Rushabhbw) | [LinkedIn](https://linkedin.com/in/rushabh-wakade-624304318)

Code and documentation in this repository are released under the MIT License (see `LICENSE`). The data and tools keep their own terms.

Questions or problems? Please open an issue.
