#!/usr/bin/env bash
# Prepare all pipeline inputs: GIAB HG002, GRCh38, chr20:10,000,000-15,000,000.
# Safe to re-run: finished parts are skipped. Run inside the conda env (conda activate germline).
set -euo pipefail
cd "$(dirname "$0")/.."

REF=data/reference
TRUTH=data/truth
RAW=data/raw
REGION=chr20:10000000-15000000
GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
mkdir -p "$REF" "$TRUTH" "$RAW"

# 1. Reference: GRCh38 no-alt analysis set, keep chr20 only
if [ ! -s "$REF/chr20.fa" ]; then
  echo "[1/5] Downloading reference (about 830 MB compressed)"
  wget -c -O "$REF/GRCh38_full.fna.gz" "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
  gunzip -f "$REF/GRCh38_full.fna.gz"
  samtools faidx "$REF/GRCh38_full.fna"
  samtools faidx "$REF/GRCh38_full.fna" chr20 > "$REF/chr20.fa"
  samtools faidx "$REF/chr20.fa"
  rm -f "$REF/GRCh38_full.fna" "$REF/GRCh38_full.fna.fai"
else
  echo "[1/5] skip: chr20.fa exists"
fi

# 2. BWA index and GATK sequence dictionary
if [ ! -s "$REF/chr20.fa.bwt" ] || [ ! -s "$REF/chr20.dict" ]; then
  echo "[2/5] Building BWA index and sequence dictionary"
  [ -s "$REF/chr20.fa.bwt" ] || bwa index "$REF/chr20.fa"
  [ -s "$REF/chr20.dict" ] || gatk CreateSequenceDictionary -R "$REF/chr20.fa"
else
  echo "[2/5] skip: BWA index and dict exist"
fi

# 3. Gene annotation (Ensembl GFF3, chr20); chromosome renamed 20 -> chr20
# Note: Ensembl's "current" folder moves to newer releases over time; the file name shows the release.
if [ ! -s "$REF/chr20.ensembl116.gff3.gz" ]; then
  echo "[3/5] Downloading gene annotation"
  wget -c -O "$REF/chr20.raw.gff3.gz" "https://ftp.ensembl.org/pub/current_gff3/homo_sapiens/Homo_sapiens.GRCh38.116.chromosome.20.gff3.gz"
  zcat "$REF/chr20.raw.gff3.gz" | awk 'BEGIN{FS=OFS="\t"} /^#/ {print; next} {$1="chr"$1; print}' | bgzip > "$REF/chr20.ensembl116.gff3.gz"
  rm -f "$REF/chr20.raw.gff3.gz"
else
  echo "[3/5] skip: gene annotation exists"
fi

# 4. GIAB v4.2.1 truth set for the region, plus confident regions
T=truth_chr20_10-15Mb.vcf.gz
B=confident_chr20_10-15Mb.bed
if [ ! -s "$TRUTH/$T" ] || [ ! -s "$TRUTH/$B" ]; then
  echo "[4/5] Downloading GIAB truth set"
  V=HG002_GRCh38_1_22_v4.2.1_benchmark
  N="$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
  wget -c -P "$TRUTH" "$N/$V.vcf.gz" "$N/$V.vcf.gz.tbi" "$N/${V}_noinconsistent.bed"
  bcftools view -r "$REGION" "$TRUTH/$V.vcf.gz" -Oz -o "$TRUTH/$T"
  bcftools index -t "$TRUTH/$T"
  awk 'BEGIN{OFS="\t"} $1=="chr20" && $3>10000000 && $2<15000000 {s=($2<10000000)?10000000:$2; e=($3>15000000)?15000000:$3; print $1,s,e}' "$TRUTH/${V}_noinconsistent.bed" > "$TRUTH/$B"
  rm -f "$TRUTH/$V.vcf.gz" "$TRUTH/$V.vcf.gz.tbi" "$TRUTH/${V}_noinconsistent.bed"
else
  echo "[4/5] skip: truth files exist"
fi

# 5. Reads: stream only the region from the GIAB HG002 2x250 BAM, convert to FASTQ
if [ ! -s "$RAW/HG002_chr20_R1.fastq.gz" ] || [ ! -s "$RAW/HG002_chr20_R2.fastq.gz" ]; then
  echo "[5/5] Extracting reads for the region (streams from NCBI, a few minutes)"
  U="$GIAB/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/HG002.GRCh38.2x250.bam"
  (
    cd "$RAW"
    samtools view -b -F 2304 -@ 4 -o hg002_chr20_10-15Mb.bam "$U" "$REGION"
    samtools collate -u -O hg002_chr20_10-15Mb.bam | samtools fastq -n -1 HG002_chr20_R1.fastq.gz -2 HG002_chr20_R2.fastq.gz -0 /dev/null -s HG002_chr20_singletons.fastq.gz -
    rm -f hg002_chr20_10-15Mb.bam HG002.GRCh38.2x250.bam.bai
  )
else
  echo "[5/5] skip: FASTQ files exist"
fi

n1=$(( $(zcat "$RAW/HG002_chr20_R1.fastq.gz" | wc -l) / 4 ))
n2=$(( $(zcat "$RAW/HG002_chr20_R2.fastq.gz" | wc -l) / 4 ))
echo "R1 reads: $n1   R2 reads: $n2   (expected 707323 each)"
echo "Done."
