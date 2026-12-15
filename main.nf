params.reads    = "${projectDir}/data/raw/HG002_chr20_R{1,2}.fastq.gz"
params.refdir   = "${projectDir}/data/reference"
params.truthdir = "${projectDir}/data/truth"
params.gff      = "${projectDir}/data/reference/chr20.ensembl116.gff3.gz"
params.sample   = "HG002_chr20"
params.region   = "chr20:10000000-15000000"
params.outdir   = "${projectDir}/results_nf"

process ALIGN {
    publishDir params.outdir, mode: 'copy'
    cpus 8
    tag "$sample"

    input:
    tuple val(sample), path(reads)
    path ref_files

    output:
    tuple val(sample), path("${sample}.sorted.bam"), path("${sample}.sorted.bam.bai")

    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:HG002\\tSM:HG002\\tPL:ILLUMINA\\tLB:lib1' chr20.fa ${reads[0]} ${reads[1]} | samtools sort -@ 4 -o ${sample}.sorted.bam -
    samtools index ${sample}.sorted.bam
    """
}

process MARKDUP {
    publishDir params.outdir, mode: 'copy'
    tag "$sample"

    input:
    tuple val(sample), path(bam), path(bai)

    output:
    tuple val(sample), path("${sample}.dedup.bam"), path("${sample}.dedup.bai"), emit: dedup
    path "${sample}.dup_metrics.txt", emit: metrics

    script:
    """
    gatk --java-options "-Xmx4g" MarkDuplicates \\
        -I ${bam} \\
        -O ${sample}.dedup.bam \\
        -M ${sample}.dup_metrics.txt \\
        --CREATE_INDEX true
    """
}

process CALL {
    publishDir params.outdir, mode: 'copy'
    cpus 4
    tag "$sample"

    input:
    tuple val(sample), path(bam), path(bai)
    path ref_files

    output:
    tuple val(sample), path("${sample}.raw.vcf.gz"), path("${sample}.raw.vcf.gz.tbi")

    script:
    """
    gatk --java-options "-Xmx4g" HaplotypeCaller \\
        -R chr20.fa \\
        -I ${bam} \\
        -L ${params.region} \\
        -O ${sample}.raw.vcf.gz \\
        --native-pair-hmm-threads ${task.cpus}
    """
}

process BENCH {
    publishDir params.outdir, mode: 'copy'
    cpus 4
    tag "$sample"

    input:
    tuple val(sample), path(vcf), path(tbi)
    path truth_files
    path ref_files

    output:
    path "${sample}_vcfeval"

    script:
    """
    rtg format -o chr20.sdf chr20.fa
    rtg RTG_MEM=4G vcfeval \\
        -b truth_chr20_10-15Mb.vcf.gz \\
        -c ${vcf} \\
        -t chr20.sdf \\
        -e confident_chr20_10-15Mb.bed \\
        -o ${sample}_vcfeval \\
        --threads ${task.cpus}
    """
}

process ANNOTATE {
    publishDir params.outdir, mode: 'copy'
    tag "$sample"

    input:
    tuple val(sample), path(vcf), path(tbi)
    path ref_files
    path gff

    output:
    tuple val(sample), path("${sample}.csq.vcf.gz"), path("${sample}.csq.vcf.gz.tbi")

    script:
    """
    bcftools csq -f chr20.fa -g ${gff} -p a --ncsq 64 ${vcf} -Oz -o ${sample}.csq.vcf.gz
    bcftools index -t ${sample}.csq.vcf.gz
    """
}

workflow {
    reads_ch = channel.fromFilePairs(params.reads).map { id, files -> tuple(params.sample, files) }
    ref_ch   = channel.value(files("${params.refdir}/chr20.{fa*,dict}"))
    truth_ch = channel.value(files("${params.truthdir}/*10-15Mb*"))
    gff_ch   = channel.value(file(params.gff))

    ALIGN(reads_ch, ref_ch)
    MARKDUP(ALIGN.out)
    CALL(MARKDUP.out.dedup, ref_ch)
    BENCH(CALL.out, truth_ch, ref_ch)
    ANNOTATE(CALL.out, ref_ch, gff_ch)
}
