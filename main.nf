params.reads  = "${projectDir}/data/raw/HG002_chr20_R{1,2}.fastq.gz"
params.refdir = "${projectDir}/data/reference"
params.sample = "HG002_chr20"
params.region = "chr20:10000000-15000000"
params.outdir = "${projectDir}/results_nf"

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

workflow {
    reads_ch = channel.fromFilePairs(params.reads).map { id, files -> tuple(params.sample, files) }
    ref_ch   = channel.value(files("${params.refdir}/chr20.{fa*,dict}"))
    ALIGN(reads_ch, ref_ch)
    MARKDUP(ALIGN.out)
    CALL(MARKDUP.out.dedup, ref_ch)
}
