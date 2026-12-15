params.reads  = "${projectDir}/data/raw/HG002_chr20_R{1,2}.fastq.gz"
params.ref    = "${projectDir}/data/reference/chr20.fa"
params.sample = "HG002_chr20"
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
    tuple val(sample), path("${sample}.dedup.bam"), path("${sample}.dedup.bai")
    path "${sample}.dup_metrics.txt"

    script:
    """
    gatk --java-options "-Xmx4g" MarkDuplicates \\
        -I ${bam} \\
        -O ${sample}.dedup.bam \\
        -M ${sample}.dup_metrics.txt \\
        --CREATE_INDEX true
    """
}

workflow {
    reads_ch = channel.fromFilePairs(params.reads).map { id, files -> tuple(params.sample, files) }
    ref_ch   = channel.value(files("${params.ref}*"))
    ALIGN(reads_ch, ref_ch)
    MARKDUP(ALIGN.out)
}
