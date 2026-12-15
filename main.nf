params.reads  = "${projectDir}/data/raw/HG002_chr20_R{1,2}.fastq.gz"
params.ref    = "${projectDir}/data/reference/chr20.fa"
params.outdir = "${projectDir}/results_nf"
params.sample = "HG002_chr20"

process ALIGN {
    publishDir params.outdir, mode: 'copy'
    cpus 8
    tag "$sample"

    input:
    tuple val(sample), path(reads)
    path ref_files

    output:
    path "${sample}.sorted.bam"
    path "${sample}.sorted.bam.bai"

    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:HG002\\tSM:HG002\\tPL:ILLUMINA\\tLB:lib1' chr20.fa ${reads[0]} ${reads[1]} | samtools sort -@ 4 -o ${sample}.sorted.bam -
    samtools index ${sample}.sorted.bam
    """
}

workflow {
    reads_ch = channel.fromFilePairs(params.reads).map { id, files -> tuple(params.sample, files) }
    ref_ch   = channel.value(files("${params.ref}*"))
    ALIGN(reads_ch, ref_ch)
}
