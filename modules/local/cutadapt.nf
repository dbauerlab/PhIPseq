// Paired adapter trimming: -g/-G anchor the library's constant adapters on
// R1/R2; --discard-untrimmed drops a pair unless both mates have their
// adapter (--pair-filter=any, the default). Was: the cutadapt step of
// scripts/run_sample.sh (same flags; -j from params.cutadapt_threads).
process CUTADAPT {
    label 'cutadapt'
    tag "${meta.id}"
    publishDir "${params.outdir}/results/${meta.id}", mode: 'copy', pattern: '*.cutadapt.log',
        saveAs: { fn -> 'cutadapt.log' }

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_R1.trimmed.fastq.gz"), path("${meta.id}_R2.trimmed.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.cutadapt.log"),                                                 emit: log

    script:
    def adapters = params.adapters[meta.library]
    """
    cutadapt -j ${params.cutadapt_threads} \\
      -g ${adapters.R1} -G ${adapters.R2} \\
      --discard-untrimmed \\
      -o ${meta.id}_R1.trimmed.fastq.gz -p ${meta.id}_R2.trimmed.fastq.gz \\
      ${r1} ${r2} \\
      > ${meta.id}.cutadapt.log 2>&1
    """
}
