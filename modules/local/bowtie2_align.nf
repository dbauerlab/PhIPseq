// Paired-end alignment to the combined reference; unaligned pairs are not
// written (--no-unal). Was: the bowtie2 step of scripts/run_sample.sh (same
// flags; -p from params.bowtie_threads). The SAM stream that used to go
// straight into `samtools view -F 4 -f 64` is kept as a BAM instead, and
// COUNT_PEPTIDES applies that filter -- the same records are counted.
process BOWTIE2_ALIGN {
    label 'bowtie2_samtools'
    tag "${meta.id}"
    publishDir "${params.outdir}/results/${meta.id}", mode: 'copy',
        saveAs: { fn -> fn.endsWith('.bowtie2.log') ? 'bowtie2.log' : (params.save_bam ? fn : null) }

    input:
    tuple val(meta), path(r1), path(r2)
    path index

    output:
    tuple val(meta), path("${meta.id}.bam"),         emit: bam
    tuple val(meta), path("${meta.id}.bowtie2.log"), emit: log

    script:
    """
    bowtie2 -p ${params.bowtie_threads} -x ${index}/combined \\
      -1 ${r1} -2 ${r2} \\
      --no-unal \\
      2> ${meta.id}.bowtie2.log \\
      | samtools view -b -o ${meta.id}.bam -
    """
}
