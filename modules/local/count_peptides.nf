// Reads per peptide: keep mapped records that are mate 1 (-F 4 -f 64), i.e.
// one record per fragment whose mate 1 aligned (concordant, discordant or
// mate-1-only), then count them per reference name (column 3). Was: the
// counting pipe at the end of scripts/run_sample.sh.
process COUNT_PEPTIDES {
    label 'samtools'
    tag "${meta.id}"
    publishDir "${params.outdir}/results/${meta.id}", mode: 'copy', saveAs: { fn -> 'counts.tsv' }

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.counts.tsv"), emit: counts

    script:
    """
    samtools view -F 4 -f 64 ${bam} \\
      | cut -f3 \\
      | sort | uniq -c | awk '{print \$2"\\t"\$1}' > ${meta.id}.counts.tsv
    """
}
