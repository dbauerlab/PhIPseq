// bowtie2 index of the combined reference. Was: scripts/build_index.sbatch.
process BUILD_INDEX {
    label 'bowtie2'
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path fasta

    output:
    path 'bowtie2_index', emit: index

    script:
    """
    mkdir -p bowtie2_index
    bowtie2-build --threads ${task.cpus} ${fasta} bowtie2_index/combined
    """
}
