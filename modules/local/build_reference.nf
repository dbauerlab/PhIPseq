// Combined peptide reference (FASTA + metadata) from the two library design
// files. Was: scripts/build_reference.py.
process BUILD_REFERENCE {
    label 'python'
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path cov_xlsx
    path vir3_csv

    output:
    path 'combined_peptides.fasta', emit: fasta
    path 'combined_metadata.csv',   emit: metadata

    script:
    """
    build_reference.py \\
        --cov-xlsx ${cov_xlsx} \\
        --vir3-csv ${vir3_csv} \\
        --cov-anchor-5 ${params.cov_anchor_5} \\
        --cov-anchor-3 ${params.cov_anchor_3} \\
        --vir3-anchor-5 ${params.vir3_anchor_5} \\
        --vir3-anchor-3 ${params.vir3_anchor_3} \\
        --min-vir3-insert-len ${params.min_vir3_insert_len}
    """
}
