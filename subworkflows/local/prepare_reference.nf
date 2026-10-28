// Combined peptide reference + bowtie2 index, or an existing pair reused via
// --bowtie2_index / --reference_metadata.
include { BUILD_REFERENCE } from '../../modules/local/build_reference'
include { BUILD_INDEX     } from '../../modules/local/build_index'

workflow PREPARE_REFERENCE {
    main:
    if (params.bowtie2_index) {
        index    = Channel.value(file(params.bowtie2_index, type: 'dir', checkIfExists: true))
        metadata = Channel.value(file(params.reference_metadata, checkIfExists: true))
    } else {
        BUILD_REFERENCE(file(params.cov_xlsx, checkIfExists: true), file(params.vir3_csv, checkIfExists: true))
        BUILD_INDEX(BUILD_REFERENCE.out.fasta)
        index    = BUILD_INDEX.out.index
        metadata = BUILD_REFERENCE.out.metadata
    }

    emit:
    index
    metadata
}
