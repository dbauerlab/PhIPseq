// Count matrix, QC summary, per-group QC figures and top-peptide tables.
// Was: scripts/summarize.sbatch.
include { COUNT_MATRIX; QC_SUMMARY; CORE_QC_FIGURES; COMPLETENESS_FIGURES; EVENNESS_FIGURE;
          OVERVIEW_FIGURE; TOP_VARIABLE_HEATMAP; TOP_ABUNDANT_TABLES } from '../../modules/local/library_qc'

workflow LIBRARY_QC {
    take:
    counts            // [meta, <tc_id>.counts.tsv], one per sample
    cutadapt_logs     // [meta, <tc_id>.cutadapt.log]
    bowtie2_logs      // [meta, <tc_id>.bowtie2.log]
    metadata          // combined_metadata.csv
    samples           // sample sheet
    samples_meta      // sample metadata
    treatment_colors  // JSON treatment -> colour overrides ({} if none)
    groups            // figure groups: ['all', <ip>, ...]

    main:
    COUNT_MATRIX(counts.map { meta, f -> f }.collect(), metadata, samples, samples_meta, treatment_colors)
    matrix = COUNT_MATRIX.out.matrix

    logs = cutadapt_logs.mix(bowtie2_logs).map { meta, f -> f }.collect()
    QC_SUMMARY(matrix, logs, metadata, samples, samples_meta, treatment_colors)

    CORE_QC_FIGURES(groups, matrix, QC_SUMMARY.out.qc, metadata, samples, samples_meta, treatment_colors)
    COMPLETENESS_FIGURES(groups, matrix, metadata, samples, samples_meta, treatment_colors)
    EVENNESS_FIGURE(groups, matrix, metadata, samples, samples_meta, treatment_colors)
    OVERVIEW_FIGURE(groups, matrix, metadata, samples, samples_meta, treatment_colors)
    TOP_VARIABLE_HEATMAP(groups, matrix, metadata, samples, samples_meta, treatment_colors)
    TOP_ABUNDANT_TABLES(matrix, COUNT_MATRIX.out.matrix_filtered, metadata, samples, samples_meta, treatment_colors)
}
