// Count matrix, QC summary, per-group QC figures and top-peptide tables.
// Was: scripts/summarize.sbatch.
include { COUNT_MATRIX; QC_SUMMARY; CORE_QC_FIGURES; BATCH_CORRELATION; COMPLETENESS_FIGURES;
          EVENNESS_FIGURE; OVERVIEW_FIGURE; TOP_VARIABLE_HEATMAP; TOP_ABUNDANT_TABLES;
          TOP_DETECTED_HEATMAPS } from '../../modules/local/library_qc'

workflow LIBRARY_QC {
    take:
    counts            // [meta, <tc_id>.counts.tsv], one per sample
    cutadapt_logs     // [meta, <tc_id>.cutadapt.log]
    bowtie2_logs      // [meta, <tc_id>.bowtie2.log]
    metadata          // combined_metadata.csv
    sample_table      // samples.tsv + sample metadata, in plotting order (sample_metadata.nf)
    plot_config       // figure roles, level orders, colour overrides, groups (JSON)
    groups            // figure groups: ['all', <split_by value>, ...]
    colours           // colour_by columns: [index, column, suffix] maps
    top_detected      // true when --top_detected_control is set

    main:
    COUNT_MATRIX(counts.map { meta, f -> f }.collect(), metadata, sample_table, plot_config)
    matrix = COUNT_MATRIX.out.matrix

    logs = cutadapt_logs.mix(bowtie2_logs).map { meta, f -> f }.collect()
    QC_SUMMARY(matrix, logs, metadata, sample_table, plot_config)

    // Once per figure group and colour_by column.
    CORE_QC_FIGURES(groups, colours, matrix, QC_SUMMARY.out.qc, metadata, sample_table, plot_config)
    COMPLETENESS_FIGURES(groups, colours, matrix, metadata, sample_table, plot_config)
    EVENNESS_FIGURE(groups, colours, matrix, metadata, sample_table, plot_config)
    OVERVIEW_FIGURE(groups, colours, matrix, metadata, sample_table, plot_config)
    // Once per figure group, one colour strip per colour_by column.
    BATCH_CORRELATION(groups, matrix, metadata, sample_table, plot_config)
    TOP_VARIABLE_HEATMAP(groups, matrix, metadata, sample_table, plot_config)
    TOP_ABUNDANT_TABLES(matrix, COUNT_MATRIX.out.matrix_filtered, metadata, sample_table, plot_config)
    // Once per figure group, one heatmap per treatment (optional step).
    if (top_detected) TOP_DETECTED_HEATMAPS(groups, matrix, metadata, sample_table, plot_config)
}
