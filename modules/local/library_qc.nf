// Aggregation, QC tables and QC figures. Was: scripts/summarize.sbatch
// (summarize.py, completeness_figures.py, evenness_summary_figure.py,
// overview_figure.py, top_peptides.py). The figure processes run once per
// figure group ("all" + one per split_by value); most also run once per
// colour_by column, the heatmaps once per group with a strip per column.
//
// Every tool's stderr (progress messages, the matrix-filter report, the QC
// table, "Skipping PCA ..." and missing-log warnings) is kept as
// <outdir>/logs/<process>/<name>.log as well as in the task's .command.err.

// Options every bin/ tool takes: the sample table, plot config, peptide
// metadata and the legend anchor.
def sampleArgs(sample_table, plot_config, metadata) {
    "--sample-table ${sample_table} --plot-config ${plot_config} --metadata ${metadata} " +
    "--legend-bbox-anchor ${params.legend_bbox_anchor.join(' ')}"
}

// The three low-count filtering thresholds.
def filterArgs() {
    "--coverage-min-count ${params.coverage_min_count} " +
    "--matrix-filter-min-count ${params.matrix_filter_min_count} " +
    "--matrix-filter-min-samples ${params.matrix_filter_min_samples}"
}

// A per-colour task's name, for its log file: the group, plus the colour
// column's file-name suffix ("" with one colour_by column, else "_by_<col>").
def taskName(group, colour) {
    "${group}${colour.suffix}"
}

// Run a command with its stderr saved to <log>, echoed back to the task's
// stderr too, and the command's exit status preserved.
def logged(cmd, log) {
    "${cmd} 2> ${log} || { status=\$?; cat ${log} >&2; exit \$status; }\ncat ${log} >&2"
}

// The bin/ tools read per-sample files as <dir>/<tc_id>/<name>; Nextflow
// stages them flat as <tc_id>.<suffix>. Recreate the folder layout with
// symlinks (the tools only read these files).
def sampleLayout(stage_dir, suffix, name) {
    """
    for f in ${stage_dir}/*.${suffix}; do
        id=\$(basename "\$f" .${suffix})
        mkdir -p "samples/\$id"
        ln -s "../../\$f" "samples/\$id/${name}"
    done
    """
}

process COUNT_MATRIX {
    label 'python'
    publishDir "${params.outdir}/results", mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/logs/count_matrix", mode: 'copy', pattern: '*.log'

    input:
    path counts, stageAs: 'counts/*'
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'count_matrix.csv',          emit: matrix
    path 'count_matrix_filtered.csv', emit: matrix_filtered
    path 'filter_report.csv',         emit: filter_report
    path 'sample_metadata.csv',       emit: sample_metadata
    path 'count_matrix.log',          emit: log

    script:
    // The sample table is published as results/sample_metadata.csv.
    "cp ${sample_table} sample_metadata.csv\n" +
    sampleLayout('counts', 'counts.tsv', 'counts.tsv') +
    logged("summarize.py count-matrix ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--sample-dir samples", 'count_matrix.log')
}

process QC_SUMMARY {
    label 'python'
    publishDir "${params.outdir}/results", mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/logs/qc_summary", mode: 'copy', pattern: '*.log'

    input:
    path matrix
    path logs, stageAs: 'logs/*'
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'qc_summary.csv', emit: qc
    path 'qc_summary.log', emit: log

    script:
    sampleLayout('logs', 'cutadapt.log', 'cutadapt.log') +
    sampleLayout('logs', 'bowtie2.log', 'bowtie2.log') +
    logged("summarize.py qc-summary ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--sample-dir samples --count-matrix ${matrix}", 'qc_summary.log')
}

process CORE_QC_FIGURES {
    label 'python'
    tag "${group} ${colour.column}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/core_qc_figures", mode: 'copy', pattern: '*.log'

    input:
    each group
    each colour
    path matrix
    path qc
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${taskName(group, colour)}.log", emit: log

    script:
    logged("summarize.py core-figures ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --qc-summary ${qc} --group '${group}' --colour-index ${colour.index} " +
           "--xtick-rotation ${params.xtick_rotation} " +
           "--pca-n-top-variable-peptides ${params.pca_n_top_variable_peptides}", "${taskName(group, colour)}.log")
}

process BATCH_CORRELATION {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/batch_correlation", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${group}.log", emit: log

    script:
    logged("summarize.py batch-correlation ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--heatmap-tick-fontsize ${params.heatmap_tick_fontsize}", "${group}.log")
}

process COMPLETENESS_FIGURES {
    label 'python'
    tag "${group} ${colour.column}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/completeness_figures", mode: 'copy', pattern: '*.log'

    input:
    each group
    each colour
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${taskName(group, colour)}.log", emit: log

    script:
    logged("completeness_figures.py ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' --colour-index ${colour.index} " +
           "--xtick-rotation ${params.xtick_rotation} --detection-histogram-ncols ${params.detection_histogram_ncols}",
           "${taskName(group, colour)}.log")
}

process EVENNESS_FIGURE {
    label 'python'
    tag "${group} ${colour.column}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/evenness_figure", mode: 'copy', pattern: '*.log'

    input:
    each group
    each colour
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${taskName(group, colour)}.log", emit: log

    script:
    logged("evenness_figure.py ${sampleArgs(sample_table, plot_config, metadata)} " +
           "--count-matrix ${matrix} --group '${group}' --colour-index ${colour.index} " +
           "--outlier-threshold ${params.outlier_threshold} --xtick-rotation ${params.xtick_rotation}",
           "${taskName(group, colour)}.log")
}

process OVERVIEW_FIGURE {
    label 'python'
    tag "${group} ${colour.column}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/overview_figure", mode: 'copy', pattern: '*.log'

    input:
    each group
    each colour
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${taskName(group, colour)}.log", emit: log

    script:
    logged("overview_figure.py ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' --colour-index ${colour.index} " +
           "--outlier-threshold ${params.outlier_threshold} --xtick-rotation ${params.xtick_rotation}",
           "${taskName(group, colour)}.log")
}

process TOP_VARIABLE_HEATMAP {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/top_variable_heatmap", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    // optional: no heatmap for a group whose samples span several libraries.
    path 'figures/**', type: 'file', emit: figures, optional: true
    path "${group}.log", emit: log

    script:
    logged("top_peptides.py heatmap ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--heatmap-n-top-variable-peptides ${params.heatmap_n_top_variable_peptides} " +
           "--heatmap-tick-fontsize ${params.heatmap_tick_fontsize}", "${group}.log")
}

process TOP_DETECTED_HEATMAPS {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/top_detected_heatmaps", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    // optional: a group with no control samples (or no treatments) draws nothing.
    path 'figures/**', type: 'file', emit: figures, optional: true
    path "${group}.log", emit: log

    script:
    logged("top_peptides.py detected ${sampleArgs(sample_table, plot_config, metadata)} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--top-detected-n-peptides ${params.top_detected_n_peptides} " +
           "--heatmap-tick-fontsize ${params.heatmap_tick_fontsize}", "${group}.log")
}

process TOP_ABUNDANT_TABLES {
    label 'python'
    publishDir "${params.outdir}/results", mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/logs/top_abundant_tables", mode: 'copy', pattern: '*.log'

    input:
    path matrix
    path matrix_filtered
    path metadata
    path sample_table, stageAs: 'sample_table.csv'
    path plot_config, stageAs: 'plot_config.json'

    output:
    path 'top_abundant_peptides*.csv', emit: tables
    path 'top_abundant_tables.log',    emit: log

    script:
    logged("top_peptides.py tables ${sampleArgs(sample_table, plot_config, metadata)} ${filterArgs()} " +
           "--count-matrix ${matrix} --count-matrix-filtered ${matrix_filtered} " +
           "--top-abundant-n-peptides ${params.top_abundant_n_peptides}", 'top_abundant_tables.log')
}
