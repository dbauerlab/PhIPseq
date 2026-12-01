// Aggregation, QC tables and QC figures. Was: scripts/summarize.sbatch
// (summarize.py, completeness_figures.py, evenness_summary_figure.py,
// overview_figure.py, top_peptides.py). The figure processes run once per
// figure group ("all" + one per ip), each drawing what the old scripts drew
// for that group inside their loop.
//
// Every tool's stderr (progress messages, the matrix-filter report, the QC
// table, "Skipping PCA ..." and missing-log warnings) is kept as
// <outdir>/logs/<process>/<name>.log as well as in the task's .command.err.

// Options every bin/ figure tool takes: the sample sheets, peptide metadata,
// treatment colour overrides and the legend anchor.
def sampleArgs(samples, samples_meta, metadata, treatment_colors) {
    "--samples ${samples} --samples-meta ${samples_meta} --metadata ${metadata} " +
    "--treatment-colors ${treatment_colors} --legend-bbox-anchor ${params.legend_bbox_anchor.join(' ')}"
}

// The three low-count filtering thresholds.
def filterArgs() {
    "--coverage-min-count ${params.coverage_min_count} " +
    "--matrix-filter-min-count ${params.matrix_filter_min_count} " +
    "--matrix-filter-min-samples ${params.matrix_filter_min_samples}"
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
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'count_matrix.csv',          emit: matrix
    path 'count_matrix_filtered.csv', emit: matrix_filtered
    path 'filter_report.csv',         emit: filter_report
    path 'count_matrix.log',          emit: log

    script:
    sampleLayout('counts', 'counts.tsv', 'counts.tsv') +
    logged("summarize.py count-matrix ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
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
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'qc_summary.csv', emit: qc
    path 'qc_summary.log', emit: log

    script:
    sampleLayout('logs', 'cutadapt.log', 'cutadapt.log') +
    sampleLayout('logs', 'bowtie2.log', 'bowtie2.log') +
    logged("summarize.py qc-summary ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--sample-dir samples --count-matrix ${matrix}", 'qc_summary.log')
}

process CORE_QC_FIGURES {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/core_qc_figures", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path qc
    path metadata
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${group}.log", emit: log

    script:
    logged("summarize.py core-figures ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--count-matrix ${matrix} --qc-summary ${qc} --group '${group}' " +
           "--xtick-rotation ${params.xtick_rotation} --heatmap-tick-fontsize ${params.heatmap_tick_fontsize} " +
           "--pca-n-top-variable-peptides ${params.pca_n_top_variable_peptides}", "${group}.log")
}

process COMPLETENESS_FIGURES {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/completeness_figures", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${group}.log", emit: log

    script:
    logged("completeness_figures.py ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--xtick-rotation ${params.xtick_rotation} --detection-histogram-ncols ${params.detection_histogram_ncols}",
           "${group}.log")
}

process EVENNESS_FIGURE {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/evenness_figure", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${group}.log", emit: log

    script:
    logged("evenness_figure.py ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--outlier-threshold ${params.outlier_threshold} --xtick-rotation ${params.xtick_rotation}",
           "${group}.log")
}

process OVERVIEW_FIGURE {
    label 'python'
    tag "${group}"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: 'figures/**'
    publishDir "${params.outdir}/logs/overview_figure", mode: 'copy', pattern: '*.log'

    input:
    each group
    path matrix
    path metadata
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'figures/**', type: 'file', emit: figures
    path "${group}.log", emit: log

    script:
    logged("overview_figure.py ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--outlier-threshold ${params.outlier_threshold} --xtick-rotation ${params.xtick_rotation}",
           "${group}.log")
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
    path samples
    path samples_meta
    path treatment_colors

    output:
    // optional: no heatmap for a group whose samples span several libraries.
    path 'figures/**', type: 'file', emit: figures, optional: true
    path "${group}.log", emit: log

    script:
    logged("top_peptides.py heatmap ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--count-matrix ${matrix} --group '${group}' " +
           "--heatmap-n-top-variable-peptides ${params.heatmap_n_top_variable_peptides} " +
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
    path samples
    path samples_meta
    path treatment_colors

    output:
    path 'top_abundant_peptides*.csv', emit: tables
    path 'top_abundant_tables.log',    emit: log

    script:
    logged("top_peptides.py tables ${sampleArgs(samples, samples_meta, metadata, treatment_colors)} ${filterArgs()} " +
           "--count-matrix ${matrix} --count-matrix-filtered ${matrix_filtered} " +
           "--top-abundant-n-peptides ${params.top_abundant_n_peptides}", 'top_abundant_tables.log')
}
