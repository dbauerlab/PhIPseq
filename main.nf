#!/usr/bin/env nextflow
// PhIP-seq library QC pipeline: raw paired-end FASTQ -> per-peptide counts ->
// count matrix, QC summary, QC figures and top-peptide tables.
//
//   nextflow run main.nf -profile crick -params-file params.yaml
//
// See docs/usage.md for parameters and outputs.

include { buildSamplePlan   } from './subworkflows/local/sample_metadata'
include { PREPARE_REFERENCE } from './subworkflows/local/prepare_reference'
include { PROCESS_SAMPLES   } from './subworkflows/local/process_samples'
include { LIBRARY_QC        } from './subworkflows/local/library_qc'

// Check params and both sample sheets before anything is submitted. Applies
// the same rules the bin/ tools enforce (so failures surface at start-up,
// not after alignment) plus pipeline-level ones.
// Returns [sample sheet rows, sample plan (see buildSamplePlan in
// subworkflows/local/sample_metadata.nf)].
def validateInputs() {
    def errors = []
    def required = ['samples', 'samples_meta', 'fastq_dir', 'outdir']
    if (!params.bowtie2_index) required += ['cov_xlsx', 'vir3_csv']
    required.each { if (!params[it]) errors << "--${it} is required" }
    if (params.bowtie2_index && !params.reference_metadata)
        errors << '--reference_metadata is required with --bowtie2_index'
    if (errors) error("Invalid parameters:\n  " + errors.join('\n  '))

    // Never publish into a protected directory (e.g. the comparison baseline).
    def outdir = file(params.outdir).toAbsolutePath().normalize()
    params.protect_dirs.each { d ->
        def p = file(d).toAbsolutePath().normalize()
        if (outdir.startsWith(p) || p.startsWith(outdir))
            errors << "--outdir ${outdir} overlaps protected directory ${p}"
    }

    // Sample sheet: tab-separated tc_id, library, sample_prefix.
    def rows = file(params.samples, checkIfExists: true).splitCsv(header: true, sep: '\t')
    if (!rows) errors << "${params.samples} has no samples"
    def missing_cols = ['tc_id', 'library', 'sample_prefix'].findAll { !(it in (rows ? rows[0].keySet() : [])) }
    if (missing_cols) errors << "${params.samples} lacks column(s): ${missing_cols.join(', ')}"
    def dup_ids = rows*.tc_id.countBy { it }.findAll { k, v -> v > 1 }.keySet()
    if (dup_ids) errors << "duplicate tc_id in ${params.samples}: ${dup_ids.join(', ')}"
    rows.findAll { !(it.library in params.adapters.keySet()) }.each {
        errors << "${it.tc_id}: library '${it.library}' has no adapters (known: ${params.adapters.keySet().join(', ')})"
    }

    if (errors) error("Invalid inputs:\n  " + errors.join('\n  '))

    // Sample metadata (any columns) and the plot roles: cleaned, checked and
    // written as the sample table + plot config the figure tools read.
    def plan = buildSamplePlan(rows, rows[0].keySet() as List, errors)
    if (errors) error("Invalid inputs:\n  " + errors.join('\n  '))

    // FASTQ lane files for every sample, checked now rather than when the
    // channel is consumed.
    rows.each { r ->
        def r1 = laneFiles(r.sample_prefix, 'R1')
        def r2 = laneFiles(r.sample_prefix, 'R2')
        def lanes1 = r1.collect { laneOf(it, r.sample_prefix) }
        def lanes2 = r2.collect { laneOf(it, r.sample_prefix) }
        if (!r1) errors << "${r.tc_id}: no FASTQ for ${params.fastq_dir}/${r.sample_prefix}_<lane>_R1_001.fastq.gz"
        else if (lanes1 != lanes2) errors << "${r.tc_id}: R1 lanes ${lanes1} differ from R2 lanes ${lanes2}"
        r.r1 = r1
        r.r2 = r2
        r.lanes = lanes1
    }
    if (errors) error("Invalid inputs:\n  " + errors.join('\n  '))

    return [rows, plan]
}

// A sample's FASTQ files for one mate, one per lane, in lane order. With
// --lanes, exactly those lanes (each must exist); otherwise every lane found
// for the sample (<prefix>_L###_<mate>_001.fastq.gz), sorted. Samples in one
// run can differ: in PhIP_Seq1, 29 samples are on L001-L003 and two on L006.
def laneFiles(prefix, mate) {
    if (params.lanes) {
        return params.lanes.collect { lane -> file("${params.fastq_dir}/${prefix}_${lane}_${mate}_001.fastq.gz") }
                           .findAll { it.exists() }
                           .with { it.size() == params.lanes.size() ? it : [] }
    }
    return files("${params.fastq_dir}/${prefix}_L[0-9][0-9][0-9]_${mate}_001.fastq.gz").sort { it.name }
}

// The lane ("L001") of a lane file name <prefix>_<lane>_<mate>_001.fastq.gz.
def laneOf(f, prefix) {
    f.name.substring(prefix.length() + 1).tokenize('_')[0]
}

workflow {
    def (rows, plan) = validateInputs()
    log.info "PhIP-seq QC: ${rows.size()} samples, figure groups ${plan.groups.join(', ')}, outdir ${params.outdir}"
    log.info "  figures: ${plan.summary}"
    if (plan.top_detected) log.info "  top-detected heatmaps: ${plan.top_detected}"

    rows.groupBy { it.lanes.join('+') }.each { lanes, rs ->
        log.info "  lanes ${lanes}: ${rs.size()} sample(s) (${rs*.tc_id.join(', ')})"
    }

    // [meta, [R1 lane files], [R2 lane files]], in lane order.
    reads = Channel.fromList(rows).map { r -> [[id: r.tc_id, library: r.library], r.r1, r.r2] }

    PREPARE_REFERENCE()
    PROCESS_SAMPLES(reads, PREPARE_REFERENCE.out.index)
    LIBRARY_QC(
        PROCESS_SAMPLES.out.counts,
        PROCESS_SAMPLES.out.cutadapt_log,
        PROCESS_SAMPLES.out.bowtie2_log,
        PREPARE_REFERENCE.out.metadata,
        plan.table,
        plan.config,
        plan.groups,
        plan.colours,
        plan.top_detected != null,
    )
}
