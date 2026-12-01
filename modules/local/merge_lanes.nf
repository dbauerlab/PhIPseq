// Concatenate a sample's lane FASTQs per mate (concatenated gzip is still
// valid gzip), or take the first N read pairs for a dev/test subsample.
// Was: merge_mate() in scripts/run_sample.sh. Only runs when there is
// something to do: a single-lane full run passes its FASTQs straight on.
process MERGE_LANES {
    tag "${meta.id}"

    input:
    tuple val(meta), path(r1_lanes, stageAs: 'lanes_R1/*'), path(r2_lanes, stageAs: 'lanes_R2/*')

    output:
    tuple val(meta), path("${meta.id}_R1.merged.fastq.gz"), path("${meta.id}_R2.merged.fastq.gz"), emit: reads

    script:
    // Lane files arrive in lane order (main.nf sorts them, or follows --lanes).
    def r1 = r1_lanes instanceof List ? r1_lanes.join(' ') : r1_lanes
    def r2 = r2_lanes instanceof List ? r2_lanes.join(' ') : r2_lanes
    def n_lines = params.subsample_reads * 4
    if (params.subsample_reads > 0)
        // zcat is killed by SIGPIPE (exit 141) when head stops reading early;
        // that is expected here, so only a non-0/141 zcat status is an error.
        // (The old run_sample.sh failed in this case under pipefail.)
        """
        for pair in "R1 ${r1}" "R2 ${r2}"; do
            set -- \$pair; mate=\$1; shift
            set +o pipefail
            zcat "\$@" | head -n ${n_lines} | gzip > ${meta.id}_\${mate}.merged.fastq.gz
            status=("\${PIPESTATUS[@]}")
            set -o pipefail
            if { [ "\${status[0]}" -ne 0 ] && [ "\${status[0]}" -ne 141 ]; } || [ "\${status[1]}" -ne 0 ] || [ "\${status[2]}" -ne 0 ]; then
                echo "subsampling \$mate failed: zcat/head/gzip exit \${status[*]}" >&2; exit 1
            fi
        done
        """
    else
        """
        cat ${r1} > ${meta.id}_R1.merged.fastq.gz
        cat ${r2} > ${meta.id}_R2.merged.fastq.gz
        """
}
