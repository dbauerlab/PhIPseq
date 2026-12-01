// Per sample: merge lanes -> trim -> align -> count. Was: scripts/run_sample.sh.
include { MERGE_LANES    } from '../../modules/local/merge_lanes'
include { CUTADAPT       } from '../../modules/local/cutadapt'
include { BOWTIE2_ALIGN  } from '../../modules/local/bowtie2_align'
include { COUNT_PEPTIDES } from '../../modules/local/count_peptides'

workflow PROCESS_SAMPLES {
    take:
    reads   // [meta, [R1 lane files], [R2 lane files]], lanes in params.lanes order
    index   // bowtie2 index directory (value channel)

    main:
    // A single-lane full run has nothing to merge: its FASTQs go straight to
    // cutadapt (byte-identical to the old copy, without the extra GBs).
    reads
        .branch { meta, r1, r2 ->
            merge:  params.subsample_reads > 0 || r1.size() > 1
            single: true
        }
        .set { by_lanes }
    MERGE_LANES(by_lanes.merge)
    merged = MERGE_LANES.out.reads.mix(by_lanes.single.map { meta, r1, r2 -> [meta, r1[0], r2[0]] })

    CUTADAPT(merged)
    BOWTIE2_ALIGN(CUTADAPT.out.reads, index)
    COUNT_PEPTIDES(BOWTIE2_ALIGN.out.bam)

    emit:
    counts       = COUNT_PEPTIDES.out.counts
    cutadapt_log = CUTADAPT.out.log
    bowtie2_log  = BOWTIE2_ALIGN.out.log
}
