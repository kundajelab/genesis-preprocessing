include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process ATAC_TRACKS {
    // As DAP-seq's TRACKS: bamCoverage runs 1.7x as fast on 4 CPUs as on 2.
    cpus 4
    // On Perlmutter, 24 Sorghum samples peaked at 2.9 GB of 3, whatever the BAM size: samtools
    // sort's 512 MB per thread, plus bamCoverage. Allow 1.5 GB more than the sort's buffers.
    memory { oomMemoryOf(task, 1.5.GB + 512.MB * task.cpus) }
    // On Perlmutter with 4 CPUs, 24 Sorghum BAMs (0.13-11.9 GB; 0.73 Gbp genome) took at most 0.14
    // hours per GB (50 minutes for 6.0 GB; 64 for the largest). Allow 10 minutes plus 0.25 hours
    // per Gbp and 0.2 per GB of BAM, at 4 CPUs' speed.
    time {
        def hours = (0.25 * meta.genome_size + 0.2 * bam.size()) / 1e9
        retryTimeOf(task, (10.min + 1.h * hours) * 4 / task.cpus)
    }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_DEEPTOOLS_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}" }, mode: 'copy',
        pattern: '*.bw'
    input:
    tuple val(meta), path(bam), path(bai)
    output:
    tuple val(meta), path("${meta.id}.cuts.counts.bw"), emit: cuts
    script:
    // Tn5 cut sites shifted +4/-4, as ChromBPNet counts them (Pampari et al., bioRxiv
    // 2024.12.25.630221): BED0 start + 4 of a forward read, end - 5 of a reverse one, the end
    // taken from its span on the reference (workflows/bin/atac-cuts). Each cut is a 1-base
    // alignment, as SCATAC_TRACKS writes them, so bulk and single-cell tracks count the same way.
    // Raw counts per base.
    """
    export MPLCONFIGDIR="\$PWD/.matplotlib"
    # bamCoverage's temporary files go in the task's folder, not a /tmp that may be held in memory.
    export TMPDIR="\$PWD/tmp"
    mkdir -p "\$MPLCONFIGDIR" "\$TMPDIR"
    samtools view -h '${bam}' | atac-cuts \\
        | samtools sort -@ ${task.cpus} -m 512M -o '${meta.id}.cuts.bam' -
    samtools index -@ ${task.cpus} '${meta.id}.cuts.bam'
    bamCoverage -b '${meta.id}.cuts.bam' -o '${meta.id}.cuts.counts.bw' --binSize 1 \\
        --normalizeUsing None -p ${task.cpus}
    # Work folders stay on scratch until the run is cleaned up; only the bigWig is needed.
    rm '${meta.id}.cuts.bam' '${meta.id}.cuts.bam.bai'
    """
    stub:
    """
    touch '${meta.id}.cuts.counts.bw'
    """
}
