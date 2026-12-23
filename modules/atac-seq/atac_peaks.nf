include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process ATAC_PEAKS {
    // As CALL_PEAKS: MACS3 bounds its threads and peak workers to --threads.
    cpus 4
    // MACS3 holds every fragment, so memory follows the read count, which per GB of BAM varies
    // with the library (14-26M reads per GB in Sorghum). On Perlmutter, 6 of 24 Sorghum samples
    // ran out of memory at 1.5 GB plus 0.30 per GB of BAM (2.5 GB at 59M reads, 4.9 GB at 170M);
    // their retries, with twice that, succeeded. Of 715 Arabidopsis samples at 1.5 GB plus 0.6 per
    // GB, 6 of 1.5-2.9 GB of BAM ran out, and their retries peaked at up to 6.3 GB (2.2 per GB
    // over 1.5); BAMs of 5.7 and 6.3 GB peaked at 3.9 GB at most. MACS3 takes seconds, so the
    // trace's sampled peak_rss understates its memory; the failures do not. Allow 2 GB plus 2.5
    // per GB, which Perlmutter's shared QOS charges no more than the 4 CPUs (7.4 GB, with the
    // profile's 512 MB) up to 1.9 GB of BAM, 97% of those samples.
    memory { oomMemoryOf(task, 2.GB + 1.B * (2.5 * bam.size()).toLong()) }
    time { retryTimeOf(task, 10.min + 30.s * bam.size() / 1e9) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_MACS3_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}" }, mode: 'copy',
        pattern: '*.macs3*'
    input:
    tuple val(meta), path(bam), path(bai)
    output:
    tuple val(meta), path("${meta.id}.macs3_peaks.narrowPeak.gz"), emit: peaks
    tuple val(meta), path("${meta.id}.macs3*"), emit: results
    script:
    // BAMPE peaks over whole unshifted fragments. Duplicates were already removed, so keep the rest.
    """
    macs3 callpeak -t '${bam}' -f BAMPE -g ${meta.nuclear_size} -q 0.01 --keep-dup all \\
        -n '${meta.id}.macs3' --threads ${task.cpus}
    gzip -f '${meta.id}.macs3_peaks.narrowPeak'
    """
    stub:
    """
    printf 'chr1\\t100\\t200\\tpeak1\\t100\\t.\\t1\\t2\\t3\\t50\\n' | gzip > '${meta.id}.macs3_peaks.narrowPeak.gz'
    touch '${meta.id}.macs3_peaks.xls'
    """
}
