include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process SCATAC_PEAKS {
    // As CALL_PEAKS: MACS3 bounds its threads and peak workers to --threads.
    cpus 4
    // MACS3's BEDPE pileup and its peak workers: peak RSS in the scATAC test sheet's first run was
    // 0.2-5.4 GB for 0.5-2 GB of fragments, 7.7 GB for 4 GB and 21.9 GB for 15 GB. A worker killed
    // for memory can leave MACS3 waiting until the time limit instead of failing.
    memory { oomMemoryOf(task, 4.GB + 1.B * (1.5 * fragments.size()).toLong()) }
    // Those runs took 0.3-7 minutes, under 0.5 per GB. A tight limit also ends sooner a MACS3
    // left waiting on a killed worker; that attempt is retried with twice the memory.
    time { retryTimeOf(task, 10.min + 1.min * (fragments.size() / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_MACS3_IMAGE')}"
    tag "${meta.id}"
    publishDir {
        "${params.publish_base}/output/${meta.species}/${meta.library}/groups/${meta.group}"
    },
        mode: 'copy', pattern: '*.macs3*'
    input:
    tuple val(meta), path(fragments)
    output:
    tuple val(meta), path("${meta.id}.macs3_peaks.narrowPeak.gz"), emit: peaks
    tuple val(meta), path("${meta.id}.macs3*"), emit: results
    script:
    // BEDPE peaks over the pseudobulk's fragments. Each row is one fragment of one cell; keep all.
    """
    cut -f1-3 '${fragments}' > fragments.bedpe
    macs3 callpeak -t fragments.bedpe -f BEDPE -g ${meta.nuclear_size} -q 0.01 --keep-dup all \\
        -n '${meta.id}.macs3' --threads ${task.cpus}
    # An uncompressed copy of the fragments; work folders stay on scratch until cleaned up.
    rm fragments.bedpe
    gzip -f '${meta.id}.macs3_peaks.narrowPeak'
    """
    stub:
    """
    printf 'chr1\\t100\\t200\\tpeak1\\t100\\t.\\t1\\t2\\t3\\t50\\n' | gzip > '${meta.id}.macs3_peaks.narrowPeak.gz'
    touch '${meta.id}.macs3_peaks.xls'
    """
}
