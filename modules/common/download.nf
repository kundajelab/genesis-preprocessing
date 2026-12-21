include { DOWNLOAD_SRA } from './download_sra'
include { DOWNLOAD_URLS } from './download_urls'
include { sraRun } from './download_support'

// A sample's downloaded mates, read1 then read2; exactly its layout's mates.
def checkedMates(meta, mates) {
    if (mates.size() != (meta.layout == 'PE' ? 2 : 1)) {
        error("${meta.id}: downloaded ${mates*.name}, expected its ${meta.layout} mates")
    }
    return mates.toSorted { read -> read.name }
}

// A sample's published record of a failed download (DOWNLOAD_URLS): its failure reason, and the
// log of every failed try. Only a failed download publishes the log, so it marks one; the reason's
// name, SAMPLE.failure-reason.txt, is shared with later steps' failures (CALL_PEAKS, RNA_ALIGN).
def downloadFailureFiles(meta) {
    def folder = "${params.publish_base}/output/${meta.species}/${meta.id}"
    [log: file("${folder}/${meta.id}.download-errors.log"),
     reason: file("${folder}/${meta.id}.failure-reason.txt")]
}

// A sample's SAMPLE.download-last-failure.txt: the timestamp of the last run in which its download
// failed, as in that run's trace file names. The manager writes it, not the task, so the task's
// script, and with it the task's cache key, stays the same from run to run. It is kept once the
// sample is fetched.
def downloadFailureStamp(meta) {
    file("${params.publish_base}/output/${meta.species}/${meta.id}/${meta.id}.download-last-failure.txt")
}

def stampDownloadFailure(meta, timestamp = params.trace_timestamp) {
    def stamp = downloadFailureStamp(meta)
    stamp.parent.mkdirs()
    stamp.text = "${timestamp}\n"
}

// DOWNLOAD_URLS's rerun key for a sample: '-' until its download fails, then the timestamp of the
// last run in which it failed. A run's key is never the timestamp it stamps on a failure, so each
// failure gives the next run a key no task has had, and the sample is fetched again rather than
// its cached failure reused; a fetch leaves the key as it was, so later runs reuse that fetch,
// never an earlier failure.
def downloadRerunKey(meta) {
    def stamp = downloadFailureStamp(meta)
    def errors = downloadFailureFiles(meta).log
    if (!stamp.exists() && errors.exists()) {
        // A failure published before failures were stamped: stamp it with when it was published,
        // in an earlier run, so it is fetched again under a key of its own.
        stampDownloadFailure(meta, new Date(errors.lastModified()).format('yyyy-MM-dd_HH-mm-ss'))
    }
    return stamp.exists() ? stamp.text.trim() : '-'
}

// Each sample's raw reads, one sample per task: from its SRA run when its URLs are ENA's FASTQs
// of one whole run (DOWNLOAD_SRA), otherwise, or when that run is unavailable, from its URLs
// (DOWNLOAD_URLS). Each fallback is logged with its reason. A sample DOWNLOAD_URLS cannot fetch is
// skipped, with a warning: it has no downloads, only its failure reason (failures), and the run's
// timestamp is stamped beside them. On -resume it is fetched again, and once it is, its stale
// failure files are deleted; the stamp stays, so later runs keep that fetch.
workflow DOWNLOAD {
    take:
    samples  // one sample's meta map per item

    main:
    def sources = samples.branch { meta ->
        sra: sraRun(meta) != null
        urls: true
    }
    DOWNLOAD_SRA(sources.sra)
    def outcomes = DOWNLOAD_SRA.out.downloads.branch { meta, status, _reason, _mates ->
        converted: status == 'ok'
        fallback: status == 'fallback'
        other: true
    }
    outcomes.other.subscribe { meta, status, _reason, _mates ->
        error("${meta.id}: DOWNLOAD_SRA recorded an unknown status '${status}'")
    }
    def fallbacks = outcomes.fallback.map { meta, _status, reason, _mates ->
        log.warn("${meta.id}: SRA run ${sraRun(meta)} unavailable (${reason}); downloading its FASTQs from their URLs")
        meta
    }
    // The rerun key in its inputs gives a sample that failed in an earlier run a new cache key,
    // so it is fetched again.
    DOWNLOAD_URLS(sources.urls.mix(fallbacks).map { meta -> tuple(meta, downloadRerunKey(meta)) })
    DOWNLOAD_URLS.out.failure.subscribe { meta, reason ->
        stampDownloadFailure(meta)
        log.warn("${meta.id}: skipped: ${reason.text.trim()}; see ${meta.id}.failure-reason.txt " +
                 "and ${meta.id}.download-errors.log")
    }
    def fetched = outcomes.converted
        .map { meta, _status, _reason, mates -> tuple(meta, checkedMates(meta, mates)) }
        .mix(DOWNLOAD_URLS.out.downloads.map { meta, mates ->
            tuple(meta, checkedMates(meta, [mates].flatten()))
        })
    fetched.subscribe { meta, _mates ->
        def stale = downloadFailureFiles(meta)
        if (stale.log.exists()) {
            stale.each { _kind, path -> path.delete() }
        }
    }

    emit:
    // tuple(meta, mates): the sample's FASTQs, read1 then read2 for paired-end.
    downloads = fetched
    // tuple(meta, reason): each sample skipped, and the file with its one-line reason.
    failures = DOWNLOAD_URLS.out.failure
}
