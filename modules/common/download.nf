include { DOWNLOAD_SRA } from './download_sra'
include { DOWNLOAD_URLS } from './download_urls'
include { sraRun } from './download_support'

// A sample's downloaded mates, read1 then read2; exactly its layout's mates.
def checkedMates(meta, mates) {
    if (mates.size() != (meta.layout == 'PE' ? 2 : 1)) {
        error("${meta.id}: downloaded ${mates*.name}, expected its ${meta.layout} mates")
    }
    return mates.sort { read -> read.name }
}

// A sample's published record of a failed download (DOWNLOAD_URLS): its failure reason, and the
// log of every failed try. Only a failed download publishes the log, so it marks one; the reason's
// name, SAMPLE.failure-reason.txt, is shared with later steps' failures (CALL_PEAKS).
def downloadFailureFiles(meta) {
    def folder = "${params.publish_base}/output/${meta.species}/${meta.id}"
    [log: file("${folder}/${meta.id}.download-errors.log"),
     reason: file("${folder}/${meta.id}.failure-reason.txt")]
}

// Each sample's raw reads, one sample per task: from its SRA run when its URLs are ENA's FASTQs
// of one whole run (DOWNLOAD_SRA), otherwise, or when that run is unavailable, from its URLs
// (DOWNLOAD_URLS). Each fallback is logged with its reason. A sample DOWNLOAD_URLS cannot fetch is
// skipped, with a warning: it has no downloads, only its failure reason (failures). On -resume it
// is fetched again, and once it is, its stale failure files are deleted.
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
    // A sample that failed in an earlier run gets this run's timestamp in its inputs, a new cache
    // key, so it is fetched again rather than its cached failure reused.
    DOWNLOAD_URLS(sources.urls.mix(fallbacks).map { meta ->
        tuple(meta, downloadFailureFiles(meta).log.exists() ? params.trace_timestamp : '-')
    })
    DOWNLOAD_URLS.out.failure.subscribe { meta, reason ->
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
