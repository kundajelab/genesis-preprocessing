// The run's sample sheet, params.input: a path, or an http(s) URL that Nextflow reads directly,
// plain TSV or gzip-compressed (.tsv.gz). Its uncompressed contents are first saved beside the
// run's trace files, as PUBLISH_BASE/trace/samplesheet_TIMESTAMP.tsv with the trace files'
// timestamp, and that copy is returned: the workflow checks and runs exactly the rows the run
// records, and a remote sheet is fetched once, even if it later changes.
def savedSampleSheet() {
    def copy = file("${params.publish_base}/trace/samplesheet_${params.trace_timestamp}.tsv")
    copy.parent.mkdirs()
    def raw = file(params.input).bytes
    def gzipped = params.input.toString().endsWith('.gz') ||
        (raw.length >= 2 && (raw[0] & 0xff) == 0x1f && (raw[1] & 0xff) == 0x8b)
    if (gzipped) {
        new java.util.zip.GZIPInputStream(new java.io.ByteArrayInputStream(raw)).withCloseable { stream ->
            copy.bytes = stream.bytes
        }
    } else {
        copy.bytes = raw
    }
    return copy
}
