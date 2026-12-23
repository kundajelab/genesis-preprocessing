include { dotenv } from 'plugin/nf-dotenv'
include { readUrls ; urlAlternatives ; urlTime } from './download_support'

// A sample's FASTQs from its URLs as given, or from their alternatives where those fail (for
// CNCB, its FTP server for its HTTPS one); decompressing them also checks their gzip integrity.
// For samples with no SRA run, and those whose run DOWNLOAD_SRA could not use. A sample that
// still cannot be fetched on the last attempt is skipped rather than stopping the run: the task
// succeeds with no FASTQs, publishing SAMPLE.failure-reason.txt (one line: "Download failed:
// ...") and SAMPLE.download-errors.log (every failed try). A local failure (a file that could
// not be written) still stops the run.
process DOWNLOAD_URLS {
    // ENA caps each connection and refuses (HTTP 403) clients with too many.
    maxForks 8
    // A transfer can end early or arrive corrupt (the checks below catch it); fetch the sample
    // again rather than stop the whole run.
    errorStrategy 'retry'
    maxRetries 2
    // curl, and pigz decompressing to check the files.
    cpus 2
    memory '1 GB'
    time { urlTime(meta, task.attempt) }
    container "${dotenv('GENESIS_SRA_IMAGE')}"
    tag "${meta.id}"
    publishDir "${params.publish_base}/output", mode: 'copy',
        pattern: '{*.fastq.lines,*.failure-reason.txt,*.download-errors.log}',
        saveAs: { name -> "${meta.species}/${meta.id}/${name}" }
    input:
    // rerun: a value that changes the task's cache key, so a sample that failed before is
    // fetched again on -resume rather than skipped again (DOWNLOAD).
    tuple val(meta), val(_rerun)
    output:
    // One path or two (no arity: Nextflow checks it even when the output is optional, as when a
    // skipped sample has none); DOWNLOAD makes it a list and checks the count.
    tuple val(meta), path("${meta.id}.read*.fastq.gz"), optional: true, emit: downloads
    path "${meta.id}.fastq.lines", optional: true, emit: counts
    tuple val(meta), path("${meta.id}.failure-reason.txt"), optional: true, emit: failure
    path "${meta.id}.download-errors.log", optional: true, emit: errors
    script:
    def id = meta.id
    // Each mate's URL, then its alternatives (params.url_alternatives).
    def sources = readUrls(meta).collect { url -> urlAlternatives(url) }
    // url-fetch keeps trying for up to 4/5 of the time limit, leaving the rest for checking the
    // files, and starts no new round of tries after half of that (at most an hour), so an
    // unreachable server holds the job for about an hour, not its whole time limit.
    def seconds = Math.max(1L, (task.time.toSeconds() * 0.8) as long)
    def window = Math.min(3600L, (seconds / 2) as long)
    def lastAttempt = task.attempt > task.maxRetries
    """
    set -o pipefail
    log='${id}.download-errors.log'
    : > "\$log"
    # Give up on the sample: on the last attempt record why and succeed with no FASTQs, otherwise
    # fail, for Nextflow to try again.
    give_up() {
        printf 'Download failed: %s\\n' "\$1" | tee -a "\$log" >&2
        if [[ ${lastAttempt} == true ]]; then
            printf 'Download failed: %s\\n' "\$1" > '${id}.failure-reason.txt'
            rm -f '${id}'.read*.fastq.gz '${id}'.read*.lines
            exit 0
        fi
        exit 1
    }

    # Each mate's URLs on a line, read from a here-document so that no URL is parsed as shell code.
    # Both mates share one wall-clock budget (4/5 of task.time) so a slow mate 1 cannot push mate 2
    # past the task's time limit.
    deadline=\$((SECONDS + ${seconds}))
    mate=0
    while read -r -u 3 -a urls; do
        mate=\$((mate + 1))
        file="${id}.read\$mate.fastq.gz"
        mate_seconds=\$((deadline - SECONDS))
        if ((mate_seconds <= 0)); then
            give_up "read\$mate: no time left before task time limit"
        fi
        mate_window=\$((mate_seconds / 2 < ${window} ? mate_seconds / 2 : ${window}))
        status=0
        reason=\$(url-fetch "\$file" "\$mate_seconds" "\$mate_window" "\${urls[@]}" 2>> "\$log") || status=\$?
        if ((status == 2)); then
            give_up "read\$mate: \$reason"
        elif ((status != 0)); then
            cat "\$log" >&2
            exit "\$status"
        fi
        if ! pigz -dc "\$file" 2>> "\$log" | wc -l | tr -d ' ' > "${id}.read\$mate.lines"; then
            give_up "read\$mate: \${urls[0]} is not a complete gzip file"
        fi
    done 3<< 'END_OF_URLS'
${sources.collect { urls -> urls.join(' ') }.join('\n')}
END_OF_URLS
    cat "\$log" >&2
    # Whole FASTQ records, at least one, and as many in each mate.
    read1=\$(cat '${id}.read1.lines')
    if ((read1 == 0 || read1 % 4)); then
        give_up "read1 has \$read1 lines, not whole FASTQ records"
    fi
    if (( ${sources.size()} == 2 )) && ! cmp -s '${id}.read1.lines' '${id}.read2.lines'; then
        give_up "read1 has \$read1 lines but read2 \$(cat '${id}.read2.lines')"
    fi
    printf '%s\\n' "\$read1" > '${id}.fastq.lines'
    rm "\$log" '${id}'.read*.lines
    """
    stub:
    def second = meta.layout == 'PE' ? "cp '${meta.id}.read1.fastq.gz' '${meta.id}.read2.fastq.gz'" : ''
    """
    printf '@read1\\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\\n+\\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\\n' | gzip > '${meta.id}.read1.fastq.gz'
    ${second}
    printf '4\\n' > '${meta.id}.fastq.lines'
    """
}
