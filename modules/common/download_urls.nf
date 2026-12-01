include { dotenv } from 'plugin/nf-dotenv'
include { readUrls ; urlAlternatives ; urlTime } from './download_support'

// A sample's FASTQs from its URLs as given, or from their alternatives where those fail (for
// CNCB, its FTP server for its HTTPS one); decompressing them also checks their gzip integrity.
// For samples with no SRA run, and those whose run DOWNLOAD_SRA could not use.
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
    publishDir "${params.publish_base}/output", mode: 'copy', pattern: '*.fastq.lines',
        saveAs: { name -> "${meta.species}/${meta.id}/${name}" }
    input:
    val meta
    output:
    tuple val(meta), path("${meta.id}.read*.fastq.gz", arity: '1..2'), emit: downloads
    path "${meta.id}.fastq.lines", emit: counts
    script:
    def id = meta.id
    // Each mate's URL, then its alternatives (params.url_alternatives).
    def sources = readUrls(meta).collect { url -> urlAlternatives(url) }
    """
    set -o pipefail
    retrying_curl() {
        curl --fail --silent --show-error --location --retry-all-errors --connect-timeout 60 "\$@"
    }
    # Fetch FILE from the first of its URLs that works, each resuming what the one before left
    # (one server's files under two protocols). A URL with an alternative after it gets a few
    # quick retries (curl's backoff: 1, 2, then 4 seconds); the last gets the full 20, 30 seconds
    # apart, as a server's brief outage needs.
    fetch() {
        local file=\$1
        shift
        while ((\$# > 1)); do
            if retrying_curl --retry 3 --continue-at - --output "\$file" "\$1"; then
                return 0
            fi
            printf '%s failed; trying %s\\n' "\$1" "\$2" >&2
            shift
        done
        retrying_curl --retry 20 --retry-delay 30 --continue-at - --output "\$file" "\$1"
    }

    # Each mate's URLs on a line, read from a here-document so that no URL is parsed as shell code.
    mate=0
    while read -r -u 3 -a urls; do
        mate=\$((mate + 1))
        fetch "${id}.read\$mate.fastq.gz" "\${urls[@]}"
        pigz -dc "${id}.read\$mate.fastq.gz" | wc -l | tr -d ' ' > "${id}.read\$mate.lines"
    done 3<< 'END_OF_URLS'
${sources.collect { urls -> urls.join(' ') }.join('\n')}
END_OF_URLS
    # Whole FASTQ records, at least one, and as many in each mate.
    awk '{if (\$1 == 0 || \$1 % 4) exit 1; print \$1}' '${id}.read1.lines' > '${id}.fastq.lines'
    if (( ${sources.size()} == 2 )); then
        cmp -s '${id}.read1.lines' '${id}.read2.lines'
    fi
    rm '${id}'.read*.lines
    """
    stub:
    def second = meta.layout == 'PE' ? "cp '${meta.id}.read1.fastq.gz' '${meta.id}.read2.fastq.gz'" : ''
    """
    printf '@read1\\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\\n+\\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\\n' | gzip > '${meta.id}.read1.fastq.gz'
    ${second}
    printf '4\\n' > '${meta.id}.fastq.lines'
    """
}
