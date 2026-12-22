include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from './retry'
include { readUrls ; sraRun ; sraTime } from './download_support'

// A sample's SRA run's .sra file from AWS, checked against NCBI's MD5 and converted to FASTQs
// named and formatted as ENA's (header "@RUN.N NAME/MATE", bare "+"): the same bytes, decompressed.
// As ENA's RUN_1 and RUN_2, a paired-end sample's FASTQs hold only the spots with both mates; the
// others are dropped, and counted in the task's log. Runs that store aligned reads (loaded from BAM; 1 of
// the 127 runs in the test sheets) are converted through an uncompressed FASTQ (see sra-split).
// SRA_STATUS is "ok", or "fallback" with the reason in SRA_REASON when the run is unavailable (an
// HTTP failure, a stalled transfer, an MD5 mismatch) or its converted reads are not the FASTQs the
// sample's URLs name (another layout, no complete spot): its partial files are deleted, and the
// task still succeeds, for DOWNLOAD_URLS to fetch the sample instead. Any other failure
// (fastq-dump, pigz, a full disk) stops the task.
process DOWNLOAD_SRA {
    // AWS's copy takes many connections; NCBI's locator is asked once per run.
    maxForks 128
    // fastq-dump slices and their pigz use them all.
    cpus 8
    // Each fastq-dump slice takes about 100-200 MB; fasterq-dump, on aligned runs, 2.3-3.7 GB.
    memory { oomMemoryOf(task, 4.GB) }
    time { retryTimeOf(task, sraTime(meta)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_SRA_IMAGE')}"
    tag "${meta.id}"
    publishDir "${params.publish_base}/output", mode: 'copy', pattern: '*.fastq.lines',
        saveAs: { name -> "${meta.species}/${meta.id}/${name}" }
    input:
    val meta
    output:
    tuple val(meta), env('SRA_STATUS'), env('SRA_REASON'), path("${meta.id}.read*.fastq.gz", arity: '0..*'), emit: downloads
    path "${meta.id}.fastq.lines", optional: true, emit: counts
    script:
    def id = meta.id
    def run = sraRun(meta)
    // A single-end sample pointing at ENA's RUN_1.fastq.gz wants mate 1 of a paired-end run
    // (complete pairs only, matching ENA's _1.fastq.gz); discard mate 2 via "2=-" in sra-split.
    def singleMateOfPair = meta.layout == 'SE' && meta.read1_url.endsWith("/${run}/${run}_1.fastq.gz")
    def expectedMates = singleMateOfPair ? 2 : readUrls(meta).size()
    def outputs = singleMateOfPair
        ? "1=${id}.read1.fastq.gz 2=-"
        : (1..expectedMates).collect { mate -> "${mate}=${id}.read${mate}.fastq.gz" }.join(' ')
    """
    set -o pipefail
    # sra-tools keeps its settings outside the home folder.
    export NCBI_SETTINGS="\$PWD/ncbi-settings.mkfg"
    SRA_STATUS=ok
    # Why the run is unavailable: set before convert returns 2.
    SRA_REASON=

    # Fetch and convert the run. Returns 2 when it is unavailable, for the sample to be fetched
    # from its URLs instead, and 1 on any other failure.
    convert() {
        local status=0
        # sra-fetch and sra-split are this repository's workflows/bin/ scripts, not the image's.
        SRA_REASON=\$(sra-fetch '${params.sra_locate_url}' '${run}') || status=\$?
        (( status == 0 )) || return "\$status"
        # Biological reads only, in spots with every mate, as ENA serves them; no file but the
        # compressed FASTQs, except for aligned runs.
        sra-split --skip-technical --complete '${run}.sra' ${task.cpus} 1 ${outputs} > counts.tsv ||
            status=\$?
        if (( status == 2 )); then
            SRA_REASON="NCBI's reference server failed while converting its aligned .sra file"
            return 2
        elif (( status != 0 )); then
            echo "${run}: sra-split failed" >&2
            return 1
        fi
        rm '${run}.sra'
        cat counts.tsv >&2
        # The reads ENA serves for this layout, read 1 or reads 1 and 2, and no others, with at
        # least one complete spot.
        awk -F '\\t' -v mates=${expectedMates} '
            \$1 == "spots" || \$1 == "complete" {count[\$1] = \$2; next}
            {n++; if (\$1 > mates) bad = 1}
            END {exit !(count["complete"] > 0 && n == mates && !bad)}' counts.tsv || {
            echo "${run}: reads per spot are not this ${meta.layout} sample's ${expectedMates}" >&2
            SRA_REASON="its .sra file is not of the sample's layout"
            return 2
        }
        awk -F '\\t' -v run='${run}' '\$1 == "spots" {spots = \$2} \$1 == "complete" {kept = \$2}
            END {if (kept < spots) printf "%s: dropped %d of %d spots, missing a read\\n", run,
                spots - kept, spots}' counts.tsv >&2
        awk -F '\\t' '\$1 == "complete" {print 4 * \$2}' counts.tsv > '${id}.fastq.lines'
        rm counts.tsv
    }

    status=0
    convert || status=\$?
    if (( status == 2 )); then
        echo "WARNING: ${id}: SRA run ${run} unavailable (\$SRA_REASON); its FASTQs will be downloaded instead" >&2
        rm -rf '${run}.sra' counts.tsv sra-split.* '${id}'.read* '${id}.fastq.lines'
        SRA_STATUS=fallback
    elif (( status != 0 )); then
        exit "\$status"
    fi
    """
    stub:
    def second = meta.layout == 'PE' ? "cp '${meta.id}.read1.fastq.gz' '${meta.id}.read2.fastq.gz'" : ''
    """
    printf '@read1\\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\\n+\\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\\n' | gzip > '${meta.id}.read1.fastq.gz'
    ${second}
    printf '4\\n' > '${meta.id}.fastq.lines'
    SRA_STATUS=ok
    SRA_REASON=
    """
}
