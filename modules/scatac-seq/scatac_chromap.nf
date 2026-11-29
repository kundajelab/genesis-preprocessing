include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

// A library's runs as one argument list: chromap takes them comma-separated, gzip space-separated.
def joined(files, separator) {
    return (files instanceof List ? files : [files]).join(separator)
}

process SCATAC_CHROMAP {
    cpus 16
    // The index (GET_CHROMAP_INDEX) is about 5 bytes per base; --low-mem's fixed 10 GiB output
    // buffer, the barcode whitelist and per-cell duplicate removal need the rest. In the scATAC
    // test sheet's runs, peak RSS was 16.3-18.9 GB for Arabidopsis (120 Mb) and 19.6-24.1 GB for
    // Sorghum (730 Mb), with or without a whitelist: about 16 GB and 10 bytes per base at most.
    // 16 CPUs on Perlmutter's shared QOS are charged as 29.5 GB anyway.
    memory { oomMemoryOf(task, 22.GB + 10.B * meta.genome_length) }
    // In the second of those runs, 26 libraries (8.7-122 GB of gzipped genomic reads) took at most
    // 0.95 minutes per GB for Sorghum and 0.51 for Arabidopsis (62 minutes for 122 GB). Allow 15
    // minutes plus 1.5 per GB.
    time { retryTimeOf(task, 15.min + 1.5.min * ([r1, r2].flatten().sum { read -> read.size() } / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_CHROMAP_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}/qc" }, mode: 'copy',
        pattern: '*.chromap.log'
    // Every barcode's fragments, for calling cells again with other tools.
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}" }, mode: 'copy',
        pattern: '*.source.fragments.gz',
        saveAs: { name -> name.replace('.source.fragments.gz', '.all_barcodes.fragments.tsv.gz') }
    input:
    // One library: the R1, R2 and barcode FASTQs of all its runs, in run order, and its
    // reference's FASTA and chromap index.
    tuple val(meta), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*'),
        path(barcodes, stageAs: 'barcodes/*'), path(fasta), path(index), path(whitelist)
    output:
    tuple val(meta), path("${meta.id}.source.fragments.gz"), emit: fragments
    tuple val(meta), path("${meta.id}.chromap.log"), emit: log
    script:
    def corrected = meta.barcode_whitelist != '-'
    // The cell barcode runs from meta.barcode_start to the end of the barcode read: all of a 10x
    // ATAC or sci-ATAC barcode read, and after the 8-base spacer in a multiome ATAC one.
    def start = meta.barcode_start
    """
    gzip -dc '${fasta}' > genome.fa
    orientation=+
    if ${corrected}; then
        gzip -dcf '${whitelist}' > known-barcodes.txt
        # Sequencers read the barcode on either strand; use the one that matches the whitelist.
        # Only the first 200,000 barcodes: the reader stops early, so gzip's SIGPIPE is expected.
        # gzip -dc, not zcat, which on macOS expects .Z files.
        { gzip -dc ${joined(barcodes, ' ')} || [ \$? -eq 141 ]; } | head -n 800000 |
            awk -v start=${start} '
            NR == FNR {list[\$1] = 1; next}
            FNR % 4 == 2 {
                code = substr(\$0, start + 1, 16); n++
                forward += code in list
                reverse = ""; for (i = 16; i >= 1; i--) reverse = reverse substr("TGCAN", index("ACGTN", substr(code, i, 1)), 1)
                backward += reverse in list
            }
            END {printf "%d\\t%d\\t%d\\n", n, forward, backward > "orientation.tsv"}' known-barcodes.txt -
        read -r n forward backward < orientation.tsv
        if [ "\$backward" -gt "\$forward" ]; then orientation=-; fi
        best=\$(( forward > backward ? forward : backward ))
        printf 'Barcode orientation %s: %s of %s barcodes in the whitelist\\n' "\$orientation" "\$best" "\$n" >&2
        if [ \$(( best * 2 )) -lt "\$n" ]; then
            printf 'Under half of the barcodes are in %s: wrong whitelist or chemistry?\\n' '${meta.barcode_whitelist}' >&2
            exit 1
        fi
    fi
    # --preset atac: adapter trimming, per-cell duplicate removal, and 10x fragments (BED0, Tn5
    # offsets applied: start + 4, end - 5), as Cell Ranger writes them.
    chromap --preset atac -t ${task.cpus} -x '${index}/genome.index' -r genome.fa \\
        -1 '${joined(r1, ',')}' -2 '${joined(r2, ',')}' -b '${joined(barcodes, ',')}' \\
        --read-format "r1:0:-1,bc:${start}:${meta.barcode_length - 1}:\$orientation,r2:0:-1" \\
        ${corrected ? '--barcode-whitelist known-barcodes.txt' : ''} \\
        -o fragments.tsv 2> '${meta.id}.chromap.log'
    rm -f genome.fa known-barcodes.txt
    test -s fragments.tsv || { cat '${meta.id}.chromap.log' >&2; exit 1; }
    bgzip --threads ${task.cpus} -c fragments.tsv > '${meta.id}.source.fragments.gz'
    rm fragments.tsv
    """
    stub:
    """
    printf 'chr1\\t100\\t300\\tACGTACGTACGTACGT\\t1\\n' | gzip > '${meta.id}.source.fragments.gz'
    touch '${meta.id}.chromap.log'
    """
}
