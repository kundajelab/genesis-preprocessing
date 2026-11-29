include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process SCATAC_CELLS {
    cpus 2
    // awk holds a count per barcode. In two runs of samplesheets/scatac-reads-test.tsv on
    // Perlmutter, 26 libraries (0.2-4.6 GB of fragments) peaked at 0.75 GB (multiome libraries
    // mapped without a whitelist, keeping every barcode seen) and took at most 9 minutes, under 2
    // per GB. Allow 2 GB, and 15 minutes plus 5 per GB.
    memory { oomMemoryOf(task, 2.GB) }
    time { retryTimeOf(task, 15.min + 5.min * (fragments.size() / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_ALIGNMENT_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}/qc" }, mode: 'copy',
        pattern: '*.barcodes.tsv'
    input:
    tuple val(meta), path(fragments)
    output:
    tuple val(meta), path(fragments), path("${meta.id}.source.cells.tsv"), emit: cells
    tuple val(meta), path("${meta.id}.barcodes.tsv"), emit: barcodes
    script:
    def organelles = meta.organelles.join(',')
    """
    # Nuclear and organelle fragments per barcode, most nuclear fragments first.
    bgzip --decompress --stdout --threads ${task.cpus} '${fragments}' | awk -F '\\t' -v OFS='\\t' \\
        -v organelles='${organelles}' '
        BEGIN {n = split(organelles, names, ","); for (i = 1; i <= n; i++) organelle[names[i]] = 1}
        /^#/ {next}
        {if (\$1 in organelle) org[\$4]++; else nuclear[\$4]++; seen[\$4] = 1}
        END {for (b in seen) print b, nuclear[b] + 0, org[b] + 0}' |
        LC_ALL=C sort -t \$'\\t' -k2,2nr -k1,1 > counts.tsv
    {
        printf 'barcode\\tnuclear_fragments\\torganelle_fragments\\tcell\\n'
        awk -F '\\t' -v OFS='\\t' -v min=${params.scatac_min_fragments} -v max=${params.scatac_max_cells} '
            {cell = \$2 >= min && (max == 0 || NR <= max); print \$1, \$2, \$3, cell ? "yes" : "no"}' counts.tsv
    } > '${meta.id}.barcodes.tsv'
    if [ '${meta.cells_url}' = - ]; then
        # Called cells form one group, all; no TSS threshold is applied, as none is tuned for plants.
        {
            printf 'barcode\\tgroup\\n'
            awk -F '\\t' 'NR > 1 && \$4 == "yes" {print \$1 "\\tall"}' '${meta.id}.barcodes.tsv'
        } > '${meta.id}.source.cells.tsv'
    else
        aria2c --max-connection-per-server=4 --retry-wait=5 --out=authors.tsv '${meta.cells_url}'
        # The authors' barcodes may carry Cell Ranger's -1 suffix; chromap writes none.
        awk -F '\\t' -v OFS='\\t' 'NR == 1 {print; next} {sub(/-1\$/, "", \$1); print}' authors.tsv \\
            > '${meta.id}.source.cells.tsv'
        # Compare listed barcodes to the this library's fragment counts:
        # - At least one barcode must be in an observed fragment
        # - The majority of found barcodes must be in cell fragments, not background (above
        #   scatac_min_fragments counts)
        # We would expect a barcode list in the other orientation or format to match no fragments.
        # We would expect another library's barcodes to mostly match background.
        awk -F '\\t' -v min=${params.scatac_min_fragments} '
            NR == FNR {nuclear[\$1] = \$2; next}
            FNR == 1 || seen[\$1]++ {next}
            {listed++}
            \$1 in nuclear {found++; cells += nuclear[\$1] >= min}
            END {
                printf "%d of %d listed barcodes found, %d of them with at least %d nuclear fragments\\n", found, listed, cells, min > "/dev/stderr"
                if (!found) {print "No listed barcode is in the fragments: wrong orientation, format or library?" > "/dev/stderr"; exit 1}
                if (cells * 2 < found) {print "Most listed barcodes found have too few fragments for cells: wrong library?" > "/dev/stderr"; exit 1}
            }' counts.tsv '${meta.id}.source.cells.tsv'
    fi
    cells=\$(( \$(wc -l < '${meta.id}.source.cells.tsv') - 1 ))
    if [ "\$cells" -lt 1 ]; then
        printf 'No cells: no barcode has %s nuclear fragments\\n' '${params.scatac_min_fragments}' >&2
        exit 1
    fi
    printf '%s cells\\n' "\$cells" >&2
    """
    stub:
    """
    printf 'barcode\\tgroup\\nACGTACGTACGTACGT\\tall\\n' > '${meta.id}.source.cells.tsv'
    printf 'barcode\\tnuclear_fragments\\torganelle_fragments\\tcell\\n' > '${meta.id}.barcodes.tsv'
    """
}
