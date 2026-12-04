include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

// Shell that writes <ref_id>.chromap.sha256 in the format GET_CHROMAP_INDEX checks: the FASTA
// hash, chromap's release, then every index file's size in bytes. Run after the index exists, so
// the recorded sizes are its final sizes.
def recordIndex(ref) {
    // Spliced into the script as is, so these escapes are the shell's.
    return """\
{
    printf '%s  %s\\n' '${ref.sha256}' '${ref.filename}'
    # chromap --version prints the release and build, e.g. 0.3.2-r518; the pin names the release.
    printf '%s  chromap\\n' "\$(chromap --version 2>&1 | sed 's/-r[0-9]*\$//')"
    for file in '${ref.id}.chromap'/*; do
        if [ -f "\$file" ]; then
            printf '%s  %s\\n' "\$(wc -c < "\$file" | tr -d ' ')" "\$file"
        fi
    done
} > '${ref.id}.chromap.sha256'"""
}

process CHROMAP_INDEX {
    cpus 2
    // chromap peaks at about 10 bytes per reference base while indexing, for an index of about
    // 5 bytes per base (measured on 50 and 200 Mb genomes). ref.length is the summed chrom sizes.
    // Locally, on 2 CPUs, the Sorghum index (730 Mb) took 25 seconds and peaked at 7.2 GB.
    memory { oomMemoryOf(task, 2.GB + 12.B * ref.length) }
    time { retryTimeOf(task, 15.min + 15.min * (ref.length / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_CHROMAP_IMAGE')}"
    tag "${ref.id}"
    // GET_CHROMAP_INDEX reuses a published index only while its record matches; stub runs never
    // publish into the shared references folder.
    // Runs resume by default (nextflow.config), and publishDir then keeps existing files;
    // overwrite, so a task taken from the cache still replaces the stale products that sent it
    // here.
    publishDir params.references, mode: 'copy', pattern: '{*.chromap,*.chromap.sha256}',
        overwrite: true, enabled: !workflow.stubRun
    input:
    // ref carries the FASTA's sha256 (GET_REFERENCES) and length (its chromosome sizes).
    tuple val(ref), path(fasta)
    output:
    tuple val(ref), path("${ref.id}.chromap"), emit: index
    path "${ref.id}.chromap.sha256", emit: record
    script:
    """
    gzip -dc '${fasta}' > genome.fa
    mkdir '${ref.id}.chromap'
    chromap -i -r genome.fa -o '${ref.id}.chromap/genome.index'
    rm genome.fa
${recordIndex(ref)}
    """
    stub:
    """
    mkdir '${ref.id}.chromap'
    printf 'stub\\n' > '${ref.id}.chromap/genome.index'
    chromap() { echo STUB; }
${recordIndex(ref)}
    """
}
