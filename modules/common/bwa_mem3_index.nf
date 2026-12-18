include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from './retry'

// The index files under <id>.bwa-mem2/genome that alignment needs. bwa-mem3 writes no .0123 (the
// unpacked reference bwa-mem2 also loaded); it reads bases from .pac instead.
def indexSuffixes() {
    return ['.amb', '.ann', '.bwt.2bit.64', '.pac']
}

// Shell that writes <fasta>.sha256: the FASTA hash, then each product's size in bytes.
// Run after the products exist, so the recorded sizes are their final sizes.
def recordProducts(ref, chromSizes) {
    return """\
{
    printf '%s  %s\\n' '${ref.sha256}' '${ref.filename}'
    printf '%s  %s\\n' "\$(wc -c < '${chromSizes}' | tr -d ' ')" '${ref.id}.chrom.sizes'
    for suffix in ${indexSuffixes().join(' ')}; do
        printf '%s  %s\\n' "\$(wc -c < '${ref.id}.bwa-mem2/genome'"\$suffix" | tr -d ' ')" \\
            '${ref.id}.bwa-mem2/genome'"\$suffix"
    done
} > '${ref.filename}.sha256'"""
}

// bwa-mem3 index refuses to start below its own memory estimate, 8 or 12 bytes per base of the
// doubled reference (N = 2 * length), depending on whether libsais needs a 64-bit suffix array.
// It does once N + 1 >= INT32_MAX - 10000 (length >= 1,073,736,823); see libsais_sa_is_64bit and
// libsais_estimate_peak_bytes in bwa-mem3 0.16.0:
// https://github.com/fg-labs/bwa-mem3/blob/fa688f0bc019968844073ae7d3fe124cf66d0011/src/libsais_build.cpp#L136-L167
// Re-check when bwa-mem3 is upgraded.
def indexBytesPerBase(length) {
    return 2 * length + 1 >= Integer.MAX_VALUE - 10000L ? 25 : 16
}

process BWA_MEM3_INDEX {
    // bwa-mem3 index builds the Sorghum reference (718 Mb) in 77 s on 1 thread, 46 s on 4, and 42 s
    // on 16: past 4, writing the FM-index takes most of the time. It peaks at ~14.5 bytes per
    // reference base whatever the threads; ref.length is the summed chrom sizes. Once both strands
    // (2 * ref.length) pass approximately 2^31 bases, its suffix array needs 64-bit entries
    // (indexBytesPerBase): maize (2.18 Gb) asked for 48.6 GiB, ~24 bytes per base, and stops with
    // exit 3 below that, which no retry doubles, so plan for it up front.
    cpus 4
    memory { oomMemoryOf(task, 1.GB + indexBytesPerBase(ref.length).B * ref.length) }
    time { retryTimeOf(task, 1.h * (1 + ref.length / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_ALIGNMENT_IMAGE')}"
    tag "${ref.id}"
    // <fasta>.sha256 records the FASTA hash and every product's size; GET_REFERENCES reuses products
    // only while both match. Stub runs never publish into the shared references folder.
    // Runs resume by default (nextflow.config), and publishDir then keeps existing files;
    // overwrite, so a task taken from the cache still replaces the stale products that sent it
    // here.
    publishDir params.references, mode: 'copy', pattern: '{*.bwa-mem2,*.sha256}',
        overwrite: true, enabled: !workflow.stubRun
    input:
    tuple val(ref), path(fasta), path(chrom_sizes)
    output:
    tuple val(ref), path("${ref.id}.bwa-mem2"), emit: index
    path "${ref.filename}.sha256", emit: sha256
    script:
    """
    mkdir '${ref.id}.bwa-mem2'
    # bwa-mem3 reads gzipped FASTA directly. Its thread count and memory budget default to what the
    # machine has, so give it the task's. The index is the same for any number of threads.
    bwa-mem3 index -t ${task.cpus} --max-memory ${task.memory.toMega()}M --tmp-dir . \\
        -p '${ref.id}.bwa-mem2/genome' '${fasta}'
    for suffix in ${indexSuffixes().join(' ')}; do
        test -s '${ref.id}.bwa-mem2/genome'"\$suffix"
    done
${recordProducts(ref, chrom_sizes)}
    """
    stub:
    """
    mkdir '${ref.id}.bwa-mem2'
    for suffix in ${indexSuffixes().join(' ')}; do
        printf 'stub\\n' > '${ref.id}.bwa-mem2/genome'"\$suffix"
    done
${recordProducts(ref, chrom_sizes)}
    """
}
