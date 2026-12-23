include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

// Align an RNA-seq library with STAR and sort/index its BAM. A sample STAR rejects because a read
// or pair exceeds its compile-time DEF_readSeqLengthMax limit cannot be aligned by this image: the
// task still succeeds, publishing only SAMPLE.failure-reason.txt with STAR's message, and nothing
// downstream (RNA_COUNTS, RNA_TRACKS, RNA_QC) runs for it. Any other STAR failure stops the run.
process RNA_ALIGN {
    cpus 8
    // The loaded index is ~10 bytes per reference base. samtools sorts after STAR exits, so it
    // can use that memory too, and spills to disk rather than failing on large libraries. On
    // Perlmutter, 20 Sorghum libraries peaked at 7.9-10 GB of 11.4, whatever their size.
    memory { oomMemoryOf(task, 4.GB + 11.B * meta.genome_size) }
    // On Perlmutter, STAR and the sort took at most 5.4 minutes per GB of FASTQ for 20 Sorghum
    // libraries (0.23-77 GB): 3.7 hours for 41 GB; 11 minutes for the slowest small one, 0.81 GB.
    // Allow 15 minutes plus 0.12 hours per GB.
    time { retryTimeOf(task, 15.min + 0.12.h * [reads].flatten().sum { read -> read.size() } / 1e9) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_STAR_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}/qc" }, mode: 'copy',
        pattern: '*.star.*'
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}" }, mode: 'copy',
        pattern: '*.failure-reason.txt'
    input:
    // reads is one FASTQ for single-end libraries and both mates for paired-end ones.
    tuple val(meta), path(reads), path(index)
    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), optional: true, emit: bam
    tuple val(meta), path("${meta.id}.star.Log.final.out"), optional: true, emit: log
    tuple val(meta), path("${meta.id}.star.SJ.out.tab"), optional: true, emit: junctions
    tuple val(meta), path("${meta.id}.failure-reason.txt"), optional: true, emit: failure
    script:
    def files = [reads].flatten().toSorted { read -> read.name }
    // Per sorting thread: cap at 512 MB so samtools's real RSS overhead stays well inside the
    // container and OOM retries add real headroom rather than scaling the sort buffer back up.
    def sortMemory = Math.min(512L, Math.max(256L, (task.memory.toMega() / 2 / task.cpus) as long))
    // No intron longer than the longest annotated intron (see RNA_ANNOTATION). The gap between
    // mates can hold such an intron plus the unread middle of the insert, up to 1 kb.
    // Up to 20 loci per read, as ENCODE does; gene counts later keep only unique alignments.
    """
    status=0
    STAR --runThreadN ${task.cpus} --genomeDir '${index}' --readFilesCommand gunzip -c \\
        --readFilesIn ${files.collect { read -> "'${read}'" }.join(' ')} \\
        --alignIntronMax ${meta.max_intron} --alignMatesGapMax ${meta.max_intron + 1000} \\
        --outFilterMultimapNmax 20 --outSAMattributes NH HI AS nM \\
        --outSAMattrRGline 'ID:${meta.id}' 'SM:${meta.id}' 'PL:ILLUMINA' \\
        --outSAMtype BAM Unsorted --outFileNamePrefix star. --outTmpDir star.tmp \\
        2> star.err || status=\$?
    cat star.err >&2
    if (( status != 0 )); then
        # STAR exits 104 when a read or read pair exceeds its compile-time DEF_readSeqLengthMax
        # (paired-end prints both phrases on one line; single-end can split them across lines):
        #   EXITING because of FATAL ERROR in reads input: Lread of the pair = 677   while DEF_readSeqLengthMax=650
        grep -q 'FATAL ERROR in reads input' star.err &&
            grep -q 'DEF_readSeqLengthMax' star.err || exit "\$status"
        reason=\$(awk '/FATAL ERROR in reads input:/ {
            sub(/.*FATAL ERROR in reads input: */, "")
            gsub(/[[:space:]]+/, " ")
            sub(/ \$/, "")
            print
            exit
        }' star.err)
        reason="\${reason:-read length exceeds DEF_readSeqLengthMax}"
        rm -rf star.*
        printf 'STAR alignment failed: %s\\n' "\$reason" > '${meta.id}.failure-reason.txt'
        printf 'WARNING: ${meta.id}: skipped alignment: %s\\n' "\$reason" >&2
    else
        rm -f star.err
        samtools sort -@ ${task.cpus} -m ${sortMemory}M -T sort.tmp -o '${meta.id}.bam' \\
            star.Aligned.out.bam
        rm star.Aligned.out.bam
        samtools index '${meta.id}.bam'
        # MultiQC recognises the STAR log by its name.
        mv star.Log.final.out '${meta.id}.star.Log.final.out'
        mv star.SJ.out.tab '${meta.id}.star.SJ.out.tab'
    fi
    """
    stub:
    """
    touch '${meta.id}.bam' '${meta.id}.bam.bai' '${meta.id}.star.SJ.out.tab'
    printf 'stub\\n' > '${meta.id}.star.Log.final.out'
    """
}
