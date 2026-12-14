include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process ATAC_FILTER {
    cpus 2
    // samtools sort uses 512 MB per thread, and GNU sort another 512 MB, but the collate pipeline
    // also grows with the BAM. On Perlmutter, of 961 Arabidopsis BAMs at 2.5 GB, none under 1.5 GB
    // ran out of memory and 86 over it did (a third of those of 2.5-5 GB, 18 of 19 over 6 GB); at
    // 5 GB, none of 61 BAMs of 1.5-8 GB did. Allow 3 GB plus 0.5 per GB of BAM, which Perlmutter's
    // shared QOS charges no more than the 2 CPUs (3.7 GB, with the profile's 512 MB) up to 0.4 GB
    // of BAM, most samples.
    memory { oomMemoryOf(task, 2.GB + 512.MB * task.cpus + 1.B * (0.5 * bam.size()).toLong()) }
    // On Perlmutter, 24 Sorghum BAMs of 0.7-23.5 GB took at most 0.11 hours per GB (48 minutes for
    // 7.6 GB; 63 for the largest). Allow 15 minutes plus 0.15 hours per GB.
    time { retryTimeOf(task, 15.min + 0.15.h * bam.size() / 1e9) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_ALIGNMENT_IMAGE')}"
    tag "${meta.id}"
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}" }, mode: 'copy',
        pattern: '*.fragments.bed.gz*'
    publishDir { "${params.publish_base}/output/${meta.species}/${meta.id}/qc" }, mode: 'copy',
        pattern: '{*.usable.flagstat.txt,*.complexity.tsv}'
    input:
    tuple val(meta), path(bam), path(bai), path(chrom_sizes)
    val mapq
    output:
    tuple val(meta), path("${meta.id}.usable.bam"), path("${meta.id}.usable.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.fragments.bed.gz"), path("${meta.id}.fragments.bed.gz.tbi"),
        emit: fragments
    tuple val(meta), path("${meta.id}.complexity.tsv"), emit: complexity
    tuple val(meta), path("${meta.id}.usable.flagstat.txt"), emit: reports
    script:
    def organelles = meta.organelles.join(',')
    // Each proper pair's outer span, BED0 half-open, from read 1: the leftmost mate's start plus the
    // template length.
    // GNU sort: the images' Ubuntu 26.04 sort is uutils', which ignores -S and held a whole BAM's
    // spans in memory (4.4 GB for a 4.9 GB BAM, against GNU's 512 MB). Ubuntu has GNU's as gnusort.
    def spans = "awk -v OFS='\\t' '{start = (\$4 < \$8 ? \$4 : \$8) - 1; " +
        "print \$3, start, start + (\$9 < 0 ? -\$9 : \$9)}' | " +
        "LC_ALL=C \$(command -v gnusort || echo sort) -S 512M -T . -k1,1 -k2,2n -k3,3n"
    """
    # samtools collate writes temporary files the size of the filtered reads to TMPDIR; keep them in
    # the task's folder, not a /tmp that may be held in memory (inputs over ~5 GB were OOM-killed).
    export TMPDIR="\$PWD/tmp"
    mkdir -p "\$TMPDIR"
    # A misspelled organelle contig would silently count organelle reads as nuclear.
    for contig in \$(printf '%s' '${organelles}' | tr ',' ' '); do
        awk -v contig="\$contig" '\$1 == contig {found = 1} END {exit !found}' '${chrom_sizes}' || {
            printf 'Organelle contig %s is not in %s\\n' "\$contig" '${meta.reference_fasta}' >&2
            exit 1
        }
    done
    awk -v OFS='\\t' -v organelles='${organelles}' '
        BEGIN {n = split(organelles, names, ","); for (i = 1; i <= n; i++) skip[names[i]] = 1}
        !(\$1 in skip) {print \$1, 0, \$2}' '${chrom_sizes}' > nuclear.bed
    # collate holds one of its -n temporary files in memory at a time, so with its default of 64 its
    # memory grew with the BAM (1.3 GB with 4 files against 0.3 GB with 64, on 8M reads), and BAMs
    # of 15 GB and more ran out of memory; 1024 keeps it small.
    # Keep pairs where both mates are primary, properly paired, not QC-failed, on a nuclear contig and
    # at least MAPQ ${mapq}. A read whose mate fails loses its mate here; fixmate then clears its
    # proper-pair flag, so the second filter drops it. Duplicates stay until complexity is counted.
    samtools view -@ ${task.cpus} -u -f 2 -F 2828 -q ${mapq} -L nuclear.bed '${bam}' | \\
        samtools collate -@ ${task.cpus} -O -u -n 1024 - | \\
        samtools fixmate -@ ${task.cpus} -u - - | \\
        samtools view -@ ${task.cpus} -u -f 2 -F 2828 - | \\
        samtools sort -@ ${task.cpus} -m 512M -o filtered.bam -
    # Library complexity as ENCODE defines it, over fragments before duplicate removal.
    samtools view -@ ${task.cpus} -f 66 filtered.bam | ${spans} | uniq -c | awk -v OFS='\\t' '
        {total += \$1; distinct++; one += (\$1 == 1); two += (\$1 == 2)}
        END {
            print "total_fragments", "distinct_fragments", "one_read_pair", "two_read_pairs", "NRF", "PBC1", "PBC2"
            print total, distinct, one, two, (total ? distinct / total : "NA"),
                (distinct ? one / distinct : "NA"), (two ? one / two : "NA")
        }' > '${meta.id}.complexity.tsv'
    samtools view -@ ${task.cpus} -b -F 1024 -o '${meta.id}.usable.bam' filtered.bam
    # Work folders stay on scratch until the run is cleaned up; the filtered BAM is larger than the
    # usable one and no longer needed.
    rm filtered.bam
    samtools index -@ ${task.cpus} '${meta.id}.usable.bam'
    samtools flagstat -@ ${task.cpus} '${meta.id}.usable.bam' > '${meta.id}.usable.flagstat.txt'
    samtools view -@ ${task.cpus} -f 66 '${meta.id}.usable.bam' | ${spans} | bgzip -@ ${task.cpus} > '${meta.id}.fragments.bed.gz'
    tabix -p bed '${meta.id}.fragments.bed.gz'
    # collate deletes its own temporary files (except when killed), leaving the empty folder.
    rm -r "\$TMPDIR"
    """
    stub:
    """
    touch '${meta.id}.usable.bam' '${meta.id}.usable.bam.bai' '${meta.id}.fragments.bed.gz.tbi'
    printf 'chr1\\t100\\t300\\n' | gzip > '${meta.id}.fragments.bed.gz'
    printf 'stub\\n' > '${meta.id}.complexity.tsv'
    printf 'stub\\n' > '${meta.id}.usable.flagstat.txt'
    """
}
