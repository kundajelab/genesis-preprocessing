include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'

process SCATAC_TRACKS {
    cpus 2
    // samtools sort keeps 512 MB of records; bamCoverage takes a few hundred MB more. Peak RSS in
    // the scATAC test sheet's runs was 0.78-0.85 GB for 0.5-15 GB of fragments. 2 CPUs on
    // Perlmutter's shared QOS are charged as 3.6 GB anyway.
    memory { oomMemoryOf(task, 3.GB) }
    // Two runs of that sheet took 7-27 min for up to 2 GB of fragments, 40-57 min for 6.8 GB and
    // 76-115 min for 15 GB (up to about 7.5 min per GB; Sorghum's larger genome is slower).
    time { retryTimeOf(task, 30.min + 15.min * (fragments.size() / 1e9)) }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_DEEPTOOLS_IMAGE')}"
    tag "${meta.id}"
    publishDir {
        "${params.publish_base}/output/${meta.species}/${meta.library}/groups/${meta.group}"
    },
        mode: 'copy', pattern: '*.bw'
    input:
    tuple val(meta), path(fragments), path(chrom_sizes)
    output:
    tuple val(meta), path("${meta.id}.cuts.counts.bw"), emit: cuts
    tuple val(meta), path("${meta.id}.cuts.bam"), path("${meta.id}.cuts.bam.bai"), emit: bam
    script:
    // Tn5 cut sites: bases s and e of each fragment [s, e), whose ends already carry the 10x +4/-5
    // offsets, so +4/-4 overall, as ChromBPNet and bulk ATAC count them. Each cut is a 1-base
    // alignment, so deepTools and samtools count cuts exactly as they count bulk ATAC reads.
    """
    export MPLCONFIGDIR="\$PWD/.matplotlib"
    mkdir -p "\$MPLCONFIGDIR"
    {
        awk -v OFS='\\t' '{print "@SQ", "SN:" \$1, "LN:" \$2}' '${chrom_sizes}'
        awk -v OFS='\\t' '{
            print "c" NR "s", 0, \$1, \$2 + 1, 255, "1M", "*", 0, 0, "*", "*"
            print "c" NR "e", 0, \$1, \$3 + 1, 255, "1M", "*", 0, 0, "*", "*"
        }' '${fragments}'
    } | samtools sort -m 512M -o '${meta.id}.cuts.bam' -
    samtools index '${meta.id}.cuts.bam'
    bamCoverage -b '${meta.id}.cuts.bam' -o '${meta.id}.cuts.counts.bw' --binSize 1 \\
        --normalizeUsing None -p ${task.cpus}
    """
    stub:
    """
    touch '${meta.id}.cuts.counts.bw' '${meta.id}.cuts.bam' '${meta.id}.cuts.bam.bai'
    """
}
