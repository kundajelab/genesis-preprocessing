include { dotenv } from 'plugin/nf-dotenv'
include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from './retry'

// Every sample sheet has a merge_group column: rows that share a value are libraries of one
// sample, merged before its peaks are called. A blank value is the row's own sample_id, a group
// of one. Only dap-seq.nf merges so far; the other workflows refuse a group of several rows.

// The sheet's merge groups, from the rows samplesheetToList read (with merge_group in their meta
// maps): each group's name and its rows, in sheet order. A group of several rows publishes its
// merged outputs under its name, so that name cannot also be a sample_id.
def mergeGroupsOf(input, rows) {
    def ids = rows.collect { row -> row.id } as Set
    def groups = rows.groupBy { row -> row.merge_group ?: row.id }
    groups.each { name, members ->
        if (members.size() > 1 && ids.contains(name)) {
            error("${input}: merge_group ${name} has ${members.size()} rows but is also a sample_id; " +
                  "name a merge_group of several rows apart from every sample_id")
        }
    }
    return groups
}

// For a workflow that does not merge samples yet: stop rather than process a group's rows apart.
def refuseMergeGroups(input, groups, workflowName) {
    def merged = groups.findAll { _name, members -> members.size() > 1 }
    if (merged) {
        def name = merged.keySet().first()
        error("${input}: merge_group ${name} has ${merged[name].size()} rows, but the " +
              "${workflowName} workflow does not merge samples yet; leave merge_group blank or give " +
              "each row its own")
    }
}

// A row's meta map without merge_group, which workflows read only from the sheet: kept out of
// task inputs, it leaves tasks' cache keys what they were before the column was added.
def withoutMergeGroup(row) {
    row.findAll { key, _value -> key != 'merge_group' }
}

// The coordinate-sorted BAMs of one sample's libraries, merged into NAME with its index. The
// libraries keep their read groups. A single BAM is rewritten as NAME, so a sample whose other
// libraries were skipped still gets its merged name.
process MERGE_SAMPLE_BAM {
    tag "${meta.id}"
    // samtools merge spends its time compressing; its threads do that.
    cpus 4
    // NOTE: not yet measured. samtools merge holds a few BGZF blocks per input and per thread.
    memory { oomMemoryOf(task, 2.GB) }
    // NOTE: not yet measured. Allow 10 minutes plus 2 per GB of BAMs, on 4 CPUs.
    time {
        def gigabytes = [bams].flatten().sum { bam -> bam.size() } / 1e9
        retryTimeOf(task, (10.min + 2.min * gigabytes) * 4 / task.cpus)
    }
    // Retry with twice the memory or time when an attempt ran out of it (modules/common/retry.nf).
    errorStrategy { retryErrorStrategy(task) }
    maxRetries 2
    container "${dotenv('GENESIS_ALIGNMENT_IMAGE')}"
    input:
    // The libraries' BAMs are staged apart from NAME, which one of them could share.
    tuple val(meta), val(name), path(bams, stageAs: 'libraries/*')
    output:
    tuple val(meta), path(name), path("${name}.bai"), emit: bam
    script:
    def inputs = [bams].flatten().collect { bam -> "'${bam}'" }.join(' ')
    """
    samtools merge -@ ${task.cpus} --write-index -o '${name}##idx##${name}.bai' ${inputs}
    """
    stub:
    """
    touch '${name}' '${name}.bai'
    """
}
