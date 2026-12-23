nextflow.enable.dsl = 2

include { validateParameters; paramsSummaryLog; samplesheetToList } from 'plugin/nf-schema'
include { savedSampleSheet } from '../modules/common/sample_sheet'
include { mergeGroupsOf ; refuseMergeGroups ; withoutMergeGroup } from '../modules/common/merge_samples'
include { DOWNLOAD } from '../modules/common/download'
include { FASTQC } from '../modules/common/fastqc'
include { GET_REFERENCES } from '../modules/common/get_references'
include { MULTIQC_REPORT } from '../modules/common/multiqc_report'
include { RNA_ANNOTATION } from '../modules/rna-seq/rna_annotation'
include { GET_STAR_INDEX } from '../modules/rna-seq/get_star_index'
include { RNA_ALIGN } from '../modules/rna-seq/rna_align'
include { RNA_COUNTS } from '../modules/rna-seq/rna_counts'
include { RNA_TRACKS } from '../modules/rna-seq/rna_tracks'
include { RNA_QC } from '../modules/rna-seq/rna_qc'

// Sheet rules a JSON schema cannot express: the exact columns, existing reference files, distinct
// reference IDs, and one annotation and organelle list per reference.
def checkSamples(sheet, rows, references) {
    def header = ['sample_id', 'species', 'read1_url', 'read2_url', 'strandedness', 'reference_fasta',
                  'reference_annotation', 'organelle_contigs', 'merge_group']
    def columns = sheet.withReader { reader -> reader.readLine() }?.split('\t')?.toList()
    if (columns != header) {
        error("${params.input}: expected header ${header.join(' ')}")
    }
    def referenceIds = [:]
    def annotations = [:]
    rows.each { row ->
        if (!references.resolve(row.reference_fasta).isFile()) {
            error("${params.input}: reference missing: ${row.reference_fasta}")
        }
        if (!references.resolve(row.reference_annotation).isFile()) {
            error("${params.input}: annotation missing: ${row.reference_annotation}")
        }
        def referenceId = row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, '')
        def previous = referenceIds.putIfAbsent(referenceId, row.reference_fasta)
        if (previous != null && previous != row.reference_fasta) {
            error("${params.input}: reference ID collision: ${previous} and ${row.reference_fasta} " +
                  "both use ${referenceId}; use distinct reference basenames")
        }
        def annotation = [row.reference_annotation, row.organelle_contigs]
        def recorded = annotations.putIfAbsent(row.reference_fasta, annotation)
        if (recorded != null && recorded != annotation) {
            error("${params.input}: rows using ${row.reference_fasta} disagree on reference_annotation " +
                  "or organelle_contigs")
        }
    }
}

workflow {
    // This script lives in workflows/; everything else it uses is relative to the repository.
    def repoDir = projectDir.parent
    // The same end-of-log banner as workflows/dap-seq.nf; see the notes there.
    workflow.onComplete = {
        def rule = '=' * 78
        def report = [
            rule,
            "PIPELINE ${workflow.success ? 'SUCCEEDED' : 'FAILED'}  (${workflow.runName})",
            "  duration: ${workflow.duration}",
            "  tasks:    ${workflow.stats.succeedCount} succeeded, ${workflow.stats.cachedCount} cached, " +
                "${workflow.stats.failedCount} failed, ${workflow.stats.ignoredCount} ignored",
            "  exit:     ${workflow.exitStatus}",
            "  output:   ${params.publish_base}/output",
            rule,
        ]
        log.info(report.join('\n'))
    }


    // assets/rna-seq.params.schema.json checks the sheet, paths and options.
    validateParameters()
    log.info(paramsSummaryLog(workflow))
    def sheet = savedSampleSheet()
    def referencesDir = file(params.references).toAbsolutePath()
    // Validate the whole sheet before any task starts, so a bad sheet downloads nothing.
    def sheetRows = samplesheetToList(sheet, "${repoDir}/assets/rna-seq.samples.schema.json")
        .collect { row -> row[0] }
    checkSamples(sheet, sheetRows, referencesDir)
    refuseMergeGroups(params.input, mergeGroupsOf(params.input, sheetRows), 'rna-seq')
    sheetRows = sheetRows.collect { row -> withoutMergeGroup(row) }
    samples = channel.fromList(sheetRows.collect { row ->
        row + [ref_id: row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, ''),
               layout: row.read2_url == '-' ? 'SE' : 'PE',
               organelles: row.organelle_contigs == '-' ? [] : row.organelle_contigs.tokenize(',')]
    })
    // One annotation and one STAR index per reference; samples rejoin them by ref_id.
    references = samples.unique { sample -> sample.ref_id }
        .map { meta ->
            def ref = [id: meta.ref_id, filename: meta.reference_fasta, annotation: meta.reference_annotation]
            tuple(ref, file("${referencesDir}/${ref.filename}", checkIfExists: true),
                  file("${referencesDir}/${meta.reference_annotation}", checkIfExists: true))
        }
    // The shared reference step reuses existing products; STAR needs only the sizes, but the
    // bwa-mem3 index will be used by the other sequencing modality pipelines.
    GET_REFERENCES(references.map { ref, fasta, _annotation -> tuple(ref, fasta) }, referencesDir)
    // Keep the ref GET_REFERENCES emits: its FASTA hash keys the STAR index record.
    sized = references.map { ref, fasta, annotation -> tuple(ref.id, fasta, annotation) }
        .join(GET_REFERENCES.out.sizes, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, fasta, annotation, ref, path ->
            def lengths = path.readLines().collect { line -> line.tokenize('\t')[1].toLong() }
            tuple(ref + [length: lengths.sum(), contigs: lengths.size()], fasta, annotation, path)
        }
    RNA_ANNOTATION(sized.map { ref, _fasta, annotation, path -> tuple(ref, annotation, path) })
    annotations = RNA_ANNOTATION.out.annotation.map { ref, gtf, rrna, maxIntron ->
        tuple(ref.id, ref, gtf, rrna, maxIntron.text.trim().toInteger())
    }
    GET_STAR_INDEX(sized.map { ref, fasta, _annotation, _path -> tuple(ref.id, ref, fasta) }
        .join(annotations, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, ref, fasta, _ref, gtf, _rrna, _maxIntron -> tuple(ref, fasta, gtf) }, referencesDir)
    // Parameters given on the command line arrive as strings.
    // A references-only run (workers' first) builds or checks references and processes no samples.
    DOWNLOAD(params.references_only ? channel.empty() : samples)
    // A single read path for SE, a list for PE.
    downloaded = DOWNLOAD.out.downloads.map { meta, mates ->
        tuple(meta, mates.size() == 1 ? mates[0] : mates)
    }
    // Observe each raw mate independently; STAR aligns the original reads.
    FASTQC(downloaded.flatMap { meta, reads ->
        [reads].flatten().collect { read ->
            tuple(meta, read.name.endsWith('.read2.fastq.gz') ? 'read2' : 'read1', read)
        }
    })
    alignmentInputs = downloaded.map { meta, reads -> tuple(meta.ref_id, meta, reads) }
        .combine(annotations, by: 0)
        .combine(GET_STAR_INDEX.out.index.map { refId, _ref, index -> tuple(refId, index) }, by: 0)
        .map { _refId, meta, reads, ref, _gtf, _rrna, maxIntron, index ->
            tuple(meta + [genome_size: ref.length, max_intron: maxIntron], reads, index)
        }
    RNA_ALIGN(alignmentInputs)
    // A sample STAR could not align (reads longer than DEF_readSeqLengthMax) has no BAM, so no
    // counts, tracks, or RNA QC: only its failure reason.
    RNA_ALIGN.out.failure.subscribe { meta, reason ->
        log.warn("${meta.id}: skipped alignment (${reason.text.trim()}); see " +
                 "${meta.id}.failure-reason.txt")
    }
    aligned = RNA_ALIGN.out.bam.map { meta, bam, bai -> tuple(meta.ref_id, meta, bam, bai) }
        .combine(annotations, by: 0)
    RNA_COUNTS(aligned.map { _refId, meta, bam, bai, _ref, gtf, _rrna, _maxIntron ->
        tuple(meta, bam, bai, gtf)
    })
    RNA_TRACKS(RNA_ALIGN.out.bam)
    qcInputs = aligned.map { _refId, meta, bam, bai, _ref, gtf, rrna, _maxIntron ->
            tuple(meta.id, meta, bam, bai, gtf, rrna)
        }
        .join(RNA_COUNTS.out.counts.map { meta, counts -> tuple(meta.id, counts) },
              failOnDuplicate: true, failOnMismatch: true)
        .join(RNA_COUNTS.out.summary.map { meta, summary -> tuple(meta.id, summary) },
              failOnDuplicate: true, failOnMismatch: true)
        .join(RNA_ALIGN.out.log.map { meta, log -> tuple(meta.id, log) },
              failOnDuplicate: true, failOnMismatch: true)
        .map { _id, meta, bam, bai, gtf, rrna, counts, summary, log ->
            tuple(meta, bam, bai, gtf, rrna, counts, summary, log)
        }
    RNA_QC(qcInputs)
    // Collect channels, not publishDir contents: wait for every library's reports.
    multiqcFiles = FASTQC.out.reports.map { _meta, _mate, _html, zip -> zip }
        .mix(RNA_ALIGN.out.log.map { _meta, log -> log })
        .mix(RNA_COUNTS.out.summary.map { _meta, summary -> summary })
        .mix(RNA_QC.out.summary.map { _meta, summary -> summary })
        .flatten().collect().map { paths -> paths.toSorted { it -> it.name } }
    // Record what produced this run beside its outputs, as workflows/dap-seq.nf does.
    def git = { List args ->
        try {
            def process = (['git', '-C', repoDir.toString()] + args).execute()
            // Trim only the end: porcelain status lines start with positional status columns.
            def text = process.text.stripTrailing()
            return process.waitFor() == 0 ? text : null
        } catch (IOException _ignored) {
            return null
        }
    }
    def gitSha = git.call(['rev-parse', 'HEAD']) ?: workflow.commitId ?: 'UNKNOWN'
    def branch = git.call(['rev-parse', '--abbrev-ref', 'HEAD'])
    def changes = branch == null ? null : git.call(['status', '--porcelain'])
    if (changes == null) {
        log.warn('Git unavailable: git-status.txt is UNKNOWN')
    }
    def engine = "container engine: ${workflow.containerEngine ?: 'none'}\n"
    def gitReport = changes == null ?
        "git status unavailable: ${repoDir} is not a Git checkout, or git is not installed\n" +
            engine :
        "branch: ${branch}\ncommit: ${gitSha}\n" + engine +
            (changes ? "dirty files:\n${changes}\n" : "dirty files: none\n")
    def runOutput = file("${params.publish_base}/output")
    runOutput.mkdirs()
    file("${repoDir}/conf/genesis-images.lock").copyTo(runOutput.resolve('genesis-images.lock'))
    runOutput.resolve('git-status.txt').text = gitReport
    MULTIQC_REPORT(multiqcFiles)
}
