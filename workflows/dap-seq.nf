nextflow.enable.dsl = 2

include { validateParameters; paramsSummaryLog; samplesheetToList } from 'plugin/nf-schema'
include { savedSampleSheet } from '../modules/common/sample_sheet'
include { GET_REFERENCES } from '../modules/common/get_references'
include { DOWNLOAD } from '../modules/common/download'
include { FASTQC } from '../modules/common/fastqc'
include { METADATA } from '../modules/dap-seq/metadata'
include { BWA_MEM3_ALIGN } from '../modules/dap-seq/bwa_mem3_align'
include { QC } from '../modules/dap-seq/qc'
include { MULTIQC } from '../modules/dap-seq/multiqc'
include { TRACKS } from '../modules/dap-seq/tracks'
include { CALL_PEAKS } from '../modules/dap-seq/call_peaks'
include { QUANTIFY } from '../modules/dap-seq/quantify'
include { MERGE_SAMPLE_BAM ; mergeGroupsOf ; withoutMergeGroup } from '../modules/common/merge_samples'

// Sheet rules a JSON schema cannot express: the exact columns, existing reference FASTAs,
// distinct reference IDs, valid control assignments and merge groups (mergedExperiments). Rows
// come from samplesheetToList. Returns the merged experiments.
def checkSamples(sheet, rows, references) {
    def header = ['sample_id', 'species', 'read1_url', 'read2_url', 'control_sample', 'reference_fasta',
                  'merge_group']
    def columns = sheet.withReader { reader -> reader.readLine() }?.split('\t')?.toList()
    if (columns != header) {
        error("${params.input}: expected header ${header.join(' ')}")
    }
    def referenceIds = [:]
    rows.each { row ->
        if (!references.resolve(row.reference_fasta).isFile()) {
            error("${params.input}: reference missing: ${row.reference_fasta}")
        }
        def referenceId = row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, '')
        def previous = referenceIds.putIfAbsent(referenceId, row.reference_fasta)
        if (previous != null && previous != row.reference_fasta) {
            error("${params.input}: reference ID collision: ${previous} and ${row.reference_fasta} " +
                  "both use ${referenceId}; use distinct reference basenames")
        }
    }
    def samples = rows.collectEntries { row -> [(row.id): row] }
    rows.findAll { row -> row.control != '-' }.each { row ->
        def control = samples[row.control]
        if (control == null || row.control == row.id || control.control != '-' ||
                control.species != row.species || control.reference_fasta != row.reference_fasta ||
                (control.read2_url == '-') != (row.read2_url == '-')) {
            error("${params.input}: invalid control ${row.control} for ${row.id}")
        }
    }
    return mergedExperiments(rows, mergeGroupsOf(params.input, rows))
}

// The sheet's merged experiments: each merge_group of several rows, all treatments of one species,
// reference and layout. Its peaks are called once, against the distinct controls its rows name in
// control_sample: that control as it is, if there is one, or else all of them merged, as
// GROUP_control. A control has its own merge_group, so a control used by several experiments is
// merged into each, and still analysed on its own.
def mergedExperiments(rows, groups) {
    def experiments = groups.findAll { _name, members -> members.size() > 1 }
        .collectEntries { name, members ->
            if (members.any { row -> row.control == '-' }) {
                error("${params.input}: merge_group ${name} includes a control; give each control " +
                      "its own merge_group (an experiment's controls are those its rows name in " +
                      "control_sample)")
            }
            if (members.collect { row -> [row.species, row.reference_fasta, row.read2_url == '-'] }
                    .unique().size() > 1) {
                error("${params.input}: merge_group ${name} mixes species, references or layouts")
            }
            def controls = members.collect { row -> row.control }.unique()
            [(name): [species: members[0].species, treatments: members.collect { row -> row.id },
                      controls: controls,
                      control: controls.size() == 1 ? controls[0] : "${name}_control"]]
        }
    // A merged control publishes nothing, but its name must not be any other sample's.
    def names = (rows.collect { row -> row.id } + experiments.keySet()) as Set
    experiments.each { name, experiment ->
        if (experiment.controls.size() > 1 && names.contains(experiment.control)) {
            error("${params.input}: merge_group ${name}: its merged control would be " +
                  "${experiment.control}, which the sheet already uses")
        }
    }
    return experiments
}

// One merged experiment once each of its libraries was aligned or skipped (DOWNLOAD), from its
// [role, outcome] pairs: the treatments and controls to merge, in sheet order, which keeps the
// merges' cache keys from run to run, and the record of every library: included, skipped (with
// DOWNLOAD's reason) or missing (neither aligned nor skipped, as when the run stopped early), with
// a warning for each library left out.
def experimentPlan(name, experiment, parts) {
    def outcomes = parts.collectEntries { _role, outcome -> [(outcome.meta.id): outcome] }
    def record = ['sample_id\trole\tstatus\treason']
    def warnings = []
    def hasMissing = false
    def included = { ids, role ->
        ids.findAll { id ->
            def outcome = outcomes[id]
            def status = outcome == null ? 'missing' : (outcome.bams ? 'included' : 'skipped')
            if (status == 'missing') {
                hasMissing = true
            }
            def reason = outcome?.reason?.replace('\t', ' ') ?: '-'
            record << [id, role, status, reason].join('\t')
            if (status != 'included') {
                warnings << "${name}: merged without its ${role} ${id}: ${status}" +
                    (outcome?.reason ? " (${outcome.reason})" : '') + "; see ${name}.merge.tsv"
            }
            status == 'included'
        }.collect { id -> outcomes[id] }
    }
    def treatments = included.call(experiment.treatments, 'treatment')
    def controls = included.call(experiment.controls, 'control')
    if (hasMissing) {
        warnings << "${name}: not merged: run stopped before all libraries completed"
    } else if (!treatments) {
        warnings << "${name}: not merged: none of its treatments was aligned; see ${name}.merge.tsv"
    } else if (!controls) {
        warnings << "${name}: no peaks called: none of its controls was aligned; see ${name}.merge.tsv"
    }
    [name: name, experiment: experiment, treatments: treatments, controls: controls,
     hasMissing: hasMissing, record: record.join('\n') + '\n', warnings: warnings]
}

// The meta map of libraries merged into the sample ID, with what later steps read from it.
def mergedMeta(id, library, control, members) {
    [id: id, species: library.species, control: control, reference_fasta: library.reference_fasta,
     ref_id: library.ref_id, layout: library.layout, genome_size: library.genome_size, members: members]
}

workflow {
    // This script lives in workflows/; everything else it uses is relative to the repository.
    def repoDir = projectDir.parent
    // Print an unmistakable banner as the last thing in the log. The submission script should set
    // NXF_ANSI_LOG=false so the log stays readable in a file, which leaves it as a flat stream of
    // process notices: without this it is hard to tell a run that finished from one that died, or
    // one that is still going.
    // NOTE: assigned here inside the entry workflow rather than declared in nextflow.config, where
    // workflow handlers are deprecated, or as a top-level "workflow.onComplete {}" statement, which
    // nextflow lint rejects as a statement mixed with script declarations. The "onComplete:" entry
    // workflow section would be tidier still, but it only compiles under NXF_SYNTAX_PARSER=v2, and
    // v2 cannot resolve the nf-dotenv "dotenv()" calls that every module uses to pick its container.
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
        // NOTE: deliberately no workflow.errorMessage here. process.shell sets -x, so for a failed
        // task that field holds the whole shell trace and would bury this summary. Nextflow already
        // prints the failing process, its exit status and its work dir immediately above.
        log.info(report.join('\n'))
    }

    // assets/dap-seq.params.schema.json checks the sheet, paths and BWA options.
    validateParameters()
    log.info(paramsSummaryLog(workflow))
    def sheet = savedSampleSheet()
    def referencesDir = file(params.references).toAbsolutePath()
    // Parameters given on the command line arrive as strings.
    def bwaOptions = [
        batch_size: params.bwa_batch_size, seed_length: params.bwa_seed_length,
        max_seed_occurrences: params.bwa_max_seed_occurrences,
        score_threshold: params.bwa_score_threshold
    ]
    // Validate the whole sheet before any task starts, so a bad sheet downloads nothing.
    def sheetRows = samplesheetToList(sheet, "${repoDir}/assets/dap-seq.samples.schema.json")
        .collect { row -> row[0] }
    def experiments = checkSamples(sheet, sheetRows, referencesDir)
    sheetRows = sheetRows.collect { row -> withoutMergeGroup(row) }
    samples = channel.fromList(sheetRows.collect { row ->
        row + [ref_id: row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, ''),
               layout: row.read2_url == '-' ? 'SE' : 'PE']
    })
    // Check each reference once; downstream steps rejoin samples to it by ref_id.
    references = samples.unique { sample -> sample.ref_id }
        .map { meta ->
            def ref = [id: meta.ref_id, filename: meta.reference_fasta]
            tuple(ref, file("${referencesDir}/${ref.filename}", checkIfExists: true))
        }
    GET_REFERENCES(references, referencesDir)
    sizes_ch = GET_REFERENCES.out.sizes
    indexes = GET_REFERENCES.out.indexes
    // Parameters given on the command line arrive as strings.
    // A references-only run (workers' first) builds or checks references and processes no samples.
    DOWNLOAD(params.references_only ? channel.empty() : samples)
    // A treatment whose control was skipped (DOWNLOAD) has no peaks. A merged experiment's record
    // reports its skipped libraries (experimentPlan).
    def merged = experiments.values().collectMany { experiment -> experiment.treatments } as Set
    DOWNLOAD.out.failures.subscribe { meta, _reason ->
        sheetRows.findAll { row -> row.control == meta.id && !merged.contains(row.id) }.each { row ->
            log.warn("${row.id}: no peaks called: its control ${meta.id} was skipped")
        }
    }
    // A single read path for SE, a list for PE.
    downloaded = DOWNLOAD.out.downloads.map { meta, mates ->
        tuple(meta.id, meta, mates.size() == 1 ? mates[0] : mates)
    }
    // Observe each raw mate independently; alignment continues to consume the original reads.
    fastqcInputs = downloaded.flatMap { _id, meta, reads ->
        def files = reads instanceof List ? reads : [reads]
        files.collect { read ->
            def mate = read.name.endsWith('.read2.fastq.gz') ? 'read2' : 'read1'
            tuple(meta, mate, read)
        }
    }
    FASTQC(fastqcInputs)
    metadataInputs = downloaded.map { _id, meta, reads -> tuple(meta.ref_id, meta, reads) }
        .combine(sizes_ch, by: 0)
        .map { _refId, meta, reads, _ref, path -> tuple(meta, reads, path) }
    METADATA(metadataInputs)
    inferred = METADATA.out.metadata.map { meta, path ->
        def lines = path.readLines()
        def values = [lines[0].split('\t').toList(), lines[1].split('\t').toList()]
            .transpose().collectEntries { pair -> pair }
        tuple(meta.id, meta + [
            genome_size: values.genome_size.toLong(),
            read_length: values.analysis_read_length.toInteger()
        ], path)
    }
    alignmentInputs = downloaded.join(inferred, by: 0, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, _original, reads, meta, metadata -> tuple(meta.ref_id, meta, reads, metadata) }
        .combine(indexes, by: 0)
        .map { _refId, meta, reads, metadata, _ref, index -> tuple(meta, reads, metadata, index) }
    BWA_MEM3_ALIGN(alignmentInputs, bwaOptions, params.spp_read_length)
    aligned = BWA_MEM3_ALIGN.out.aligned
    sppBams = BWA_MEM3_ALIGN.out.spp.map { meta, sppBam -> tuple(meta.id, sppBam) }
    qcInputs = aligned
        .map { meta, bam, bai, qcBam, qcBai -> tuple(meta.id, meta, bam, bai, qcBam, qcBai) }
        .join(sppBams, by: 0, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, meta, bam, bai, qcBam, qcBai, sppBam ->
            tuple(meta, bam, bai, qcBam, qcBai, sppBam)
        }
    QC(qcInputs, file(params.spp_script))
    // Collect channels, not publishDir contents: wait for every library's QC and metadata.
    multiqcFiles = FASTQC.out.reports.map { _meta, _mate, _html, zip -> zip }
        .mix(QC.out.reports.map { _meta, reports -> reports })
        .mix(METADATA.out.metadata.map { _meta, path -> path })
        .flatten().collect().map { paths -> paths.toSorted { path -> path.name } }
    // Only the samples downloaded: a skipped one has no reports.
    multiqcSamples = downloaded.map { _id, meta, _reads ->
        [id: meta.id, species: meta.species, ref_id: meta.ref_id,
         reference_fasta: meta.reference_fasta, layout: meta.layout, control: meta.control]
    }.collect().map { rows -> rows.toSorted { row -> row.id } }
    // Record what produced this run beside its outputs: the container image pins, and the
    // checkout's branch, commit and uncommitted changes. Local runs can have a null commitId.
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
    // MultiQC's source status ignores untracked files; git-status.txt lists them too.
    def sourceStatus = changes == null ? 'UNKNOWN' :
        (changes.readLines().any { line -> !line.startsWith('??') } ? 'dirty' : 'clean')
    if (changes == null) {
        log.warn('Git unavailable: git-status.txt and MultiQC source provenance are UNKNOWN')
    }
    // Curation treats a run as complete only from a clean checkout run in pinned containers.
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
    def reportProvenance = [name: file(params.run_dir).name, git_sha: gitSha,
                           source_status: sourceStatus, pipeline_version: workflow.manifest.version]
    MULTIQC(multiqcFiles, multiqcSamples, reportProvenance,
            file("${repoDir}/multiqc_config.yaml"),
            file("${repoDir}/genesis_tools/src/genesis_tools/multiqc_reporting.py"))
    // Each merged experiment's libraries, aligned or skipped, gathered once all have arrived; a
    // control can be in several experiments. remainder keeps an experiment that never got them all.
    def roles = [:]
    experiments.each { name, experiment ->
        experiment.treatments.each { id -> roles[id] = (roles[id] ?: []) + [[name, 'treatment']] }
        experiment.controls.each { id -> roles[id] = (roles[id] ?: []) + [[name, 'control']] }
    }
    plans = aligned
        .map { meta, bam, bai, qcBam, qcBai ->
            tuple(meta.id, [meta: meta, bams: [bam, bai, qcBam, qcBai]])
        }
        .mix(DOWNLOAD.out.failures.map { meta, reason ->
            tuple(meta.id, [meta: meta, reason: reason.text.trim()])
        })
        .flatMap { id, outcome ->
            (roles[id] ?: []).collect { name, role ->
                def experiment = experiments[name]
                def size = experiment.treatments.size() + experiment.controls.size()
                tuple(groupKey(name, size), role, outcome)
            }
        }
        .groupTuple(remainder: true)
        .map { key, partRoles, outcomes ->
            def name = key.toString()
            experimentPlan(name, experiments[name], [partRoles, outcomes].transpose())
        }
    // Each experiment's record goes beside its outputs, its warnings in the log. Skip writing a
    // merge record or launching MERGE_SAMPLE_BAM if the run stopped before every member arrived.
    plans.subscribe { plan ->
        if (!plan.hasMissing) {
            def folder = "${params.publish_base}/output/${plan.experiment.species}/${plan.name}"
            def record = file("${folder}/${plan.name}.merge.tsv")
            record.parent.mkdirs()
            record.text = plan.record
        }
        plan.warnings.each { warning -> log.warn(warning) }
    }
    // An experiment merges its treatments' main and, for paired-end, read 1 BAMs, and its controls'
    // main BAMs when it has several.
    mergeInputs = plans.filter { plan -> !plan.hasMissing && plan.treatments }.flatMap { plan ->
        def first = plan.treatments[0].meta
        def members = plan.treatments.collect { library -> library.meta.id }
        def meta = mergedMeta(plan.name, first, plan.experiment.control, members)
        def inputs = [tuple(meta, "${plan.name}.primary.bam",
                            plan.treatments.collect { library -> library.bams[0] })]
        if (first.layout == 'PE') {
            inputs << tuple(meta, "${plan.name}.qc.bam",
                            plan.treatments.collect { library -> library.bams[2] })
        }
        if (plan.experiment.controls.size() > 1 && plan.controls) {
            def control = plan.experiment.control
            def controlMeta = mergedMeta(control, plan.controls[0].meta, '-',
                                         plan.controls.collect { library -> library.meta.id })
            inputs << tuple(controlMeta, "${control}.primary.bam",
                            plan.controls.collect { library -> library.bams[0] })
        }
        inputs
    }
    MERGE_SAMPLE_BAM(mergeInputs)
    mergedBams = MERGE_SAMPLE_BAM.out.bam.branch { _meta, bam, _bai ->
        readOne: bam.name.endsWith('.qc.bam')
        main: true
    }
    // NOTE: a single-end library's read 1 BAM is its main BAM, which TRACKS reads only for
    // paired-end samples. A merged single-end sample passes its first library's as a stand-in:
    // its own main BAM, staged twice under one name, would collide.
    readOneBams = mergedBams.readOne.map { meta, bam, bai -> tuple(meta.id, bam, bai) }
        .mix(plans.filter { plan -> plan.treatments && plan.treatments[0].meta.layout == 'SE' }
            .map { plan -> tuple(plan.name, plan.treatments[0].bams[2], plan.treatments[0].bams[3]) })
    mergedTreatments = mergedBams.main.filter { meta, _bam, _bai -> meta.control != '-' }
        .map { meta, bam, bai -> tuple(meta.id, meta, bam, bai) }
        .join(readOneBams, by: 0, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, meta, bam, bai, qcBam, qcBai -> tuple(meta, bam, bai, qcBam, qcBai) }
    // The samples analysed: each library not merged into an experiment (controls included), and
    // each merged experiment. Merged controls are only peak calling's.
    analysed = aligned.filter { meta, _bam, _bai, _qcBam, _qcBai -> !merged.contains(meta.id) }
        .mix(mergedTreatments)
    TRACKS(analysed)
    mainBams = analysed.map { meta, bam, bai, _qcBam, _qcBai -> tuple(meta, bam, bai) }
        .mix(mergedBams.main.filter { meta, _bam, _bai -> meta.control == '-' })
    treatments = mainBams.filter { meta, _bam, _bai -> meta.control != '-' }
        .map { meta, bam, bai -> tuple(meta.control, meta, bam, bai) }
    controls = mainBams.filter { meta, _bam, _bai -> meta.control == '-' }
        .map { meta, bam, bai -> tuple(meta.id, bam, bai) }
    peakInputs = treatments.combine(controls, by: 0)
        .map { _controlId, meta, bam, bai, controlBam, controlBai ->
            tuple(meta, bam, bai, controlBam, controlBai)
        }
    CALL_PEAKS(peakInputs)
    // A sample MACS3 could not model has no peaks, so no quantification: only its failure reason.
    CALL_PEAKS.out.failure.subscribe { meta, reason ->
        log.warn("${meta.id}: no peaks called (${reason.text.trim()}); see " +
                 "${meta.id}.failure-reason.txt")
    }
    peaksBySample = CALL_PEAKS.out.peaks.map { meta, peaks -> tuple(meta.id, meta, peaks) }
    bamsBySample = mainBams.map { meta, bam, bai -> tuple(meta.id, bam, bai) }
    coverageBySample = TRACKS.out.rpkm.map { meta, coverage -> tuple(meta.id, coverage) }
    quantificationInputs = peaksBySample.join(bamsBySample, by: 0, failOnDuplicate: true)
        .join(coverageBySample, by: 0, failOnDuplicate: true)
        .map { _id, meta, peaks, bam, _bai, coverage ->
            tuple(meta.ref_id, meta, peaks, bam, coverage)
        }
        .combine(sizes_ch, by: 0)
        .map { _refId, meta, peaks, bam, coverage, _ref, path ->
            tuple(meta, peaks, bam, coverage, path)
        }
    QUANTIFY(quantificationInputs)
}
