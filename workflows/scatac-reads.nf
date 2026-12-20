nextflow.enable.dsl = 2

include { validateParameters; paramsSummaryLog; samplesheetToList } from 'plugin/nf-schema'
include { savedSampleSheet } from '../modules/common/sample_sheet'
include { mergeGroupsOf ; refuseMergeGroups ; withoutMergeGroup } from '../modules/common/merge_samples'
include { GET_REFERENCES } from '../modules/common/get_references'
include { MULTIQC_REPORT } from '../modules/common/multiqc_report'
include { GET_CHROMAP_INDEX } from '../modules/scatac-seq/get_chromap_index'
include { GET_WHITELIST } from '../modules/scatac-seq/get_whitelist'
include { DOWNLOAD_SCATAC_READS } from '../modules/scatac-seq/download_scatac_reads'
include { SCATAC_CHROMAP } from '../modules/scatac-seq/scatac_chromap'
include { SCATAC_CELLS } from '../modules/scatac-seq/scatac_cells'
include { SCATAC_PSEUDOBULKS } from '../modules/scatac-seq/scatac_pseudobulks'

// The barcode read of each chemistry: its length, and where the cell barcode starts in it. 10x
// ATAC reads the 16-base barcode alone, multiome ATAC after an 8-base spacer. sci-ATAC's 28-base
// index read (a fixed sample index, then the combinatorial cell index) is the barcode as a whole;
// there is no list to correct it against.
def barcodeRead(chemistry) {
    return [
        '10x-atac-v1': [length: 16, start: 0],
        '10x-atac-v2': [length: 16, start: 0],
        '10x-multiome-atac': [length: 24, start: 8],
        'sci-atac': [length: 28, start: 0],
    ][chemistry]
}

// 10x barcode lists the workflow downloads into the references folder when they are missing: the
// source, pinned (to a commit, or a versioned Zenodo record), and the SHA256 of the file as served.
// GET_WHITELIST stores each as plain text under its name here, decompressing a gzipped one.
def knownWhitelists() {
    return [
        '737K-cratac-v1.txt': [
            url: 'https://raw.githubusercontent.com/10XGenomics/cellranger-atac/' +
                '5753003c286de55c193f02e1d66c847cb635aa60/lib/python/barcodes/737K-cratac-v1.txt',
            sha256: '707392c93c1ee4168631958a8df61aeefc6eb2d5a3ca3e9ad54e069d8e7fd776',
        ],
        '737K-arc-v1.txt': [
            url: 'https://zenodo.org/records/14973592/files/737K-arc-v1.snATAC.txt.gz',
            sha256: '8d9aa8efdda30848e6f60a228a94e6f06eb7213d33a3558fb2ef7c8e53e4340e',
        ],
    ]
}

// Sheet rules a JSON schema cannot express: the exact columns, existing reference files, a
// whitelist that exists or can be downloaded, distinct reference IDs, one gene annotation and organelle list per reference, and runs
// used by one library only.
def checkSamples(sheet, rows, references) {
    def header = ['sample_id', 'species', 'sra_runs', 'chemistry', 'cells_url', 'reference_fasta',
                  'reference_genes', 'organelle_contigs', 'barcode_whitelist', 'merge_group']
    def columns = sheet.withReader { reader -> reader.readLine() }?.split('\t')?.toList()
    if (columns != header) {
        error("${params.input}: expected header ${header.join(' ')}")
    }
    def referenceIds = [:]
    def annotations = [:]
    def runs = [:]
    rows.each { row ->
        if (!references.resolve(row.reference_fasta).isFile()) {
            error("${params.input}: reference missing: ${row.reference_fasta}")
        }
        if (row.reference_genes != '-' && !references.resolve(row.reference_genes).isFile()) {
            error("${params.input}: gene annotation missing: ${row.reference_genes}")
        }
        if (row.chemistry == 'sci-atac' && row.barcode_whitelist != '-') {
            error("${params.input}: ${row.sample_id}: sci-atac barcodes are combinatorial; set " +
                  "barcode_whitelist to -")
        }
        if (row.barcode_whitelist != '-' && !references.resolve(row.barcode_whitelist).isFile() &&
            !knownWhitelists().containsKey(row.barcode_whitelist)) {
            error("${params.input}: barcode whitelist missing: ${row.barcode_whitelist} (the workflow " +
                  "downloads only ${knownWhitelists().keySet().join(', ')})")
        }
        row.sra_runs.tokenize(',').each { run ->
            def owner = runs.putIfAbsent(run, row.id)
            if (owner != null) {
                error("${params.input}: run ${run} is listed for both ${owner} and ${row.id}")
            }
        }
        def referenceId = row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, '')
        def previous = referenceIds.putIfAbsent(referenceId, row.reference_fasta)
        if (previous != null && previous != row.reference_fasta) {
            error("${params.input}: reference ID collision: ${previous} and ${row.reference_fasta} " +
                  "both use ${referenceId}; use distinct reference basenames")
        }
        def annotation = [row.reference_genes, row.organelle_contigs]
        def recorded = annotations.putIfAbsent(row.reference_fasta, annotation)
        if (recorded != null && recorded != annotation) {
            error("${params.input}: rows using ${row.reference_fasta} disagree on reference_genes or " +
                  "organelle_contigs")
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

    // assets/scatac-reads.params.schema.json checks the sheet, paths and options.
    validateParameters()
    log.info(paramsSummaryLog(workflow))
    def sheet = savedSampleSheet()
    def referencesDir = file(params.references).toAbsolutePath()
    // Validate the whole sheet before any task starts, so a bad sheet downloads nothing.
    def sheetRows = samplesheetToList(sheet, "${repoDir}/assets/scatac-reads.samples.schema.json")
        .collect { row -> row[0] }
    checkSamples(sheet, sheetRows, referencesDir)
    refuseMergeGroups(params.input, mergeGroupsOf(params.input, sheetRows), 'scatac-reads')
    sheetRows = sheetRows.collect { row -> withoutMergeGroup(row) }
    samples = channel.fromList(sheetRows.collect { row ->
        row + [ref_id: row.reference_fasta.replaceFirst(/\.(fa|fasta|fna)\.gz$/, ''),
               organelles: row.organelle_contigs == '-' ? [] : row.organelle_contigs.tokenize(','),
               runs: row.sra_runs.tokenize(','), barcode_length: barcodeRead(row.chemistry).length,
               barcode_start: barcodeRead(row.chemistry).start]
    })
    // The shared reference step gives chromosome sizes, reusing existing products, and builds the
    // bwa-mem3 index for other modalities; the chromap index is reused the same way.
    references = samples.unique { sample -> sample.ref_id }
        .map { meta ->
            def ref = [id: meta.ref_id, filename: meta.reference_fasta]
            tuple(ref, file("${referencesDir}/${ref.filename}", checkIfExists: true))
        }
    GET_REFERENCES(references, referencesDir)
    sizes_ch = GET_REFERENCES.out.sizes.map { refId, _ref, path -> tuple(refId, path) }
    // Keep the ref GET_REFERENCES emits: its FASTA hash keys the chromap index record.
    GET_CHROMAP_INDEX(references.map { ref, fasta -> tuple(ref.id, fasta) }
        .join(GET_REFERENCES.out.sizes, failOnDuplicate: true, failOnMismatch: true)
        .map { _id, fasta, ref, sizes ->
            def length = sizes.readLines().sum(0L) { line -> line.tokenize('\t')[1].toLong() }
            tuple(ref + [length: length], fasta)
        }, referencesDir)
    // Each barcode list once: the references folder's copy, or a download of a known list.
    named = samples.map { meta -> meta.barcode_whitelist }.filter { name -> name != '-' }.unique()
        .branch { name ->
            present: referencesDir.resolve(name).isFile()
            missing: true
        }
    GET_WHITELIST(named.missing.map { name ->
        tuple(name, knownWhitelists()[name].url, knownWhitelists()[name].sha256)
    })
    whitelists = named.present.map { name -> tuple(name, referencesDir.resolve(name)) }
        .mix(GET_WHITELIST.out.whitelist)
        .mix(channel.of(tuple('-', [])))
    // One task per run (lane), fetched and converted at once; a library's runs are mapped together.
    // A references-only run (workers' first) builds or checks references and processes no samples.
    DOWNLOAD_SCATAC_READS((params.references_only ? channel.empty() : samples).flatMap { meta ->
        meta.runs.collect { run -> tuple(meta, run) }
    })
    libraries = DOWNLOAD_SCATAC_READS.out.reads
        .map { meta, run, r1, r2, barcodes ->
            tuple(groupKey(meta.id, meta.runs.size()), meta, run, r1, r2, barcodes)
        }
        .groupTuple()
        .map { _id, metas, runs, r1, r2, barcodes ->
            def meta = metas[0]
            // Keep the sheet's run order, so the inputs and so the outputs are reproducible.
            def order = meta.runs.collect { run -> runs.indexOf(run) }
            tuple(meta.ref_id, meta, order.collect { i -> r1[i] }, order.collect { i -> r2[i] },
                  order.collect { i -> barcodes[i] })
        }
        .combine(sizes_ch, by: 0)
        .combine(GET_CHROMAP_INDEX.out.index, by: 0)
        .map { _refId, meta, r1, r2, barcodes, sizes, index ->
            tuple(meta.barcode_whitelist, meta, r1, r2, barcodes, sizes, index)
        }
        .combine(whitelists, by: 0)
        .map { _name, meta, r1, r2, barcodes, sizes, index, whitelist ->
            def length = sizes.readLines().sum(0L) { line -> line.tokenize('\t')[1].toLong() }
            tuple(meta + [genome_length: length], r1, r2, barcodes,
                  file("${referencesDir}/${meta.reference_fasta}"), index, whitelist)
        }
    SCATAC_CHROMAP(libraries)
    SCATAC_CELLS(SCATAC_CHROMAP.out.fragments)
    SCATAC_PSEUDOBULKS(SCATAC_CELLS.out.cells, sizes_ch, referencesDir)
    // Collect channels, not publishDir contents: wait for every library's reports.
    multiqcFiles = SCATAC_PSEUDOBULKS.out.multiqc
        .flatten().collect().map { paths -> paths.toSorted { path -> path.name } }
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
