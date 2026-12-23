// Runs RNA_ALIGN on the samples in --input (sample_id, read1: path), so tests/verify_rna.py can
// check STAR's DEF_readSeqLengthMax skip path offline with stand-in STAR and samtools on PATH.
// Samples that produce a BAM and STAR log (matching workflows/rna-seq.nf's downstream join) are
// listed in --run_dir/aligned.txt; skipped ones in --run_dir/failures.txt.
nextflow.enable.dsl = 2

include { RNA_ALIGN } from '../modules/rna-seq/rna_align'

workflow {
    def index = file(params.index_dir)
    def samples = channel.fromPath(params.input)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def meta = [id: row.sample_id, species: 'Plant', layout: 'SE',
                        genome_size: 1000, max_intron: 5000]
            tuple(meta, file(row.read1), index)
        }
    RNA_ALIGN(samples)
    RNA_ALIGN.out.bam
        .map { meta, _bam, _bai -> tuple(meta.id, meta) }
        .join(RNA_ALIGN.out.log.map { meta, _log -> tuple(meta.id, meta) },
              failOnDuplicate: true, failOnMismatch: true)
        .join(RNA_ALIGN.out.junctions.map { meta, _sj -> tuple(meta.id, meta) },
              failOnDuplicate: true, failOnMismatch: true)
        .map { id, _m1, _m2, _m3 -> id }
        .collectFile(name: 'aligned.txt', storeDir: params.run_dir, newLine: true, sort: true)
    RNA_ALIGN.out.failure
        .map { meta, _reason -> meta.id }
        .collectFile(name: 'failures.txt', storeDir: params.run_dir, newLine: true, sort: true)
}
