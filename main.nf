#!/usr/bin/env nextflow
/*
 * ESPRESSO long-read transcript assembly with SQANTI3 QC/filtering.
 * Nextflow port of run.v2.sh. Work is scattered per "chunk" (today one
 * chromosome; the key is generic so sub-chromosome chunks can come later).
 */
nextflow.enable.dsl = 2

include { SPLIT_BAM; SPLIT_SJ }                                 from './modules/split'
include { ESPRESSO_S; ESPRESSO_C; FSM_FILTER }                  from './modules/espresso'
include { ESPRESSO_Q as ESPRESSO_Q_INITIAL }                    from './modules/espresso'
include { ESPRESSO_Q as ESPRESSO_Q_REQUANT }                    from './modules/espresso'
include { ESPRESSO_Q as ESPRESSO_Q_FSM }                        from './modules/espresso'
include { MERGE_ESPRESSO as MERGE_INITIAL }                     from './modules/merge'
include { MERGE_ESPRESSO as MERGE_FILTERED }                    from './modules/merge'
include { MERGE_ESPRESSO as MERGE_FSM }                         from './modules/merge'
include { MERGE_FSM_BAMS }                                      from './modules/merge'
include { SQANTI_QC; SQANTI_MERGE; SQANTI_FILTER; RESTORE_ENSEMBL } from './modules/sqanti'
include { FINALIZE }                                            from './modules/finalize'

// The bash pipeline visited per-chunk dirs with a C-locale glob ("chr1/" < "chr10/" < "chr2/"),
// and merge order (and so output order) follows it. Sort chunks the same way.
def chunkKey(String c) { c + '/' }

// Sort [chunk, ...] tuples into chunk order and return them as a list.
def sortByChunk(list) { list.sort(false) { a, b -> chunkKey(a[0]) <=> chunkKey(b[0]) } }

def asList(x) { x instanceof List ? x : [x] }

// <bam>.bai or <name>.bai
def findIndex(bam) {
    def bai = [file("${bam}.bai"), file(bam.toString().replaceAll(/\.bam$/, '.bai'))].find { it.exists() }
    if (!bai) error "No index (.bai) found for BAM ${bam}"
    return bai
}

def readSheet(path, required) {
    def f = file(path, checkIfExists: true)
    def rows = f.splitCsv(header: true)
    if (!rows) error "Samplesheet ${path} has no rows"
    def missing = required - rows[0].keySet()
    if (missing) error "Samplesheet ${path} is missing column(s): ${missing.join(', ')}"
    def ids = rows*.sample
    def dups = ids.findAll { id -> ids.count(id) > 1 }.unique()
    if (dups) error "Samplesheet ${path} has duplicate sample names: ${dups.join(', ')}"
    return rows
}

workflow {
    if (!params.longreads || !params.shortreads || !params.fasta || !params.gtf) {
        error "Required: --longreads <csv> --shortreads <csv> --fasta <fa> --gtf <gtf>"
    }

    // ---- inputs ----------------------------------------------------------------------
    def lr_rows = readSheet(params.longreads, ['sample', 'bam'])
    def sr_rows = readSheet(params.shortreads, ['sample', 'bam', 'sjout'])

    def ref     = Channel.value([file(params.fasta, checkIfExists: true),
                                 file("${params.fasta}.fai", checkIfExists: true)])
    def gtf     = Channel.value(file(params.gtf, checkIfExists: true))

    // long reads keep their samplesheet order: ESPRESSO numbers samples by it
    def longreads = Channel.fromList(lr_rows.withIndex().collect { row, i ->
        def bam = file(row.bam, checkIfExists: true)
        [[id: row.sample, group: row.group, index: i], bam, findIndex(bam)]
    })

    def sr_bams = sr_rows.collect { file(it.bam, checkIfExists: true) }
    def sr_bais = sr_bams.collect { findIndex(it) }
    def sr_names = (sr_bams + sr_bais)*.name
    if (sr_names.unique(false).size() != sr_names.size()) {
        error "Short-read BAM file names must be unique (they are staged into one directory)"
    }
    def sr_files = Channel.value(sr_bams + sr_bais)
    def sjouts   = Channel.value(sr_rows.collect { file(it.sjout, checkIfExists: true) })

    // ---- split long reads into chunks --------------------------------------------------
    SPLIT_BAM(longreads)

    def per_chunk = SPLIT_BAM.out.bams
        .flatMap { meta, bams ->
            asList(bams).collect { b -> [b.name.substring(meta.id.length() + 1).replaceAll(/\.bam$/, ''), meta, b] }
        }
        .groupTuple(size: lr_rows.size(), remainder: true)
        .map { chunk, metas, bams ->
            def s = [metas, bams].transpose().sort { it[0].index }
            [chunk, s.collect { it[0].id }, s.collect { it[1] }]
        }

    // ---- ESPRESSO S / C / Q ------------------------------------------------------------
    ESPRESSO_S(per_chunk, ref, gtf)

    def c_in = ESPRESSO_S.out.dir
        .join(ESPRESSO_S.out.tsv)
        .flatMap { chunk, dir, tsv ->
            def idxs = tsv.readLines().findAll { it.trim() }.collect { it.split('\t')[2] }
            idxs.collect { i -> [chunk, i, idxs.size(), dir] }
        }
    ESPRESSO_C(c_in, ref)

    def c_dirs = ESPRESSO_C.out.dir
        .map { chunk, n, d -> [groupKey(chunk, n), d] }
        .groupTuple()
        .map { key, dirs -> [key.toString(), dirs.sort { it.name as int }] }

    def chunk_data = ESPRESSO_S.out.tsv.join(c_dirs)     // [chunk, tsv.updated, [<i> dirs]]

    ESPRESSO_Q_INITIAL(chunk_data.combine(gtf))

    def q0     = ESPRESSO_Q_INITIAL.out.quant.toSortedList { a, b -> chunkKey(a[0]) <=> chunkKey(b[0]) }
    def chunks = q0.map { l -> l.collect { it[0] } }
    MERGE_INITIAL('initial', chunks, q0.map { l -> l.collect { it[1] } }, q0.map { l -> l.collect { it[2] } })

    // ---- SQANTI3 -----------------------------------------------------------------------
    SPLIT_SJ(chunks, sjouts)
    def sj_dirs = SPLIT_SJ.out.dirs.flatten().map { d -> [d.name, d] }

    def qc_in = ESPRESSO_Q_INITIAL.out.quant
        .map { chunk, q_gtf, esp -> [chunk, q_gtf] }
        .join(sj_dirs)
    SQANTI_QC(qc_in, sr_files, gtf, ref)

    def qc_dirs = SQANTI_QC.out.dir.toSortedList { a, b -> chunkKey(a[0]) <=> chunkKey(b[0]) }
    SQANTI_MERGE(chunks, qc_dirs.map { l -> l.collect { it[1] } })
    SQANTI_FILTER(SQANTI_MERGE.out.classification, SQANTI_MERGE.out.corrected_gtf)

    RESTORE_ENSEMBL(
        SQANTI_FILTER.out.ml_classification,
        SQANTI_FILTER.out.filtered_gtf,
        MERGE_INITIAL.out.merged.map { it[0] },
        chunks
    )
    def filtered_gtfs = RESTORE_ENSEMBL.out.per_chunk.flatten()
        .map { f -> [f.name.replaceAll(/_N2_R0_updated\.filtered\.gtf$/, ''), f] }

    // ---- requant against the filtered GTF ----------------------------------------------
    ESPRESSO_Q_REQUANT(chunk_data.join(filtered_gtfs))

    def q2 = ESPRESSO_Q_REQUANT.out.quant.toSortedList { a, b -> chunkKey(a[0]) <=> chunkKey(b[0]) }
    MERGE_FILTERED('filtered', chunks, q2.map { l -> l.collect { it[1] } }, q2.map { l -> l.collect { it[2] } })

    // ---- FSM-only requant --------------------------------------------------------------
    FSM_FILTER(chunk_data.join(ESPRESSO_Q_REQUANT.out.compat))
    ESPRESSO_Q_FSM(FSM_FILTER.out.q_in.join(filtered_gtfs))

    def qf = ESPRESSO_Q_FSM.out.quant.toSortedList { a, b -> chunkKey(a[0]) <=> chunkKey(b[0]) }
    MERGE_FSM('fsm', chunks, qf.map { l -> l.collect { it[1] } }, qf.map { l -> l.collect { it[2] } })

    def fsm_bams = FSM_FILTER.out.bams
        .flatMap { chunk, bams -> asList(bams).collect { b -> [b.baseName, chunk, b] } }
        .groupTuple()
        .map { sample, cs, bams -> [sample, sortByChunk([cs, bams].transpose()).collect { it[1] }] }
    MERGE_FSM_BAMS(fsm_bams)

    // ---- final filtering and matrices --------------------------------------------------
    FINALIZE(MERGE_FSM.out.merged, SQANTI_FILTER.out.ml_classification, gtf)
}
