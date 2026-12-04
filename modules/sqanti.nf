/*
 * SQANTI3 QC per chunk, merge, ML filter, and restoring Ensembl transcripts
 * the filter called artifacts.
 */

process SQANTI_QC {
    tag "${chunk}"
    label 'sqanti'

    input:
    tuple val(chunk), path(iso_gtf), path(sj_dir, stageAs: 'sj')
    path sr_files, stageAs: 'sr/*'      // STAR BAMs plus their .bai files
    path gtf
    tuple path(fasta), path(fai)

    output:
    tuple val(chunk), path("${chunk}", type: 'dir'), emit: dir

    script:
    """
    ls -1 \$PWD/sr/*.bam > sr_bams.fofn

    set +u; source activate SQANTI3.env; set -u
    /app/SQANTI3-5.2.1/sqanti3_qc.py \\
        -t ${task.cpus} \\
        -d ${chunk} \\
        -c sj \\
        --SR_bam sr_bams.fofn \\
        ${iso_gtf} ${gtf} ${fasta}
    """

    stub:
    def p = "${chunk}_N2_R0_updated"
    """
    mkdir -p ${chunk}
    printf "isoform\tchrom\tlength\tstructural_category\n${chunk}_tx\t${chunk}\t100\tfull-splice_match\n" > ${chunk}/${p}_classification.txt
    printf "isoform\tjunction_number\n" > ${chunk}/${p}_junctions.txt
    for s in _corrected.faa _corrected.fasta _corrected.genePred _corrected.gtf _corrected.gtf.cds.gff; do
        touch ${chunk}/${p}\$s
    done
    touch ${chunk}/refAnnotation_${p}.genePred
    """
}

/*
 * Concatenate the per-chunk QC outputs (in chunk order; the first chunk's
 * header is kept for the two files that have one).
 */
process SQANTI_MERGE {
    label 'utils'

    input:
    val chunks
    path qc_dirs, stageAs: 'sqanti/*'

    output:
    path "merged_N2_R0_updated_classification.txt",       emit: classification
    path "merged_N2_R0_updated_corrected.gtf",            emit: corrected_gtf
    path "merged_*",                                      emit: all
    path "refAnnotation_merged_N2_R0_updated.genePred",   emit: ref_genepred

    script:
    def first = chunks[0]
    def dirs = chunks.collect { "sqanti/${it}" }.join(' ')
    """
    for i in N2_R0_updated_classification.txt N2_R0_updated_junctions.txt; do
        head -n 1 sqanti/${first}/${first}_\$i > merged_\$i
        for c in ${chunks.join(' ')}; do
            tail -n +2 sqanti/\$c/\${c}_\$i >> merged_\$i
        done
    done
    for i in _N2_R0_updated_corrected.faa _N2_R0_updated_corrected.fasta _N2_R0_updated_corrected.genePred _N2_R0_updated_corrected.gtf _N2_R0_updated_corrected.gtf.cds.gff; do
        : > merged\$i
        for c in ${chunks.join(' ')}; do
            cat sqanti/\$c/\${c}\$i >> merged\$i
        done
    done
    : > refAnnotation_merged_N2_R0_updated.genePred
    for d in ${dirs}; do
        cat \$d/refAnnotation_*_N2_R0_updated.genePred >> refAnnotation_merged_N2_R0_updated.genePred
    done
    """
}

process SQANTI_FILTER {
    label 'sqanti'

    input:
    path classification
    path corrected_gtf

    output:
    path "filter_ml_default", type: 'dir',                                                     emit: dir
    path "filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt",                emit: ml_classification
    path "filter_ml_default/merged_N2_R0_updated.filtered.gtf",                               emit: filtered_gtf

    script:
    """
    set +u; source activate SQANTI3.env; set -u
    /app/SQANTI3-5.2.1/sqanti3_filter.py ml \\
        ${classification} \\
        --gtf ${corrected_gtf} \\
        -d filter_ml_default
    """

    stub:
    """
    mkdir -p filter_ml_default
    cp ${classification} filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt
    cp ${corrected_gtf} filter_ml_default/merged_N2_R0_updated.filtered.gtf
    """
}

/*
 * Add back Ensembl transcripts that SQANTI's ML filter flagged as artifacts,
 * then split the restored GTF per chunk for requantification.
 */
process RESTORE_ENSEMBL {
    label 'utils'

    input:
    path ml_classification
    path filtered_gtf
    path merged_r0_gtf
    val chunks

    output:
    path "merged_N2_R0_updated.filtered.ensrestore.gtf",   emit: gtf
    path "per_chunk/*_N2_R0_updated.filtered.gtf",         emit: per_chunk

    script:
    """
    { grep '^ENST' ${ml_classification} || true; } | { grep Artifact || true; } | cut -f 1 > restore.txt
    cp ${filtered_gtf} restore.gtf
    filter_gtf.pl restore.txt ${merged_r0_gtf} >> restore.gtf
    head -n 1 restore.gtf > merged_N2_R0_updated.filtered.ensrestore.gtf
    sort -k 1,1 -k 4,4n restore.gtf >> merged_N2_R0_updated.filtered.ensrestore.gtf

    mkdir per_chunk
    for c in ${chunks.join(' ')}; do
        grep "^\$c[[:space:]]" merged_N2_R0_updated.filtered.ensrestore.gtf > per_chunk/\${c}_N2_R0_updated.filtered.gtf || true
    done
    """
}
