/*
 * Final filtering and outputs, from the merged FSM-only requant:
 *   1. coverage filter (>= 2 samples and >= 5 reads, or Ensembl)
 *   2. drop transcripts SQANTI marked as ISM
 *   3. novel transcripts, and novel + Ensembl GTF (sorted on start)
 *   4. SQANTI rows for passing transcripts; CPM and TPM matrices
 */
process FINALIZE {
    label 'utils'

    input:
    tuple path(fsm_gtf), path(fsm_esp)
    path ml_classification
    path gtf

    output:
    path "merged_fsm_N2_R2_*",   emit: intermediates
    path "sqanti_passing_tx.tsv", emit: sqanti
    path "final.gtf",            emit: final_gtf
    path "final_cpm_matrix.tsv", emit: cpm
    path "final_tpm_matrix.tsv", emit: tpm
    path "final_sqanti.tsv",     emit: final_sqanti

    script:
    def p = 'merged_fsm_N2_R2'
    """
    filter_transcripts_by_coverage.R ${fsm_esp} ${p}_abundance.covfilt.esp
    filter_gtf.pl ${p}_abundance.covfilt.esp ${fsm_gtf} > ${p}_updated.covfilt.gtf

    { grep incomplete-splice_match ${ml_classification} || true; } | cut -f 1 | sort | uniq > ism.ids
    if [[ -s ism.ids ]]; then
        grep -wvf ism.ids ${p}_updated.covfilt.gtf > ${p}_updated.covfilt.noism.gtf || true
        grep -wvf ism.ids ${p}_abundance.covfilt.esp > ${p}_abundance.covfilt.noism.esp || true
    else
        # grep -f with an empty pattern file matches nothing, so -v keeps every line
        cp ${p}_updated.covfilt.gtf ${p}_updated.covfilt.noism.gtf
        cp ${p}_abundance.covfilt.esp ${p}_abundance.covfilt.noism.esp
    fi

    { grep ESPRESSO ${p}_updated.covfilt.noism.gtf || true; } > ${p}_updated.covfilt.noism.novel_transcripts.gtf
    cat ${gtf} ${p}_updated.covfilt.noism.novel_transcripts.gtf | sort -k 1,1 -k 4,4n \\
        > ${p}_updated.covfilt.noism.novel_transcripts.plus_ens.gtf

    head -n 1 ${ml_classification} > sqanti_passing_tx.tsv
    matchTranscripts.pl ${p}_abundance.covfilt.noism.esp ${ml_classification} >> sqanti_passing_tx.tsv

    espresso_counts_to_cpm.R ${p}_abundance.covfilt.noism.esp ${p}_abundance.covfilt.noism.cpm.esp
    espresso_counts_to_tpm.R ${p}_abundance.covfilt.noism.esp sqanti_passing_tx.tsv ${p}_abundance.covfilt.noism.tpm.esp

    cp ${p}_updated.covfilt.noism.novel_transcripts.plus_ens.gtf final.gtf
    cp ${p}_abundance.covfilt.noism.cpm.esp final_cpm_matrix.tsv
    cp ${p}_abundance.covfilt.noism.tpm.esp final_tpm_matrix.tsv
    cp sqanti_passing_tx.tsv final_sqanti.tsv
    """

    stub:
    """
    touch ${'merged_fsm_N2_R2'}_abundance.covfilt.esp sqanti_passing_tx.tsv final.gtf final_cpm_matrix.tsv final_tpm_matrix.tsv final_sqanti.tsv
    """
}
