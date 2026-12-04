/*
 * Merge per-chunk ESPRESSO_Q outputs, reproducing the three merge styles in
 * run.v2.sh. `chunks` is the chunk list in the order the bash glob visited
 * the per-chromosome dirs (sorted on "<chunk>/"); the first one supplies the
 * header line.
 *
 *   initial  (R0):  esp bodies concatenated; each gtf body sorted -k1,1 -k4,4n
 *                   and lines with start > end dropped
 *   filtered (R2):  plain concatenation of bodies
 *   fsm      (R2):  esp bodies sorted; gtf bodies sorted -k1,1 -k4,4n together
 */
process MERGE_ESPRESSO {
    tag "${mode}"
    label 'utils'

    input:
    val mode
    val chunks
    path gtfs
    path esps

    output:
    tuple path("${prefix}_updated.gtf"), path("${prefix}_abundance.esp"), emit: merged

    script:
    def r = mode == 'initial' ? 'R0' : 'R2'
    prefix = mode == 'fsm' ? "merged_fsm_N2_${r}" : "merged_N2_${r}"
    def esp_list = chunks.collect { "${it}_N2_${r}_abundance.esp" }.join(' ')
    def gtf_list = chunks.collect { "${it}_N2_${r}_updated.gtf" }.join(' ')
    def first = chunks[0]
    def esp_body = mode == 'fsm'
        ? "for f in ${esp_list}; do tail -n +2 \$f; done | sort >> ${prefix}_abundance.esp"
        : "for f in ${esp_list}; do tail -n +2 \$f >> ${prefix}_abundance.esp; done"
    def gtf_body = [
        initial:  "for f in ${gtf_list}; do tail -n +2 \$f | sort -k 1,1 -k 4,4n | perl -nae 'print \$_ unless \$F[3] > \$F[4]' >> ${prefix}_updated.gtf; done",
        filtered: "for f in ${gtf_list}; do tail -n +2 \$f >> ${prefix}_updated.gtf; done",
        fsm:      "for f in ${gtf_list}; do tail -n +2 \$f; done | sort -k 1,1 -k 4,4n >> ${prefix}_updated.gtf",
    ][mode]
    """
    head -n 1 ${first}_N2_${r}_abundance.esp > ${prefix}_abundance.esp
    ${esp_body}
    head -n 1 ${first}_N2_${r}_updated.gtf > ${prefix}_updated.gtf
    ${gtf_body}
    """

    stub:
    def r = mode == 'initial' ? 'R0' : 'R2'
    prefix = mode == 'fsm' ? "merged_fsm_N2_${r}" : "merged_N2_${r}"
    """
    cat ${chunks.collect { "${it}_N2_${r}_updated.gtf" }.join(' ')} > ${prefix}_updated.gtf
    cat ${chunks.collect { "${it}_N2_${r}_abundance.esp" }.join(' ')} > ${prefix}_abundance.esp
    """
}

/*
 * Merge one sample's FSM-only BAMs across chunks and index the result.
 * The BAMs all share a name (<sample>.bam), so each is staged in its own dir.
 */
process MERGE_FSM_BAMS {
    tag "${sample}"
    label 'utils'

    input:
    tuple val(sample), path(bams, stageAs: 'in*/*')

    output:
    tuple val(sample), path("${sample}.bam"), path("${sample}.bam.bai"), emit: bam

    script:
    def bam_list = bams instanceof List ? bams : [bams]
    """
    samtools merge -f ${sample}.bam ${bam_list.join(' ')}
    samtools index ${sample}.bam
    """

    stub:
    """
    touch ${sample}.bam ${sample}.bam.bai
    """
}
