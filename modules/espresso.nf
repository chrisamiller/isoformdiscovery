/*
 * ESPRESSO 1.6.0 steps (image: chrisamiller/espresso:1.6.0, from github.com/chrisamiller/docker-espresso).
 *
 * ESPRESSO keeps one working directory per chunk (today: per chromosome) and
 * every later step reads from it. Here each process stages what came before
 * and emits only what it creates:
 *
 *   ESPRESSO_S  -> <chunk>/ : <chunk>.tsv.updated, <chunk>_SJ_simplified.list,
 *                             SJ_group_all.fa, <i>/{sam.list3,sj.list}
 *   ESPRESSO_C  -> <i>/     : <chunk>_read_final.txt, sam.list3 (sorted),
 *                             sj.list (symlink back to the S output)
 *   ESPRESSO_Q  -> out/     : <chunk>_N2_R<r>_{updated.gtf,abundance.esp},
 *                             <chunk>_compatible_isoform.tsv
 *   FSM_FILTER  -> <chunk>/fsm/ : FSM-only copies of the <i>/ files, bams/, tsv
 *
 * Q is given -T 1: 1.6.0 Q runs at most one worker thread per chromosome, and each
 * chunk is one chromosome.
 *
 * Paths inside *.tsv.updated are absolute paths into work/, so work/ must stay
 * in place for the whole run (and be mounted in every container).
 */

process ESPRESSO_S {
    tag "${chunk}"
    label 'espresso'

    input:
    tuple val(chunk), val(samples), path(bams)
    tuple path(fasta), path(fai)
    path gtf

    output:
    tuple val(chunk), path("${chunk}", type: 'dir'),            emit: dir
    tuple val(chunk), path("${chunk}/${chunk}.tsv.updated"),    emit: tsv

    script:
    def bam_list = bams instanceof List ? bams : [bams]
    def lines = [bam_list, samples].transpose().collect { b, s -> "\$(readlink -f ${b})\t${s}" }.join('\n')
    // 1.6.0: at most one S thread per input alignment file
    def threads = Math.max(1, Math.min(task.cpus, bam_list.size()))
    """
    mkdir -p inputs
    cat > inputs/${chunk}.tsv <<EOF
${lines}
EOF

    perl /docker_data/espresso/src/ESPRESSO_S.pl \\
        -L inputs/${chunk}.tsv \\
        -F ${fasta} \\
        -A ${gtf} \\
        -O ${chunk} \\
        -T ${threads}
    """

    stub:
    """
    mkdir -p ${chunk}
    i=0
    for s in ${samples.join(' ')}; do
        printf "/fake/\$s.bam\t\$s\t\$i\n" >> ${chunk}/${chunk}.tsv.updated
        mkdir -p ${chunk}/\$i; touch ${chunk}/\$i/sam.list3 ${chunk}/\$i/sj.list
        i=\$((i+1))
    done
    touch ${chunk}/${chunk}_SJ_simplified.list ${chunk}/SJ_group_all.fa
    """
}

process ESPRESSO_C {
    tag "${chunk}:${idx}"
    label 'espresso'

    input:
    tuple val(chunk), val(idx), val(n_samples), path(s_dir, stageAs: 's_out')
    tuple path(fasta), path(fai)

    output:
    tuple val(chunk), val(n_samples), path("out/${idx}", type: 'dir'), emit: dir

    script:
    """
    # Rebuild the chunk dir with symlinked files and a real <idx>/ dir: ESPRESSO_C
    # writes into <idx>/ and sorts sam.list3 in place (replacing the symlink), so
    # nothing in the S output is modified.
    mkdir -p ${chunk}/${idx}
    for f in s_out/*; do
        [[ -f \$f ]] && ln -s "\$(readlink -f \$f)" ${chunk}/
    done
    for f in s_out/${idx}/*; do
        ln -s "\$(readlink -f \$f)" ${chunk}/${idx}/
    done

    perl /docker_data/espresso/src/ESPRESSO_C.pl \\
        -I ${chunk}/ \\
        -F ${fasta} \\
        -X ${idx} \\
        -T ${task.cpus}

    mkdir out
    mv ${chunk}/${idx} out/
    """

    stub:
    """
    mkdir -p out/${idx}
    touch out/${idx}/${chunk}_read_final.txt out/${idx}/sam.list3 out/${idx}/sj.list
    """
}

/*
 * ESPRESSO_Q, used three times (initial quant, requant against the SQANTI-filtered
 * GTF, and requant of FSM-only reads). Extra flags (e.g. --read_ratio_cutoff 2)
 * come from ext.args. The output prefix comes from the tsv's file name, so the
 * tsv is always staged as <chunk>/<chunk>.tsv.updated.
 */
process ESPRESSO_Q {
    tag "${chunk}"
    label 'espresso'

    input:
    tuple val(chunk), path(tsv), path(sample_dirs, stageAs: 'samples/*'), path(q_gtf)

    output:
    tuple val(chunk), path("out/${chunk}_N2_R*_updated.gtf"), path("out/${chunk}_N2_R*_abundance.esp"), emit: quant
    tuple val(chunk), path("out/${chunk}_compatible_isoform.tsv"),                                    emit: compat

    script:
    def args = task.ext.args ?: ''
    """
    mkdir -p ${chunk} out
    ln -s "\$(readlink -f ${tsv})" ${chunk}/${chunk}.tsv.updated
    for d in samples/*; do
        ln -s "\$(readlink -f \$d)" ${chunk}/\$(basename \$d)
    done

    perl /docker_data/espresso/src/ESPRESSO_Q.pl \\
        -L ${chunk}/${chunk}.tsv.updated \\
        -A ${q_gtf} \\
        -O out \\
        -V out/${chunk}_compatible_isoform.tsv \\
        -T 1 \\
        ${args}
    """

    stub:
    def r = (task.ext.args ?: '').contains('--read_ratio_cutoff 2') ? 'R2' : 'R0'
    """
    mkdir -p out
    printf "#header\n${chunk}\tESPRESSO\ttranscript\t1\t100\t.\t+\t.\ttranscript_id \\"ESPRESSO:${chunk}:0\\";\n" > out/${chunk}_N2_${r}_updated.gtf
    printf "transcript_ID\ttranscript_name\tgene_ID\tsampleA\nESPRESSO:${chunk}:0\tNA\tNA\t5\n" > out/${chunk}_N2_${r}_abundance.esp
    touch out/${chunk}_compatible_isoform.tsv
    """
}

process FSM_FILTER {
    tag "${chunk}"
    label 'utils'

    input:
    tuple val(chunk), path(tsv), path(sample_dirs, stageAs: 'samples/*'), path(compat)

    output:
    tuple val(chunk), path("${chunk}/fsm/${chunk}.tsv.updated"), path("${chunk}/fsm/[0-9]*", type: 'dir'), emit: q_in
    tuple val(chunk), path("${chunk}/fsm/bams/*.bam"),                                                    emit: bams

    script:
    """
    mkdir -p ${chunk}
    ln -s "\$(readlink -f ${tsv})" ${chunk}/${chunk}.tsv.updated
    for d in samples/*; do
        ln -s "\$(readlink -f \$d)" ${chunk}/\$(basename \$d)
    done

    remove_nonfsm_data.pl ${compat} ${chunk} ${chunk}/${chunk}.tsv.updated
    """

    stub:
    """
    mkdir -p ${chunk}/fsm/bams
    cp ${tsv} ${chunk}/fsm/${chunk}.tsv.updated
    for d in samples/*; do mkdir -p ${chunk}/fsm/\$(basename \$d); done
    cut -f 2 ${tsv} | while read s; do touch ${chunk}/fsm/bams/\$s.bam; done
    """
}
