/*
 * Split each long-read BAM into one BAM per chunk (today: per chromosome),
 * dropping secondary and supplementary alignments, as split_and_filter_bam.sh does.
 * Chromosomes come from params.chromosomes if set, otherwise from the @SQ
 * lines that match the original regex (chr1-22, X, Y; no chrM, no contigs).
 */
process SPLIT_BAM {
    tag "${meta.id}"
    label 'utils'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("split/*.bam"), emit: bams

    script:
    def chroms = params.chromosomes ? params.chromosomes.toString().split(',')*.trim().join(' ') : ''
    """
    mkdir -p split
    chroms="${chroms}"
    if [[ -z "\$chroms" ]]; then
        chroms=\$(samtools view -H ${bam} | grep '^@SQ' \\
            | perl -a -F'\\t' -ne 'print \$1 . "\\n" if \$_ =~ /SN:((chr)?[1-9]?[0-9|X|Y])\\s/')
    fi
    for chr in \$chroms; do
        samtools view -F 0x900 -h -b -o split/${meta.id}.\$chr.bam ${bam} \$chr:1-999999999
    done
    """

    stub:
    def chroms = params.chromosomes ? params.chromosomes.toString().split(',')*.trim() : ['chr21', 'chr22']
    """
    mkdir -p split
    for chr in ${chroms.join(' ')}; do touch split/${meta.id}.\$chr.bam; done
    """
}

/*
 * Split every STAR SJ.out.tab by chromosome, numbering the files 1..n in
 * samplesheet order (<chunk>/<n>.SJ.out.tab), as the original loop meant to.
 * A dir is made for every chunk, so chunks with no junctions still get one.
 */
process SPLIT_SJ {
    label 'utils'

    input:
    val chunks
    path sjouts, stageAs: 'in??/*'

    output:
    path "sj/*", type: 'dir', emit: dirs

    script:
    def files = sjouts instanceof List ? sjouts : [sjouts]
    """
    for c in ${chunks.join(' ')}; do mkdir -p sj/\$c; done
    count=1
    for f in ${files.join(' ')}; do
        awk -v count=\$count -v keep="${chunks.join(' ')}" \\
            'BEGIN { n = split(keep, k, " "); for (i = 1; i <= n; i++) ok[k[i]] = 1 }
             /^(chr)?[1-9]?[0-9|X|Y][[:space:]]/ && (\$1 in ok) { print > ("sj/" \$1 "/" count ".SJ.out.tab") }' \$f
        count=\$((count+1))
    done
    """

    stub:
    """
    for c in ${chunks.join(' ')}; do mkdir -p sj/\$c; touch sj/\$c/1.SJ.out.tab; done
    """
}
