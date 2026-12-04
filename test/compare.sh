#!/bin/bash
# Compare Nextflow outputs against the bash reference run.
# usage: bash test/compare.sh reference/run results_test
ref=${1:?reference run dir}/outputs
nf=${2:?nextflow outdir}
export LC_ALL=C
status=0

# ESPRESSO writes multi-gene gene_id lists ("ENSG1,ENSG2,...") in Perl hash order, which
# varies run to run; sort each list so that alone doesn't count as a difference
norm() { perl -pe 's/(ENSG\d+(?:,ENSG\d+)+)/join(",",sort split(",",$1))/ge' "$1" | sort; }

same() {  # label refpath nfpath [sorted]
    local label=$1 a=$2 b=$3 how=${4:-exact}
    if [[ ! -e $a ]]; then echo "MISSING-REF  $label"; status=1; return; fi
    if [[ ! -e $b ]]; then echo "MISSING-NF   $label"; status=1; return; fi
    if [[ $how == sorted ]]; then
        cmp -s <(sort "$a") <(sort "$b") && r=same-sorted || r=DIFF
    else
        if cmp -s "$a" "$b"; then r=identical
        elif cmp -s <(sort "$a") <(sort "$b"); then r=same-sorted
        elif cmp -s <(norm "$a") <(norm "$b"); then r=same-genelist
        else r=DIFF; fi
    fi
    [[ $r == DIFF ]] && status=1
    printf "%-14s %-70s %8s lines\n" "$r" "$label" "$(wc -l <"$a" | tr -d ' ')"
}

for f in merged_N2_R0_abundance.esp merged_N2_R0_updated.gtf \
         filtered/merged_N2_R2_abundance.esp filtered/merged_N2_R2_updated.gtf \
         merged_fsm_N2_R2_abundance.esp merged_fsm_N2_R2_updated.gtf \
         merged_fsm_N2_R2_abundance.covfilt.esp merged_fsm_N2_R2_updated.covfilt.gtf \
         merged_fsm_N2_R2_abundance.covfilt.noism.esp merged_fsm_N2_R2_updated.covfilt.noism.gtf \
         merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.gtf \
         merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.plus_ens.gtf \
         merged_fsm_N2_R2_abundance.covfilt.noism.cpm.esp merged_fsm_N2_R2_abundance.covfilt.noism.tpm.esp \
         sqanti_passing_tx.tsv \
         sqanti/merged_N2_R0_updated_classification.txt sqanti/merged_N2_R0_updated_junctions.txt \
         sqanti/merged_N2_R0_updated_corrected.gtf sqanti/refAnnotation_merged_N2_R0_updated.genePred \
         sqanti/filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt \
         sqanti/filter_ml_default/merged_N2_R0_updated.filtered.gtf \
         sqanti/filter_ml_default/merged_N2_R0_updated.filtered.ensrestore.gtf; do
    same "$f" "$ref/$f" "$nf/$f"
done

# per-chunk SQANTI classification
for d in "$ref"/sqanti/*/; do
    c=$(basename "$d"); [[ $c == filter_ml_default ]] && continue
    same "sqanti/$c/${c}_N2_R0_updated_classification.txt" "$d/${c}_N2_R0_updated_classification.txt" \
        "$nf/sqanti/$c/${c}_N2_R0_updated_classification.txt"
done

# FSM bams: compare records (headers carry @PG lines with paths)
for b in "$ref"/fsm_bams/*.bam; do
    s=$(basename "$b")
    if cmp -s <(samtools view "$b" | sort) <(samtools view "$nf/fsm_bams/$s" | sort); then
        echo "same-reads     fsm_bams/$s"
    else
        echo "DIFF           fsm_bams/$s"; status=1
    fi
done
exit $status
