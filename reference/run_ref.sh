#!/bin/bash
# Local reference run of run.v2.sh on the tiny test data.
#
# Kept as close as possible to /Volumes/k562_assembly/run.v2.sh. Differences:
#   - paths point at test_data/ and reference/src (copies of src/)
#   - bsub/bwait are shims (reference/shims) that run each job synchronously in docker
#   - chrisamiller/genomic-analysis images -> chrisamiller/espresso-utils:0.1
#   - agreed fixes: remove_nonfsm_data.pl sj.list col-8 bug (patched copy in src/),
#     final GTF sort -k4,4n, SJ.out split written explicitly, task-local tmp files
#   - the stray `exit`, the uncommented comment lines, and `sumcol` checks removed
#   - SJ split redirect target parenthesized (BSD awk on macOS needs it; gawk does not)
#   - LC_ALL=C so host-side sorts match the containerized sorts in the Nextflow version
#
# usage: bash reference/run_ref.sh [outdir]     (run from the workflow root)
set -uo pipefail
export LC_ALL=C

root=$(cd "$(dirname "$0")/.." && pwd)
export PATH=$root/reference/shims:$PATH
export SHIM_MOUNT=$root

td=$root/test_data
config=$td/config
scratch=${1:-$root/reference/run}
scripts=$root/reference/src
gtf=$td/ref/annotation.gtf
reffasta=$td/ref/genome.fa
star_sjouts=$td/star_sjouts
star_bams=$td/star_bams
utils_img=chrisamiller/espresso-utils:0.1

mkdir -p $scratch/inputs $scratch/outputs $scratch/logs $scratch/tmp

echo "splitting inputs"
cat $config | while read group samp bam;do
    mkdir -p $scratch/inputs/$samp;
    bsub -J split -oo $scratch/logs/step0_split_${samp}.log -G compute-timley -q siteman -M 4G -R 'select[mem>4G] span[hosts=1] rusage[mem=4G]' -a "docker($utils_img)" bash $scripts/split_and_filter_bam.sh $bam $scratch/inputs/$samp
done
bwait -n split -d 30

echo "creating per-chr input files"
cut -f 2 $config | while read samp;do
    ls -1 $scratch/inputs/$samp | while read bam;do
        echo "$scratch/inputs/$samp/$bam $samp" | awk 'OFS="\t"{print $1,$2}' >>$scratch/inputs/$(basename $bam .bam).tsv;
    done;
done
headerchr=$(basename $(ls -1 $scratch/inputs/*.tsv | head -n 1) .tsv)

echo "running espresso_s"
for i in $scratch/inputs/*.tsv;do
    bash $scripts/espresso_step1.sh $i $scratch/outputs $scratch/logs $reffasta $gtf;
done
bwait -n espresso

echo "running espresso_c"
for i in $scratch/inputs/*.tsv;do
    bash $scripts/espresso_step2.sh $i $scratch/outputs $scratch/logs $reffasta $gtf;
done
if grep -q Exit $scratch/logs/*step2*.out; then echo "detected failures in step2"; exit 1; fi

echo "running espresso_q"
for i in $scratch/inputs/*.tsv;do
    bash $scripts/espresso_step3.sh $i $scratch/outputs $scratch/logs $reffasta $gtf;
done
if grep -q Exit $scratch/logs/*step3*.out; then echo "detected failures in step3"; exit 1; fi

echo "merging outputs"
head -n 1 $scratch/outputs/${headerchr}/${headerchr}_N2_R0_abundance.esp >$scratch/outputs/merged_N2_R0_abundance.esp
for i in $scratch/outputs/*/*_N2_R0_abundance.esp;do tail -n +2 $i >>$scratch/outputs/merged_N2_R0_abundance.esp;done
head -n 1 $scratch/outputs/${headerchr}/${headerchr}_N2_R0_updated.gtf >$scratch/outputs/merged_N2_R0_updated.gtf
for i in $scratch/outputs/*/*_N2_R0_updated.gtf;do tail -n +2 $i | sort -k 1,1 -k 4,4n | perl -nae 'print $_ unless $F[3] > $F[4]' >>$scratch/outputs/merged_N2_R0_updated.gtf;done

echo "running sqanti"
mkdir -p $scratch/outputs/sqanti
ls -1 $scratch/inputs/*.tsv | while read i;do
    chr=$(basename $i .tsv);
    mkdir -p $scratch/tmp/$chr
done
# split sjouts by chromosome (fix: written explicitly; the original only worked because $chr was empty)
count=1;
cat $star_sjouts | while read file;do
    awk -v count=$count -v outpath="$scratch/tmp" '/^(chr)?[1-9]?[0-9|X|Y][[:space:]]/{print $0 > (outpath"/"$1"/"count".SJ.out.tab")}' $file
    count=$((count+1));
done

ls -1 $scratch/inputs/*.tsv | while read i;do
    chr=$(basename $i .tsv);
    LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub -G compute-timley -J sqanti -oo $scratch/logs/sqanti_qc.$chr.log -n 8 -R"select[mem>32G] rusage[mem=32G] span[hosts=1]" -M 32G -q general -a "docker(chrisamiller/sqanti3:v5.2.1)" /bin/bash -c "source activate SQANTI3.env && /app/SQANTI3-5.2.1/sqanti3_qc.py -t 8 -d $scratch/outputs/sqanti/$chr -c $scratch/tmp/$chr --SR_bam $star_bams $scratch/outputs/${chr}/${chr}_N2_R0_updated.gtf $gtf $reffasta"
done
bwait -n sqanti -s 60 -d 30

# merge sqanti outputs before filtering
# files with headers
for i in N2_R0_updated_classification.txt N2_R0_updated_junctions.txt;do
    head -n 1 $scratch/outputs/sqanti/$headerchr/${headerchr}_${i} >$scratch/outputs/sqanti/merged_${i}
    for j in $scratch/outputs/sqanti/*/*${i};do
        tail -n +2 $j >>$scratch/outputs/sqanti/merged_${i}
    done
done
# files without headers
for i in _N2_R0_updated_corrected.faa _N2_R0_updated_corrected.fasta _N2_R0_updated_corrected.genePred _N2_R0_updated_corrected.gtf _N2_R0_updated_corrected.gtf.cds.gff;do
    cat $scratch/outputs/sqanti/*/*${i} >>$scratch/outputs/sqanti/merged${i}
done
cat $scratch/outputs/sqanti/*/refAnnotation_*_N2_R0_updated.genePred >>$scratch/outputs/sqanti/refAnnotation_merged_N2_R0_updated.genePred

LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub -G compute-timley -J sqanti -oo $scratch/logs/sqanti_filter.log -n 16 -R"select[mem>48G] rusage[mem=48G] span[hosts=1]" -M 48G -q timley -a "docker(chrisamiller/sqanti3:v5.2.1)" /bin/bash -c "source activate SQANTI3.env && /app/SQANTI3-5.2.1/sqanti3_filter.py ml $scratch/outputs/sqanti/merged_N2_R0_updated_classification.txt --gtf $scratch/outputs/sqanti/merged_N2_R0_updated_corrected.gtf -d $scratch/outputs/sqanti/filter_ml_default"
bwait -n sqanti -s 60 -d 30

# restore ensembl fsm transcripts flagged as artifacts (fix: tmp files local, not /tmp)
grep ^ENST $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt | grep Artifact | cut -f 1 >$scratch/tmp/restore.txt
cp $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated.filtered.gtf $scratch/tmp/restore.gtf
perl $scripts/filter_gtf.pl $scratch/tmp/restore.txt $scratch/outputs/merged_N2_R0_updated.gtf >>$scratch/tmp/restore.gtf
head -n 1 $scratch/tmp/restore.gtf >$scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated.filtered.ensrestore.gtf
sort -k 1,1 -k 4,4n $scratch/tmp/restore.gtf >>$scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated.filtered.ensrestore.gtf

echo "rerun espresso_q"
ls -1 $scratch/inputs/*.tsv | while read i;do
    chr=$(basename $i .tsv);
    grep "^$chr[[:space:]]" $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated.filtered.ensrestore.gtf >$scratch/outputs/${chr}/${chr}_N2_R0_updated.filtered.gtf
    bash $scripts/espresso_step5_requant.sh $scratch/inputs/$chr.tsv $scratch/outputs $scratch/logs
done
bwait -n espresso

echo "merging outputs, removing non fsm reads"
mkdir -p $scratch/outputs/filtered/
head -n 1 $scratch/outputs/${headerchr}/filtered/${headerchr}_N2_R2_abundance.esp >$scratch/outputs/filtered/merged_N2_R2_abundance.esp
for i in $scratch/outputs/*/filtered/*_N2_R2_abundance.esp;do tail -n +2 $i >>$scratch/outputs/filtered/merged_N2_R2_abundance.esp;done
head -n 1 $scratch/outputs/${headerchr}/filtered/${headerchr}_N2_R2_updated.gtf >$scratch/outputs/filtered/merged_N2_R2_updated.gtf
for i in $scratch/outputs/*/filtered/*_N2_R2_updated.gtf;do tail -n +2 $i >>$scratch/outputs/filtered/merged_N2_R2_updated.gtf;done

ls -1 $scratch/inputs/*.tsv | while read i;do
    chr=$(basename $i .tsv);
    bsub -G compute-timley -J fsmfilt -oo $scratch/logs/${chr}_fsm_filter.log -n 1 -R"select[mem>24G] rusage[mem=24G] span[hosts=1]" -M 24G -q timley -a "docker($utils_img)" perl $scripts/remove_nonfsm_data.pl $scratch/outputs/${chr}/filtered/${chr}_compatible_isoform.tsv $scratch/outputs/${chr} /$scratch/outputs/${chr}/${chr}.tsv.updated
done
bwait -n fsmfilt -d 30

echo "running espresso_q with fsm-filtered files"
for i in $scratch/inputs/*.tsv;do
    bash $scripts/espresso_step6_requantfsm.sh $i $scratch/outputs $scratch/logs $reffasta
done
bwait -n espres

echo "merging outputs"
head -n 1 $scratch/outputs/${headerchr}/fsm/${headerchr}_N2_R2_abundance.esp >$scratch/outputs/merged_fsm_N2_R2_abundance.esp
for i in $scratch/outputs/*/fsm/*_N2_R2_abundance.esp;do tail -n +2 $i;done | sort >>$scratch/outputs/merged_fsm_N2_R2_abundance.esp
head -n 1 $scratch/outputs/${headerchr}/fsm/${headerchr}_N2_R2_updated.gtf >$scratch/outputs/merged_fsm_N2_R2_updated.gtf
for i in $scratch/outputs/*/fsm/*_N2_R2_updated.gtf;do tail -n +2 $i;done | sort -k 1,1 -k 4,4n >>$scratch/outputs/merged_fsm_N2_R2_updated.gtf

# 1) filter for coverage - transcripts must appear in two samples, 5 total long reads
echo "coverage filtering"
bsub -M 2G -J filter -G compute-timley -n 1 -oo $scratch/logs/covfilt.log -R 'select[mem>2G] rusage[mem=2G]' -q timley -a "docker($utils_img)" "Rscript $scripts/filter_transcripts_by_coverage.R $scratch/outputs/merged_fsm_N2_R2_abundance.esp $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.esp"
bwait -n filter

perl $scripts/filter_gtf.pl $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.esp $scratch/outputs/merged_fsm_N2_R2_updated.gtf >$scratch/outputs/merged_fsm_N2_R2_updated.covfilt.gtf
# 2) remove the handful of transcripts that are marked ISM
grep incomplete-splice_match $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt | cut -f 1 | sort | uniq >$scratch/tmp/ism.ids
grep -wvf $scratch/tmp/ism.ids $scratch/outputs/merged_fsm_N2_R2_updated.covfilt.gtf >$scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.gtf
grep -wvf $scratch/tmp/ism.ids $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.esp >$scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.esp

# create combined bams
mkdir -p $scratch/outputs/fsm_bams
cat $scratch/inputs/${headerchr}.tsv | while read bam samp;do
    bsub -G compute-timley -J merge -oo $scratch/logs/fsm_merge_bams_${samp}.log -n 1 -R"select[mem>16G] rusage[mem=16G] span[hosts=1]" -M 16G -q timley -a "docker($utils_img)" "samtools merge -f $scratch/outputs/fsm_bams/${samp}.bam $scratch/outputs/*/fsm/bams/$samp.bam"
done
bwait -n merge -d 30
cat $scratch/inputs/${headerchr}.tsv | while read bam samp;do
    bsub -G compute-timley -J index -oo $scratch/logs/fsm_index_bams_${samp}.log -n 1 -R"select[mem>4G] rusage[mem=4G] span[hosts=1]" -M 4G -q timley -a "docker($utils_img)" samtools index $scratch/outputs/fsm_bams/${samp}.bam
done

# extract novel transcripts
grep ESPRESSO $scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.gtf >$scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.gtf

# add the novel transcripts to the stock ensembl gtf (fix: sort on start, col 4)
cat $gtf $scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.gtf | sort -k 1,1 -k 4,4n >$scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.plus_ens.gtf

head -n 1 $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt >$scratch/outputs/sqanti_passing_tx.tsv
perl $scripts/matchTranscripts.pl $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.esp $scratch/outputs/sqanti/filter_ml_default/merged_N2_R0_updated_MLresult_classification.txt >>$scratch/outputs/sqanti_passing_tx.tsv

bsub -G compute-timley -J convert -oo $scratch/logs/convert_matrices.log -n 1 -R"select[mem>4G] rusage[mem=4G] span[hosts=1]" -M 4G -q timley -a "docker($utils_img)" "Rscript $scripts/espresso_counts_to_cpm.R $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.esp $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.cpm.esp && Rscript $scripts/espresso_counts_to_tpm.R $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.esp $scratch/outputs/sqanti_passing_tx.tsv $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.tpm.esp"
bwait -n convert -d 30

cd $scratch
ln -sf $scratch/outputs/merged_fsm_N2_R2_updated.covfilt.noism.novel_transcripts.plus_ens.gtf final.gtf
ln -sf $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.cpm.esp final_cpm_matrix.tsv
ln -sf $scratch/outputs/merged_fsm_N2_R2_abundance.covfilt.noism.tpm.esp final_tpm_matrix.tsv
ln -sf $scratch/outputs/sqanti_passing_tx.tsv final_sqanti.tsv

if grep -l Exit $scratch/logs/*.log $scratch/logs/*.out 2>/dev/null; then echo "WARNING: some jobs failed (files above)"; fi
echo "Done"
