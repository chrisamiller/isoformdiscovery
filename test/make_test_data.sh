#!/bin/bash
# Build a tiny, self-consistent test dataset from the full k562 inputs.
#
#   - reference: chr21 + chr22 only (coordinates unchanged), GTF subset to match
#   - long reads: 3 samples, reads in two gene-dense windows, downsampled
#   - short reads: the 2 STAR bams/SJ.out files, same windows (bams downsampled)
#
# BAM headers are rewritten so @SQ lists only chr21/chr22; reads are round-tripped
# through SAM text so reference ids stay correct.
#
# usage: bash make_test_data.sh /Volumes/k562_assembly ./test_data
set -euo pipefail

src=${1:?source dir (k562_assembly)}
out=${2:?output dir}
regions="chr21:33000000-35000000 chr22:39000000-41000000"
chroms="chr21 chr22"
lr_frac=0.2     # long-read downsampling fraction
sr_frac=0.1     # short-read downsampling fraction
seed=42

mkdir -p "$out"/{ref,longread,shortread}
out=$(cd "$out" && pwd)

# keep only header lines for our chromosomes (plus non-@SQ lines)
filter_header() {
    awk -v keep="$chroms" 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) ok["SN:"k[i]]=1}
        /^@SQ/ { if ($2 in ok) print; next } { print }'
}

subset_bam() {  # in_bam frac out_bam
    local in=$1 frac=$2 bam_out=$3
    {
        samtools view -H "$in" | filter_header
        samtools view -F 0x900 --subsample "$frac" --subsample-seed $seed "$in" $regions
    } | samtools sort -o "$bam_out" -
    samtools index "$bam_out"
    echo "  $(basename "$bam_out"): $(samtools view -c "$bam_out") reads"
}

echo "reference"
if [[ ! -s $out/ref/genome.fa.fai ]]; then
    samtools faidx "$src/inputs/all_sequences.fa" $chroms >"$out/ref/genome.fa"
    samtools faidx "$out/ref/genome.fa"
fi
if [[ ! -s $out/ref/annotation.gtf ]]; then
    awk -v keep="$chroms" 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) ok[k[i]]=1}
        /^#/ || ($1 in ok)' "$src/inputs/Homo_sapiens.GRCh38.95.gtf" >"$out/ref/annotation.gtf"
fi

echo "long reads"
lr_sheet=$out/longread_samplesheet.csv
echo "sample,group,bam" >"$lr_sheet"
: >"$out/config"
head -n 3 "$src/config" | while read -r group samp bam; do
    in=$(ls "$src"/inputs/${samp}_*.bam | head -n 1)
    subset_bam "$in" $lr_frac "$out/longread/$samp.bam"
    echo "$samp,$group,$out/longread/$samp.bam" >>"$lr_sheet"
    printf "%s\t%s\t%s\n" "$group" "$samp" "$out/longread/$samp.bam" >>"$out/config"
done

echo "short reads"
sr_sheet=$out/shortread_samplesheet.csv
echo "sample,bam,sjout" >"$sr_sheet"
: >"$out/star_bams"; : >"$out/star_sjouts"
for s in samp1 samp2; do
    subset_bam "$src/star_files.tmp/STAR_bam.$s.bam" $sr_frac "$out/shortread/$s.bam"
    awk -v keep="$chroms" 'BEGIN{n=split(keep,k," "); for(i=1;i<=n;i++) ok[k[i]]=1} ($1 in ok)' \
        "$src/star_files.tmp/STAR_SJ.out.$s.tab" >"$out/shortread/$s.SJ.out.tab"
    echo "$s,$out/shortread/$s.bam,$out/shortread/$s.SJ.out.tab" >>"$sr_sheet"
    echo "$out/shortread/$s.bam" >>"$out/star_bams"
    echo "$out/shortread/$s.SJ.out.tab" >>"$out/star_sjouts"
done

du -sh "$out"/*
