#!/bin/bash
# Launch the pipeline on RIS compute1. The Nextflow head job runs in a container on LSF;
# it submits each task as its own LSF job running in that task's container.
#
# usage: bash submit_lsf.sh <longread.csv> <shortread.csv> <fasta> <gtf> [extra nextflow args...]
#   e.g. bash submit_lsf.sh lr.csv sr.csv /storage1/.../all_sequences.fa /storage1/.../Homo_sapiens.GRCh38.95.gtf \
#            -w /scratch1/fs1/timley/espresso_work --outdir results -resume
set -euo pipefail

longreads=${1:?longread samplesheet}
shortreads=${2:?shortread samplesheet}
fasta=${3:?fasta}
gtf=${4:?gtf}
shift 4

queue=${QUEUE:-general}
group=${JOB_GROUP:-/timley/nextflow_workers}
pipeline=$(cd "$(dirname "$0")" && pwd)

# every task container must see the work dir (paths into other tasks' work dirs are absolute),
# the inputs, and the pipeline's bin/
export LSF_DOCKER_VOLUMES="/scratch1/fs1/timley:/scratch1/fs1/timley /storage1/fs1/timley:/storage1/fs1/timley /storage1/fs1/bga/Active:/storage1/fs1/bga/Active /storage3/fs1/timley:/storage3/fs1/timley $HOME:$HOME"
# don't carry the head job's environment (PATH etc.) into the tool containers
export LSF_DOCKER_PRESERVE_ENVIRONMENT=false
export NXF_HOME=$PWD/.nextflow

mkdir -p logs
bsub -g "$group" -G compute-timley -q "$queue" -J espresso-nf \
    -oo logs/nextflow.%J.out -eo logs/nextflow.%J.err \
    -n 2 -M 16G -R 'select[mem>16G] rusage[mem=16G] span[hosts=1]' \
    -a 'docker(ghcr.io/dhslab/docker-nextflow)' \
    "nextflow run $pipeline -profile lsf \
        --longreads $longreads --shortreads $shortreads --fasta $fasta --gtf $gtf \
        --queue $queue --job_group $group $*"
