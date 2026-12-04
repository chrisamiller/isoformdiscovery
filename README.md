# ESPRESSO + SQANTI3 assembly (Nextflow)

A Nextflow port of `run.v2.sh`, the long-read ONT transcript assembly, using ESPRESSO 1.6.0. The steps:

1. Split the long-read BAMs by chromosome.
2. Run ESPRESSO S, then C (per chromosome × sample), then Q.
3. Run SQANTI3 QC (per chromosome), merge the results, run the ML filter, and restore any Ensembl transcripts the filter called artifacts.
4. Requantify against the filtered GTF.
5. Keep only FSM reads and requantify again.
6. Apply the coverage filter and remove ISMs. Then build the novel + Ensembl GTF, the CPM/TPM matrices and the merged FSM BAMs.

rMATS is not included.

## Inputs

`--longreads` takes a CSV with columns `sample,group,bam`. Each BAM needs a `.bai`. Row order sets the ESPRESSO sample order.

`--shortreads` takes a CSV with columns `sample,bam,sjout`. These are the STAR BAMs, which need a `.bai` and unique file names, plus each sample's `SJ.out.tab`.

Other inputs:
- `--fasta`: needs `<fasta>.fai` alongside.
- `--gtf`
- `--chromosomes` (optional), e.g. `chr21,chr22`. The default is chr1–22, X and Y from the BAM header.

## Running

On compute1 (LSF):

```bash
bash submit_lsf.sh lr.csv sr.csv /path/all_sequences.fa /path/Homo_sapiens.GRCh38.95.gtf \
    -w /scratch1/fs1/timley/espresso_work --outdir results -resume
```

- The head job runs `ghcr.io/dhslab/docker-nextflow`. Each task is submitted with `-a 'docker(<image>)' -G compute-timley -g /timley/nextflow_workers`.
- All jobs go to one queue (`QUEUE=…`, default `general`).
- `executor.queueGlobalStatus = true` keeps tracking jobs that you `bswitch` to another queue.
- `LSF_DOCKER_VOLUMES` in `submit_lsf.sh` must cover the work dir, the inputs and the pipeline dir.

Locally (Docker, small data only), on the bundled test set:

```bash
nextflow run . -profile local,test
```

`work/` defaults to `./work`. Point it somewhere else with `-w` or `NXF_WORK`. Several files ESPRESSO writes (`*.tsv.updated`) hold absolute paths into other tasks' work dirs, so don't move or clean `work/` mid-run.

## Resources

Defaults come from the original bsub calls:

| Step | Memory | CPUs |
|---|---|---|
| S | 96G | 8 |
| C | 72G | 8 |
| Q | 300G | 1 |
| requant / FSM requant | 200G | 1 |
| SQANTI QC | 32G | 8 |
| SQANTI filter | 48G | 16 |
| FSM filter | 24G | 1 |

ESPRESSO 1.6.0 uses threads differently from 1.3.2:
- S gets `-T min(cpus, number of samples)`, because it runs at most one thread per input BAM.
- C gets `-T cpus`, because it runs one thread per read group.
- Q gets `-T 1`, because it runs at most one thread per chromosome and each chunk is one chromosome.

The memory requests above come from the 1.3.2 run. 1.6.0 should need much less, especially Q, so lower them once you have trace data from a full run.

A task killed for running out of memory is retried up to twice, with its memory multiplied by the attempt number. Requests are capped at `--max_cpus 32 --max_memory 320.GB`.

## Changes from run.v2.sh

- The pipeline uses ESPRESSO 1.6.0 (image `chrisamiller/espresso:1.6.0`, built from https://github.com/chrisamiller/docker-espresso). `run.v2.sh` used 1.3.2 (`sridnona/espresso:v2`). The image includes the compiled Parasail module, so C uses 1.6.0's default Smith-Waterman realignment instead of failing without `--blast`. Other 1.6.0 defaults also apply and change the results: gene-based read groups (instead of alignment-based) and Q's endpoint checks.

- `remove_nonfsm_data.pl`: the sj.list "8th col" block now splits `$F[8]`, not `$F[7]`.
- The final novel + Ensembl GTF is sorted with `-k1,1 -k4,4n`. The original sorted on column 2.
- The SJ.out.tab split by chromosome is written explicitly. The original only worked because `$chr` was empty.
- Temp files are task-local, not in `/tmp`.
- New utility image `chrisamiller/espresso-utils:0.1` (`docker/espresso-utils`), with samtools, perl, GNU coreutils and R with edgeR. It replaces the genomic-analysis images.

## Testing

- `test/make_test_data.sh` builds `test_data/`: chr21+chr22, two 2 Mb windows, and 3 long-read and 2 short-read samples.
- `reference/run_ref.sh` runs the original bash pipeline on that data, with `bsub` shimmed to local Docker.
- `test/compare.sh reference/run2 results_test` diffs the two runs.

The reference run uses ESPRESSO 1.3.2, so with 1.6.0 the ESPRESSO-derived outputs are expected to differ. Matching outputs were confirmed only for the 1.3.2 version of this pipeline.
