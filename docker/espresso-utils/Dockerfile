# Small utility image for the ESPRESSO/SQANTI workflow's glue steps:
# samtools (split/merge/index, remove_nonfsm_data.pl), perl helper scripts,
# coreutils/gawk for merges, and R + edgeR for the coverage filter and CPM/TPM.
#
# build: docker build --platform linux/amd64 -t chrisamiller/espresso-utils:0.1 .
FROM mambaorg/micromamba:2.0.5

COPY --chown=$MAMBA_USER:$MAMBA_USER env.yaml /tmp/env.yaml
RUN micromamba install -y -n base -f /tmp/env.yaml && \
    micromamba clean --all --yes

USER root
# procps provides `ps`, which Nextflow uses for task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && \
    rm -rf /var/lib/apt/lists/*

ENV PATH=/opt/conda/bin:$PATH
# LSF's docker integration overrides the entrypoint, so don't rely on it to activate the env
ENTRYPOINT []
CMD ["/bin/bash"]
