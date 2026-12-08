FROM mambaorg/micromamba:1.5.8

LABEL org.opencontainers.image.title="rna-seq-reproducible-pipeline" \
      org.opencontainers.image.version="0.1.0" \
      org.opencontainers.image.description="Reproducible bulk RNA-seq pipeline environment (FastQC, fastp, HISAT2, SAMtools, Subread, MultiQC, Python, R/DESeq2/fgsea)" \
      org.opencontainers.image.licenses="MIT"

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes \
    && rm -f /tmp/environment.yml

ENV PATH="/opt/conda/bin:${PATH}"
ENV PYTHONPATH="/opt/pipeline/src"

WORKDIR /opt/pipeline
COPY --chown=$MAMBA_USER:$MAMBA_USER src/ /opt/pipeline/src/
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/ /opt/pipeline/scripts/

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
CMD ["bash"]
