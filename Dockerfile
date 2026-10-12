FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/compPASS
WORKDIR /opt/compPASS
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "bash", "scripts/run_compPASS_pipeline.sh"]
