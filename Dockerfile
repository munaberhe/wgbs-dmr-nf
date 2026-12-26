FROM mambaorg/micromamba:2.3.0

USER root
COPY environment.yml /tmp/environment.yml
RUN micromamba create --yes --name wgbs --file /tmp/environment.yml \
    && micromamba create --yes --name aws --channel conda-forge awscli \
    && micromamba clean --all --yes \
    && ln -s /opt/conda/envs/aws/bin/aws /usr/local/bin/aws

# AWS CLI is only needed on AWS Batch. It has its own environment to avoid version conflicts.
ENV PATH="/opt/conda/envs/wgbs/bin:$PATH"

# Nextflow starts tasks with bash, so remove the micromamba entrypoint
ENTRYPOINT []
CMD ["/bin/bash"]