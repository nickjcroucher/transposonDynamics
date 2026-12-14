#FROM mambaorg/micromamba
FROM ghcr.io/mamba-org/micromamba:git-fddee42-cuda12.2.2-ubuntu20.04
RUN micromamba install --yes unzip && micromamba clean --all --yes
ARG MAMBA_DOCKERFILE_ACTIVATE=1
USER root
COPY env.yaml /tmp/env.yaml
RUN micromamba install -y -n base -f /tmp/env.yaml && micromamba clean --all --yes
#RUN Rscript -e "BiocManager::install('xlsx2dfs')"
RUN Rscript -e "for(i in c('ape', 'stringdist')){install.packages(i, dependencies=T, repos = 'https://cloud.r-project.org')}"
COPY src /src
COPY raw /raw
# scenario.csv is stored gzipped in git (over GitHub's 100 MB limit): unpack the plain csv that simulate.r reads
RUN gunzip -f /raw/scenario.csv.gz && test -s /raw/scenario.csv
#COPY /nfs/users/nfs_l/lf16/scripts/gbk_to_gff3.py /src/gbk_to_gff3.py
WORKDIR /src
CMD ["R", "--version"]
