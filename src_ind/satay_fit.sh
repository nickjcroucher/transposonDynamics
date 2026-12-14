#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: satay_fit.sh
# desc: farm22 LSF job: diploid gene fitness table from SATAY data, and a check that data/tnseq.csv remakes the
#       haploid (D39) table. Runs in the current container image (pulled to node-local space; src/*.sif is left alone).
# in: bsub < src_ind/satay_fit.sh        (from the project folder or src_ind/; paths below are absolute)
#     needs satay/ (TraDIS2counts results, satay_download.sh), data/input.csv, data/tnseq.csv,
#     data/GCA_000014365.gff and data/GCA_000146045.gff, and src_ind/satay_tnseq.sh
# out: data/GCA_000146045-gFitness.csv  (S. cerevisiae S288C, SATAY Michel2017-WildType1, unique insertion sites)
#      data/GCA_000014365-gFitness.csv  (S. pneumoniae D39, from data/tnseq.csv)
#      work/satay_fit/counts/            per-sample SATAY count tables (satay_tnseq.sh nested=keep)
# date: 20261214
# BSUB -q normal
# BSUB -G ph17g
# BSUB -M 8000
# BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
# BSUB -J satay_fit
# BSUB -o /lustre/scratch125/pam/teams/team377/ph17/pj02/work/satay_fit-%J.o
# BSUB -e /lustre/scratch125/pam/teams/team377/ph17/pj02/work/satay_fit-%J.e

set -euo pipefail
pj=/lustre/scratch125/pam/teams/team377/ph17/pj02
jd=${pj}/work/satay_fit; mkdir -p "${jd}"
sample=Michel2017-WildType1
export PATH="/software/isg/private/wrappers/apptainer/1.4.0:${PATH}"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/satay_fit.XXXXXX"); trap 'rm -rf "${tmp}"' EXIT
export APPTAINER_CACHEDIR=${tmp}/cache
echo "[$(date '+%F %T')] host $(hostname); job ${LSB_JOBID:-NA}"

# 1) current image (node-local copy; src/transposondynamics_latest.sif is left as it is)
apptainer pull "${tmp}/td.sif" docker://ghcr.io/nickjcroucher/transposondynamics:latest
apptainer exec "${tmp}/td.sif" grep -q "fitFile" /src/func.r || { echo "ERROR: image predates <ref>-gFitness.csv" >&2; exit 1; }
apptainer exec "${tmp}/td.sif" sh -c 'grep "^ref genome" /raw/input.csv | cut -d, -f1-2'
run() { apptainer run --bind "${pj}/data:/data" --bind "${jd}:/job" --pwd /src "${tmp}/td.sif" "$@"; }

# 2) SATAY insertion counts per SGD gene, nested genes kept (the NCBI GFF has them)
bash "${pj}/src_ind/satay_tnseq.sh" satay="${pj}/satay" out="${jd}/counts" nested=keep
csv=$(ls "${jd}"/counts/SATAY_${sample}_*.csv)
echo "[$(date '+%F %T')] yeast counts: ${csv}"

# 3) gene fitness tables (data/input.csv needs the per-cell 'ref genome' lines)
run Rscript gFitness.r ../data/input.csv "/job/counts/$(basename "${csv}")" diploid
run Rscript gFitness.r ../data/input.csv ../data/tnseq.csv

# 4) checks (from a file: the image's run script re-parses an inline Rscript -e)
cat > "${jd}/check.r" <<'EOF'
argv = "../data/input.csv"; source("func.r"); H = host.0
for(cl in c("diploid", "haploid")){
  host.0 = H[which(H$cell == cl)[1],]; f = fitFile(); g = read.csv(f)
  gi = gIn()$gene; n = nrow(gi)/2; tg = substr(gi$locus_tag[1:n], 2, 99)
  cat("\n==", cl, ":", f, "| ref genome", xIn(paste0("ref genome ", cl)), "\n")
  cat("rows", nrow(g), "| GFF genes", n, "| GFF genes in table", sum(tg %in% g$locus_tag), "| table tags not in GFF", sum(!g$locus_tag %in% tg), "\n")
  cat("genes at fitness 0 in the model (missing from table or length 0):", sum(gi$fitness[1:n] == 0), "\n")
  cat("fitness < 0.01:", sum(g$fitness < .01), "| < 0.1:", sum(g$fitness < .1), "| quantiles:", signif(quantile(g$fitness, c(.1,.25,.5,.75,.9)), 3), "\n")
  rG = strsplit(xIn(paste0("genes for recombination mechanism ", cl)), ";")[[1]]
  cat("recombination genes in table:", sum(rG %in% g$locus_tag), "of", length(rG), "\n")
}
if(file.exists("../data/gFitness.csv")){ # an older, untagged D39 table, if there is one
a = read.csv("../data/gFitness.csv"); b = read.csv("../data/GCA_000014365-gFitness.csv")
cat("\n== data/gFitness.csv vs regenerated GCA_000014365-gFitness.csv: same tags", identical(a$locus_tag, b$locus_tag),
    "| all.equal", isTRUE(all.equal(a$fitness, b$fitness, tolerance = 1e-12)), "| max abs diff", max(abs(a$fitness - b$fitness)), "\n")
cat("data/gFitness.csv tags in the haploid GFF (GCA_000014365):", { host.0 = H[which(H$cell == "haploid")[1],]; g = gIn()$gene; sum(a$locus_tag %in% substr(g$locus_tag, 2, 99)) }, "of", nrow(a), "\n")
}
EOF
run Rscript /job/check.r
md5sum "${pj}"/data/*-gFitness.csv
echo "[$(date '+%F %T')] done"
