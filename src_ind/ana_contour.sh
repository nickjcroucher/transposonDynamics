#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: ana_contour.sh
# desc: farm22 LSF job (normal queue) for ana_contour.r: contour maps across the batch in data/rerun.csv
# in: bsub < ana_contour.sh                      (from src_ind/; uses ana_contour.r defaults)
#     or, with options: bsub < <(sed "s|^Rscript ana_contour.r|& step=10|" ana_contour.sh)
# out: res/ana_contour--<date>.{html,pdf} and _cells.csv / _runs.csv; job log in work/ana_contour-<job>.{o,e}
# arg: 0
# date: 20261207

# BSUB -G ph17g
# BSUB -o ../work/ana_contour-%J.o
# BSUB -e ../work/ana_contour-%J.e
# BSUB -q week
# BSUB -n 4
# BSUB -M 4000
# BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
# BSUB -J "anaContour"

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH" # apptainer, for the table check against the container (as in src/sangerHPC_child.sh)
mkdir -p ../work ../res
Rscript ana_contour.r

exit
