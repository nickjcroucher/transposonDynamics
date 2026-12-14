#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: ana_contour.sh
# desc: farm22 LSF job (week queue) for ana_contour.r: contour maps across the batch in data/rerun.csv, from the bundle
#       summaries in data/sum/ (step 3 of run_batch.sh; 1 quota check -> 2 tpnMassRun.nf + pack_runs.sh -> 3 this job)
# in: bash run_batch.sh                          (submitted after the simulations, bsub -K)
#     bsub < ana_contour.sh                      (by hand, from src_ind/: any time, also while the batch runs: packed runs only)
#     or, with options: bsub < <(sed "s|^Rscript ana_contour.r sums=../data/sum|& step=10|" ana_contour.sh)
# out: res/ana_contour--<date>.{html,pdf} and _cells.csv / _runs.csv; job log in work/ana_contour-<job>.{o,e}
# arg: 0
# date: 20261207, 20261214

# BSUB -G ph17g
# BSUB -o ../work/ana_contour-%J.o
# BSUB -e ../work/ana_contour-%J.e
# BSUB -q week
# BSUB -n 4
# COORD: memory for every run's per-generation values at once (~2.4 GB of summaries for 699,840 runs, more in R)
# BSUB -M 32000
# BSUB -R "select[mem>32000] rusage[mem=32000] span[hosts=1]"
# BSUB -J "anaContour"

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH" # apptainer, for the table check against the container (as in src/sangerHPC_child.sh)
mkdir -p ../work ../res
# COORD: sums=../data/sum reads every batch's summaries (data/sum/<batch>/bundle-*.rds); runs listed in data/rerun.csv
#        but in no bundle yet (running, or staged and not yet packed) are reported as skipped in
#        res/ana_contour--<date>_runs.csv, so a run mid-batch is fine
Rscript ana_contour.r sums=../data/sum

exit
