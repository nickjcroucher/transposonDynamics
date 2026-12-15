#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: ana_contour.sh
# desc: farm22 LSF job (week queue) for ana_contour.r: contour maps across the batch in data/rerun.csv, from the bundle
#       summaries in data/sum/ (step 3 of run_batch.sh; 1 quota check -> 2 tpnMassRun.nf + pack_runs.sh -> 3 this job)
# in: bash run_batch.sh                          (submitted after the simulations, bsub -K)
#     bsub < ana_contour.sh                      (by hand, from src_ind/: any time, also while the batch runs: packed runs only)
#     ANA_OPT="..." bsub < ana_contour.sh        (with ana_contour.r options; LSF passes the environment to the job)
#       e.g. ANA_OPT="step=10"                            a coarser generation slider
#            ANA_OPT="flip=TRUE"                          the total on the colour scale
#            ANA_OPT="rates=FALSE"                        no realised-rate trace (the bulkiest part of the page)
#            ANA_OPT="sums=../data/sum/xmas1 rerun=../data/rerun-xmas.csv tag=xmas1"   one batch on its own
#       (christmasRun.sh submits the special batches and the all-evolving runs this way)
# out: res/ana_contour--<date>[-<tag>].{html,pdf} and _cells.csv / _runs.csv; job log in work/ana_contour-<job>.{o,e}
# arg: 0
# date: 20261207, 20261214, 20261215 (ANA_OPT)

# BSUB -G ph17g
# BSUB -o ../work/ana_contour-%J.o
# BSUB -e ../work/ana_contour-%J.e
# BSUB -q week
# BSUB -n 4
# COORD: memory for every run's per-generation values at once (~4.2 GB of summaries for the 1,399,680 runs of
#        data/rerun.csv, several times that in R; the realised rates ana_contour.r traces are about half of it).
#        It scales with the run count, so raise it with the batch; rates=FALSE on the Rscript line below, or a
#        smaller rerun=, leaves the rates out if this ever runs short.
# BSUB -M 96000
# BSUB -R "select[mem>96000] rusage[mem=96000] span[hosts=1]"
# BSUB -J "anaContour"

PATH="/software/isg/private/wrappers/apptainer/1.4.0:$PATH" # apptainer, for the table check against the container (as in src/sangerHPC_child.sh)
mkdir -p ../work ../res
# COORD: sums=../data/sum reads every batch's summaries (data/sum/<batch>/bundle-*.rds). Batches share scenario
#        numbers, so once more than one batch is packed, point sums= at one batch's folder through ANA_OPT (run_batch.sh
#        and christmasRun.sh always do). Runs in the run list but in no bundle yet (running, or staged and not yet
#        packed) are reported as skipped in res/ana_contour--<date>_runs.csv, so a run mid-batch is fine
Rscript ana_contour.r sums=../data/sum ${ANA_OPT:-} # ANA_OPT: later options win, so sums= and rerun= can be replaced

exit
