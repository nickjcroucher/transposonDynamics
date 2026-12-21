#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: ana_contour.sh
# desc: farm22 LSF job (normal queue) for ana_contour.r: contour maps across the batch in data/rerun.csv, from the
#       bundle summaries in data/sum/ (step 3 of run_batch.sh; 1 quota check -> 2 tpnMassRun.nf + pack_runs.sh -> 3 this)
#       The normal queue gives 12 h on any standard host with no cap on how many jobs the farm takes, rather than the
#       week queue's 7 d on the basement hosts behind a 3000-job cap. A map that needs longer is not lost: LSF warns
#       the job 20 min before the limit (URG), it stops and submits this file again, and ana_contour.r carries on
#       from its checkpoint (resume=), which holds the summaries already read and averaged. At most ANA_MAX jobs.
# in: bash run_batch.sh                          (submitted after the simulations, bsub -K)
#     bsub < ana_contour.sh                      (by hand, from src_ind/: any time, also while the batch runs: packed runs only)
#     ANA_OPT="..." bsub < ana_contour.sh        (with ana_contour.r options; LSF passes the environment to the job)
#       e.g. ANA_OPT="step=10"                            a coarser generation slider
#            ANA_OPT="flip=TRUE"                          the total on the colour scale
#            ANA_OPT="rates=FALSE"                        no realised-rate trace (the bulkiest part of the page)
#            ANA_OPT="sums=../data/sum/xmas1 rerun=../data/rerun-xmas.csv tag=xmas1"   one batch on its own
#       (christmasRun.sh submits the special batches and the all-evolving runs this way)
#     ANA_MAX=8 bsub < ana_contour.sh            (jobs the hand-over chain may use before it gives up; 5 by default)
#     follow a chain: bjobs -J anaContour        stop it: bkill -J anaContour
# out: res/ana_contour--<date>[-<tag>].{html,pdf} and _cells.csv / _runs.csv; job log in work/ana_contour-<job>.{o,e}
#      exit 0 maps written, or handed over to the next job; 1 the chain ran out of jobs; otherwise ana_contour.r's
# arg: 0
# date: 20261207, 20261214, 20261215 (ANA_OPT), 20261221 (normal queue, hand-over at the run limit)

# BSUB -G ph17g
# BSUB -o ../work/ana_contour-%J.o
# BSUB -e ../work/ana_contour-%J.e
# BSUB -q normal
# COORD: -W 720 is the normal queue's run limit (bqueues -l normal); -wa URG -wt 20 make LSF warn the job 20 min
#        before it, which the hand-over below answers by submitting this file again.
#        URG, not USR2: LSF signals every process of the job, and R quits on an outside USR2, so the map would stop
#        wherever it happened to be instead of where this script decides. URG does nothing to a process that does not
#        ask for it (run_batch.bsub moved to it for the same reason: Nextflow's Java crashes on USR2).
# BSUB -W 720
# BSUB -wa URG
# BSUB -wt 20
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
jOb=${ANA_JOBFILE:-${LS_SUBCWD:-$PWD}/ana_contour.sh} # this file, for the hand-over
tRy=${ANA_TRY:-1}; mAx=${ANA_MAX:-5}
say(){ echo "$(date '+%F %T') ana_contour: $*"; }

# COORD: URG (20 min before the run limit) stops the map and hands the rest to a new job, which ana_contour.r
#        resumes from its checkpoint. tRy / mAx end the chain instead of resubmitting for ever, which is what would
#        happen if reading the summaries alone did not fit in 12 h.
hAnd=0
handOver(){ hAnd=1; say "LSF run limit near: stopping this map for the next job to carry on"; kill -TERM "$pId" 2> /dev/null; }
trap handOver URG USR2 # COORD: USR2 too, for a job submitted before 20261221 (-wa USR2)

# COORD: sums=../data/sum reads every batch's summaries (data/sum/<batch>/bundle-*.rds). Batches share scenario
#        numbers, so once more than one batch is packed, point sums= at one batch's folder through ANA_OPT (run_batch.sh
#        and christmasRun.sh always do). Runs in the run list but in no bundle yet (running, or staged and not yet
#        packed) are reported as skipped in res/ana_contour--<date>_runs.csv, so a run mid-batch is fine
# COORD: checked on 20261221: R installs its own USR1 / USR2 handlers at startup and quits on either, whatever the
#        shell it was started from ignores, so a job warned by USR2 would stop the map wherever it happened to be.
#        It has no handler for URG and carries on through it, which leaves the trap above the only thing that stops
#        the map, by TERM, where this script decides.
Rscript ana_contour.r sums=../data/sum ${ANA_OPT:-} & # ANA_OPT: later options win, so sums= and rerun= can be replaced
pId=$!
wait "$pId"; rc=$?
while (( rc > 128 )) && kill -0 "$pId" 2> /dev/null; do wait "$pId"; rc=$?; done # a trapped signal interrupts wait

# COORD: hand over only when this job was stopped for the run limit, never after a map that finished (rc 0) or one
#        that failed for its own reason, which would fail the same way again
if (( hAnd == 1 && rc != 0 )); then
  if (( tRy < mAx )); then
    ( cd "$(dirname "$jOb")" && ANA_TRY=$((tRy + 1)) ANA_MAX=$mAx ANA_OPT="${ANA_OPT:-}" bsub < "$jOb" ) &&
      say "map $((tRy + 1)) of at most $mAx submitted; it carries on from the checkpoint in ../res" ||
      say "WARNING: could not submit the next map; by hand from src_ind/: ANA_OPT=\"${ANA_OPT:-}\" bsub < ana_contour.sh"
    exit 0
  fi
  say "WARNING: $mAx jobs were not enough. Map one batch at a time (ANA_OPT=\"sums=../data/sum/<batch> rerun=../data/<list> tag=<batch>\"), or leave the realised-rate trace out with rates=FALSE"
  exit 1
fi
exit $rc
