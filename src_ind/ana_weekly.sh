#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: ana_weekly.sh
# desc: farm22 LSF job that maps the model space every Monday at 09:00 while the batches of christmasRun.sh are still
#       running, so the picture so far can be reviewed without stopping anything. Each run books the next Monday
#       first, then submits one ana_contour.sh job per batch that has summaries by then (christmasRun.sh --maps-only
#       --no-wait, so the maps run side by side and this job is over in seconds).
#       It books a new Monday only while a batch is still running. Once every batch is finished it says so, submits
#       one last round and books nothing more; when those ana_contour.sh jobs end, the pipeline is done.
#       LSF holds a booked job as PEND until its start time, so one job is queued at any moment, and nothing here
#       competes with the simulations.
# in: from src_ind/, once; it keeps itself going from there:
#       cd /lustre/scratch125/pam/teams/team377/ph17/pj02/src_ind && bsub < ana_weekly.sh
#     what is booked: bjobs -J pj02weekly ("Job will not be scheduled until ...")
#     stop the weekly maps: bkill -J pj02weekly    (the maps already submitted still finish)
#     batches to watch: AW_BATCH="xmas1 xmas2 main evolving" (the default, as in christmasRun.sh)
# out: res/ana_contour--<date>-<batch>.{html,pdf,_cells.csv,_runs.csv}, one set per batch per week
#      log: work/ana_weekly-<job>.{o,e}; the maps themselves log to work/ana_contour-<job>.{o,e}
# arg: 0
# date: 20261215, 20261221 (09:00 instead of 12:00)

#BSUB -q normal
#BSUB -G ph17g
#BSUB -J pj02weekly
#BSUB -n 1
#BSUB -M 2000
#BSUB -R "select[mem>2000] rusage[mem=2000] span[hosts=1]"
#BSUB -o ../work/ana_weekly-%J.o
#BSUB -e ../work/ana_weekly-%J.e

set -uo pipefail
src=${AW_DIR:-${LS_SUBCWD:-$PWD}} # LSF starts the job in the folder bsub ran in: src_ind/
[[ -r $src/christmasRun.sh && -r $src/ana_contour.sh ]] ||
  { echo "Submit from src_ind/: cd .../pj02/src_ind && bsub < ana_weekly.sh" >&2; exit 1; }
cd "$src" || exit 1
pj=$(cd .. && pwd)
mkdir -p "$pj/work" "$pj/res"
say(){ echo "$(date '+%F %T') ana_weekly: $*"; }
bAtch=${AW_BATCH:-"xmas1 xmas2 main evolving"}

##### Is the whole workflow done? #####
# COORD: run_batch.sh marks a batch with data/sum/<batch>/.batch_complete once it has no runs left. Every batch
#        marked means the simulations are over, so this round is the last one.
lEft=""
for b in $bAtch; do [[ -f $pj/data/sum/$b/.batch_complete ]] || lEft="$lEft $b"; done

##### Book the next Monday, before mapping, so a map that fails never breaks the chain #####
if [[ -n $lEft ]]; then
  # today if it is Monday before 09:00, else the coming Monday; LSF -b takes year:month:day:hour:minute
  if [[ $(date +%u) -eq 1 && 10#$(date +%H%M) -lt 900 ]]; then wHen="today"; else wHen="next monday"; fi
  if nXt=$(date -d "$wHen 09:00" +%Y:%m:%d:%H:%M 2> /dev/null); then
    if AW_DIR=$src AW_BATCH="$bAtch" bsub -b "$nXt" < "$src/ana_weekly.sh"; then
      say "next maps booked for $nXt; still running:$lEft"
    else
      say "WARNING: could not book $nXt - the weekly maps stop here (submit this file again to restart them)"
    fi
  else
    say "WARNING: could not work out the next Monday - the weekly maps stop here"
  fi
else
  say "every batch is finished: last round of maps, nothing more booked"
fi

##### This week's maps: every batch that has summaries so far #####
# COORD: --maps-only skips the simulations, so this never takes run_batch.sh's lock and never touches a running batch.
#        A batch with no summaries yet is skipped with a note (christmasRun.sh map()).
bash christmasRun.sh --maps-only --no-wait
say "maps submitted (bjobs -J anaContour); results in $pj/res"
