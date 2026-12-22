#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: christmasRun.sh
# desc: runs every batch of the study on farm22, one after another, and maps each one. It is a coordinator on top of
#       run_batch.sh (which keeps the team377f lustre file quota, see its header), so only one batch ever holds files:
#         0 prep      one LSF job: pull the container into src/, remake the measured gene fitness tables (gFitness.r),
#                     write the special tables (src/gFitness_special.r: -flat and -full) and the settings file of each
#                     special batch (data/input-xmas1.csv, data/input-xmas2.csv: a copy of data/input.csv with its
#                     'gene fitness' line pointing at the special table)
#         1 xmas1     special batch, flat gene fitness: every gene at fitness 1
#         2 xmas2     special batch, full gene fitness: no gene at 0, no gene of the GFF missing
#                     (both: no gene recombination across every jump and copy rate, all three hypotheses fixed,
#                      homologousAutoRecom = 0.5, haploid, everything else at its default; data/rerun-xmas.csv)
#         3 main      the parameter space apart from its all-evolving runs (data/rerun-main.csv), 200 generations
#                     each, on the measured gene fitness table
#         4 evolving  the all-evolving runs (data/rerun-evolving.csv), which simulate.r gives 1000 generations. Far
#                     too long for the short queue in one job, so each job runs for --budget minutes and the next one
#                     carries on from where it stopped (tpnMassRun.nf --budget / --chunks, simulate.r)
#         5 stragglers  whatever each batch gave up on (data/<batch>_failed.csv), once more on the long queue, where
#                     a chunk is worth days rather than hours, under the same batch name so the maps still cover them
#         6 maps      one ana_contour.sh job per batch
#       Steps 1-4 run on the short queue (normal): 12 h per job, but every standard host and no cap on how many jobs
#       the farm runs at once. The long queue (week) allows 7 d per job but only on the basement hosts and at most
#       3000 jobs cluster-wide, so it is kept for step 5 (bqueues -l normal week).
#       Safe to rerun at any point: each step picks up where it stopped (run_batch.sh / done.csv), and a batch that
#       finished before is skipped.
# in: from src_ind/, inside tmux (detach with Ctrl-b d; closing the window stops the batches):
#       tmux new -s pj02
#       cd /lustre/scratch125/pam/teams/team377/ph17/pj02/src_ind
#       bash christmasRun.sh [options] [-- run_batch.sh options]
#     (nextflow is put on PATH below if it is not there already)
#     The main batch takes weeks, so it can be left to LSF instead of tmux: run the special batches here
#       (--only xmas1 --only xmas2 --no-maps), submit the main one as its own driver job (bsub < run_batch.bsub,
#       which survives reboots and hands over at the queue's run limit), then map everything with --maps-only.
#     options: --only xmas1|xmas2|main|evolving|stragglers   one step only (repeatable)
#              --no-prep                 skip step 0 (container and fitness tables already in place)
#              --no-maps                 skip step 6
#              --maps-only               step 6 only
#              --no-wait                 step 6 submits the maps and returns instead of waiting for each
#                                        (src_ind/ana_weekly.sh uses this for its weekly maps)
#              --queue normal            queue of steps 1-4
#              --long-queue week         queue of step 5
#              --budget 600              minutes per job in step 4; keep it under the short queue's run limit
#              --long-budget 9000        the same for step 5, under the long queue's run limit
#              --chunks 50               the most jobs one run may be spread over
#     e.g. bash christmasRun.sh                       everything, in the order above
#          bash christmasRun.sh --only xmas1 --only xmas2     the two special batches only
#          bash christmasRun.sh --maps-only            remap what has been packed so far
#          bash christmasRun.sh --only main            the main batch only (weeks; see run_batch.bsub above)
#          bash christmasRun.sh --only stragglers      what the batches gave up on, on the long queue
#          bash christmasRun.sh -- --bundle 5000       passed on to run_batch.sh (and, after a further --, to tpnMassRun.nf)
# needs in data/ (copied from the repository with the scripts; made by src/setScenario.r):
#       input.csv tnseq.csv <ref>.gff rerun-main.csv rerun-evolving.csv rerun-xmas.csv
# out: per batch, as run_batch.sh: data/sum/<batch>/ (summaries + done.csv), data/arc/<batch>/ (bundle tars)
#      res/ana_contour--<date>-<batch>.{html,pdf,_cells.csv,_runs.csv}, one set per batch
#      data/tPn--<rep>_<sce>.rda, one per paused run of step 4 until it finishes
#      log: work/christmasRun-<date>.log (each batch also keeps its own work/run_batch-<date>.log)
# arg: 0 (options above are optional)
# date: 20261215 (queue split: short queue with chunked runs, long queue for the stragglers), 20261221 (xmas maps: 8 GB)

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1 # COORD: run_batch.sh and nextflow.config are read from src_ind/
pj=$(cd .. && pwd)
only=(); doPrep=1; doMaps=1; doSim=1
# Queues (bqueues -l): normal is 12 h but runs on every standard host with no cap on how many jobs the farm runs at
# once; week is 7 d but only on the basement hosts, capped at 3000 cluster-wide. So the batches run on normal and are
# chunked to fit its limit, and week is kept for the few runs that chunking gives up on.
qShort=normal; qLong=week; budget=600; budgetLong=9000; chunks=50; doWait=1 # budgets in minutes, each under its
# queue's run limit (normal 720, week 10080). Chunking the long queue too means no run is too long to finish: a run
# that needs more than one go there simply takes another.
while [[ $# -gt 0 ]]; do
  case $1 in
    --only) only+=("$2"); shift 2;;
    --no-prep) doPrep=0; shift;;
    --no-maps) doMaps=0; shift;;
    --maps-only) doSim=0; doPrep=0; shift;;
    --no-wait) doWait=0; shift;;
    --queue) qShort=$2; shift 2;;
    --long-queue) qLong=$2; shift 2;;
    --budget) budget=$2; shift 2;;
    --long-budget) budgetLong=$2; shift 2;;
    --chunks) chunks=$2; shift 2;;
    --) shift; break;;
    *) echo "Unknown option $1 (run_batch.sh options go after --)" >&2; exit 1;;
  esac
done
rbArgs=("$@") # COORD: passed unchanged to run_batch.sh
(( ${#only[@]} == 0 )) && only=(xmas1 xmas2 main evolving stragglers)
mkdir -p ../work ../res
lg=../work/christmasRun-$(date +%Y%m%d).log
exec > >(tee -a "$lg") 2>&1
say(){ echo "$(date '+%F %T') christmasRun: $*"; }
# COORD: the same farm-wide copy run_batch.bsub falls back to, used only when nextflow is not already on PATH
command -v nextflow > /dev/null || export PATH="/data/pam/installs/packages/nextflow/v25.10.4_nextflow_manual_21_10_2026/nextflow:$PATH"
wanted(){ local b; for b in "${only[@]}"; do [[ $b == "$1" ]] && return 0; done; return 1; }

##### 0 Prep: container, gene fitness tables and the settings file of each special batch #####
# COORD: one normal-queue job, so the login node never pulls the container or reads the Tn-seq tables. The batches
#        below run with --pull false --fitness false: what this step made is what every run uses.
if (( doPrep )); then
  for f in input.csv tnseq.csv rerun-xmas.csv; do
    [[ -s $pj/data/$f ]] || { say "data/$f missing: copy it from the repository (src/setScenario.r writes the run lists)"; exit 1; }
  done
  # the two special settings files differ from data/input.csv in one line only
  for n in 1 2; do
    sed "s|^gene fitness,\([^,]*\)/\([^,/]*\)\.csv,|gene fitness,\1/\2-$([[ $n == 1 ]] && echo flat || echo full).csv,|" \
      "$pj/data/input.csv" > "$pj/data/input-xmas$n.csv"
    grep -q -- "-$([[ $n == 1 ]] && echo flat || echo full)\.csv" "$pj/data/input-xmas$n.csv" ||
      { say "could not point data/input-xmas$n.csv at its gene fitness table (check the 'gene fitness' line of data/input.csv)"; exit 1; }
  done
  say "wrote data/input-xmas1.csv (flat gene fitness) and data/input-xmas2.csv (full gene fitness)"
  cat > ../work/christmasRun-prep.bsub <<- PREP
	#!/bin/env bash
	# BSUB -q normal
	# BSUB -G ph17g
	# BSUB -M 8000
	# BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
	# BSUB -J xmasPrep
	# BSUB -o $pj/work/christmasRun-prep-%J.o
	# BSUB -e $pj/work/christmasRun-prep-%J.e
	set -euo pipefail
	export PATH="/software/isg/private/wrappers/apptainer/1.4.0:\$PATH"
	cd $pj/src
	apptainer pull --force transposondynamics_latest.sif docker://ghcr.io/nickjcroucher/transposondynamics:latest
	run(){ apptainer run --bind $pj/data:/data --pwd /src transposondynamics_latest.sif "\$@"; }
	run Rscript gFitness.r ../data/input.csv ../data/tnseq.csv   # measured table of the haploid reference
	run Rscript gFitness_special.r ../data/input.csv             # -flat and -full, per cell type with a measured table
	ls -l $pj/data/*-gFitness*.csv
	PREP
  say "step 0: container and gene fitness tables (bsub -K, normal queue)"
  bsub -K < ../work/christmasRun-prep.bsub || { say "prep job failed: see work/christmasRun-prep-*.{o,e}"; exit 1; }
fi

##### 1-5 Batches, one at a time #####
# COORD: one run_batch.sh at a time, so the file budget of its quota check holds for the whole script. Its own
#        contour step is off here: step 6 maps every batch, each with its own tag.
sim(){ # sim <batch> <run list> <settings file> [tpnMassRun.nf options ...]
  local b=$1 r=$2 i=$3; shift 3
  [[ -s $pj/data/$r ]] || { say "$b: run list data/$r missing (src/setScenario.r writes it): skipped"; return 1; }
  if [[ -f $pj/data/sum/$b/.batch_complete ]]; then say "$b: finished before ($(cat "$pj/data/sum/$b/.batch_complete")); skipped"; return 0; fi
  say "$b: $(wc -l < "$pj/data/$r") runs from data/$r, settings data/$i, $*"
  bash run_batch.sh --no-contour ${rbArgs[@]+"${rbArgs[@]}"} -- --rerun "$pj/data/$r" --batch "$b" --input "$pj/data/$i" --pull false --fitness false "$@"
  local rc=$?
  (( rc == 0 )) || say "$b: run_batch.sh exit $rc (rerun this script to carry on)"
  return $rc
}
inputOf(){ case $1 in xmas1) echo input-xmas1.csv;; xmas2) echo input-xmas2.csv;; *) echo input.csv;; esac; }

# The runs a batch gave up on: more chunks than --chunks allows, or failing for some other reason. One more go each
# on the long queue, where a chunk is worth days rather than hours.
# COORD: same batch name, so they join that batch's data/sum/<batch> and done.csv and step 6 maps them with the rest.
#        run_batch.sh skips a batch it has marked finished, so that mark goes first.
straggle(){
  local b f
  for b in xmas1 xmas2 main evolving; do
    f=$pj/data/${b}_failed.csv
    [[ -s $f ]] || { say "stragglers $b: nothing left in data/${b}_failed.csv"; continue; }
    say "stragglers $b: $(wc -l < "$f") runs back to the $qLong queue"
    rm -f "$pj/data/sum/$b/.batch_complete"
    sim "$b" "${b}_failed.csv" "$(inputOf "$b")" --queue "$qLong" --budget "$budgetLong" --chunks "$chunks" || return $?
  done
}

if (( doSim )); then
  wanted xmas1      && { sim xmas1 rerun-xmas.csv input-xmas1.csv --queue "$qShort" || exit $?; }
  wanted xmas2      && { sim xmas2 rerun-xmas.csv input-xmas2.csv --queue "$qShort" || exit $?; }
  wanted main       && { sim main rerun-main.csv input.csv --queue "$qShort" || exit $?; }
  # 1000 generations: too long for the short queue in one go, so each job takes $budget minutes and the next one
  # carries on from where it stopped (tpnMassRun.nf --budget, simulate.r)
  wanted evolving   && { sim evolving rerun-evolving.csv input.csv --queue "$qShort" --budget "$budget" --chunks "$chunks" || exit $?; }
  wanted stragglers && { straggle || exit $?; }
fi

##### 6 Maps, one job per batch #####
# COORD: ana_contour.r maps the run length most of a batch shares, which is why the 1000-generation runs are a batch
#        of their own (data/rerun-evolving.csv) rather than part of the main one.
map(){ # map <tag> <summary folder> <run list>
  local t=$1 s=$2 r=$3; local k=()
  [[ -d $pj/data/sum/$s ]] || { say "map $t: no summaries in data/sum/$s yet; skipped"; return 0; }
  # COORD: -K waits for the map, so the batches are mapped one after another (96 GB each). --no-wait drops it and
  #        lets them run side by side, which is how ana_weekly.sh stays a job of a few seconds.
  (( doWait )) && k=(-K)
  # COORD: the special batches hold 1080 runs (~30 KB each in R), so 8 GB is plenty; a 96 GB request waits for one of
  #        the few large-memory hosts (on 20261221 for hours). The other batches keep ana_contour.sh's own 96 GB.
  case $t in xmas1|xmas2) k+=(-M 8000 -R "select[mem>8000] rusage[mem=8000] span[hosts=1]");; esac
  say "map $t: bsub ${k[*]:-} ana_contour.sh (sums=../data/sum/$s rerun=../data/$r)"
  ANA_OPT="sums=../data/sum/$s rerun=../data/$r tag=$t" bsub ${k[@]+"${k[@]}"} < ana_contour.sh ||
    say "map $t: ana_contour.sh failed (see work/ana_contour-*.{o,e})"
}
if (( doMaps )); then
  wanted xmas1    && map xmas1 xmas1 rerun-xmas.csv
  wanted xmas2    && map xmas2 xmas2 rerun-xmas.csv
  wanted main     && map main main rerun-main.csv
  wanted evolving && map evolving evolving rerun-evolving.csv
fi
say "done; maps in $pj/res, logs in $pj/work"
exit 0
