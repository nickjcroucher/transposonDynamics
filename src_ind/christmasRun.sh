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
#         3 main      the whole parameter space (data/rerun.csv) on the measured gene fitness table
#         4 maps      one ana_contour.sh job per batch, plus one for the all-evolving runs of the main batch, which
#                     simulate.r runs for 1000 generations instead of 200 (data/rerun-evolving.csv)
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
#     options: --only xmas1|xmas2|main   one batch only (repeatable)
#              --no-prep                 skip step 0 (container and fitness tables already in place)
#              --no-maps                 skip step 4
#              --maps-only               step 4 only
#     e.g. bash christmasRun.sh                       everything, in the order above
#          bash christmasRun.sh --only xmas1 --only xmas2     the two special batches only
#          bash christmasRun.sh --maps-only            remap what has been packed so far
#          bash christmasRun.sh --only main            the main batch only (weeks; see run_batch.bsub above)
#          bash christmasRun.sh -- --bundle 5000       passed on to run_batch.sh (and, after a further --, to tpnMassRun.nf)
# needs in data/ (copied from the repository with the scripts; made by src/setScenario.r):
#       input.csv tnseq.csv <ref>.gff rerun.csv rerun-evolving.csv rerun-xmas.csv
# out: per batch, as run_batch.sh: data/sum/<batch>/ (summaries + done.csv), data/arc/<batch>/ (bundle tars)
#      res/ana_contour--<date>-<batch>.{html,pdf,_cells.csv,_runs.csv}, one set per batch, plus -evolving
#      log: work/christmasRun-<date>.log (each batch also keeps its own work/run_batch-<date>.log)
# arg: 0 (options above are optional)
# date: 20261215

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1 # COORD: run_batch.sh and nextflow.config are read from src_ind/
pj=$(cd .. && pwd)
only=(); doPrep=1; doMaps=1; doSim=1
while [[ $# -gt 0 ]]; do
  case $1 in
    --only) only+=("$2"); shift 2;;
    --no-prep) doPrep=0; shift;;
    --no-maps) doMaps=0; shift;;
    --maps-only) doSim=0; doPrep=0; shift;;
    --) shift; break;;
    *) echo "Unknown option $1 (run_batch.sh options go after --)" >&2; exit 1;;
  esac
done
rbArgs=("$@") # COORD: passed unchanged to run_batch.sh
(( ${#only[@]} == 0 )) && only=(xmas1 xmas2 main)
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

##### 1-3 Batches, one at a time #####
# COORD: one run_batch.sh at a time, so the file budget of its quota check holds for the whole script. Its own
#        contour step is off here: step 4 maps every batch, each with its own tag.
sim(){ # sim <batch> <run list> <settings file>
  local b=$1 r=$2 i=$3
  [[ -s $pj/data/$r ]] || { say "$b: run list data/$r missing (src/setScenario.r writes it): skipped"; return 1; }
  if [[ -f $pj/data/sum/$b/.batch_complete ]]; then say "$b: finished before ($(cat "$pj/data/sum/$b/.batch_complete")); skipped"; return 0; fi
  say "$b: $(wc -l < "$pj/data/$r") runs from data/$r, settings data/$i"
  bash run_batch.sh --no-contour ${rbArgs[@]+"${rbArgs[@]}"} -- --rerun "$pj/data/$r" --batch "$b" --input "$pj/data/$i" --pull false --fitness false
  local rc=$?
  (( rc == 0 )) || say "$b: run_batch.sh exit $rc (rerun this script to carry on)"
  return $rc
}
if (( doSim )); then
  wanted xmas1 && { sim xmas1 rerun-xmas.csv input-xmas1.csv || exit $?; }
  wanted xmas2 && { sim xmas2 rerun-xmas.csv input-xmas2.csv || exit $?; }
  wanted main  && { sim rerun rerun.csv input.csv || exit $?; } # COORD: batch name = run list name, as run_batch.sh defaults
fi

##### 4 Maps, one job per batch #####
# COORD: ana_contour.r maps the run length most of a batch shares, so the all-evolving runs of the main batch
#        (1000 generations, simulate.r) get a map of their own from the same summaries.
map(){ # map <tag> <summary folder> <run list>
  local t=$1 s=$2 r=$3
  [[ -d $pj/data/sum/$s ]] || { say "map $t: no summaries in data/sum/$s yet; skipped"; return 0; }
  say "map $t: bsub -K ana_contour.sh (sums=../data/sum/$s rerun=../data/$r)"
  ANA_OPT="sums=../data/sum/$s rerun=../data/$r tag=$t" bsub -K < ana_contour.sh ||
    say "map $t: ana_contour.sh failed (see work/ana_contour-*.{o,e})"
}
if (( doMaps )); then
  wanted xmas1 && map xmas1 xmas1 rerun-xmas.csv
  wanted xmas2 && map xmas2 xmas2 rerun-xmas.csv
  wanted main  && { map main rerun rerun.csv; map evolving rerun rerun-evolving.csv; }
fi
say "done; maps in $pj/res, logs in $pj/work"
exit 0
