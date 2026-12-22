#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: prioRun.sh
# desc: farm22 LSF job (normal queue) that runs the special and the all-evolving batches to the end, one after another:
#       xmas1, then xmas2, then evolving. Only the normal queue is used (week / basement / long were full on 20261221).
#       For each batch it writes the runs not finished yet (run list minus data/sum/<batch>/done.csv) to the batch's
#       own run list, data/rerun-<batch>.csv (rerun-evolving-left.csv for evolving, so the full list stays), and runs
#       them with run_batch.sh, chunked: --budget 600 (10 h of a 12 h job), then the run saves, stops (exit 67) and
#       carries on in the next job from its save (data/tPn--<rep>_<sce>.rda). Stragglers are handled the same way,
#       on the normal queue: after each pass the unfinished runs are listed again and resumed in another pass
#       (--budget 480, and a run killed at the run limit is retried from its save instead of given up). A batch is
#       given up only when two passes in a row finish no further run (its runs then go to data/<batch>_unfinished.csv).
#       The job holds the normal queue's 12 h limit: LSF warns it (URG) 2 h before; run_batch.sh then stops
#       submitting and leaves running simulations to finish, and this job submits itself again; the next copy picks up
#       where this one stopped (done.csv, claims of running jobs, saved states).
# in: from src_ind/, once (it keeps itself going until evolving is finished):
#       cd /lustre/scratch125/pam/teams/team377/ph17/pj02/src_ind && bsub < prioRun.sh
#     follow: tail -f ../work/prioRun-$(date +%Y%m%d).log     (each pass also logs to ../work/run_batch-<date>.log)
#     what runs: bjobs -J pj02prio
#     pause: bkill -s USR1 -J pj02prio   (no new submissions, running simulations finish; bsub < prioRun.sh to carry on)
#     batches: PR_BATCH="xmas1 xmas2 evolving" (the default)
#     a lane, beside the usual copy (20261222: evolving beside xmas1 / xmas2):
#       PR_LANE=evolving PR_BATCH=evolving PR_CAP=9000 PR_SP=10 bsub -J pj02evo < prioRun.sh
#       own lock / state / log (work/.prioRun-<lane>.lock, prioRun-<lane>.state, prioRun-<lane>-<date>.log), run_batch.sh
#       --lane/--cap/--sp (own task folders and LSF job names <lane>-SIM_(..); at most PR_CAP jobs; LSF priority PR_SP,
#       below the default 50, so the usual copy's jobs start first). It claims its batches (work/prioRun-owner-<batch>):
#       another copy skips a batch claimed by someone else. Its batches' run keys must not overlap the other copy's.
# out: data/rerun-xmas1.csv, data/rerun-xmas2.csv, data/rerun-evolving-left.csv (runs left, rewritten every pass);
#      data/sum|arc/<batch>/ as run_batch.sh; data/<batch>_unfinished.csv only for a batch given up;
#      log: work/prioRun-<date>.log and work/prioRun-<job>.{o,e}; pass state in work/prioRun.state
# arg: 0
# date: 20261221, 20261222 (lanes: PR_LANE / PR_CAP / PR_SP; saves moved aside per batch only; runs left right with no done.csv yet)

#BSUB -q normal
#BSUB -G ph17g
#BSUB -J pj02prio
#BSUB -W 720
#BSUB -wa URG
#BSUB -wt 120
#BSUB -n 2
#BSUB -M 12000
#BSUB -R "select[mem>12000] rusage[mem=12000] span[hosts=1]"
#BSUB -o ../work/prioRun-%J.o
#BSUB -e ../work/prioRun-%J.e

set -uo pipefail
src=${PR_DIR:-${LS_SUBCWD:-$PWD}} # LSF starts the job in the folder bsub ran in: src_ind/
[[ -r $src/run_batch.sh && -r $src/tpnMassRun.nf ]] || { echo "Submit from src_ind/: cd .../pj02/src_ind && bsub < prioRun.sh" >&2; exit 1; }
cd "$src" || exit 1
pj=$(cd .. && pwd)
command -v nextflow > /dev/null || export PATH="/data/pam/installs/packages/nextflow/v25.10.4_nextflow_manual_21_10_2026/nextflow:$PATH"
mkdir -p "$pj/work"
lane=${PR_LANE:-}; [[ -z $lane || $lane =~ ^[A-Za-z0-9]+$ ]] || { echo "PR_LANE: letters and digits only" >&2; exit 1; }
exec > >(trap '' USR1 USR2; exec tee -a "$pj/work/prioRun${lane:+-$lane}-$(date +%Y%m%d).log") 2>&1
say(){ echo "$(date '+%F %T') prioRun${lane:+ ($lane)}: $*"; }
bAtch=${PR_BATCH:-"xmas1 xmas2 evolving"}
stAte=$pj/work/prioRun${lane:+-$lane}.state # lines: <batch> <passes done> <passes in a row that finished no further run>

# COORD: one copy at a time. A copy submitted at hand-over waits here until the old one has ended.
exec 9> "$pj/work/.prioRun${lane:+-$lane}.lock"
flock -w 7200 9 || { say "another prioRun.sh is still running (lock work/.prioRun${lane:+-$lane}.lock); not started"; exit 1; }
# COORD: batches claimed by a lane are left to it (the file names the lane; the usual copy is "main")
me=${lane:-main}
if [[ -n $lane ]]; then for b in $bAtch; do echo "$me" > "$pj/work/prioRun-owner-$b"; done; fi
rbOpt=(); [[ -n $lane ]] && rbOpt+=(--lane "$lane"); [[ -n ${PR_CAP:-} ]] && rbOpt+=(--cap "$PR_CAP"); [[ -n ${PR_SP:-} ]] && rbOpt+=(--sp "$PR_SP")

# COORD: LSF sends URG 2 h before this job's run limit (-wa URG -wt 120) to every process of the job. run_batch.sh
#        pauses on it (stops submitting, running simulations go on, exit 0); this script then submits itself again.
#        RB_JOBFILE is unset so that run_batch.sh does not submit run_batch.bsub (basement) instead.
unset RB_JOBFILE RB_ARGS
handed=0; stopped=0
trap 'handed=1' URG
trap 'stopped=1' USR1
handOver(){
  if ( cd "$src" && PR_DIR=$src PR_BATCH="$bAtch" PR_LANE=$lane PR_CAP=${PR_CAP:-} PR_SP=${PR_SP:-} bsub -J "${LSB_JOBNAME:-pj02prio}" < "$src/prioRun.sh" ); then say "run limit near: submitted the next prioRun.sh job; it carries on once this one ends"
  else say "run limit near, but could not submit the next job: run  bsub < prioRun.sh  from src_ind/"; fi
  exit 0
}
srcOf(){ case $1 in xmas1|xmas2) echo rerun-xmas.csv;; *) echo "rerun-$1.csv";; esac; }
leftOf(){ case $1 in xmas1|xmas2) echo "rerun-$1.csv";; *) echo "rerun-$1-left.csv";; esac; }
inputOf(){ case $1 in xmas1) echo input-xmas1.csv;; xmas2) echo input-xmas2.csv;; *) echo input.csv;; esac; }
getSt(){ awk -v b="$1" '$1 == b {print $2, $3}' "$stAte" 2>/dev/null; }
putSt(){ { grep -v "^$1 " "$stAte" 2>/dev/null; echo "$*"; } > "$stAte.tmp" && mv -f "$stAte.tmp" "$stAte"; }
left(){ # runs left: the batch's run list minus the runs packed into its summaries -> data/<left list>
  # COORD: done.csv is read in BEGIN, not with NR == FNR: with no done.csv yet (evolving, 20261222) that test held for
  #        the run list too and every run counted as finished
  awk -F, -v D="$sum/done.csv" 'BEGIN {while ((getline x < D) > 0) {split(x, a, ","); d[a[1] "," a[2]]}}
    NF >= 2 && !(($1 "," $2) in d) {print $1 "," $2}' "$pj/data/$s" | awk '!seen[$0]++' > "$pj/data/$l.tmp" && mv -f "$pj/data/$l.tmp" "$pj/data/$l"
}
# COORD: xmas1 and xmas2 share run keys (rep_sce), and a paused run's save is data/tPn--<rep>_<sce>.rda whatever the
#        batch, so saves left by a batch are moved aside before the next batch starts (else xmas2 would carry on
#        from xmas1's save).
#        Only the saves of this batch's runs (data/$s): a lane may be running another batch at the same time (20261222).
stashSaves(){
  local f n=0
  while read -r f; do
    [[ -f $pj/data/$f ]] || continue
    mkdir -p "$pj/data/tPn-left-$1" && mv "$pj/data/$f" "$pj/data/tPn-left-$1/" && n=$((n + 1))
  done < <(awk -F, 'NF >= 2 {print "tPn--" $1 "_" $2 ".rda"}' "$pj/data/$s" | tr -d ' \r' | sort -u)
  (( n > 0 )) && say "$1: moved $n saved run states aside to data/tPn-left-$1/"
  return 0
}

for b in $bAtch; do
  s=$(srcOf "$b"); l=$(leftOf "$b"); i=$(inputOf "$b"); sum=$pj/data/sum/$b
  [[ -s $pj/data/$s ]] || { say "$b: run list data/$s missing; skipped"; continue; }
  own=$(cat "$pj/work/prioRun-owner-$b" 2>/dev/null)
  [[ -n $own && $own != "$me" ]] && { say "$b: run by lane $own (work/prioRun-owner-$b); skipped here"; continue; }
  errs=0
  while :; do
    left; n=$(wc -l < "$pj/data/$l")
    read -r pass noProg <<< "$(getSt "$b")"; pass=${pass:-0}; noProg=${noProg:-0}
    if (( n == 0 )); then
      say "$b: all $(wc -l < "$pj/data/$s") runs of data/$s finished"
      [[ -f $sum/.batch_complete ]] || { mkdir -p "$sum" && date > "$sum/.batch_complete"; }
      stashSaves "$b"; break
    fi
    if (( noProg >= 2 )); then
      cp "$pj/data/$l" "$pj/data/${b}_unfinished.csv"
      say "$b: two passes in a row finished no further run; giving up on $n runs (data/${b}_unfinished.csv)"
      stashSaves "$b"; break
    fi
    # first pass: runs killed at the run limit go straight to the next pass (--limitExit default); later passes:
    # a shorter budget, and such runs are retried from their save in the same pass (--limitExit 0: never matches)
    if (( pass == 0 )); then opt=(--budget 600 --chunks 50); else opt=(--budget 480 --chunks 50 --limitExit 0); fi
    rm -f "$sum/.batch_complete"
    say "$b: pass $((pass + 1)): $n runs left of $(wc -l < "$pj/data/$s") (data/$l), settings data/$i, normal queue, ${opt[*]}"
    bash run_batch.sh --no-contour --lock-wait 7200 "${rbOpt[@]}" -- --rerun "$pj/data/$l" --batch "$b" --input "$pj/data/$i" \
      --pull false --fitness false --queue normal "${opt[@]}"
    rc=$?
    (( handed )) && handOver
    (( stopped )) && { say "paused (USR1): running simulations finish on their own; bsub < prioRun.sh to carry on"; exit 1; }
    if (( rc == 0 )); then
      # progress is judged on whole passes only (a hand-over restarts the pass and is not counted)
      left; n2=$(wc -l < "$pj/data/$l")
      if (( n2 < n )); then noProg=0; else noProg=$((noProg + 1)); fi
      putSt "$b" "$((pass + 1))" "$noProg"; errs=0
      say "$b: pass $((pass + 1)) ended: $n2 runs left (from $n)"
    else
      errs=$((errs + 1))
      (( errs >= 3 )) && { say "$b: run_batch.sh failed $errs times in a row (exit $rc): see work/run_batch-$(date +%Y%m%d).log; stopped"; exit 1; }
      say "$b: run_batch.sh exit $rc (e.g. quota pause); trying again in 30 min"
      sleep 1800
      (( handed )) && handOver
    fi
  done
done
say "all done: $bAtch"
exit 0
