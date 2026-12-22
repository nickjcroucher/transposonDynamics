#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: run_batch.sh
# desc: coordinator for the batch in data/rerun.csv, run as an LSF job (run_batch.bsub) or in tmux: simulations (tpnMassRun.nf, one LSF job
#       per run, minutes to ~4 days each) then contour maps (ana_contour.sh), inside the team377f lustre file quota
#       (5.3M files shared by the team):
#         1 quota check   lfs quota -g team377f: free files vs the most the batch holds at once (~20 per queued job)
#         2 simulations   nextflow run tpnMassRun.nf in the background; each run works on its node's local disk and
#                         stages 1 file (sim_run.sh). Every --every seconds this script calls pack_runs.sh:
#                           staged runs -> bundles of --bundle runs (data/arc/<batch>/bundle-*.tar + data/sum/<batch>/bundle-*.rds),
#                           finished runs -> data/sum/<batch>/done.csv, ended Nextflow task folders removed;
#                         then checks the quota: below --floor it warns, below --stop it pauses the batch (see USR1)
#         3 contour maps  after the last run (also runs left in LSF by an earlier session) and the last bundle:
#                         bsub -K < ana_contour.sh (reads data/sum/, waits for it)
#       Safe to rerun at any point (driver job ended, host rebooted, quota pause, Ctrl-C): finished runs (done.csv) and
#       runs still running in LSF are not submitted again, and a finished batch goes straight to step 3.
#       Signals: URG (sent by LSF 2 h before the driver job's run limit) hand over: pause, then submit RB_JOBFILE again
#                USR1 pause: no new submissions, pending simulation jobs cancelled, running ones finish (packed by the
#                     next run of this script); Nextflow is stopped hard, because its clean stop cancels running jobs
#                INT / TERM full stop: Nextflow cancels its queued and running jobs
#       Only one copy runs at a time (lock work/.run_batch.lock), unless --lane: a lane is a batch run beside the usual
#       copy, with its own lock, log, task folders and LSF job names, so the two never touch each other's jobs.
# in: usual, as an LSF job:   cd .../pj02/src_ind && bsub < run_batch.bsub         (see run_batch.bsub)
#       pause:  bkill -s USR1 -J pj02batch          stop all:  bkill -J pj02batch; bkill -J 'nf-SIM*' 0
#     or in the foreground, from src_ind/ inside tmux (detach with Ctrl-b d; do not close the window):
#       bash run_batch.sh [own options] [-- tpnMassRun.nf options]       (nextflow, Rscript and LSF on PATH)
#     own options: --floor 50000   warn when the team's free files drop below this
#                  --stop 20000    pause the batch below this (as USR1; free files, then rerun)
#                  --share 0.5     refuse to start if the batch may hold more than this share of the free files
#                  --every 600     seconds between packing rounds and quota checks
#                  --bundle 2000   runs per bundle (larger: fewer files; each round packs only whole bundles)
#                  --no-contour    steps 1-2 only;   --contour-only   step 3 only
#     a batch with its own settings file and gene fitness table (the special batches) goes through christmasRun.sh,
#     which calls this script once per batch, --no-contour, and maps each batch itself; see its header
#                  --lock-wait 0   seconds to wait for another copy to end (run_batch.bsub: 7200, for hand-overs)
#                  --lane ''       run beside the usual copy (prioRun.sh PR_LANE): lock work/.run_batch-<lane>.lock,
#                                  log work/run_batch-<lane>-<date>.log, task folders <pj>/nf-work-<lane>, Nextflow
#                                  started from work/nf-<lane>/ (its own -resume history), LSF jobs named <lane>-SIM_(..)
#                                  (a pause cancels only its own pending jobs). Run keys must not overlap the other copy's
#                                  (saves are data/tPn--<rep>_<sce>.rda for every batch): xmas1/xmas2 cannot be lanes of each other
#                  --cap <nextflow.config>   most LSF jobs of this copy at once (a lane: the rest of the 9999)
#                  --sp ''         LSF user priority of its jobs (1-100, default 50), e.g. 10 so that the other copy's go first
#     e.g. bash run_batch.sh
#          bash run_batch.sh -- --rerun ../data/rerun_failed.csv        (runs that did not finish, as a batch of their own)
#          bash run_batch.sh -- --arc /nfs/<team volume>/pj02/arc       (bundle tars on NFS instead of lustre)
# out: as tpnMassRun.nf, pack_runs.sh and ana_contour.sh (res/ana_contour--<date>-<batch>.*); log: work/run_batch-<date>.log
#      exit 0 done or handed over; 1 bad option, another copy running, quota too tight, paused or packing failed;
#      130 interrupted; other: Nextflow's exit code
# arg: 0 (options above are optional)
# date: 20261214, 20261215, 20261221 (pause / hand-over signals no longer kill tee and Nextflow; hand-over on URG), 20261222 (staged results packed before a restart and at a pause; --lane / --cap / --sp: evolving beside xmas)

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1 # COORD: Nextflow reads src_ind/nextflow.config only when started from src_ind/
pj=$(cd .. && pwd)
grp=team377f; fs=/lustre/scratch125
floor=50000; stop=20000; share=0.5; every=600; bundle=2000; doSim=1; doCon=1; lockWait=0; lane=; capOpt=; sp=
while [[ $# -gt 0 ]]; do
  case $1 in
    --floor) floor=$2; shift 2;;
    --stop) stop=$2; shift 2;;
    --share) share=$2; shift 2;;
    --every) every=$2; shift 2;;
    --bundle) bundle=$2; shift 2;;
    --no-contour) doCon=0; shift;;
    --contour-only) doSim=0; shift;;
    --lock-wait) lockWait=$2; shift 2;;
    --lane) lane=$2; shift 2;;
    --cap) capOpt=$2; shift 2;;
    --sp) sp=$2; shift 2;;
    --) shift; break;;
    *) echo "Unknown option $1 (tpnMassRun.nf options go after --)" >&2; exit 1;;
  esac
done
nfArgs=("$@") # COORD: passed unchanged to tpnMassRun.nf
[[ -z $lane || $lane =~ ^[A-Za-z0-9]+$ ]] || { echo "--lane: letters and digits only" >&2; exit 1; }
mkdir -p ../work
lg=../work/run_batch${lane:+-$lane}-$(date +%Y%m%d).log
# COORD: what a lane keeps apart from the usual copy (see --lane); the usual copy keeps its names of before 20261222
wd=$pj/nf-work${lane:+-$lane}; jobPfx=${lane:-nf}-SIM; src=$PWD
# COORD: bkill -s USR1 (pause) and LSF's run-limit warning go to EVERY process of the driver job, not only to this script. Programs
#        it starts are therefore shielded (USR1/USR2 ignored, which they inherit and keep); only this script acts on
#        them (traps below). Without it, on 20261221 a pause killed tee, then this script on its next log line (SIGPIPE).
shield(){ ( trap '' USR1 USR2; exec "$@" ); }
exec > >(trap '' USR1 USR2; exec tee -a "$lg") 2>&1 # COORD: everything shown in tmux / the LSF job log is also kept in the log
say(){ echo "$(date '+%F %T') run_batch: $*"; }
# COORD: one coordinator per project: two would submit the same runs twice. A new driver submitted on hand-over waits
#        (--lock-wait) for the old one to finish its last packing round.
lk=../work/.run_batch${lane:+-$lane}.lock
exec 8> "$lk"
flock -w "$lockWait" 8 || { say "another run_batch.sh is running for $pj (lock $lk); not started"; exit 1; }
say "started (host $(hostname); LSF job ${LSB_JOBID:-none}); options: ${nfArgs[*]:-none}"

## free files of the team: limit (hard, else soft) minus used; "" if lfs cannot tell
freeFiles(){
  lfs quota -q -g "$grp" "$fs" 2>/dev/null | tr -s ' \t\n' '\n' | grep -v '^$' |
    awk -v fs="$fs" '$0 == fs {f = 1; next} f {n++; v[n] = $0} END {gsub(/[^0-9]/, "", v[5]); gsub(/[^0-9]/, "", v[6]); gsub(/[^0-9]/, "", v[7])
                      l = (v[7] > 0) ? v[7] : v[6]; if (l > 0) print l - v[5]}'
}
opt(){ # value of a tpnMassRun.nf option in nfArgs, else $2
  local i; for (( i = 0; i < ${#nfArgs[@]}; i++ )); do [[ ${nfArgs[i]} == "--$1" ]] && { echo "${nfArgs[i+1]}"; return; }; done; echo "$2"
}
heldRuns(){ # runs claimed by an LSF job that has not ended (sim_run.sh claims); 0 if LSF cannot be asked
  local live c n=0
  live=$(bjobs -noheader -o jobid 2>/dev/null) || { echo 0; return; }
  for c in "$stage"/claims/*; do [[ -f $c ]] && grep -qxF "$(cat "$c")" <<< "$live" && n=$((n + 1)); done
  echo $n
}
pack(){ # COORD: one packing round (pack_runs.sh); "final" also packs a part bundle and every ended task folder
  shield bash pack_runs.sh "$stage" "$sum" "$arc" "$bundle" "$wd" "$([[ ${1:-} == final ]] && echo 0 || echo 30)" "${1:-}" ||
    { say "pack_runs.sh failed (see above); staged runs are kept, fix and rerun this command"; return 1; }
}
phase=start; nf=
pause(){ # COORD: stop submitting, keep running simulations (they hold claims; the next run of this script skips them
         #        and packs their results). Nextflow is killed hard: its clean stop would cancel the running jobs too.
  if [[ -n $nf ]] && kill -0 "$nf" 2>/dev/null; then kill -KILL "$nf"; wait "$nf" 2>/dev/null; fi
  local p; p=$(bjobs -p -noheader -o 'jobid job_name' 2>/dev/null | awk -v p="$jobPfx" 'index($2, p) == 1 {print $1}')
  [[ -n $p ]] && bkill $p > /dev/null 2>&1 && say "cancelled $(wc -w <<< "$p") pending simulation jobs (not started; submitted again on the next run)"
  say "$(heldRuns) simulation jobs still running; they finish on their own"
  pack final # COORD: every staged result into done.csv now, so the next driver does not run them again (20261222)
}
handOver(){ # COORD: LSF sends URG 2 h before the driver job's run limit (run_batch.bsub: -wa URG -wt 120)
  say "LSF run limit near (URG)"
  if [[ $phase == contour ]]; then say "ana_contour.sh is already submitted; it runs on as its own job"; return; fi
  pause
  if [[ -n ${RB_JOBFILE:-} ]]; then
    ( cd "$(dirname "$RB_JOBFILE")" && RB_ARGS=${RB_ARGS:-} bsub < "$RB_JOBFILE" ) && say "submitted the next driver ($RB_JOBFILE); it carries on once this one ends" ||
      say "could not submit the next driver: run  bsub < $RB_JOBFILE  from src_ind/"
  else say "not an LSF driver job: rerun this command to carry on"; fi
  exit 0
}
trap handOver URG USR2 # COORD: USR2 too, for a driver submitted before 20261221 (-wa USR2)
trap '[[ $phase == contour ]] && { say "ana_contour.sh is already submitted; it runs on as its own job"; } || { say "paused (USR1)"; pause; exit 1; }' USR1

##### 0 Which batch, and has it finished before #####
# COORD: same defaults as tpnMassRun.nf (batch = rerun file name; data/stage|sum|arc/<batch>); keep the two in step
rerun=$(opt rerun "$pj/data/rerun.csv")
batch=$(opt batch "$(basename "${rerun%.*}")")
stage=$(opt stage "$pj/data/stage/$batch"); sum=$(opt sum "$pj/data/sum/$batch"); arc=$(opt arc "$pj/data/arc/$batch")
done=$sum/.batch_complete
# COORD: a batch claimed by a lane (prioRun.sh PR_LANE writes work/prioRun-owner-<batch>) runs only in that lane: a
#        prioRun.sh started before 20261222 still lists evolving after xmas2 and would run it a second time
own=$(cat "$pj/work/prioRun-owner-$batch" 2>/dev/null)
if (( doSim )) && [[ -n $own && $own != "${lane:-main}" ]]; then say "batch $batch is run by lane $own (work/prioRun-owner-$batch); not started here"; exit 1; fi
if (( doSim )) && [[ -f $done ]]; then
  say "batch $batch finished before ($done); skipping the simulations (delete that file to run them again)"; doSim=0
fi

if (( doSim )); then
  command -v nextflow > /dev/null || { say "nextflow not on PATH (farm copy: /data/pam/installs/packages/nextflow/v25.10.4_nextflow_manual_21_10_2026/nextflow)"; exit 1; }
  [[ -r $rerun ]] || { say "run list $rerun not found. Run lists in $pj/data: $(cd "$pj/data" && ls rerun*.csv 2>/dev/null | tr '\n' ' ')"
                       say "the study's batches (rerun-xmas/main/evolving.csv) are run by christmasRun.sh, e.g. bash christmasRun.sh --only main --no-prep"; exit 1; }

  ##### 1 Quota check #####
  # COORD: the batch holds at most, at once: per queued/running job ~11 files (task folder ~9, claim, staged result),
  #        plus 1 more while that run is paused (its state in data/, tpnMassRun.nf --budget), plus task folders of
  #        jobs ended in the last ~40 min (up to the queue cap again), plus a bundle's worth of staged runs, plus 2
  #        files per bundle made. A run's own files stay on its node and arrive inside a tar. The 20 below covers
  #        all of it. With --budget, mind the space too: a paused run's state is tens of MB, so a full queue of them
  #        is a few hundred GB (the team's space quota is far larger, but it is not free).
  cap=$(grep -E '^params\.queueCap *=' nextflow.config | grep -oE '[0-9]+' | head -1); cap=${capOpt:-${cap:-9999}}
  nRun=$(tr -d ' \r' < "$rerun" | cut -d, -f1,2 | grep -E '^[0-9]+,[0-9]+$' | sort -u | wc -l)
  need=$(( cap * 20 + bundle + (nRun / bundle + 1) * 2 + 1000 ))
  free=$(freeFiles)
  say "batch $rerun: $nRun runs; up to $cap LSF jobs at once (nextflow.config); lustre files held at most ~$need; ${lane:+lane $lane, }team $grp free files: ${free:-unknown}"
  if [[ -z $free ]]; then
    say "WARNING: could not read the quota of $grp on $fs; the quota watch is off"
  elif awk -v n="$need" -v f="$free" -v s="$share" 'BEGIN {exit !(n > f * s)}'; then
    say "the batch may hold more than $share of the team's free files: lower params.queueCap in nextflow.config, free files, or --share"; exit 1
  fi
  # COORD: results staged by jobs that ran while no coordinator was running (after a hand-over, a pause or a reboot).
  #        "final" packs them all, part bundle included, BEFORE Nextflow reads done.csv: a finished run counts as done
  #        only once packed, so with the plain 2000-run bundles, on 20261222 a hand-over ran 442 finished runs again.
  pack final || exit 1

  ##### 2 Simulations, packing and quota watch #####
  # COORD: Nextflow runs as a child of this script, so it lives as long as this job / tmux session. HUP is ignored (a
  #        lost terminal does not cancel days-long jobs); Ctrl-C / SIGTERM (bkill) is Nextflow's clean stop, which
  #        cancels its queued and running LSF jobs; USR1 / USR2 / the quota pause keep running jobs (pause above).
  export NXF_OPTS=${NXF_OPTS:-'-Xms1g -Xmx6g'}
  trap '' HUP
  nfRun=(nextflow run tpnMassRun.nf); nfDir=$src
  if [[ -n $lane || -n $capOpt || -n $sp ]]; then
    # COORD: a lane starts Nextflow from its own folder (src_ind/.nextflow holds the usual copy's -resume history and
    #        lock); src_ind/nextflow.config is still read, as the script's project folder, and lane.config on top of it
    nfDir=$pj/work/nf-${lane:-main}; mkdir -p "$nfDir"
    { echo "// written by run_batch.sh $(date '+%F %T'); options --lane '$lane' --cap '$capOpt' --sp '$sp'"
      [[ -n $capOpt ]] && echo "params.queueCap = $capOpt" && echo "executor.queueSize = $capOpt"
      [[ -n $lane ]] && echo "executor.jobName = { '$lane-' + task.name.replaceAll(/[^A-Za-z0-9_()-]/, '_') }" # e.g. evolving-SIM_(1_2295955)
      [[ -n $sp ]] && echo "params.lsfExtra = '-sp $sp'"
    } > "$nfDir/lane.config"
    nfRun=(nextflow run "$src/tpnMassRun.nf" -c "$nfDir/lane.config" -w "$wd")
  fi
  ( cd "$nfDir" && trap '' USR1 USR2 && exec "${nfRun[@]}" -resume -ansi-log false "${nfArgs[@]}" ) & # COORD: shielded as
  #        shield() does, written out so that $! is Nextflow itself (exec), which pause() kills
  nf=$!; phase=sim
  trap 'say "interrupted: stopping Nextflow (rerun this command to carry on)"; kill -TERM $nf 2>/dev/null; wait $nf; pack; exit 130' INT TERM
  while kill -0 $nf 2>/dev/null; do
    for (( t = 0; t < every && $(kill -0 $nf 2>/dev/null; echo $?) == 0; t += 10 )); do sleep 10; done
    kill -0 $nf 2>/dev/null || break
    pack || { pause; exit 1; }
    f=$(freeFiles); [[ -z $f ]] && continue
    say "quota watch: team $grp free files $f; staged runs waiting $(find "$stage" -maxdepth 1 -name '*.tar' | wc -l); runs done $(cat "$sum/done.csv" 2>/dev/null | wc -l)"
    if (( f < stop )); then
      say "free files below $stop: pausing the batch. Free some files, then rerun this command (or bsub < run_batch.bsub)"
      pause; exit 1
    elif (( f < floor )); then
      say "WARNING: free files below $floor (Nextflow is stopped below $stop): check the team's use with lfs quota -g $grp $fs"
    fi
  done
  wait $nf; rc=$?; nf=; phase=held
  trap - INT TERM
  if (( rc != 0 )); then pack; say "tpnMassRun.nf stopped (exit $rc); rerun this command to carry on (finished runs are kept)"; exit $rc; fi

  # COORD: runs left in LSF by an earlier session were not submitted by this Nextflow: wait for them, packing as usual
  while (( $(heldRuns) > 0 )); do
    say "$(heldRuns) runs from an earlier session still running in LSF; waiting"
    sleep "$every"; pack || exit 1
  done
  pack final || exit 1
  date > "$done"
  say "simulations done; removing Nextflow task folders in $wd and the staging folder $stage"
  rm -rf "$wd"
  rmdir "$stage/claims" "$stage/bad" "$stage" 2> /dev/null || say "kept $stage (files left in it: see $stage/bad/ for unreadable results)"
  [[ -s $pj/data/${batch}_failed.csv ]] && say "$(wc -l < "$pj/data/${batch}_failed.csv") runs did not finish: rerun them with  bash run_batch.sh -- --rerun ../data/${batch}_failed.csv"
fi

##### 3 Contour maps #####
# COORD: this batch only: sums=<sum> reads its own bundle summaries and rerun=<run list> its own runs. Batches share
#        scenario numbers (the special batches of christmasRun.sh are a subset of data/rerun.csv on another gene
#        fitness table), so a map over data/sum as a whole would mix them. A --rerun of the failed runs maps that list
#        alone; for the whole batch again, submit ana_contour.sh by hand with the batch's own sums= and rerun=.
#        It can be submitted by hand at any time to see the batch so far (packed runs only).
if (( doCon )); then
  phase=contour
  say "submitting ana_contour.sh and waiting for it (bsub -K): sums=$sum rerun=$rerun tag=$batch"
  # COORD: LSF options given here, as in ana_contour.sh's header (they win over the file's own, whatever their form).
  #        The normal queue, as in that header; its -W / -wa / -wt are not repeated here, so the file's own apply and
  #        a map that outgrows 12 h hands over to a new job. -K then returns when THIS job ends, so a hand-over reads
  #        here as a finished map while the next job carries on by itself (bjobs -J anaContour).
  ANA_OPT="sums=$sum rerun=$rerun tag=$batch ${ANA_OPT:-}" \
  shield bsub -K -q normal -G ph17g -n 4 -M 96000 -R "select[mem>96000] rusage[mem=96000] span[hosts=1]" -J anaContour \
    -o ../work/ana_contour-%J.o -e ../work/ana_contour-%J.e < ana_contour.sh; rc=$?
  say "ana_contour.sh finished (exit $rc); outputs in $pj/res, log in $pj/work/ana_contour-<job>.{o,e}"
  exit $rc
fi
exit 0 # COORD: --no-contour ends here (christmasRun.sh maps the batches itself); without this the exit status is the last test's
