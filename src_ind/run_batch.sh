#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: run_batch.sh
# desc: coordinator for the batch in data/rerun.csv, run in a tmux session: simulations (tpnMassRun.nf, one LSF job
#       per run, minutes to ~4 days each) then contour maps (ana_contour.sh), inside the team377f lustre file quota
#       (5.3M files shared by the team):
#         1 quota check   lfs quota -g team377f: free files vs the most the batch holds at once (~20 per queued job)
#         2 simulations   nextflow run tpnMassRun.nf in the background; each run works on its node's local disk and
#                         stages 1 file (sim_run.sh). Every --every seconds this script calls pack_runs.sh:
#                           staged runs -> bundles of --bundle runs (data/arc/<batch>/bundle-*.tar + data/sum/<batch>/bundle-*.rds),
#                           finished runs -> data/sum/<batch>/done.csv, ended Nextflow task folders removed;
#                         then checks the quota: below --floor it warns, below --stop it stops Nextflow cleanly
#         3 contour maps  after the last run (also runs left in LSF by an earlier session) and the last bundle:
#                         bsub -K < ana_contour.sh (reads data/sum/, waits for it)
#       Safe to rerun at any point (tmux host rebooted, quota stop, Ctrl-C): finished runs (done.csv) and runs still
#       running in LSF are not submitted again, and a finished batch goes straight to step 3.
# in: from src_ind/, inside tmux (detach with Ctrl-b d; do not close the window: that stops the batch):
#       tmux new -s pj02
#       module load nextflow/25.10.4
#       bash run_batch.sh [own options] [-- tpnMassRun.nf options]
#     own options: --floor 50000   warn when the team's free files drop below this
#                  --stop 20000    stop Nextflow below this (its queued and running jobs are cancelled; rerun later)
#                  --share 0.5     refuse to start if the batch may hold more than this share of the free files
#                  --every 600     seconds between packing rounds and quota checks
#                  --bundle 2000   runs per bundle (larger: fewer files; each round packs only whole bundles)
#                  --no-contour    steps 1-2 only;   --contour-only   step 3 only
#     a batch with its own settings file and gene fitness table (the special batches) goes through christmasRun.sh,
#     which calls this script once per batch; see its header
#     e.g. bash run_batch.sh
#          bash run_batch.sh -- --rerun ../data/rerun_failed.csv        (runs that did not finish, as a batch of their own)
#          bash run_batch.sh -- --arc /nfs/<team volume>/pj02/arc       (bundle tars on NFS instead of lustre)
# out: as tpnMassRun.nf, pack_runs.sh and ana_contour.sh (res/ana_contour--<date>.*); log: work/run_batch-<date>.log
#      exit 0 done; 1 bad option, quota too tight or packing failed; 130 interrupted; other: Nextflow's exit code
# arg: 0 (options above are optional)
# date: 20261214, 20261215

set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1 # COORD: Nextflow reads src_ind/nextflow.config only when started from src_ind/
pj=$(cd .. && pwd)
grp=team377f; fs=/lustre/scratch125
floor=50000; stop=20000; share=0.5; every=600; bundle=2000; doSim=1; doCon=1
while [[ $# -gt 0 ]]; do
  case $1 in
    --floor) floor=$2; shift 2;;
    --stop) stop=$2; shift 2;;
    --share) share=$2; shift 2;;
    --every) every=$2; shift 2;;
    --bundle) bundle=$2; shift 2;;
    --no-contour) doCon=0; shift;;
    --contour-only) doSim=0; shift;;
    --) shift; break;;
    *) echo "Unknown option $1 (tpnMassRun.nf options go after --)" >&2; exit 1;;
  esac
done
nfArgs=("$@") # COORD: passed unchanged to tpnMassRun.nf
mkdir -p ../work
lg=../work/run_batch-$(date +%Y%m%d).log
exec > >(tee -a "$lg") 2>&1 # COORD: everything shown in tmux is also kept in the log
say(){ echo "$(date '+%F %T') run_batch: $*"; }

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
  bash pack_runs.sh "$stage" "$sum" "$arc" "$bundle" "$pj/nf-work" "$([[ ${1:-} == final ]] && echo 0 || echo 30)" "${1:-}" ||
    { say "pack_runs.sh failed (see above); staged runs are kept, fix and rerun this command"; return 1; }
}

##### 0 Which batch, and has it finished before #####
# COORD: same defaults as tpnMassRun.nf (batch = rerun file name; data/stage|sum|arc/<batch>); keep the two in step
rerun=$(opt rerun "$pj/data/rerun.csv")
batch=$(opt batch "$(basename "${rerun%.*}")")
stage=$(opt stage "$pj/data/stage/$batch"); sum=$(opt sum "$pj/data/sum/$batch"); arc=$(opt arc "$pj/data/arc/$batch")
done=$sum/.batch_complete
if (( doSim )) && [[ -f $done ]]; then
  say "batch $batch finished before ($done); skipping the simulations (delete that file to run them again)"; doSim=0
fi

if (( doSim )); then
  command -v nextflow > /dev/null || { say "nextflow not on PATH: module load nextflow/25.10.4"; exit 1; }
  [[ -r $rerun ]] || { say "run list $rerun not found"; exit 1; }

  ##### 1 Quota check #####
  # COORD: the batch holds at most, at once: per queued/running job ~11 files (task folder ~9, claim, staged result),
  #        plus task folders of jobs ended in the last ~40 min (up to the queue cap again), plus a bundle's worth of
  #        staged runs, plus 2 files per bundle made. A run's own files stay on its node and arrive inside a tar.
  cap=$(grep -E '^params\.queueCap *=' nextflow.config | grep -oE '[0-9]+' | head -1); cap=${cap:-9999}
  nRun=$(tr -d ' \r' < "$rerun" | cut -d, -f1,2 | grep -E '^[0-9]+,[0-9]+$' | sort -u | wc -l)
  need=$(( cap * 20 + bundle + (nRun / bundle + 1) * 2 + 1000 ))
  free=$(freeFiles)
  say "batch $rerun: $nRun runs; up to $cap LSF jobs at once (nextflow.config); lustre files held at most ~$need; team $grp free files: ${free:-unknown}"
  if [[ -z $free ]]; then
    say "WARNING: could not read the quota of $grp on $fs; the quota watch is off"
  elif awk -v n="$need" -v f="$free" -v s="$share" 'BEGIN {exit !(n > f * s)}'; then
    say "the batch may hold more than $share of the team's free files: lower params.queueCap in nextflow.config, free files, or --share"; exit 1
  fi
  pack || exit 1 # COORD: results staged by jobs that ran while no coordinator was running (e.g. after a reboot)

  ##### 2 Simulations, packing and quota watch #####
  # COORD: Nextflow runs as a child of this script, so it lives as long as the tmux session. HUP is ignored (a lost
  #        terminal does not cancel days-long jobs); Ctrl-C / SIGTERM is Nextflow's clean stop, which cancels its
  #        queued and running LSF jobs: those runs start again on the next run of this command.
  export NXF_OPTS=${NXF_OPTS:-'-Xms1g -Xmx6g'}
  trap '' HUP
  nextflow run tpnMassRun.nf -resume -ansi-log false "${nfArgs[@]}" &
  nf=$!
  trap 'say "interrupted: stopping Nextflow (rerun this command to carry on)"; kill -TERM $nf 2>/dev/null; wait $nf; pack; exit 130' INT TERM
  while kill -0 $nf 2>/dev/null; do
    for (( t = 0; t < every && $(kill -0 $nf 2>/dev/null; echo $?) == 0; t += 10 )); do sleep 10; done
    kill -0 $nf 2>/dev/null || break
    pack || { kill -TERM $nf; wait $nf; exit 1; }
    f=$(freeFiles); [[ -z $f ]] && continue
    say "quota watch: team $grp free files $f; staged runs waiting $(find "$stage" -maxdepth 1 -name '*.tar' | wc -l); runs done $(cat "$sum/done.csv" 2>/dev/null | wc -l)"
    if (( f < stop )); then
      say "free files below $stop: stopping Nextflow (its LSF jobs are cancelled). Free some files, then rerun this command"
      kill -TERM $nf; wait $nf; pack; exit 1
    elif (( f < floor )); then
      say "WARNING: free files below $floor (Nextflow is stopped below $stop): check the team's use with lfs quota -g $grp $fs"
    fi
  done
  wait $nf; rc=$?
  trap - INT TERM
  if (( rc != 0 )); then pack; say "tpnMassRun.nf stopped (exit $rc); rerun this command to carry on (finished runs are kept)"; exit $rc; fi

  # COORD: runs left in LSF by an earlier session were not submitted by this Nextflow: wait for them, packing as usual
  while (( $(heldRuns) > 0 )); do
    say "$(heldRuns) runs from an earlier session still running in LSF; waiting"
    sleep "$every"; pack || exit 1
  done
  pack final || exit 1
  date > "$done"
  say "simulations done; removing Nextflow task folders in $pj/nf-work and the staging folder $stage"
  rm -rf "$pj/nf-work"
  rmdir "$stage/claims" "$stage/bad" "$stage" 2> /dev/null || say "kept $stage (files left in it: see $stage/bad/ for unreadable results)"
  [[ -s $pj/data/${batch}_failed.csv ]] && say "$(wc -l < "$pj/data/${batch}_failed.csv") runs did not finish: rerun them with  bash run_batch.sh -- --rerun ../data/${batch}_failed.csv"
fi

##### 3 Contour maps #####
# COORD: ana_contour.sh reads every bundle summary under data/sum/ (all batches; a run in several: its latest log wins),
#        so after a --rerun of the failed runs this step covers the whole of data/rerun.csv again. It can also be
#        submitted by hand at any time (bsub < ana_contour.sh) to see the batch so far (packed runs only).
if (( doCon )); then
  say "submitting ana_contour.sh and waiting for it (bsub -K)"
  bsub -K < ana_contour.sh; rc=$?
  say "ana_contour.sh finished (exit $rc); outputs in $pj/res, log in $pj/work/ana_contour-<job>.{o,e}"
  exit $rc
fi
exit 0 # COORD: --no-contour ends here (christmasRun.sh maps the batches itself); without this the exit status is the last test's
