#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: sim_run.sh
# desc: one LSF job of tpnMassRun.nf = one simulation run, on the node's local disk, so the run's own files (ana--*.rda,
#       ana--*.pdf, tPn--*.rda, log) never count against the team377f lustre file quota while it runs (up to days).
#       At the end the run leaves ONE file on lustre, in the staging folder; pack_runs.sh (called by run_batch.sh)
#       later merges staged runs into bundles and deletes them.
# in: sim_run.sh <pj> <stage dir> <replicate> <scenario> <attempt> [input.csv]
#     input.csv: the batch's simulation settings (default <pj>/data/input.csv); its 'gene fitness' line picks the
#                fitness table the run reads, so a batch can run on a table of its own (src_ind/christmasRun.sh)
#     env TPN_BUDGET_MIN: minutes of wall clock per attempt, passed to simulate.r. With it, a run too long for the
#       queue's limit crosses several jobs: each attempt stops at its budget and the next one carries on from the
#       state left in <pj>/data/ (tpnMassRun.nf resubmits on exit 67). 0 or unset: the whole run in one attempt.
#     started by tpnMassRun.nf (process SIM); by hand only for testing
# out: <stage dir>/<rep>_<sce>-<LSF job>.tar   every output of the run: data/<outputs>, log/pj02-nf-<rep>_<sce>.log,
#                                              sum/<rep>_<sce>.rds (what ana_contour.r needs; ana_condense.r)
#                                              a paused attempt stages only log/ and sum/ (see below)
#      <pj>/data/tPn--<rep>_<sce>.rda          state of a paused run, until it finishes; 1 file per paused run
#      <stage dir>/claims/<rep>_<sce>          LSF job id, only while the job runs
#      exit 0 run finished ("simulation completed" line); 67 paused, carry on in the next attempt ("simulation
#      paused" line); 1 not finished (Nextflow retries; the attempt is staged too, so its log is kept);
#      64 project folder unreachable; 65 node-local disk problem; 66 result not staged
# arg: 5 (6th optional)
# date: 20261214, 20261215 (per-batch settings file; TPN_BUDGET_MIN: a run can cross several jobs)

set -uo pipefail
pj=$1; stage=$2; rep=$3; sce=$4; att=$5; inp=${6:-$pj/data/input.csv}
export PATH="${APPTAINER_DIR:-/software/isg/private/wrappers/apptainer/1.4.0}:$PATH" # APPTAINER_DIR: for testing only
sif=$pj/src/transposondynamics_latest.sif
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
job=${LSB_JOBID:-$$}
run=${rep}_${sce}
# COORD: exit 64 makes Nextflow retry the run (another host may see the project folder)
if [[ ! -r $sif || ! -r $inp ]] || ! mkdir -p "$stage/claims" || [[ ! -w $stage ]]; then
  echo "$(hostname) cannot reach $pj or $stage" >&2; exit 64
fi

##### Claim #####
# COORD: while this file exists and its LSF job is alive, a restarted tpnMassRun.nf does not submit the run again
#        (Nextflow can die without stopping LSF jobs, e.g. a reboot of the tmux host). 1 file per running job.
echo "$job" > "$stage/claims/$run"
loc=$(mktemp -d "${TMPDIR:-/tmp}/pj02-$run.XXXXXX") || { echo "$(hostname): no node-local temp folder" >&2; rm -f "$stage/claims/$run"; exit 65; }
trap 'rm -rf "$loc"; [[ $(cat "$stage/claims/$run" 2>/dev/null) == "$job" ]] && rm -f "$stage/claims/$run"' EXIT

##### Node-local run #####
# COORD: everything the run writes goes to $loc (LSF's $TMPDIR on the node), not to lustre; removed when the job ends
mkdir -p "$loc/data" "$loc/log" "$loc/sum"
# simulation inputs, as the container sees them in /data: the batch's settings file and each cell type's GFF and
# fitness tables (made by SETUP; the -flat / -full tables of the special batches are copied too, they are tiny)
cp "$inp" "$pj"/data/*.gff "$pj"/data/*-gFitness*.csv "$loc/data/" || { echo "$(hostname): cannot copy inputs to $loc" >&2; exit 65; }
[[ -r $pj/data/tnseq.csv ]] && cp "$pj/data/tnseq.csv" "$loc/data/"
ls "$loc/data" > "$loc/inputs.txt" # inputs are left out of the tar
# COORD: the state of a paused run waits in the project folder. It is copied in after inputs.txt is written, so a run
#        that finishes this time tars its finished state as one of its outputs.
stAte=$pj/data/tPn--$run.rda
[[ -r $stAte ]] && { cp "$stAte" "$loc/data/" || { echo "$(hostname): cannot copy $stAte to $loc" >&2; exit 65; }; }
log=$loc/log/pj02-nf-$run.log
echo "$(date) : host $(hostname); LSF job $job; attempt $att; local folder $loc; budget ${TPN_BUDGET_MIN:-0} min" > "$log"
apptainer run --bind "$loc/data":/data --pwd /src --env TPN_BUDGET_MIN="${TPN_BUDGET_MIN:-0}" "$sif" \
  Rscript simulate.r "../data/$(basename "$inp")" ../raw/seed.csv "$rep" ../raw/scenario.csv.gz "$sce" >> "$log" 2>&1
ok=1; grep -q "simulation completed $rep - $sce *$" "$log" && ok=0 # COORD: the same line ana_contour.r counts as finished
pause=0; (( ok != 0 )) && grep -q "simulation paused $rep - $sce " "$log" && pause=1

##### Result to lustre: 1 file #####
# COORD: summary first (same container, so the rda files load in the R that wrote them), then one tar with everything;
#        written as .part and renamed, so pack_runs.sh only ever picks up whole files
echo "$rep,$sce" > "$loc/run.csv"
apptainer run --bind "$loc":/loc --bind "$here":/ind --pwd /src "$sif" \
  Rscript /ind/ana_condense.r /loc/run.csv /loc/data /loc/log "/loc/sum/$run.rds" >&2 ||
  { echo "$(hostname): summary of $run not made" >&2; exit 66; }
##### Paused run: its state goes back to the project folder for the next attempt #####
# COORD: 1 file per paused run on lustre. Nothing else of the chunk is kept: the next chunk rebuilds every data
#        output from the same records, so carrying them back and forth would spend file quota for nothing.
if (( pause )); then
  cp "$loc/data/tPn--$run.rda" "$stAte.part" && mv -f "$stAte.part" "$stAte" ||
    { echo "$(hostname): state of $run not kept; the run starts over" >&2; rm -f "$stAte.part" "$stAte"; }
fi

out=$stage/$run-$job.tar
( cd "$loc" && { (( pause )) || { ls data | grep -vxF -f inputs.txt || true; } | sed 's|^|data/|'; } > outputs.txt &&
  tar -cf "$out.part" -T outputs.txt log sum ) &&
  mv -f "$out.part" "$out" || { echo "$(hostname): $out not written" >&2; rm -f "$out.part"; exit 66; }

if (( pause )); then echo "run $rep - $sce: paused, carries on in the next attempt" >&2; exit 67; fi
if (( ok != 0 )); then echo "run $rep - $sce: no completion line; log end:" >&2; tail -n 20 "$log" >&2; fi
rm -f "$stAte" # finished: the carried state is the run's output now, inside the staged tar
exit $ok
