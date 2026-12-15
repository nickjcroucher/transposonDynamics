#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: pack_runs.sh
# desc: keeps the batch inside the team377f lustre file quota while tpnMassRun.nf runs (one LSF job per run):
#         1 packs finished runs: every <bundle> staged run files (sim_run.sh, 1 file per run) -> 2 files:
#             <arc>/bundle-<time>.tar  the runs' tars as they were staged (every output, nothing dropped)
#             <sum>/bundle-<time>.rds  the runs' summaries, merged (ana_bundle.r; read by ana_contour.r sums=)
#           then adds finished runs to <sum>/done.csv (tpnMassRun.nf skips them on restart) and deletes the staged files
#         2 removes Nextflow task folders (~9 files each) of jobs that ended more than <min> minutes ago
#       One copy at a time (lock file); safe to stop at any point and to run again.
# in: bash pack_runs.sh <stage dir> <sum dir> <arc dir> [bundle 2000] [nf-work dir] [min 30] [final]
#       called by run_batch.sh every --every seconds and once more at the end ("final": also packs a part bundle);
#       by hand: bash pack_runs.sh ../data/stage/rerun ../data/sum/rerun ../data/arc/rerun 2000 ../nf-work 30 final
# out: as above; stdout: one line per bundle and per clean-up
# arg: 3 (4 optional)
# date: 20261214, 20261215

set -uo pipefail
stage=$1; sum=$2; arc=$3; bundle=${4:-2000}; work=${5:-}; min=${6:-30}; final=${7:-}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
say(){ echo "$(date '+%F %T') pack_runs: $*"; }
mkdir -p "$stage" "$sum" "$arc" "$stage/bad" || exit 1
exec 9> "$sum/.pack.lock"
flock -n 9 || { say "another pack_runs.sh is running on $sum; skipped"; exit 0; }

##### 1 Pack staged runs #####
# COORD: a bundle is made only when <bundle> runs are waiting, so bundles stay few (1,399,680 runs / 2000 = ~700 bundles,
#        1400 files); "final" (end of batch) packs the rest too. Staged files waiting: at most ~<bundle> + runs ended
#        since the last call.
while :; do
  mapfile -t f < <(find "$stage" -maxdepth 1 -name '*.tar' -printf '%T@ %f\n' | sort -n | head -n "$bundle" | cut -d' ' -f2)
  (( ${#f[@]} == 0 )) && break
  (( ${#f[@]} < bundle )) && [[ $final != final ]] && break
  # COORD: a bundle name is never reused (several bundles can be made in one second): an existing name is skipped
  k=0; while id=bundle-$(date +%Y%m%d-%H%M%S)-$$-$k; [[ -e $arc/$id.tar || -e $sum/$id.rds ]]; do k=$((k + 1)); done
  tmp=$(mktemp -d "${TMPDIR:-/tmp}/pj02-pack.XXXXXX") || { say "no local temp folder"; exit 1; }
  ok=()
  for x in "${f[@]}"; do # each run's summary; a staged file that cannot be read is set aside in <stage>/bad/
    if tar -xf "$stage/$x" -C "$tmp" sum 2> /dev/null; then ok+=("$x"); else say "unreadable $x -> $stage/bad/"; mv -f "$stage/$x" "$stage/bad/"; fi
  done
  if (( ${#ok[@]} > 0 )); then
    # COORD: archive first, then summary + ledger, then delete: a crash leaves at worst a run in two bundles (harmless)
    tar -cf "$arc/$id.tar.part" -C "$stage" "${ok[@]}" && mv -f "$arc/$id.tar.part" "$arc/$id.tar" ||
      { say "archive $arc/$id.tar not written; stopping"; rm -rf "$tmp"; exit 1; }
    n=$(Rscript "$here/ana_bundle.r" "$sum/$id.rds" "$tmp/sum" "$sum/done.csv") ||
      { say "summary $sum/$id.rds not written; stopping (archive kept, staged files kept)"; rm -rf "$tmp"; exit 1; }
    ( cd "$stage" && rm -f "${ok[@]}" )
    read -r nr nd <<< "$n"
    say "$id: $nr runs ($nd finished) -> $arc/$id.tar + $sum/$id.rds"
  fi
  rm -rf "$tmp"
done

##### 2 Nextflow task folders of ended jobs #####
# COORD: Nextflow reads a job's .exitcode within minutes (pollInterval 1 min, exitReadTimeout 10 min in
#        nextflow.config), so a folder whose .exitcode is <min> minutes old is no longer needed for this run.
#        -resume cannot use removed folders; tpnMassRun.nf skips runs in done.csv instead.
if [[ -n $work && -d $work ]]; then
  mapfile -t d < <(find "$work" -mindepth 3 -maxdepth 3 -name .exitcode -mmin +"$min" -printf '%h\n')
  (( ${#d[@]} > 0 )) && printf '%s\0' "${d[@]}" | xargs -0 rm -rf && say "removed ${#d[@]} ended Nextflow task folders from $work"
fi
exit 0
