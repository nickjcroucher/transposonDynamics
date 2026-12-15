#!/bin/env Rscript
# author: ph-u (drafted with Claude)
# script: ana_condense.r
# desc: summary of a run for ana_contour.r: how its log ended and what its ana file holds (via ana_read.r), in one
#       .rds file; written whole or not at all. pack_runs.sh / ana_bundle.r later merge these into bundle summaries.
# in: Rscript ana_condense.r <runs.csv> <data dir> <log dir> <out.rds>
#       runs.csv  "replicate,scenario" per line, no header
#       data dir  holds ana--<rep>_<scenario>.rda;  log dir holds pj02-nf-<rep>_<scenario>.log
#     run by sim_run.sh inside the simulation container (base R only), on the node's local copies of the run files
#     (one run per call there; several runs per runs.csv also work)
# out: <out.rds> = list(runs = data.frame(rep, sce, end, eGen, mtime), ana = list of anaIn() results, one per row;
#      the realised rates thinned to every rStep generations, ana_read.r)
#      ~3 kB per run (201 generations): ~6 MB per bundle of 2000, ~4.2 GB for the 1,399,680 runs of data/rerun.csv
# arg: 4
# date: 20261214, 20261215

argv = commandArgs(TRUE)
if(length(argv) != 4){stop("Usage: Rscript ana_condense.r <runs.csv> <data dir> <log dir> <out.rds>")}
me = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(me), "ana_read.r"))

## COORD: a run's end comes from its log (the "simulation completed" line), its numbers from its ana file, exactly as
##        ana_contour.r would read them on lustre; ana_contour.r sums= later applies its finished / skipped rules to these
rs = unique(read.csv(argv[1], header = FALSE, col.names = c("rep", "sce"), colClasses = c("integer", "integer")))
lg = file.path(argv[3], paste0("pj02-nf-", rs$rep, "_", rs$sce, ".log"))
end = lapply(seq_len(nrow(rs)), function(k){
  if(!file.exists(lg[k])){return(data.frame(end = NA_character_, eGen = NA_integer_))}
  e = endOf(readLines(lg[k], warn = FALSE))
  e = e[e$rep == rs$rep[k] & e$sce == rs$sce[k], c("end", "eGen")]
  if(nrow(e) == 0){data.frame(end = NA_character_, eGen = NA_integer_)}else{e[nrow(e),]}
})
rs = cbind(rs, do.call(rbind, end), mtime = as.numeric(file.mtime(lg)))
row.names(rs) = NULL
ana = lapply(file.path(argv[2], paste0("ana--", rs$rep, "_", rs$sce, ".rda")), anaIn)
ana = lapply(ana, function(a){if(!is.null(a$rate)){a$rate = rateThin(a$rate)}; a}) # realised rates every rStep generations (ana_read.r)

## COORD: written under a .part name and renamed: ana_contour.r reads only *.rds, so never a half-written summary
tmp = paste0(argv[4], ".part")
saveRDS(list(runs = rs, ana = ana), tmp)
if(!file.rename(tmp, argv[4])){stop("Could not move ", tmp, " to ", argv[4])}
cat(date(), ": run summary", argv[4], ":", nrow(rs), "runs,", sum(!is.na(rs$end)), "with a completion line\n")
