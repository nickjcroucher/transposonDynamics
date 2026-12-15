#!/bin/env Rscript
# author: ph-u (drafted with Claude)
# script: ana_bundle.r
# desc: merges the per-run summaries of a bundle (sum/<rep>_<sce>.rds from sim_run.sh, made by ana_condense.r) into one
#       bundle summary in the same format, and adds the bundle's finished runs to the batch ledger
# in: Rscript ana_bundle.r <out.rds> <folder of per-run .rds> <ledger.csv>      (called by pack_runs.sh; base R only)
# out: <out.rds> = list(runs = data.frame(rep, sce, end, eGen, mtime), ana = list, one per row)  (read by ana_contour.r sums=)
#      <ledger.csv> one "replicate,scenario" line appended per run with a completion line (read by tpnMassRun.nf)
#      stdout: "<n runs> <n finished>"
# arg: 3
# date: 20261214, 20261215

argv = commandArgs(TRUE)
if(length(argv) != 3){stop("Usage: Rscript ana_bundle.r <out.rds> <folder of per-run .rds> <ledger.csv>")}
f = list.files(argv[2], pattern = "\\.rds$", full.names = TRUE)
if(length(f) == 0){stop("No .rds files in ", argv[2])}
s = lapply(f, readRDS)
b = list(runs = do.call(rbind, lapply(s, `[[`, "runs")), ana = do.call(c, lapply(s, `[[`, "ana")))
row.names(b$runs) = NULL
if(length(b$ana) != nrow(b$runs)){stop("Per-run summaries in ", argv[2], " do not match their run tables")}

## COORD: bundle summary first (.part, renamed: ana_contour.r reads only *.rds), then the ledger: a run in the ledger
##        always has its summary. A crash in between leaves the run out of the ledger only; it is then run again on
##        restart, and ana_contour.r keeps the run's latest log (duplicates are expected and handled).
tmp = paste0(argv[1], ".part")
saveRDS(b, tmp)
if(!file.rename(tmp, argv[1])){stop("Could not move ", tmp, " to ", argv[1])}
d = b$runs[!is.na(b$runs$end), c("rep", "sce")]
if(nrow(d) > 0){cat(paste(d$rep, d$sce, sep = ","), sep = "\n", file = argv[3], append = TRUE)}
cat(nrow(b$runs), nrow(d), "\n")
