#!/bin/env Rscript
# author: ph-u (drafted with Claude)
# script: ana_contour.r
# desc: maps of transposon outcomes across a batch of simulations (data/rerun.csv), over every parameter of the
#       transposon and host templates (size, jumpRate, jumpH1, copyRate, copyH1, copyDir, recom, recomH1, cell,
#       essentialGeneMaxFitness, homologousAutoRecom, hAReomH1, transposonEffect, asymmetricRecom, genotoxic, and any
#       other host-table column).
#       Interactive page: choose the x, y and optional z axis parameters; all other parameters are held at the value
#       chosen on their slider (numeric) or drop-down list (categorical).
#       2D: colour = share of hosts with no transposons, contour lines = total transposon count.
#       3D: marker colour = share of transposon-free hosts, marker size and grey isosurfaces = total transposon count.
#       flip= (and a switch on the page) swaps the two: colour / marker colour = total transposon count,
#       contour lines / marker size and isosurfaces = share of transposon-free hosts.
#       All values are means over finished replicates.
#       Both views also carry the realised-rate trace (pink, #ff00ffff): one trace per scenario on view, holding only
#       that scenario's own replicates (never several scenarios averaged together), with one point per generation up to
#       the one on the slider, joined point-to-point (type "b"), at the mean jump, copy and gene recombination rate
#       actually in force there (rec.rate, simulate.r: after the jumpH1 / copyH1 / recomH1 modifiers), with its 95%
#       confidence region (ellipse) or volume (ellipsoid) as a pink halo. Each mean is taken on the scale of its own
#       axis, so on a log axis it is a geometric mean and its region is symmetric as drawn: dot and halo always read
#       against the axis they sit on. Hovering gives the rate it stands for, whose interval is then uneven. Drawn only while every axis holds one of
#       those three rates, and only for runs whose ana file carries rec.rate (runs made before it was recorded have none).
# in: Rscript ana_contour.r [key=value ...]          (run from src_ind/; on farm22: bsub < ana_contour.sh)
#     keys (defaults):
#       data=../data            folder with ana--<rep>_<scenario>.rda files and rerun.csv
#       rerun=<data>/rerun.csv  runs in the batch: "replicate,scenario" per line, no header
#       raw=../raw              scenario.csv.gz (as stored in git and the container; plain scenario.csv also works), *-tpn.csv and *-host.csv; must be the tables the simulations used (checked, see sif)
#       sif=../src/transposondynamics_latest.sif   container the simulations ran in; its /raw tables are compared with raw=
#       logs=../work            simulation logs; searched for the "simulation completed" line of each run
#       sums=                   folder of run summaries (*.rds, searched recursively): the bundles of pack_runs.sh,
#                               e.g. sums=../data/sum; when set, runs are read from these instead of data= ana files and logs=
#       out=../res              output folder
#       tag=                    added to the output names (ana_contour--<date>-<tag>.*), so batches mapped from the
#                               same folder on the same day do not overwrite each other
#       step=5                  generation step of the slider in the interactive plot
#       logTotal=FALSE          contour lines on the raw (linear) total; TRUE for log10(total + 1)
#       flip=FALSE              TRUE starts with the total on the colour scale and the transposon-free share on the
#                               contour lines / marker size (the page's "flip" switch does the same)
#       rates=TRUE              FALSE leaves the realised-rate trace out (its per-cell means and SDs are the bulkiest
#                               part of the page; worth turning off for batches with very many parameter combinations)
#       resume=TRUE             keep a checkpoint of the summaries once read and averaged (<out>/.ana_contour[-<tag>]
#                               _state.rds), so a job that runs out of time on the normal queue hands the plots to the
#                               next one (ana_contour.sh). It is removed when the maps are written, and ignored once
#                               the run list or the summaries have changed. FALSE neither writes nor reads it
#       cores=$LSB_DJOB_NUMPROC parallel workers for reading files (1 if unset)
# out: (<date> is followed by -<tag> when tag= is given)
#      <out>/ana_contour--<date>.html       standalone interactive plot (plotly.js embedded; email/Slack-ready)
#      <out>/ana_contour--<date>.pdf        static lattice version: jump x copy rate by recombination rate,
#                                           last generation, one page per combination of the other varying parameters
#      <out>/ana_contour--<date>_cells.csv  plotted values per parameter combination and generation
#      <out>/ana_contour--<date>_runs.csv   status of every run in the batch, and why skipped runs were skipped
# rules for runs that are still going or ended early:
#   - a run counts only if it finished: its log has a "simulation completed" line and its ana file
#     holds every generation up to that point; unfinished, missing, unreadable or inconsistent runs are skipped
#   - runs longer than the length most of the batch shares are read up to that generation; shorter ones are skipped
#   - "Host population eliminated: gen N"  -> generations N .. max are NA (left out of the replicate means)
#   - "Transposons eliminated: gen N"      -> generations N .. max have 0 transposons in every host
# arg: 0 (key=value options above are optional)
# date: 20261207, 20261208, 20261211, 20261214 (sums=: run summaries, rules shared with ana_condense.r via ana_read.r),
#       20261215 (flip=, the realised-rate trace with its 95% confidence region, tag=, and runs longer than
#       the batch's usual length read up to it instead of skipped)

##### Settings #####
opt = list(data = "../data", rerun = NA, raw = "../raw", sif = "../src/transposondynamics_latest.sif", logs = "../work", sums = NA, out = "../res", tag = "",
           step = "5", logTotal = "FALSE", flip = "FALSE", rates = "TRUE", resume = "TRUE", cores = Sys.getenv("LSB_DJOB_NUMPROC", "1"))
for(a in commandArgs(TRUE)){
  kv = strsplit(a, "=", fixed = TRUE)[[1]]
  if(length(kv) < 2 || !(kv[1] %in% names(opt))){stop("Unknown argument '", a, "'. Use key=value with keys: ", paste(names(opt), collapse = ", "))}
  opt[[kv[1]]] = paste(kv[-1], collapse = "=")
};rm(a)
if(is.na(opt$rerun)){opt$rerun = file.path(opt$data, "rerun.csv")}
if(identical(opt$sums, "")){opt$sums = NA}
opt$step = max(1, as.integer(opt$step)); opt$cores = max(1, as.integer(opt$cores))
for(b in c("logTotal", "flip", "rates", "resume")){opt[[b]] = as.logical(opt[[b]]); if(is.na(opt[[b]])){stop(b, "= needs TRUE or FALSE")}};rm(b)

for(p in c("lattice", "plotly", "jsonlite", "parallel")){
  if(!requireNamespace(p, quietly = TRUE)){stop("R package '", p, "' is missing: install.packages(\"", p, "\")")}
};rm(p)
suppressPackageStartupMessages({library(lattice); library(plotly)})
source("ana_read.r") # rxEnd, endOf(), anaIn(): also used by ana_condense.r for the run summaries (run from src_ind/)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
oUt = file.path(opt$out, paste0("ana_contour--", format(Sys.Date(), "%Y%m%d"), ifelse(nzchar(opt$tag), paste0("-", opt$tag), "")))
cat(date(), ": settings", paste(names(opt), unlist(opt), sep = "=", collapse = "; "), "\n")

## Axis scale of a parameter's grid: a log axis when its positive values span orders of magnitude, with 0 one step
## below the smallest positive value. axPos() below places the grid this way, and the rate trace follows it.
axLo = function(v){p = v[v > 0]; if(length(p)) floor(log10(min(p))) - 1 else 0}
axLg = function(v){p = v[v > 0]; is.numeric(v) && all(v >= 0) && length(p) > 1 && max(p) / min(p) >= 100}

##### Checkpoint: the long part of the job, saved once, so a job that runs out of time hands the rest to the next #####
## COORD: ana_contour.sh runs on the normal queue (12 h) and resubmits itself when LSF warns it (USR2, 20 min before
##        the limit). Reading the summaries and averaging them over replicates is the long part; once it is done it is
##        saved here, so the next job goes straight to the plots. The file is removed as soon as the maps are written,
##        and it is ignored when the run list or the summaries have changed since, so a later map never quietly
##        reuses a stale average. resume=FALSE skips it in both directions.
ckFile = file.path(opt$out, paste0(".ana_contour", ifelse(nzchar(opt$tag), paste0("-", opt$tag), ""), "_state.rds"))
ckKey = function(){ # what the summaries and the run list looked like when the checkpoint was written
  f = if(is.na(opt$sums)){list.files(opt$data, pattern = "^ana--.*\\.rda$", full.names = TRUE)
      }else{list.files(opt$sums, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)}
  i = file.info(f)
  list(opt = opt[c("data", "rerun", "raw", "logs", "sums", "step", "rates")], rerun = unname(tools::md5sum(opt$rerun)),
       n = length(f), bytes = sum(i$size), last = if(nrow(i) > 0){as.numeric(max(i$mtime))}else{0})
}
ckVar = c("runs", "use", "G", "gens", "cells", "nRun", "nOk", "mTot", "mFre", "rAte", "nHost", "long", "oUt", "pAr", "pLab")
rSm = FALSE
if(opt$resume && file.exists(ckFile)){
  s = tryCatch(readRDS(ckFile), error = function(e){NULL})
  if(is.list(s) && identical(s$key, ckKey()) && all(ckVar %in% names(s$d))){
    list2env(s$d, envir = globalenv()); rSm = TRUE # oUt comes back too, so the maps keep the first job's date and tag
    cat(date(), ": carrying on from", ckFile, ": summaries already read and averaged, writing the maps\n")
  }else{
    cat(date(), ": the checkpoint", ckFile, "is not for these summaries; reading them again\n"); unlink(ckFile)
  }
}

if(!rSm){ ##### ----- read and average: everything down to the end of section 4 is what the checkpoint replaces -----
##### 1 Runs and their parameters #####
runs = unique(read.csv(opt$rerun, header = FALSE, col.names = c("rep", "sce")))
f0 = list.files(opt$raw, full.names = TRUE)
f.tpn = f0[grepl("-tpn\\.csv$", f0)]; f.hos = f0[grepl("-host\\.csv$", f0)]
if(length(f.tpn) != 1 || length(f.hos) != 1){stop("Need exactly one *-tpn.csv and one *-host.csv in ", opt$raw)}
tpn = read.csv(f.tpn, header = TRUE)
hos = read.csv(f.hos, header = TRUE)
f.sce = file.path(opt$raw, "scenario.csv.gz"); if(!file.exists(f.sce)){f.sce = sub("\\.gz$", "", f.sce)} # the gzipped copy (as in git and the container); plain csv only as a fallback
sCe = read.csv(f.sce, header = TRUE, colClasses = c("character", "integer")) # data row n = scenario n (as in simulate.r)
rm(f0)
if(any(runs$sce > nrow(sCe))){stop("Scenario numbers beyond the end of scenario.csv: ", paste(head(runs$sce[runs$sce > nrow(sCe)]), collapse = ", "))}

t0 = strsplit(sCe$transposon[runs$sce], ";")
if(any(lengths(t0) > 1)){warning(sum(lengths(t0) > 1), " scenarios hold several transposons; their first transposon's rates are used")}
runs = cbind(runs,
             tpn[match(sapply(t0, `[`, 1), tpn$uniqID), c("jumpRate", "jumpH1", "copyRate", "copyH1", "copyDir", "size")],
             hos[sCe$host[runs$sce], ])
row.names(runs) = NULL; rm(t0)

## Table check: the simulations read the tables inside the container (sif), this script reads opt$raw. If they differ, scenario
## numbers point to other parameters and every run is mislabelled. 1) compare file fingerprints with the container's /raw;
## 2) without the container, compare the transposon IDs recorded at generation 0 in a few run files (smallest readable
## tPn--*.rda) with scenario.csv; 3) ana files from newer runs carry their own scenario row (sCene), checked per run in section 3.
tblErr = function(n, eg){stop("The tables in ", normalizePath(opt$raw), " do not match the ones the simulations used (", n, ", e.g. ", eg,
                              "). Copy raw/template-tpn.csv, raw/template-host.csv and raw/scenario.csv.gz from the repository (the container holds the same file) into ", opt$raw, ", or point raw= at them.", call. = FALSE)}
i0 = c(tpn = f.tpn, host = f.hos, scenario = f.sce); rm(f.tpn, f.hos)
if(file.exists(opt$sif) && nzchar(Sys.which("apptainer"))){
  i1 = suppressWarnings(system2("apptainer", c("exec", shQuote(opt$sif), "sh", "-c", shQuote("md5sum /raw/template-tpn.csv /raw/template-host.csv; if [ -f /raw/scenario.csv.gz ]; then gzip -dc /raw/scenario.csv.gz; else cat /raw/scenario.csv; fi | md5sum")), stdout = TRUE, stderr = FALSE))
  i1 = sub(" .*", "", i1)
  if(length(i1) != 3){stop("Could not read the tables inside ", opt$sif, " to check raw=", opt$raw, call. = FALSE)}
  i3 = i0
  if(grepl("\\.gz$", f.sce)){ # scenario content is compared unpacked (the container gives the md5 of the unpacked csv, older images held it plain)
    i3["scenario"] = tempfile(fileext = ".csv"); i4 = gzfile(f.sce, "rb"); i5 = file(i3["scenario"], "wb")
    repeat{b = readBin(i4, "raw", 2^24); if(length(b) == 0){break}; writeBin(b, i5)}; close(i4); close(i5); rm(i4, i5, b)
  }
  i2 = unname(tools::md5sum(i3)) != i1
  if(i3["scenario"] != i0["scenario"]){unlink(i3["scenario"])}
  if(any(i2)){tblErr(paste(names(i0)[i2], "table differs from the container's"), paste0(basename(i0[i2][1]), " in raw= vs /raw in ", basename(opt$sif)))}
  cat(date(), ": table check: raw= tables match the container", basename(opt$sif), "\n")
}else{
  i1 = file.path(opt$data, paste0("tPn--", runs$rep, "_", runs$sce, ".rda")); i2 = file.size(i1); i2[is.na(i2)] = Inf
  cHk = 0; bAd = character(0)
  for(k in order(i2)[seq_len(min(5, sum(is.finite(i2))))]){
    e = new.env()
    if(is.null(tryCatch({withCallingHandlers(load(i1[k], envir = e), warning = function(w){stop(conditionMessage(w))}); TRUE}, error = function(err){NULL})) || !is.matrix(e$rec.transposon)){next} # still being written
    rID = unique(sub("^(?:[^!]*!){4}([^!]*)!.*$", "\\1", unlist(strsplit(e$rec.transposon[1, e$rec.transposon[1,] != ""], ";")), perl = TRUE))
    cHk = cHk + 1
    if(!all(rID %in% strsplit(sCe$transposon[runs$sce[k]], ";")[[1]])){bAd = c(bAd, paste0("run ", runs$rep[k], "-", runs$sce[k], " carries transposon ", rID[1], ", scenario.csv says ", sCe$transposon[runs$sce[k]]))}
  }
  if(length(bAd) > 0){tblErr(paste(length(bAd), "of", cHk, "checked runs disagree"), bAd[1])}
  warning("Container ", opt$sif, if(nzchar(Sys.which("apptainer"))) " not found" else " not checked (apptainer not on PATH)", "; table check on ", cHk, " run file(s)",
          if(cHk == 0) " only: none readable yet, so raw= is unchecked except for runs whose ana file carries its scenario row" else "", call. = FALSE)
  rm(cHk, bAd)
}
rm(list = intersect(ls(), c("i0", "i1", "i2", "i3", "k", "e", "rID", "f.sce")))

## Parameters other than jump, copy and recombination rates that vary across the batch: one plot per combination
gV = c("jumpH1", "copyH1", "copyDir", "size", "recomH1", "cell", "essentialGeneMaxFitness", "homologousAutoRecom", "hAReomH1", "transposonEffect", "genotoxic")
gV = c(gV, setdiff(names(hos), c(gV, "recom"))) # host-table columns added later are parameters too
gV = intersect(gV, names(runs))                 # older tables lack some columns
gV = gV[sapply(gV, function(v){length(unique(runs[[v]])) > 1})]
runs$group = if(length(gV) > 0){apply(runs[, gV, drop = FALSE], 1, function(x){paste(gV, trimws(x), sep = " = ", collapse = "; ")})}else{"all runs"}
cat(date(), ":", nrow(runs), "runs;", length(unique(runs$group)), "parameter group(s):", if(length(gV)) paste(gV, collapse = ", ") else "none", "\n")

##### 2 How each run ended, from the logs (or from the run summaries) #####
## COORD: sums= (ana_contour.sh, run_batch.sh step 3) reads the bundle summaries of pack_runs.sh instead of ~700k ana
##        files and logs; the per-run values are the ones anaIn() / endOf() (ana_read.r) give, so section 3 is the same either way
sHd = NULL # sums= mode: per run of `runs`, its anaIn() result from the run summaries (NULL: in no summary yet)
if(!is.na(opt$sums)){
  f = list.files(opt$sums, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  cat(date(), ": reading", length(f), "run summaries from", opt$sums, "\n")
  if(length(f) == 0){stop("No run summaries (*.rds) in ", opt$sums)}
  s = parallel::mclapply(f, function(x){tryCatch(readRDS(x), error = function(e){NULL})}, mc.cores = opt$cores)
  i = sapply(s, function(x){!is.list(x) || !is.data.frame(x$runs) || length(x$ana) != nrow(x$runs)})
  if(any(i)){warning(sum(i), " unreadable run summaries skipped, e.g. ", f[i][1], call. = FALSE); s = s[!i]}
  lOg = do.call(rbind, lapply(s, `[[`, "runs")); aIn = do.call(c, lapply(s, `[[`, "ana")); rm(s, f)
  i = order(lOg$mtime); lOg = lOg[i,]; aIn = aIn[i]
  i = !duplicated(lOg[, c("rep", "sce")], fromLast = TRUE); lOg = lOg[i,]; aIn = aIn[i] # a run in several summaries: its latest log wins
  i = match(paste(runs$rep, runs$sce), paste(lOg$rep, lOg$sce))
  sHd = aIn[i]; sHd[is.na(i)] = list(NULL)
  cat(date(), ":", sum(!is.na(i)), "of", nrow(runs), "runs found in the run summaries\n")
  runs$logEnd = lOg$end[i]; runs$logGen = lOg$eGen[i]; rm(i, lOg, aIn)
}else{
cat(date(), ": reading run endings from", opt$logs, "\n")
lOg = data.frame(rep = integer(0), sce = integer(0), end = character(0), eGen = integer(0), mtime = numeric(0))
if(dir.exists(opt$logs)){
  h = suppressWarnings(system2("grep", c("-r", "-H", "-a", "-E", shQuote("simulation completed [0-9]+ - [0-9]+"), shQuote(opt$logs)), stdout = TRUE, stderr = FALSE))
  if(length(h) > 0){
    m = regmatches(h, regexec(paste0("^(.*?):", rxEnd), h, perl = TRUE))
    m = do.call(rbind, m[lengths(m) == 6])
    lOg = data.frame(rep = as.integer(m[,5]), sce = as.integer(m[,6]),
                     end = ifelse(m[,3] == "", "completed", ifelse(grepl("^Host", m[,3]), "host", "transposons")),
                     eGen = suppressWarnings(as.integer(m[,4])), mtime = as.numeric(file.mtime(m[,2])))
    lOg = lOg[order(lOg$mtime),]
    lOg = lOg[!duplicated(lOg[, c("rep", "sce")], fromLast = TRUE),] # a run logged more than once: its latest log wins
    rm(m)
  }
  rm(h)
}else{warning("Log folder ", opt$logs, " not found: only runs whose ana file holds every generation can be used")}
i = match(paste(runs$rep, runs$sce), paste(lOg$rep, lOg$sce))
runs$logEnd = lOg$end[i]; runs$logGen = lOg$eGen[i]; rm(i, lOg)
}

##### 3 Read the ana files; incomplete or corrupted files are expected while the batch is running #####
cat(date(), ":", if(is.null(sHd)) "reading" else "checking", nrow(runs), if(is.null(sHd)) "ana files" else "runs from the run summaries", "on", opt$cores, "core(s)\n")
rdAna = function(k){
  a = if(is.null(sHd)){anaIn(file.path(opt$data, paste0("ana--", runs$rep[k], "_", runs$sce[k], ".rda")))}else{sHd[[k]]}
  if(is.null(a)){return(list(reason = "in no bundle summary yet (running, or not packed yet)"))}
  if(!is.null(a$sCene) && !identical(c(a$sCene$transposon, a$sCene$host), c(sCe$transposon[runs$sce[k]], sCe$host[runs$sce[k]]))){ # scenario row the run used vs opt$raw
    return(list(reason = NA, tableMismatch = paste0("run ", runs$rep[k], "-", runs$sce[k], " used transposon ", a$sCene$transposon, " / host row ", a$sCene$host,
                                                    ", scenario.csv says ", sCe$transposon[runs$sce[k]], " / ", sCe$host[runs$sce[k]])))
  }
  if(!is.na(a$reason)){return(list(reason = a$reason))}
  nG = a$nG; done = a$done; tot = a$tot; fre = a$fre; rat = a$rate
  end = runs$logEnd[k]; eG = runs$logGen[k]
  if(done == nG){
    st = "completed"
  }else if(!is.na(end) && end %in% c("transposons", "host")){
    if(done != eG){return(list(reason = paste0("log says ", end, " eliminated at gen ", eG, " but the ana file holds ", done, " generations")))}
    st = paste0(end, " eliminated at gen ", eG)
    g1 = (eG + 1):nG # rows of generations eG .. max
    if(end == "transposons"){tot[g1] = 0; fre[g1] = 1}else{tot[g1] = NA; fre[g1] = NA}
    if(!is.null(rat)){rat[g1, ] = NA} # no run left to take a rate from, whichever way it ended
  }else if(!is.na(end) && end == "completed"){
    return(list(reason = paste0("log says completed but the ana file holds ", done, " of ", nG, " generations")))
  }else{
    return(list(reason = paste0("unfinished: ", done, " of ", nG, " generations")))
  }
  list(reason = NA, status = st, nG = nG, nHost = a$nHost, tot = tot, fre = fre, rate = rat)
}
aNa = parallel::mclapply(seq_len(nrow(runs)), rdAna, mc.cores = opt$cores, mc.preschedule = !is.null(sHd)) # file reads: one at a time per worker; summaries: in memory, in blocks
bad = sapply(aNa, function(x){inherits(x, "try-error") || is.null(x$reason) && is.null(x$tot)})
if(any(bad)){aNa[bad] = lapply(aNa[bad], function(x){list(reason = paste("worker failed:", as.character(x)))})}
i0 = unlist(lapply(aNa, `[[`, "tableMismatch")); if(length(i0) > 0){tblErr(paste(length(i0), "run(s) used another scenario row"), i0[1])}; rm(i0)
runs$status = sapply(aNa, function(x){if(is.na(x$reason)) x$status else "skipped"})
runs$reason = sapply(aNa, function(x){x$reason})

## Generations: the map covers the run length most of the runs share. A longer run is read up to that generation
## (simulate.r runs 1000 generations instead of 200 when jumpH1, copyH1 and hAReomH1 all evolve); a shorter one is skipped.
## To see a longer run over its whole length, map those runs on their own: rerun=../data/rerun-evolving.csv (setScenario.r).
## COORD: "full result" = no (input.csv) exports 11 evenly spread generations whatever the run length, which makes runs
##        of different lengths look alike here: with that setting, map one run length at a time.
nG = sapply(aNa, function(x){if(is.null(x$nG)) NA else x$nG})
if(all(is.na(nG))){
  write.csv(runs, paste0(oUt, "_runs.csv"), row.names = FALSE)
  stop("No finished runs yet. Run status written to ", oUt, "_runs.csv")
}
G = as.integer(names(which.max(table(nG))))
k = which(!is.na(nG) & nG > G)
for(i in k){
  aNa[[i]]$tot = aNa[[i]]$tot[seq_len(G)]; aNa[[i]]$fre = aNa[[i]]$fre[seq_len(G)]
  if(!is.null(aNa[[i]]$rate)){aNa[[i]]$rate = aNa[[i]]$rate[seq_len(G), , drop = FALSE]}
  runs$reason[i] = paste0("read to generation ", G - 1, " of ", nG[i] - 1)
};rm(i)
nG[k] = G
k = which(!is.na(nG) & nG != G)
runs$status[k] = "skipped"; runs$reason[k] = paste0("run length ", nG[k] - 1, " generations, fewer than ", G - 1)
use = which(runs$status != "skipped")
write.csv(runs, paste0(oUt, "_runs.csv"), row.names = FALSE)
cat(date(), ": runs used", length(use), "of", nrow(runs), "\n"); runs$kind = ifelse(runs$status == "skipped", paste("skipped:", gsub("[0-9]+", "N", sub(":.*", "", runs$reason))), sub(" at gen.*", "", runs$status))
print(as.data.frame(table(run = runs$kind), responseName = "n"), row.names = FALSE)
tOt = do.call(rbind, lapply(aNa[use], `[[`, "tot")) # runs x generations
fRe = do.call(rbind, lapply(aNa[use], `[[`, "fre"))
nHost = as.integer(names(which.max(table(sapply(aNa[use], `[[`, "nHost"))))) # hosts per run: the weight behind a recombination-rate mean

## Realised rates (rec.rate, simulate.r), kept only at the generations the slider shows: one runs x generations
## matrix per column, so the rate trace costs ~1/5 of what the full per-generation record would
gens = unique(c(seq(0, G - 1, by = opt$step), G - 1)) # generations on the slider
hasR = if(opt$rates){which(!sapply(aNa[use], function(x){is.null(x$rate)}))}else{integer(0)}
rAw = NULL
if(length(hasR) > 0){
  rAw = lapply(setNames(rCol, rCol), function(cc){do.call(rbind, lapply(aNa[use][hasR], function(x){x$rate[gens + 1, cc]}))})
  cat(date(), ":", length(hasR), "of", length(use), "used runs carry realised rates (rec.rate)\n")
  i = which(colSums(!is.na(rAw$nTpn)) == 0 & gens > 0) # generation 0 never has rates: they are set in the first cycle
  if(length(i) > 0){cat(date(), ":", length(i), "of", length(gens), "slider generations hold no realised rates: the run summaries keep them every",
                        rStep, "generations and step=", opt$step, "asks for more; the trace skips those generations\n")}; rm(i)
}else if(opt$rates){cat(date(), ": no used run carries realised rates (rec.rate): the rate trace is left out\n")}
rm(aNa, nG, k)

##### 4 Replicate means per parameter combination and generation #####
## Every parameter of the transposon and host templates; each run's values come from its scenario
pAr = c("size", "jumpRate", "jumpH1", "copyRate", "copyH1", "copyDir",
        "recom", "recomH1", "cell", "essentialGeneMaxFitness", "homologousAutoRecom", "hAReomH1", "transposonEffect", "genotoxic")
pAr = intersect(c(pAr, names(hos)), names(runs)) # older tables lack some columns; newer host columns are included
pLab = c(size = "Transposon size", jumpRate = "Transposon jump rate", jumpH1 = "Jump-rate model", copyRate = "Transposon copy rate",
         copyH1 = "Copy-rate model", copyDir = "Copy direction", recom = "Gene recombination rate", recomH1 = "Recombination model",
         cell = "Cell type", essentialGeneMaxFitness = "Essential-gene fitness cut-off", homologousAutoRecom = "Homologous repair probability", hAReomH1 = "Repair-rate model",
         transposonEffect = "Transposon size effect", genotoxic = "Genotoxic events")
pLab = c(pLab, setNames(setdiff(pAr, names(pLab)), setdiff(pAr, names(pLab)))) # unlabelled new columns: their own name
u = runs[use,]
key = do.call(paste, c(u[pAr], sep = "|"))
nRun = rowsum(rep(1, nrow(u)), key)[, 1]
nOk = rowsum((!is.na(tOt)) * 1, key)                       # replicates with a value (not host-eliminated)
mTot = rowsum(ifelse(is.na(tOt), 0, tOt), key) / nOk
mFre = rowsum(ifelse(is.na(fRe), 0, fRe), key) / nOk
mTot[nOk == 0] = NA; mFre[nOk == 0] = NA
nRun = nRun[row.names(nOk)]
cells = u[match(row.names(nOk), key), c(pAr, "group")]; row.names(cells) = NULL

## Realised-rate mean per parameter combination and generation, taken on the scale of that parameter's own axis: on a
## log axis (every rate grid spanning orders of magnitude) the logs are averaged, so the trace carries a geometric
## mean and its confidence region is symmetric where it is drawn, matching the axis instead of fighting it.
## Individuals whose rate is 0 go to the axis's zero mark, exactly where the grid's own 0 sits.
## The replicates of a cell are pooled over the individuals behind them (transposons for jump / copy, hosts for
## recombination), so a cell's SD is the spread across all of those and not of the replicate means; the page pools
## the cells on view the same way.
rAte = NULL
if(!is.null(rAw)){
  kR = key[hasR]
  pool = function(m, s, n){ # runs x generations, on the axis scale -> cells x generations, in the row order of `cells`
    n[is.na(n) | is.na(m)] = 0; m[is.na(m)] = 0; s[is.na(s)] = 0
    N = rowsum(n, kR); M = rowsum(n * m, kR) / N
    d = m - M[match(kR, row.names(M)), , drop = FALSE]
    V = (rowsum(pmax(n - 1, 0) * s^2, kR) + rowsum(n * d^2, kR)) / pmax(N - 1, 1) # within-run spread + between-run spread
    i = match(row.names(nOk), row.names(N)) # NA for cells no rate-carrying run reached
    M = M[i, , drop = FALSE]; N = N[i, , drop = FALSE]; V = V[i, , drop = FALSE]
    M[is.na(N) | N == 0] = NA; V[is.na(N) | N == 0] = NA; N[is.na(N)] = 0
    list(m = M, sd = sqrt(pmax(V, 0)), n = N)
  }
  pFx = c(jumpRate = "jump", copyRate = "copy", recom = "recom") # rate parameter -> its rec.rate columns
  pFx = pFx[intersect(names(pFx), pAr)]
  axRate = function(nm){
    x = pFx[[nm]]; v = sort(unique(runs[[nm]])); lg = axLg(v); lo = axLo(v)
    n = if(x == "recom"){(!is.na(rAw[[paste0(x, "Mean")]])) * nHost}else{rAw$nTpn} # individuals behind each run's mean
    r = if(!lg){pool(rAw[[paste0(x, "Mean")]], rAw[[paste0(x, "SD")]], n)}else{
      nP = rAw[[paste0(x, "Pos")]]; lM = rAw[[paste0(x, "LogMean")]]; lS = rAw[[paste0(x, "LogSD")]]
      lM[is.na(lM)] = 0; lS[is.na(lS)] = 0; nP[is.na(nP)] = 0
      nZ = pmax(n - nP, 0)                                   # individuals at rate 0, placed on the axis's zero mark
      M = (nP * lM + nZ * lo) / n
      V = (pmax(nP - 1, 0) * lS^2 + nP * (lM - M)^2 + nZ * (lo - M)^2) / pmax(n - 1, 1)
      pool(M, sqrt(pmax(V, 0)), n)
    }
    c(r, list(log = lg, lo = lo))
  }
  rAte = lapply(setNames(names(pFx), names(pFx)), axRate)
  rm(kR, pool, pFx, axRate)
}
rm(u, key, tOt, fRe, rAw)

long = do.call(rbind, lapply(gens, function(g){
  data.frame(cells, generation = g, totalTransposons = mTot[, g + 1], transposonFreeHosts = mFre[, g + 1],
             finishedRuns = nRun, hostEliminatedRuns = nRun - nOk[, g + 1])
}))
write.csv(long[, names(long) != "group"], paste0(oUt, "_cells.csv"), row.names = FALSE)

if(opt$resume){ # COORD: written after _cells.csv, so a checkpoint always has its csv beside it
  saveRDS(list(key = ckKey(), d = mget(ckVar, envir = globalenv())), ckFile)
  cat(date(), ": checkpoint saved:", ckFile, "\n")
}
} ##### ----- end of the part the checkpoint replaces -----

## Axis positions: log10 of the value, with 0 one step below the smallest positive value (axLo(), above)
axPos = function(v){lo = axLo(v); ifelse(v > 0, log10(v), lo)}
axLab = function(v){ifelse(v == 0, "0", formatC(v, format = "e", digits = 0))}
xV = sort(unique(runs$jumpRate)); yV = sort(unique(runs$copyRate)); rV = sort(unique(runs$recom))
grp = sort(unique(runs$group))
zT = function(v){if(opt$logTotal) log10(v + 1) else v}
zLab = if(opt$logTotal) "log10(total transposons + 1)" else "total transposons"
tRng = range(zT(long$totalTransposons), na.rm = TRUE)
cLev = pretty(tRng, n = 10)      # contour levels on the total (flip = FALSE)
fLev = seq(0, 1, .1)             # contour levels on the transposon-free share (flip = TRUE)
fLab = "share of transposon-free hosts"

## Realised-rate trace: ONE point per scenario (parameter combination), its own replicates averaged and nothing else.
## Scenarios are never averaged together: each keeps its own trace, next to the grid point it was run at.
cellRate = function(nm, k, t){
  r = rAte[[nm]]
  if(is.null(r)){return(NULL)}
  m = r$m[k, t]; s = r$sd[k, t]; n = r$n[k, t]
  if(is.na(m) || is.na(n) || n <= 0){return(NULL)}
  c(mean = m, ci = 1.96 * ifelse(is.na(s), 0, s) / sqrt(n))
}
## An axis position (what cellRate() returns) onto a lattice axis of grid indices, interpolated between its ticks and
## carried on past them at the end segment's slope: a realised rate often sits outside the grid it was run on (a
## Charlesworth jump rate divided by copy number, say), and clamping it to the last tick would hide the drift
toIdx = function(pos, vals){
  a = axPos(vals); b = seq_along(vals); n = length(b)
  if(n < 2){return(rep(1, length(pos)))}
  y = approx(a, b, pos, rule = 1)$y
  i = !is.na(pos) & pos < a[1];  y[i] = b[1] + (pos[i] - a[1]) * (b[2] - b[1]) / (a[2] - a[1])
  i = !is.na(pos) & pos > a[n];  y[i] = b[n] + (pos[i] - a[n]) * (b[n] - b[n - 1]) / (a[n] - a[n - 1])
  y
}
pInk = "#ff00ffff"; pHalo = "#ff00ff4d" # the trace, and its 95% region at alpha 0.3

##### 5 Static version (lattice): jump x copy rate by recombination rate, last generation, one page per parameter group #####
cat(date(), ": lattice pdf\n")
d = long[long$generation == G - 1,]
d$xi = match(d$jumpRate, xV); d$yi = match(d$copyRate, yV); d$zt = zT(d$totalTransposons)
d$panel = factor(paste("recombination rate", axLab(d$recom)), levels = paste("recombination rate", axLab(rV)))
## flip= swaps the two maps: the colour scale carries one of them, the contour lines the other
hVar = if(opt$flip) "zt" else "transposonFreeHosts"
cVar = if(opt$flip) "transposonFreeHosts" else "zt"
hAt = if(opt$flip) pretty(tRng, n = 24) else seq(0, 1, .05)
cAt = if(opt$flip) fLev else cLev
mLab = if(opt$flip) paste0("colour = ", zLab, "; lines = ", fLab) else paste0("colour = ", fLab, "; lines = ", zLab)
## Pink trace: the realised jump and copy rates of generations 0 .. G-1, one trace per panel (packet = recombination rate)
latTrace = function(cs){ # one trace per scenario in the panel, each over the generations
  if(length(cs) == 0 || length(xV) < 2 || length(yV) < 2){return(NULL)}
  th = seq(0, 2 * pi, length.out = 49)
  o = lapply(cs, function(k){
    p = lapply(seq_along(gens), function(t){
      a = cellRate("jumpRate", k, t); b = cellRate("copyRate", k, t)
      if(is.null(a) || is.null(b)){return(NULL)}
      list(x = toIdx(a[1], xV), y = toIdx(b[1], yV),
           hx = toIdx(a[1] + a[2] * cos(th), xV), hy = toIdx(b[1] + b[2] * sin(th), yV))
    })
    p = p[!sapply(p, is.null)]
    if(length(p) == 0){NULL}else{p}
  })
  o = o[!sapply(o, is.null)]
  if(length(o) == 0){NULL}else{o}
}
pdf(paste0(oUt, ".pdf"), width = 11, height = 8.5)
for(g in intersect(grp, d$group[!is.na(d$transposonFreeHosts)])){ # groups without a finished run have nothing to draw
  dg = d[d$group == g,]
  trc = if(is.null(rAte)){NULL}else{lapply(rV, function(r){latTrace(which(cells$group == g & cells$recom == r))})}
  ## room for traces that run outside the grid, so a drift past the last tick is still drawn
  xR = c(.5, length(xV) + .5); yR = c(.5, length(yV) + .5)
  pTs = if(is.null(trc)){list()}else{unlist(unlist(trc, recursive = FALSE), recursive = FALSE)}
  if(length(pTs) > 0){
    xR = range(xR, sapply(pTs, function(q){range(q$hx, q$x, na.rm = TRUE)}), na.rm = TRUE)
    yR = range(yR, sapply(pTs, function(q){range(q$hy, q$y, na.rm = TRUE)}), na.rm = TRUE)
  }
  print(levelplot(as.formula(paste(hVar, "~ xi * yi | panel")), data = dg, at = hAt, col.regions = hcl.colors(length(hAt) - 1, "viridis", alpha = .5),
    xlab = "Transposon jump rate", ylab = "Transposon copy rate", as.table = TRUE, xlim = xR, ylim = yR,
    main = list(paste0(g, "\ngeneration ", G - 1, ": ", mLab,
                       if(!is.null(rAte)) "\npink: realised jump and copy rate, one trace per scenario over its own replicates;\ngeneration 0 to the last, averaged on each axis's scale, with its 95% confidence region" else ""), cex = .9),
    scales = list(x = list(at = seq_along(xV), labels = axLab(xV), rot = 45), y = list(at = seq_along(yV), labels = axLab(yV))),
    panel = function(x, y, z, subscripts, ...){
      panel.levelplot(x, y, z, subscripts = subscripts, ...)
      cv = dg[[cVar]]
      ok = subscripts[!is.na(cv[subscripts])]
      if(length(unique(cv[ok])) > 1){panel.contourplot(x, y, cv, subscripts = ok, at = cAt, contour = TRUE, region = FALSE, labels = TRUE, col = "black")}
      tr = if(is.null(trc) || length(subscripts) == 0){NULL}else{trc[[match(dg$recom[subscripts[1]], rV)]]} # the panel's own recombination rate: lattice drops empty panels, so packet numbers need not line up
      if(!is.null(tr)){for(cl in tr){ # one scenario at a time: its halos, then its points joined over the generations
        for(q in cl){panel.polygon(q$hx, q$hy, col = pHalo, border = NA)}
        panel.xyplot(sapply(cl, `[[`, "x"), sapply(cl, `[[`, "y"), type = "b", col = pInk, pch = 16, cex = .5, lwd = 1)
      }}
    }))
};rm(list = intersect(ls(), c("g", "dg", "trc", "pTs", "xR", "yR"))) # nothing to remove when no group had a finished run
invisible(dev.off()); rm(d)

##### 6 Interactive version (plotly), saved as one standalone HTML file #####
## The page picks any parameters for the x, y and optional z axes; every other parameter is held at the value
## chosen on its slider (numeric) or drop-down list (categorical). 2D: heatmap + contour lines; 3D: markers + isosurfaces.
cat(date(), ": interactive html\n")
pInfo = lapply(pAr, function(p){
  v = sort(unique(runs[[p]]))
  num = is.numeric(v)
  lg = axLg(v) # spans orders of magnitude: log axis
  list(name = p, label = unname(pLab[p]), type = if(num) "num" else "cat", log = lg,
       values = I(if(lg) axLab(v) else as.character(v)),
       pos = I(if(lg) axPos(v) else if(num) v else seq_along(v) - 1), raw = v,
       lo = if(lg) axLo(v) else 0) # where a rate of 0 sits on a log axis (as axPos())
})
names(pInfo) = pAr
cI = lapply(pInfo, function(p){I(match(cells[[p$name]], p$raw) - 1)}) # each cell's value index per parameter
dEf = lapply(pInfo, function(p){ # starting value of each slider / list: the value with most finished runs
  w = tapply(nRun, factor(cI[[p$name]], levels = seq_along(p$raw) - 1), sum); w[is.na(w)] = 0
  as.integer(which.max(w) - 1)
})
pInfo = unname(lapply(pInfo, function(p){p$raw = NULL; p}))
dAt = list(params = pInfo, ci = cI, n = I(unname(nRun)), gens = I(gens),
           free = lapply(gens, function(g){I(unname(signif(mFre[, g + 1], 4)))}),
           tot = lapply(gens, function(g){I(unname(signif(mTot[, g + 1], 5)))}),
           nh = lapply(gens, function(g){I(unname(nRun - nOk[, g + 1]))}),
           def = list(x = "jumpRate", y = "copyRate", z = "none", fixed = dEf),
           logTotal = opt$logTotal, zLab = zLab, fLab = fLab, cLev = list(start = min(cLev), end = max(cLev), size = diff(cLev)[1]),
           fLev = list(start = 0, end = 1, size = .1), flip = opt$flip,
           tMax = max(zT(long$totalTransposons), na.rm = TRUE),
           ## realised rates per cell and generation, already on each axis's own scale: the page pools the cells on
           ## view into the pink trace and plots the result where it stands, with no further transform
           rate = if(is.null(rAte)){NULL}else{lapply(rAte, function(r){
             list(log = r$log, lo = r$lo,
                  m = lapply(seq_along(gens), function(t){I(unname(signif(r$m[, t], 6)))}),
                  sd = lapply(seq_along(gens), function(t){I(unname(signif(r$sd[, t], 6)))}),
                  n = lapply(seq_along(gens), function(t){I(unname(r$n[, t]))}))})})

## Trace and layout templates from plotly; the page fills in the data for the chosen axes
cAx = list(colorscale = "Viridis", cmin = 0, cmax = 1, colorbar = list(title = list(text = "Transposon-free<br>hosts"), tickformat = ".0%"))
i0 = grDevices::col2rgb(viridisLite::viridis(11)) # 2D heatmap: Viridis at alpha 0.5 so contour lines and labels read through; the colour bar shows the same alpha
c2D = lapply(0:10, function(k){list(k / 10, sprintf("rgba(%d,%d,%d,0.5)", i0[1, k + 1], i0[2, k + 1], i0[3, k + 1]))}); rm(i0)
t2 = plotly_build(plot_ly() %>%
  add_heatmap(x = 0:1, y = 0:1, z = matrix(0, 2, 2), coloraxis = "coloraxis", xgap = 1, ygap = 1, hovertemplate = "%{text}<extra></extra>") %>%
  add_contour(x = 0:1, y = 0:1, z = matrix(0, 2, 2), showscale = FALSE, hoverinfo = "skip", autocontour = FALSE, # fixed levels (cLev) in every view
              colorscale = list(c(0, "black"), c(1, "black")), line = list(width = 1.5),
              contours = list(coloring = "lines", showlabels = FALSE, # values are drawn by contourLabels() on the page, one per line piece start = min(cLev), end = max(cLev), size = diff(cLev)[1],
                              labelfont = list(size = 13, color = "black"))) %>%
  layout(coloraxis = modifyList(cAx, list(colorscale = c2D)), xaxis = list(title = list(text = "x"), zeroline = FALSE), yaxis = list(title = list(text = "y"), zeroline = FALSE),
         margin = list(t = 70, r = 20), showlegend = FALSE, title = list(text = "", font = list(size = 13), x = 0, xanchor = "left")))$x
t3 = plotly_build(plot_ly() %>%
  add_trace(type = "scatter3d", mode = "markers", x = 0, y = 0, z = 0, hovertemplate = "%{text}<extra></extra>",
            marker = list(coloraxis = "coloraxis", size = 6, opacity = 1, line = list(width = .5, color = "#333333"))) %>%
  add_trace(type = "isosurface", x = c(0, 1), y = c(0, 1), z = c(0, 1), value = c(0, 1), hoverinfo = "skip", showscale = FALSE,
            opacity = .2, colorscale = list(c(0, "#555555"), c(1, "#555555")), surface = list(count = 4),
            caps = list(x = list(show = FALSE), y = list(show = FALSE), z = list(show = FALSE))) %>%
  layout(coloraxis = cAx, scene = list(aspectmode = "cube", camera = list(eye = list(x = 1.6, y = -1.6, z = 0.9))), margin = list(t = 70, r = 20, l = 0, b = 0), showlegend = FALSE,
         title = list(text = "", font = list(size = 13), x = 0, xanchor = "left")))$x
## Colour-axis settings for either map, so the page's "flip" switch can move the colour bar from one to the other
jInk = "rgba(255,0,255,1)"; jHalo = "rgba(255,0,255,0.3)" # #ff00ffff and the same pink at alpha 0.3, as plotly reads them
tPl = list(heat = t2$data[[1]], cont = t2$data[[2]], lay2 = t2$layout, mark = t3$data[[1]], iso = t3$data[[2]], lay3 = t3$layout,
           caxF = list(cmin = 0, cmax = 1, colorbar = list(title = list(text = "Transposon-free<br>hosts"), tickformat = ".0%")),
           caxT = list(cmin = tRng[1], cmax = tRng[2], colorbar = list(title = list(text = sub(" ", "<br>", zLab)), tickformat = "")),
           c2D = c2D, cVir = "Viridis",
           ## the realised-rate trace: points joined point-to-point, each inside its 95% confidence region
           rPt2 = list(type = "scatter", mode = "lines+markers", line = list(color = jInk, width = 1.5),
                       marker = list(color = jInk, size = 7, line = list(width = .5, color = "#7a007a")),
                       hovertemplate = "%{text}<extra></extra>", showlegend = FALSE),
           rHalo2 = list(type = "scatter", mode = "lines", fill = "toself", fillcolor = jHalo,
                         line = list(color = "rgba(0,0,0,0)", width = 0), hoverinfo = "skip", showlegend = FALSE),
           rPt3 = list(type = "scatter3d", mode = "lines+markers", line = list(color = jInk, width = 4),
                       marker = list(color = jInk, size = 4, line = list(width = .5, color = "#7a007a")),
                       hovertemplate = "%{text}<extra></extra>", showlegend = FALSE),
           rHalo3 = list(type = "mesh3d", color = jInk, opacity = .3, flatshading = TRUE, hoverinfo = "skip", showlegend = FALSE),
           config = list(displaylogo = FALSE, responsive = TRUE, toImageButtonOptions = list(format = "png", filename = basename(oUt), scale = 2)))
rm(t2, t3)
toJ = function(x){jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = NA, force = TRUE)}

nSk = table(sub("^skipped: ", "", runs$kind[runs$status == "skipped"]))
sUm = paste0(length(use), " of ", nrow(runs), " runs used",
             if(length(nSk)) paste0(" (skipped: ", paste(names(nSk), nSk, sep = " ", collapse = "; "), ")") else "",
             ". Host-eliminated runs: ", sum(grepl("^host", runs$status)), ". Transposon-eliminated runs: ", sum(grepl("^transposons", runs$status)), ".")
js = readLines(system.file("htmlwidgets/lib/plotlyjs/plotly-latest.min.js", package = "plotly"), warn = FALSE)
esc = function(s){gsub("</", "<\\/", s, fixed = TRUE)} # keep "</script>" inside data from closing the script tag
hTml = c('<!doctype html>', '<html lang="en"><head><meta charset="utf-8">',
'<meta name="viewport" content="width=device-width, initial-scale=1">',
'<title>Transposon contour maps</title>',
paste0('<script src="data:application/javascript;base64,', jsonlite::base64_enc(paste(js, collapse = "\n")), '"></script>'),
'<style>
 body{font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;margin:16px;color:#1f2328;background:#fff}
 h1{font-size:20px;margin:0 0 4px} h2{font-size:14px;margin:14px 0 6px} p{margin:4px 0;font-size:14px;color:#57606a}
 .ctl{display:flex;flex-wrap:wrap;gap:12px 20px;align-items:center;margin:12px 0;font-size:14px}
 .ctl label{display:flex;gap:6px;align-items:center} .ctl b{min-width:2.5em}
 #gen{width:min(320px,60vw)} select{font-size:14px;max-width:min(320px,90vw)}
 #fixed{display:grid;grid-template-columns:repeat(auto-fill,minmax(250px,1fr));gap:8px 16px;font-size:13px}
 .par{display:flex;flex-direction:column;gap:2px;padding:6px 8px;border:1px solid #d0d7de;border-radius:6px}
 .par .nm{display:flex;justify-content:space-between;gap:8px} .par .vl{font-weight:600}
 .par.axis{background:#f6f8fa;color:#8c959f} .par input[type=range]{width:100%}
 #plot{width:100%;min-height:560px}
</style></head><body>',
'<h1>Transposon outcomes across simulation parameters</h1>',
paste0('<p>2D (z = none): colour = ', fLab, '; lines = ', zLab, '. ',
       '3D: marker colour = ', fLab, '; marker size and grey surfaces = ', zLab, '. ',
       '"flip" swaps the two. All values are means over finished replicates; hover for details.</p>'),
paste0('<p>Pink (#ff00ffff): the jump, copy and gene recombination rate actually in force, one trace per scenario on ',
       'view and nothing averaged across scenarios: each is the mean over the replicates of that scenario, ',
       'one point per generation up to the one on the slider and joined point to point, each inside its 95% confidence ',
       'region at alpha 0.3. Every mean is taken on the scale of the axis it is drawn against, so on a log axis it is a ',
       'geometric mean and its region is symmetric as you see it; hover for the rate itself. It is drawn only while ',
       'every axis holds one of those three rates.</p>'),
paste0('<p>', sUm, ' Made ', format(Sys.time(), "%Y-%m-%d %H:%M"), '.</p>'),
'<div class="ctl">
 <label>x <select id="ax-x"></select></label>
 <label>y <select id="ax-y"></select></label>
 <label>z <select id="ax-z"></select></label>
 <label><input type="checkbox" id="flip"> flip</label>
 <label id="rateWrap"><input type="checkbox" id="rate" checked> rate trace<span id="rateNote" style="color:#57606a"></span></label>
 <label id="isoWrap"><input type="checkbox" id="iso" checked> surfaces<span id="isoNote" style="color:#57606a"></span></label>
 <label>Generation <input type="range" id="gen" min="0" step="1"> <b id="genLab"></b></label>
</div>',
'<div id="plot"></div>',
'<h2>Fixed parameters (all parameters not on an axis)</h2><div id="fixed"></div>',
'<script>',
esc(paste0('const DAT = ', toJ(dAt), ';')),
esc(paste0('const TPL = ', toJ(tPl), ';')),
'const el = document.getElementById("plot"), P = DAT.params, byName = {};
P.forEach(p => { p.values = [].concat(p.values); p.pos = [].concat(p.pos); byName[p.name] = p; });
for (const k in DAT.ci) DAT.ci[k] = [].concat(DAT.ci[k]);
DAT.n = [].concat(DAT.n); DAT.gens = [].concat(DAT.gens);
["free", "tot", "nh"].forEach(k => { DAT[k] = DAT[k].map(a => [].concat(a)); });
if (DAT.rate) for (const k in DAT.rate) ["m", "sd", "n"].forEach(w => { DAT.rate[k][w] = DAT.rate[k][w].map(a => [].concat(a)); });
const C = DAT.n.length, AX = ["x", "y", "z"];
const st = {x: DAT.def.x, y: DAT.def.y, z: DAT.def.z, fixed: Object.assign({}, DAT.def.fixed), t: DAT.gens.length - 1,
            iso: true, flip: !!DAT.flip, rate: true};
const fmt = new Intl.NumberFormat("en", {maximumFractionDigits: 0});
const fmtE = v => (v === 0 ? "0" : v.toExponential(2));
const lt = v => v === null ? null : (DAT.logTotal ? Math.log10(v + 1) : v);
// Contour values: one label per connected piece of each contour line. Crossings are found on the edges between
// neighbouring cells with values (as plotly draws the lines, between cell centres); crossings sharing a grid square
// belong to the same piece; each piece is labelled at the crossing nearest its centroid.
function contourLabels(xs, ys, Z, LV) {
  const nx = xs.length, ny = ys.length, ok = v => v !== null && v !== undefined && !isNaN(v), ann = [];
  const lv = []; for (let v = LV.start; v <= LV.end + 1e-9; v += LV.size) lv.push(+v.toFixed(10));
  lv.forEach(L => {
    const pts = {}, par = {}, find = k => par[k] === k ? k : (par[k] = find(par[k]));
    const cut = (a, b) => ok(a) && ok(b) && ((a < L) !== (b < L)), f = (a, b) => (L - a) / (b - a);
    for (let i = 0; i < ny; i++) for (let j = 0; j < nx; j++) {
      if (j + 1 < nx && cut(Z[i][j], Z[i][j + 1])) pts["h" + i + "," + j] = {x: xs[j] + f(Z[i][j], Z[i][j + 1]) * (xs[j + 1] - xs[j]), y: ys[i]};
      if (i + 1 < ny && cut(Z[i][j], Z[i + 1][j])) pts["v" + i + "," + j] = {x: xs[j], y: ys[i] + f(Z[i][j], Z[i + 1][j]) * (ys[i + 1] - ys[i])};
    }
    Object.keys(pts).forEach(k => { par[k] = k; });
    for (let i = 0; i + 1 < ny; i++) for (let j = 0; j + 1 < nx; j++) { // a square with four values joins its crossings
      if (![Z[i][j], Z[i][j + 1], Z[i + 1][j], Z[i + 1][j + 1]].every(ok)) continue;
      const e = ["h" + i + "," + j, "h" + (i + 1) + "," + j, "v" + i + "," + j, "v" + i + "," + (j + 1)].filter(k => k in pts);
      e.slice(1).forEach(k => { par[find(k)] = find(e[0]); });
    }
    const grp = {}; Object.keys(pts).forEach(k => { (grp[find(k)] = grp[find(k)] || []).push(pts[k]); });
    Object.values(grp).forEach(g => {
      if (g.length < 2) return; // a lone crossing draws no line
      const cx = g.reduce((s, p) => s + p.x, 0) / g.length, cy = g.reduce((s, p) => s + p.y, 0) / g.length;
      const p = g.reduce((b, q) => ((q.x - cx) ** 2 + (q.y - cy) ** 2 < (b.x - cx) ** 2 + (b.y - cy) ** 2 ? q : b));
      ann.push({x: p.x, y: p.y, text: String(+L.toPrecision(3)), showarrow: false, font: {size: 12, color: "black"},
                bgcolor: "rgba(255,255,255,0.8)", borderpad: 1});
    });
  });
  return ann;
}
const clone = o => JSON.parse(JSON.stringify(o));
const onAxes = () => AX.map(a => st[a]).filter(v => v !== "none");

// axis selectors
const sel = {};
AX.forEach(a => {
  const s = sel[a] = document.getElementById("ax-" + a);
  if (a === "z") s.add(new Option("none (2D)", "none"));
  P.forEach(p => s.add(new Option(p.label, p.name)));
  s.value = st[a];
  s.addEventListener("change", () => setAxis(a, s.value));
});
function setAxis(a, v) {
  const old = st[a];
  AX.forEach(o => { // a parameter can sit on one axis only: the other axis takes the old value
    if (o === a || v === "none" || st[o] !== v) return;
    if (old !== "none") st[o] = old;
    else if (o === "z") st[o] = "none";
    else { // a free parameter, preferring one that varies in the batch
      const free = P.filter(p => p.name !== v && !AX.some(b => b !== o && st[b] === p.name));
      st[o] = (free.find(p => p.values.length > 1) || free[0]).name;
    }
  });
  st[a] = v;
  AX.forEach(o => { sel[o].value = st[o]; });
  syncFixed(); draw();
}

// one control per parameter: slider for numeric, drop-down list for categorical
const box = document.getElementById("fixed"), ctl = {};
P.forEach(p => {
  const d = document.createElement("div"); d.className = "par";
  const head = document.createElement("div"); head.className = "nm";
  const nm = document.createElement("span"); nm.textContent = p.label;
  const vl = document.createElement("span"); vl.className = "vl";
  head.append(nm, vl); d.append(head);
  let inp;
  if (p.type === "num") {
    inp = document.createElement("input"); inp.type = "range"; inp.min = 0; inp.max = p.values.length - 1; inp.step = 1;
    inp.addEventListener("input", () => { st.fixed[p.name] = +inp.value; vl.textContent = p.values[+inp.value]; draw(); });
  } else {
    inp = document.createElement("select");
    p.values.forEach((v, i) => inp.add(new Option(v, i)));
    inp.addEventListener("change", () => { st.fixed[p.name] = +inp.value; draw(); });
  }
  inp.value = st.fixed[p.name];
  d.append(inp); box.append(d);
  ctl[p.name] = {d, inp, vl};
});
function syncFixed() {
  P.forEach(p => {
    const c = ctl[p.name], a = AX.find(o => st[o] === p.name);
    c.inp.disabled = !!a || p.values.length < 2;
    c.d.classList.toggle("axis", !!a);
    c.vl.textContent = a ? "on " + a + " axis" : p.values[st.fixed[p.name]] + (p.values.length < 2 ? " (only value)" : "");
  });
  document.getElementById("isoWrap").style.display = st.z === "none" ? "none" : "";
}

// generation slider and surface switch
const gR = document.getElementById("gen"), gL = document.getElementById("genLab");
gR.max = DAT.gens.length - 1; gR.value = st.t;
gR.addEventListener("input", () => { st.t = +gR.value; draw(); });
document.getElementById("iso").addEventListener("change", e => { st.iso = e.target.checked; draw(); });
const flipBox = document.getElementById("flip"); flipBox.checked = st.flip;
flipBox.addEventListener("change", e => { st.flip = e.target.checked; draw(); });
document.getElementById("rate").addEventListener("change", e => { st.rate = e.target.checked; draw(); });
if (!DAT.rate) { document.getElementById("rate").disabled = true; }

// cells: parameter combinations in the batch that match every fixed value
function matching() {
  const ax = onAxes(), fx = P.filter(p => !ax.includes(p.name)), out = [];
  for (let c = 0; c < C; c++) if (fx.every(p => DAT.ci[p.name][c] === st.fixed[p.name])) out.push(c);
  return out;
}
function axisText(idx) { return onAxes().map((a, k) => byName[a].label + ": " + byName[a].values[idx[k]]).join("<br>"); }
function cellText(c) {
  const t = st.t, f = DAT.free[t][c], s = axisText(onAxes().map(a => DAT.ci[a][c])) + "<br>";
  if (f === null) return s + "no value: " + DAT.n[c] + " finished run(s), all host-eliminated";
  return s + "transposon-free hosts: " + (100 * f).toFixed(1) + "%<br>total transposons: " + fmt.format(DAT.tot[st.t][c]) +
    "<br>finished runs: " + DAT.n[c] + (DAT.nh[t][c] > 0 ? " (" + DAT.nh[t][c] + " host-eliminated, left out)" : "");
}
function title() {
  const fx = P.filter(p => !onAxes().includes(p.name) && p.values.length > 1).map(p => p.label + " = " + p.values[st.fixed[p.name]]);
  const rows = []; for (let i = 0; i < fx.length; i += 3) rows.push(fx.slice(i, i + 3).join(" \\u00b7 "));
  const other = st.z === "none" ? "lines" : "size &amp; surfaces";
  const map = st.flip ? "colour = " + DAT.zLab + "; " + other + " = " + DAT.fLab
                      : "colour = " + DAT.fLab + "; " + other + " = " + DAT.zLab;
  return "<b>Generation " + DAT.gens[st.t] + "</b> \\u00b7 " + map + (rows.length ? "<br>" + rows.join("<br>") : "");
}
function axisDef(p) { return {title: {text: p.label}, tickvals: p.pos, ticktext: p.values, zeroline: false}; }

// Realised-rate trace. ONE point per scenario (parameter combination), holding only its own replicates\' average:
// the mean already pools that cell\'s replicates over the individuals behind them (transposons for the jump and copy
// rate, hosts for the gene recombination rate), so the 95% half-width is 1.96 * sd / sqrt(n) of that cell alone.
// Scenarios are never averaged together: each keeps its own trace, beside the grid point it was run at.
function cellRate(nm, t, c) {
  const R = DAT.rate && DAT.rate[nm]; if (!R) return null;
  const m = R.m[t][c], n = R.n[t][c];
  if (m === null || m === undefined || isNaN(m) || !(n > 0)) return null;
  const s = (R.sd[t][c] === null || R.sd[t][c] === undefined || isNaN(R.sd[t][c])) ? 0 : R.sd[t][c];
  return {m: m, ci: 1.96 * s / Math.sqrt(n)};
}
// The pooled values are already on the axis\'s scale, so they are plotted where they stand and the confidence region
// is a plain ellipse / ellipsoid around them. Only the readout converts back: on a log axis the mean is a geometric
// mean, so 10^m is the rate it stands for and 10^(m -/+ ci) its interval, which is not symmetric in rate units.
const rTxt = (R, q) => R.log
  ? fmtE(Math.pow(10, q.m)) + " (95% CI " + fmtE(Math.pow(10, q.m - q.ci)) + " to " + fmtE(Math.pow(10, q.m + q.ci)) + ")"
  : fmtE(q.m) + " \\u00b1 " + fmtE(q.ci) + " (95% CI)";
let rateNote = "";
function rateTraces(is3d, X, Y, Z) {
  rateNote = "";
  if (!DAT.rate) { rateNote = " (these runs do not record the rates)"; return []; }
  if (!st.rate) return [];
  const ax = is3d ? [X, Y, Z] : [X, Y];
  if (!ax.every(p => p && DAT.rate[p.name])) { rateNote = " (only for jump, copy and gene recombination rate axes)"; return []; }
  const sEr = []; // one series of generations per scenario on view
  matching().forEach(c => {
    const pt = [];
    for (let t = 0; t <= st.t; t++) {
      const v = ax.map(p => cellRate(p.name, t, c));
      if (!v.some(q => q === null)) pt.push({g: DAT.gens[t], c: c, v: v});
    }
    if (pt.length) sEr.push(pt);
  });
  if (!sEr.length) { rateNote = " (no rate recorded for what is on view)"; return []; }
  // every scenario in one trace, the series kept apart by nulls, so the line never jumps between scenarios
  const px = [], py = [], pz = [], tx = [];
  sEr.forEach(pt => {
    pt.forEach(p => {
      px.push(p.v[0].m); py.push(p.v[1].m); if (is3d) pz.push(p.v[2].m);
      tx.push("<b>Generation " + p.g + "</b><br>" + axisText(onAxes().map(a => DAT.ci[a][p.c])) + "<br>" +
              ax.map((q, k) => "mean " + q.label.toLowerCase() + ": " + rTxt(DAT.rate[q.name], p.v[k])).join("<br>"));
    });
    px.push(null); py.push(null); if (is3d) pz.push(null); tx.push("");
  });
  const T = Object.assign(clone(is3d ? TPL.rPt3 : TPL.rPt2), {x: px, y: py, text: tx});
  if (is3d) T.z = pz;
  let H;
  if (is3d) { // one mesh of ellipsoids, each spanning its own point\'s confidence half-width on all three axes
    const NU = 12, NV = 8, vx = [], vy = [], vz = [], ii = [], jj = [], kk = [];
    sEr.forEach(pt => pt.forEach(p => {
      const b0 = vx.length;
      for (let a = 0; a <= NV; a++) for (let b = 0; b < NU; b++) {
        const ph = Math.PI * a / NV, th = 2 * Math.PI * b / NU;
        vx.push(p.v[0].m + p.v[0].ci * Math.sin(ph) * Math.cos(th));
        vy.push(p.v[1].m + p.v[1].ci * Math.sin(ph) * Math.sin(th));
        vz.push(p.v[2].m + p.v[2].ci * Math.cos(ph));
      }
      for (let a = 0; a < NV; a++) for (let b = 0; b < NU; b++) {
        const q = b0 + a * NU + b, q2 = b0 + a * NU + (b + 1) % NU;
        ii.push(q, q); jj.push(q2, q2 + NU); kk.push(q2 + NU, q + NU);
      }
    }));
    H = Object.assign(clone(TPL.rHalo3), {x: vx, y: vy, z: vz, i: ii, j: jj, k: kk});
  } else { // one filled trace holding every point\'s confidence ellipse, the pieces kept apart by nulls
    const hx = [], hy = [];
    sEr.forEach(pt => pt.forEach(p => {
      for (let i = 0; i <= 32; i++) { const a = 2 * Math.PI * i / 32;
        hx.push(p.v[0].m + p.v[0].ci * Math.cos(a));
        hy.push(p.v[1].m + p.v[1].ci * Math.sin(a)); }
      hx.push(null); hy.push(null);
    }));
    H = Object.assign(clone(TPL.rHalo2), {x: hx, y: hy});
  }
  return [H, T]; // halo first, so the points sit on top of it
}

function fillGaps(v, nx, ny, nz) { // fill NaN grid points (index (i*ny + j)*nz + k) with the mean of their filled neighbours
  let miss = v.filter(w => isNaN(w)).length; const n0 = miss;
  for (let it = 0; miss > 0 && it < nx + ny + nz; it++) {
    const old = v.slice();
    for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) for (let k = 0; k < nz; k++) {
      const q = (i * ny + j) * nz + k; if (!isNaN(old[q])) continue;
      let s = 0, m = 0;
      [[i - 1, j, k], [i + 1, j, k], [i, j - 1, k], [i, j + 1, k], [i, j, k - 1], [i, j, k + 1]].forEach(([a, b, c]) => {
        if (a < 0 || b < 0 || c < 0 || a >= nx || b >= ny || c >= nz) return;
        const w = old[(a * ny + b) * nz + c]; if (!isNaN(w)) { s += w; m++; } });
      if (m) v[q] = s / m;
    }
    miss = v.filter(w => isNaN(w)).length;
  }
  return n0;
}
let isoNote = "";
function draw() {
  gL.textContent = DAT.gens[st.t];
  const X = byName[st.x], Y = byName[st.y], cs = matching();
  let data, lay;
  isoNote = "";
  if (st.z === "none") {
    const nx = X.pos.length, ny = Y.pos.length, blank = () => Y.pos.map(() => X.pos.map(() => null));
    const F = blank(), T = blank(), H = Y.pos.map((_, i) => X.pos.map((_, j) => axisText([j, i]) + "<br>no finished runs yet"));
    cs.forEach(c => { const i = DAT.ci[Y.name][c], j = DAT.ci[X.name][c]; F[i][j] = DAT.free[st.t][c]; T[i][j] = lt(DAT.tot[st.t][c]); H[i][j] = cellText(c); });
    const HT = st.flip ? T : F, CT = st.flip ? F : T, LV = st.flip ? DAT.fLev : DAT.cLev; // flip: the total takes the colour scale, the free share the lines
    data = [Object.assign(clone(TPL.heat), {x: X.pos, y: Y.pos, z: HT, text: H})];
    if (nx > 1 && ny > 1) data.push(Object.assign(clone(TPL.cont), {x: X.pos, y: Y.pos, z: CT, autocontour: false, // levels set here: plotly_build drops start/end/size from the template
      contours: Object.assign(clone(TPL.cont.contours), {start: LV.start, end: LV.end, size: LV.size})}));
    data = data.concat(rateTraces(false, X, Y, null));
    lay = clone(TPL.lay2); lay.xaxis = Object.assign(lay.xaxis || {}, axisDef(X)); lay.yaxis = Object.assign(lay.yaxis || {}, axisDef(Y));
    if (nx > 1 && ny > 1) lay.annotations = (lay.annotations || []).concat(contourLabels(X.pos, Y.pos, CT, LV));
    lay.height = 620;
  } else {
    const Z = byName[st.z], pts = cs.filter(c => DAT.free[st.t][c] !== null);
    const m = clone(TPL.mark);
    Object.assign(m, {x: pts.map(c => X.pos[DAT.ci[X.name][c]]), y: pts.map(c => Y.pos[DAT.ci[Y.name][c]]), z: pts.map(c => Z.pos[DAT.ci[Z.name][c]]),
                      text: pts.map(cellText)});
    // flip: the total takes the marker colour, the free share the marker size and the isosurfaces
    const sz = c => st.flip ? Math.max(0, DAT.free[st.t][c] || 0) : Math.max(0, lt(DAT.tot[st.t][c])) / Math.max(DAT.tMax, 1e-9);
    m.marker.color = pts.map(c => st.flip ? lt(DAT.tot[st.t][c]) : DAT.free[st.t][c]);
    m.marker.size = pts.map(c => 4 + 14 * sz(c));
    data = [m];
    if (st.iso && X.pos.length > 1 && Y.pos.length > 1 && Z.pos.length > 1) { // grey isosurfaces, over the full x-y-z grid
      const v = {}; cs.forEach(c => { v[DAT.ci[X.name][c] + "," + DAT.ci[Y.name][c] + "," + DAT.ci[Z.name][c]] = st.flip ? DAT.free[st.t][c] : lt(DAT.tot[st.t][c]); });
      const iso = clone(TPL.iso), gx = [], gy = [], gz = [], gv = [];
      X.pos.forEach((x, i) => Y.pos.forEach((y, j) => Z.pos.forEach((z, k) => {
        const w = v[i + "," + j + "," + k]; gx.push(x); gy.push(y); gz.push(z); gv.push(w === undefined || w === null ? NaN : w); })));
      const lv = gv.filter(w => !isNaN(w));
      if (lv.length > 1 && Math.min(...lv) < Math.max(...lv)) {
        const nf = fillGaps(gv, X.pos.length, Y.pos.length, Z.pos.length); // plotly draws no surface if any grid point is missing
        Object.assign(iso, {x: gx, y: gy, z: gz, value: gv, isomin: Math.min(...lv), isomax: Math.max(...lv)});
        data.push(iso);
        isoNote = nf ? " (" + nf + " missing combination" + (nf > 1 ? "s" : "") + " filled from neighbours for the surfaces only)" : "";
      }
    }
    data = data.concat(rateTraces(true, X, Y, Z));
    lay = clone(TPL.lay3);
    lay.scene = Object.assign(lay.scene || {}, {xaxis: axisDef(X), yaxis: axisDef(Y), zaxis: axisDef(Z)});
    lay.height = 720;
  }
  lay.coloraxis = Object.assign({colorscale: st.z === "none" ? TPL.c2D : TPL.cVir}, st.flip ? TPL.caxT : TPL.caxF);
  document.getElementById("isoNote").textContent = isoNote;
  document.getElementById("rateNote").textContent = rateNote;
  lay.title = Object.assign(lay.title || {}, {text: title()});
  lay.margin = Object.assign(lay.margin || {}, {t: 40 + 18 * (title().split("<br>").length)});
  Plotly.react(el, data, lay, TPL.config);
}
syncFixed(); draw();',
'</script></body></html>')
writeLines(hTml, paste0(oUt, ".html"))
if(opt$resume && file.exists(ckFile)){unlink(ckFile)} # the maps are written: nothing left to carry on from
cat(date(), ": done:", paste0(oUt, c(".html", ".pdf", "_cells.csv", "_runs.csv"), collapse = ", "), "\n")
