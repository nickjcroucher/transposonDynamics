#!/bin/env Rscript
# author: ph-u (drafted with Claude)
# script: ana_contour.r
# desc: maps of transposon outcomes across a batch of simulations (data/rerun.csv), over every parameter of the
#       transposon and host templates (size, jumpRate, jumpH1, copyRate, copyH1, copyDir, recom, recomH1, cell,
#       essentialGeneMaxFitness, homologousAutoRecom, hAReomH1, transposonEffect, genotoxic, and any other host-table column).
#       Interactive page: choose the x, y and optional z axis parameters; all other parameters are held at the value
#       chosen on their slider (numeric) or drop-down list (categorical).
#       2D: colour = share of hosts with no transposons, contour lines = total transposon count.
#       3D: marker colour = share of transposon-free hosts, marker size and grey isosurfaces = total transposon count.
#       All values are means over finished replicates.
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
#       step=5                  generation step of the slider in the interactive plot
#       logTotal=FALSE          contour lines on the raw (linear) total; TRUE for log10(total + 1)
#       cores=$LSB_DJOB_NUMPROC parallel workers for reading files (1 if unset)
# out: <out>/ana_contour--<date>.html       standalone interactive plot (plotly.js embedded; email/Slack-ready)
#      <out>/ana_contour--<date>.pdf        static lattice version: jump x copy rate by recombination rate,
#                                           last generation, one page per combination of the other varying parameters
#      <out>/ana_contour--<date>_cells.csv  plotted values per parameter combination and generation
#      <out>/ana_contour--<date>_runs.csv   status of every run in the batch, and why skipped runs were skipped
# rules for runs that are still going or ended early:
#   - a run counts only if it finished: its log has a "simulation completed" line and its ana file
#     holds every generation up to that point; unfinished, missing, unreadable or inconsistent runs are skipped
#   - "Host population eliminated: gen N"  -> generations N .. max are NA (left out of the replicate means)
#   - "Transposons eliminated: gen N"      -> generations N .. max have 0 transposons in every host
# arg: 0 (key=value options above are optional)
# date: 20261207, 20261208, 20261211, 20261214 (sums=: run summaries, rules shared with ana_condense.r via ana_read.r)

##### Settings #####
opt = list(data = "../data", rerun = NA, raw = "../raw", sif = "../src/transposondynamics_latest.sif", logs = "../work", sums = NA, out = "../res",
           step = "5", logTotal = "FALSE", cores = Sys.getenv("LSB_DJOB_NUMPROC", "1"))
for(a in commandArgs(TRUE)){
  kv = strsplit(a, "=", fixed = TRUE)[[1]]
  if(length(kv) < 2 || !(kv[1] %in% names(opt))){stop("Unknown argument '", a, "'. Use key=value with keys: ", paste(names(opt), collapse = ", "))}
  opt[[kv[1]]] = paste(kv[-1], collapse = "=")
};rm(a)
if(is.na(opt$rerun)){opt$rerun = file.path(opt$data, "rerun.csv")}
if(identical(opt$sums, "")){opt$sums = NA}
opt$step = max(1, as.integer(opt$step)); opt$cores = max(1, as.integer(opt$cores)); opt$logTotal = as.logical(opt$logTotal)

for(p in c("lattice", "plotly", "jsonlite", "parallel")){
  if(!requireNamespace(p, quietly = TRUE)){stop("R package '", p, "' is missing: install.packages(\"", p, "\")")}
};rm(p)
suppressPackageStartupMessages({library(lattice); library(plotly)})
source("ana_read.r") # rxEnd, endOf(), anaIn(): also used by ana_condense.r for the run summaries (run from src_ind/)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
oUt = file.path(opt$out, paste0("ana_contour--", format(Sys.Date(), "%Y%m%d")))
cat(date(), ": settings", paste(names(opt), unlist(opt), sep = "=", collapse = "; "), "\n")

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
  nG = a$nG; done = a$done; tot = a$tot; fre = a$fre
  end = runs$logEnd[k]; eG = runs$logGen[k]
  if(done == nG){
    st = "completed"
  }else if(!is.na(end) && end %in% c("transposons", "host")){
    if(done != eG){return(list(reason = paste0("log says ", end, " eliminated at gen ", eG, " but the ana file holds ", done, " generations")))}
    st = paste0(end, " eliminated at gen ", eG)
    g1 = (eG + 1):nG # rows of generations eG .. max
    if(end == "transposons"){tot[g1] = 0; fre[g1] = 1}else{tot[g1] = NA; fre[g1] = NA}
  }else if(!is.na(end) && end == "completed"){
    return(list(reason = paste0("log says completed but the ana file holds ", done, " of ", nG, " generations")))
  }else{
    return(list(reason = paste0("unfinished: ", done, " of ", nG, " generations")))
  }
  list(reason = NA, status = st, nG = nG, nHost = a$nHost, tot = tot, fre = fre)
}
aNa = parallel::mclapply(seq_len(nrow(runs)), rdAna, mc.cores = opt$cores, mc.preschedule = !is.null(sHd)) # file reads: one at a time per worker; summaries: in memory, in blocks
bad = sapply(aNa, function(x){inherits(x, "try-error") || is.null(x$reason) && is.null(x$tot)})
if(any(bad)){aNa[bad] = lapply(aNa[bad], function(x){list(reason = paste("worker failed:", as.character(x)))})}
i0 = unlist(lapply(aNa, `[[`, "tableMismatch")); if(length(i0) > 0){tblErr(paste(length(i0), "run(s) used another scenario row"), i0[1])}; rm(i0)
runs$status = sapply(aNa, function(x){if(is.na(x$reason)) x$status else "skipped"})
runs$reason = sapply(aNa, function(x){x$reason})

## Generations: all used runs must share one run length
nG = sapply(aNa, function(x){if(is.null(x$nG)) NA else x$nG})
if(all(is.na(nG))){
  write.csv(runs, paste0(oUt, "_runs.csv"), row.names = FALSE)
  stop("No finished runs yet. Run status written to ", oUt, "_runs.csv")
}
G = as.integer(names(which.max(table(nG))))
k = which(!is.na(nG) & nG != G)
runs$status[k] = "skipped"; runs$reason[k] = paste0("run length ", nG[k] - 1, " generations, not ", G - 1)
use = which(runs$status != "skipped")
write.csv(runs, paste0(oUt, "_runs.csv"), row.names = FALSE)
cat(date(), ": runs used", length(use), "of", nrow(runs), "\n"); runs$kind = ifelse(runs$status == "skipped", paste("skipped:", gsub("[0-9]+", "N", sub(":.*", "", runs$reason))), sub(" at gen.*", "", runs$status))
print(as.data.frame(table(run = runs$kind), responseName = "n"), row.names = FALSE)
tOt = do.call(rbind, lapply(aNa[use], `[[`, "tot")) # runs x generations
fRe = do.call(rbind, lapply(aNa[use], `[[`, "fre"))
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
rm(u, key, tOt, fRe)

gens = unique(c(seq(0, G - 1, by = opt$step), G - 1)) # generations on the slider
long = do.call(rbind, lapply(gens, function(g){
  data.frame(cells, generation = g, totalTransposons = mTot[, g + 1], transposonFreeHosts = mFre[, g + 1],
             finishedRuns = nRun, hostEliminatedRuns = nRun - nOk[, g + 1])
}))
write.csv(long[, names(long) != "group"], paste0(oUt, "_cells.csv"), row.names = FALSE)

## Axis positions: log10 of the value, with 0 one step below the smallest positive value
axPos = function(v){
  p = sort(unique(v[v > 0])); lo = if(length(p)) floor(log10(min(p))) - 1 else 0
  ifelse(v > 0, log10(v), lo)
}
axLab = function(v){ifelse(v == 0, "0", formatC(v, format = "e", digits = 0))}
xV = sort(unique(runs$jumpRate)); yV = sort(unique(runs$copyRate)); rV = sort(unique(runs$recom))
grp = sort(unique(runs$group))
zT = function(v){if(opt$logTotal) log10(v + 1) else v}
zLab = if(opt$logTotal) "log10(total transposons + 1)" else "total transposons"
cLev = pretty(range(zT(long$totalTransposons), na.rm = TRUE), n = 10)

##### 5 Static version (lattice): jump x copy rate by recombination rate, last generation, one page per parameter group #####
cat(date(), ": lattice pdf\n")
d = long[long$generation == G - 1,]
d$xi = match(d$jumpRate, xV); d$yi = match(d$copyRate, yV); d$zt = zT(d$totalTransposons)
d$panel = factor(paste("recombination rate", axLab(d$recom)), levels = paste("recombination rate", axLab(rV)))
pdf(paste0(oUt, ".pdf"), width = 11, height = 8.5)
for(g in intersect(grp, d$group[!is.na(d$transposonFreeHosts)])){ # groups without a finished run have nothing to draw
  dg = d[d$group == g,]
  print(levelplot(transposonFreeHosts ~ xi * yi | panel, data = dg, at = seq(0, 1, .05), col.regions = hcl.colors(25, "viridis", alpha = .5),
    xlab = "Transposon jump rate", ylab = "Transposon copy rate", as.table = TRUE,
    main = list(paste0(g, "\ngeneration ", G - 1, ": colour = share of transposon-free hosts; lines = ", zLab), cex = .9),
    scales = list(x = list(at = seq_along(xV), labels = axLab(xV), rot = 45), y = list(at = seq_along(yV), labels = axLab(yV))),
    panel = function(x, y, z, subscripts, ...){
      panel.levelplot(x, y, z, subscripts = subscripts, ...)
      zt = dg$zt
      ok = subscripts[!is.na(zt[subscripts])]
      if(length(unique(zt[ok])) > 1){panel.contourplot(x, y, zt, subscripts = ok, at = cLev, contour = TRUE, region = FALSE, labels = TRUE, col = "black")}
    }))
};rm(g, dg)
invisible(dev.off()); rm(d)

##### 6 Interactive version (plotly), saved as one standalone HTML file #####
## The page picks any parameters for the x, y and optional z axes; every other parameter is held at the value
## chosen on its slider (numeric) or drop-down list (categorical). 2D: heatmap + contour lines; 3D: markers + isosurfaces.
cat(date(), ": interactive html\n")
pInfo = lapply(pAr, function(p){
  v = sort(unique(runs[[p]]))
  num = is.numeric(v)
  pp = v[v > 0]
  lg = num && all(v >= 0) && length(pp) > 1 && max(pp) / min(pp) >= 100 # spans orders of magnitude: log axis
  list(name = p, label = unname(pLab[p]), type = if(num) "num" else "cat", log = lg,
       values = I(if(lg) axLab(v) else as.character(v)),
       pos = I(if(lg) axPos(v) else if(num) v else seq_along(v) - 1), raw = v)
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
           logTotal = opt$logTotal, zLab = zLab, cLev = list(start = min(cLev), end = max(cLev), size = diff(cLev)[1]),
           tMax = max(zT(long$totalTransposons), na.rm = TRUE))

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
tPl = list(heat = t2$data[[1]], cont = t2$data[[2]], lay2 = t2$layout, mark = t3$data[[1]], iso = t3$data[[2]], lay3 = t3$layout,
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
paste0('<p>2D (z = none): colour = share of hosts with no transposons; lines = ', zLab, '. ',
       '3D: marker colour = share of hosts with no transposons; marker size and grey surfaces = ', zLab, '. ',
       'All values are means over finished replicates; hover for details.</p>'),
paste0('<p>', sUm, ' Made ', format(Sys.time(), "%Y-%m-%d %H:%M"), '.</p>'),
'<div class="ctl">
 <label>x <select id="ax-x"></select></label>
 <label>y <select id="ax-y"></select></label>
 <label>z <select id="ax-z"></select></label>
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
const C = DAT.n.length, AX = ["x", "y", "z"];
const st = {x: DAT.def.x, y: DAT.def.y, z: DAT.def.z, fixed: Object.assign({}, DAT.def.fixed), t: DAT.gens.length - 1, iso: true};
const fmt = new Intl.NumberFormat("en", {maximumFractionDigits: 0});
const lt = v => v === null ? null : (DAT.logTotal ? Math.log10(v + 1) : v);
// Contour values: one label per connected piece of each contour line. Crossings are found on the edges between
// neighbouring cells with values (as plotly draws the lines, between cell centres); crossings sharing a grid square
// belong to the same piece; each piece is labelled at the crossing nearest its centroid.
function contourLabels(xs, ys, Z) {
  const nx = xs.length, ny = ys.length, ok = v => v !== null && v !== undefined && !isNaN(v), ann = [];
  const lv = []; for (let v = DAT.cLev.start; v <= DAT.cLev.end + 1e-9; v += DAT.cLev.size) lv.push(+v.toFixed(10));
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
  return "<b>Generation " + DAT.gens[st.t] + "</b>" + (rows.length ? "<br>" + rows.join("<br>") : "");
}
function axisDef(p) { return {title: {text: p.label}, tickvals: p.pos, ticktext: p.values, zeroline: false}; }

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
    data = [Object.assign(clone(TPL.heat), {x: X.pos, y: Y.pos, z: F, text: H})];
    if (nx > 1 && ny > 1) data.push(Object.assign(clone(TPL.cont), {x: X.pos, y: Y.pos, z: T, autocontour: false, // levels set here: plotly_build drops start/end/size from the template
      contours: Object.assign(clone(TPL.cont.contours), {start: DAT.cLev.start, end: DAT.cLev.end, size: DAT.cLev.size})}));
    lay = clone(TPL.lay2); lay.xaxis = Object.assign(lay.xaxis || {}, axisDef(X)); lay.yaxis = Object.assign(lay.yaxis || {}, axisDef(Y));
    if (nx > 1 && ny > 1) lay.annotations = (lay.annotations || []).concat(contourLabels(X.pos, Y.pos, T));
    lay.height = 620;
  } else {
    const Z = byName[st.z], pts = cs.filter(c => DAT.free[st.t][c] !== null);
    const m = clone(TPL.mark);
    Object.assign(m, {x: pts.map(c => X.pos[DAT.ci[X.name][c]]), y: pts.map(c => Y.pos[DAT.ci[Y.name][c]]), z: pts.map(c => Z.pos[DAT.ci[Z.name][c]]),
                      text: pts.map(cellText)});
    m.marker.color = pts.map(c => DAT.free[st.t][c]);
    m.marker.size = pts.map(c => 4 + 14 * Math.max(0, lt(DAT.tot[st.t][c])) / Math.max(DAT.tMax, 1e-9));
    data = [m];
    if (st.iso && X.pos.length > 1 && Y.pos.length > 1 && Z.pos.length > 1) { // grey isosurfaces of the total, over the full x-y-z grid
      const v = {}; cs.forEach(c => { v[DAT.ci[X.name][c] + "," + DAT.ci[Y.name][c] + "," + DAT.ci[Z.name][c]] = lt(DAT.tot[st.t][c]); });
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
    lay = clone(TPL.lay3);
    lay.scene = Object.assign(lay.scene || {}, {xaxis: axisDef(X), yaxis: axisDef(Y), zaxis: axisDef(Z)});
    lay.height = 720;
  }
  document.getElementById("isoNote").textContent = isoNote;
  lay.title = Object.assign(lay.title || {}, {text: title()});
  lay.margin = Object.assign(lay.margin || {}, {t: 40 + 18 * (title().split("<br>").length)});
  Plotly.react(el, data, lay, TPL.config);
}
syncFixed(); draw();',
'</script></body></html>')
writeLines(hTml, paste0(oUt, ".html"))
cat(date(), ": done:", paste0(oUt, c(".html", ".pdf", "_cells.csv", "_runs.csv"), collapse = ", "), "\n")
