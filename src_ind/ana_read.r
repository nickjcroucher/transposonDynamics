# author: ph-u (drafted with Claude)
# script: ana_read.r
# desc: shared by ana_contour.r and ana_condense.r (sourced, base R only): reads a run log and an ana--<rep>_<scenario>.rda
#       file into the few values ana_contour.r uses (per-generation totals, transposon-free shares and the realised
#       rates), so a run reads the same whether ana_contour.r opens its files directly or takes them from a run
#       summary written by ana_condense.r
# in: source("ana_read.r")      (ana_contour.r from src_ind/; ana_condense.r inside the container, as /ind/ana_read.r)
# out: rxEnd, endOf(), anaIn(); rCol, rStep, rateThin() for the realised rates (rec.rate)
# arg: 0
# date: 20261214, 20261215

## COORD: one copy of the rules, two readers: sim_run.sh -> ana_condense.r applies them on the node, ana_contour.r
##        (sums= mode) reads the result via the bundles of pack_runs.sh; ana_contour.r without sums= applies them to
##        ana files on lustre. Change the rules here only; summaries already made keep the old reading.

## simulate.r's last line: "<date> : [Transposons|Host population] eliminated: gen N; simulation completed <rep> - <scenario>"
## groups: 1 elimination type, 2 its generation, 3 replicate, 4 scenario
rxEnd = ".*?(Transposons eliminated|Host population eliminated)?(?:: gen ([0-9]+);)? *simulation completed ([0-9]+) - ([0-9]+)"

## Log lines -> data.frame(rep, sce, end, eGen), one row per completion line found
endOf = function(h){
  m = regmatches(h, regexec(rxEnd, h, perl = TRUE))
  m = m[lengths(m) == 5]
  if(length(m) == 0){return(data.frame(rep = integer(0), sce = integer(0), end = character(0), eGen = integer(0)))}
  m = do.call(rbind, m)
  data.frame(rep = as.integer(m[,4]), sce = as.integer(m[,5]),
             end = ifelse(m[,2] == "", "completed", ifelse(grepl("^Host", m[,2]), "host", "transposons")),
             eGen = suppressWarnings(as.integer(m[,3])))
}

## One ana file -> list(reason = NA or why it cannot be used, sCene, nG, nHost, done, tot, fre, rate)
##   done: generations recorded from generation 0 on; tot / fre: total transposons / share of transposon-free hosts per generation
##   rate: rec.rate (simulate.r), one row per generation: the realised rates in force, i.e. after the jumpH1 / copyH1 /
##         recomH1 modifiers. Per rate, Mean / SD over the individuals and LogMean / LogSD / Pos over those above zero,
##         which is what ana_contour.r averages on a log axis. NULL for runs made before rec.rate held these columns.
rCol = c("nTpn", paste0(rep(c("jump", "copy", "recom"), each = 5), c("Mean", "SD", "LogMean", "LogSD", "Pos")))

## COORD: a run summary keeps the realised rates only every rStep generations (plus the first and the last), the rest
##        of the rows left NA. That is a disk saving and not a memory one (the matrix keeps its shape): measured on
##        201-generation runs, about 4.2 GB against 6.0 GB for the 1,399,680 runs of data/rerun.csv. ana_contour.r's
##        generation slider steps by 5 as well, so its rate trace still gets a point on every generation it can show,
##        and it says so when a finer step= asks for generations the summaries did not keep. ana_condense.r thins;
##        reading an ana file directly (ana_contour.r without sums=) keeps every generation.
rStep = 5
rateThin = function(r, step = rStep){
  if(is.null(r) || nrow(r) < 3){return(r)}
  r[setdiff(seq_len(nrow(r)), unique(c(seq(1, nrow(r), step), nrow(r)))), ] = NA
  r
}

anaIn = function(f){
  if(!file.exists(f)){return(list(reason = "no ana file yet"))}
  e = new.env()
  r = tryCatch({withCallingHandlers(load(f, envir = e), warning = function(w){stop(conditionMessage(w))}); NULL},
               error = function(err){paste("unreadable ana file (still being written or corrupted):", conditionMessage(err))})
  if(!is.null(r)){return(list(reason = r))}
  s = if(is.null(e$sCene)) NULL else list(transposon = as.character(e$sCene$transposon), host = as.integer(e$sCene$host))
  x = e$rec.tpnCount
  if(!is.matrix(x) || !is.numeric(x) || nrow(x) < 1){return(list(reason = "ana file has no rec.tpnCount matrix", sCene = s))}
  r = e$rec.rate # signif(): the summaries hold one of these per run, so only the digits the rate trace shows are kept
  r = if(is.matrix(r) && is.numeric(r) && nrow(r) == nrow(x) && all(rCol %in% colnames(r))){signif(r[, rCol, drop = FALSE], 6)}else{NULL}
  list(reason = NA, sCene = s, nG = nrow(x), nHost = ncol(x), done = sum(cumprod(rowSums(is.na(x)) == 0)),
       tot = rowSums(x), fre = rowMeans(x == 0), rate = r)
}
