#!/bin/env Rscript
# author: ph-u (drafted with Claude)
# script: ana_contour.r
# desc: contour maps of transposon outcomes across a batch of simulations (data/rerun.csv).
#       One panel per gene recombination rate; x = transposon jump rate, y = transposon copy rate.
#       Colour = share of hosts with no transposons; contour lines = total transposon count
#       (mean over finished replicates).
# in: Rscript ana_contour.r [key=value ...]          (run from src_ind/; on farm22: bsub < ana_contour.sh)
#     keys (defaults):
#       data=../data            folder with ana--<rep>_<scenario>.rda files and rerun.csv
#       rerun=<data>/rerun.csv  runs in the batch: "replicate,scenario" per line, no header
#       raw=../raw              scenario.csv, *-tpn.csv and *-host.csv
#       logs=../work            simulation logs; searched for the "simulation completed" line of each run
#       out=../res              output folder
#       step=5                  generation step of the slider in the interactive plot
#       logTotal=TRUE           contour lines on log10(total + 1) instead of the raw total
#       cores=$LSB_DJOB_NUMPROC parallel workers for reading files (1 if unset)
# out: <out>/ana_contour--<date>.html       standalone interactive plot (plotly.js embedded; email/Slack-ready)
#      <out>/ana_contour--<date>.pdf        static lattice version, last generation, one page per parameter group
#      <out>/ana_contour--<date>_cells.csv  plotted values per panel cell and generation
#      <out>/ana_contour--<date>_runs.csv   status of every run in the batch, and why skipped runs were skipped
# rules for runs that are still going or ended early:
#   - a run counts only if it finished: its log has a "simulation completed" line and its ana file
#     holds every generation up to that point; unfinished, missing, unreadable or inconsistent runs are skipped
#   - "Host population eliminated: gen N"  -> generations N .. max are NA (left out of the replicate means)
#   - "Transposons eliminated: gen N"      -> generations N .. max have 0 transposons in every host
# date: 20261207

##### Settings #####
opt = list(data = "../data", rerun = NA, raw = "../raw", logs = "../work", out = "../res",
           step = "5", logTotal = "TRUE", cores = Sys.getenv("LSB_DJOB_NUMPROC", "1"))
for(a in commandArgs(TRUE)){
  kv = strsplit(a, "=", fixed = TRUE)[[1]]
  if(length(kv) < 2 || !(kv[1] %in% names(opt))){stop("Unknown argument '", a, "'. Use key=value with keys: ", paste(names(opt), collapse = ", "))}
  opt[[kv[1]]] = paste(kv[-1], collapse = "=")
};rm(a)
if(is.na(opt$rerun)){opt$rerun = file.path(opt$data, "rerun.csv")}
opt$step = max(1, as.integer(opt$step)); opt$cores = max(1, as.integer(opt$cores)); opt$logTotal = as.logical(opt$logTotal)

for(p in c("lattice", "plotly", "jsonlite", "parallel")){
  if(!requireNamespace(p, quietly = TRUE)){stop("R package '", p, "' is missing: install.packages(\"", p, "\")")}
};rm(p)
suppressPackageStartupMessages({library(lattice); library(plotly)})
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
sCe = read.csv(file.path(opt$raw, "scenario.csv"), header = TRUE, colClasses = c("character", "integer")) # data row n = scenario n (as in simulate.r)
rm(f0, f.tpn, f.hos)
if(any(runs$sce > nrow(sCe))){stop("Scenario numbers beyond the end of scenario.csv: ", paste(head(runs$sce[runs$sce > nrow(sCe)]), collapse = ", "))}

t0 = strsplit(sCe$transposon[runs$sce], ";")
if(any(lengths(t0) > 1)){warning(sum(lengths(t0) > 1), " scenarios hold several transposons; their first transposon's rates are used")}
runs = cbind(runs,
             tpn[match(sapply(t0, `[`, 1), tpn$uniqID), c("jumpRate", "jumpH1", "copyRate", "copyH1", "copyDir", "size")],
             hos[sCe$host[runs$sce], ])
row.names(runs) = NULL; rm(t0)

## Parameters other than jump, copy and recombination rates that vary across the batch: one plot per combination
gV = c("jumpH1", "copyH1", "copyDir", "size", "recomH1", "cell", "homologousAutoRecom", "hAReomH1", "transposonEffect", "genotoxic")
gV = gV[sapply(gV, function(v){length(unique(runs[[v]])) > 1})]
runs$group = if(length(gV) > 0){apply(runs[, gV, drop = FALSE], 1, function(x){paste(gV, trimws(x), sep = " = ", collapse = "; ")})}else{"all runs"}
cat(date(), ":", nrow(runs), "runs;", length(unique(runs$group)), "parameter group(s):", if(length(gV)) paste(gV, collapse = ", ") else "none", "\n")

##### 2 How each run ended, from the logs #####
cat(date(), ": reading run endings from", opt$logs, "\n")
lOg = data.frame(rep = integer(0), sce = integer(0), end = character(0), eGen = integer(0), mtime = numeric(0))
if(dir.exists(opt$logs)){
  h = suppressWarnings(system2("grep", c("-r", "-H", "-a", "-E", shQuote("simulation completed [0-9]+ - [0-9]+"), shQuote(opt$logs)), stdout = TRUE, stderr = FALSE))
  if(length(h) > 0){
    m = regmatches(h, regexec("^(.*?):.*?(Transposons eliminated|Host population eliminated)?(?:: gen ([0-9]+);)? *simulation completed ([0-9]+) - ([0-9]+)", h, perl = TRUE))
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

##### 3 Read the ana files; incomplete or corrupted files are expected while the batch is running #####
cat(date(), ": reading", nrow(runs), "ana files on", opt$cores, "core(s)\n")
rdAna = function(k){
  f = file.path(opt$data, paste0("ana--", runs$rep[k], "_", runs$sce[k], ".rda"))
  if(!file.exists(f)){return(list(reason = "no ana file yet"))}
  e = new.env()
  r = tryCatch({withCallingHandlers(load(f, envir = e), warning = function(w){stop(conditionMessage(w))}); NULL},
               error = function(err){paste("unreadable ana file (still being written or corrupted):", conditionMessage(err))})
  if(!is.null(r)){return(list(reason = r))}
  x = e$rec.tpnCount
  if(!is.matrix(x) || !is.numeric(x) || nrow(x) < 1){return(list(reason = "ana file has no rec.tpnCount matrix"))}
  nG = nrow(x)
  done = sum(cumprod(rowSums(is.na(x)) == 0)) # generations recorded, from generation 0 onward
  tot = rowSums(x); fre = rowMeans(x == 0)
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
  list(reason = NA, status = st, nG = nG, nHost = ncol(x), tot = tot, fre = fre)
}
aNa = parallel::mclapply(seq_len(nrow(runs)), rdAna, mc.cores = opt$cores, mc.preschedule = FALSE)
bad = sapply(aNa, function(x){inherits(x, "try-error") || is.null(x$reason) && is.null(x$tot)})
if(any(bad)){aNa[bad] = lapply(aNa[bad], function(x){list(reason = paste("worker failed:", as.character(x)))})}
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

##### 4 Replicate means per plotted cell and generation #####
u = runs[use,]
key = paste(u$group, u$recom, u$jumpRate, u$copyRate, sep = "|")
nRun = rowsum(rep(1, nrow(u)), key)[, 1]
nOk = rowsum((!is.na(tOt)) * 1, key)                       # replicates with a value (not host-eliminated)
mTot = rowsum(ifelse(is.na(tOt), 0, tOt), key) / nOk
mFre = rowsum(ifelse(is.na(fRe), 0, fRe), key) / nOk
mTot[nOk == 0] = NA; mFre[nOk == 0] = NA
cK = do.call(rbind, strsplit(row.names(nOk), "|", fixed = TRUE))
cells = data.frame(group = cK[,1], recom = as.numeric(cK[,2]), jumpRate = as.numeric(cK[,3]), copyRate = as.numeric(cK[,4]))
rm(u, key, cK, tOt, fRe)

gens = unique(c(seq(0, G - 1, by = opt$step), G - 1)) # generations on the slider
long = do.call(rbind, lapply(gens, function(g){
  data.frame(cells, generation = g, totalTransposons = mTot[, g + 1], transposonFreeHosts = mFre[, g + 1],
             finishedRuns = nRun[row.names(nOk)], hostEliminatedRuns = nRun[row.names(nOk)] - nOk[, g + 1])
}))
write.csv(long, paste0(oUt, "_cells.csv"), row.names = FALSE)

## Axis positions: log10 of the rate, with a rate of 0 one step below the smallest positive rate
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

##### 5 Static version (lattice): last generation, one page per parameter group #####
cat(date(), ": lattice pdf\n")
d = long[long$generation == G - 1,]
d$xi = match(d$jumpRate, xV); d$yi = match(d$copyRate, yV); d$zt = zT(d$totalTransposons)
d$panel = factor(paste("recombination rate", axLab(d$recom)), levels = paste("recombination rate", axLab(rV)))
pdf(paste0(oUt, ".pdf"), width = 11, height = 8.5)
for(g in grp){
  dg = d[d$group == g,]
  print(levelplot(transposonFreeHosts ~ xi * yi | panel, data = dg, at = seq(0, 1, .05), col.regions = hcl.colors(25, "viridis"),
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
cat(date(), ": interactive html\n")
## Values for every group x generation x recombination panel, as [y][x] grids; the page switches between them
grid = function(v, sub){m = matrix(NA_real_, length(yV), length(xV)); m[cbind(match(sub$copyRate, yV), match(sub$jumpRate, xV))] = v; m}
vAl = lapply(grp, function(g){lapply(gens, function(t){lapply(rV, function(r){
  s = long[long$group == g & long$generation == t & long$recom == r,]
  list(free = signif(grid(s$transposonFreeHosts, s), 4), tot = signif(grid(s$totalTransposons, s), 5),
       n = grid(s$finishedRuns, s), nh = grid(s$hostEliminatedRuns, s))
})})})

## Figure template from plotly: one heatmap (colour) + one contour (lines) per recombination panel
xP = axPos(xV); yP = axPos(yV)
pAn = lapply(rV, function(r){
  plot_ly() %>%
    add_heatmap(x = xP, y = yP, z = matrix(0, length(yV), length(xV)), coloraxis = "coloraxis", xgap = 1, ygap = 1,
                text = matrix("", length(yV), length(xV)), hovertemplate = "%{text}<extra></extra>") %>%
    add_contour(x = xP, y = yP, z = matrix(0, length(yV), length(xV)), showscale = FALSE, hoverinfo = "skip",
                colorscale = list(c(0, "black"), c(1, "black")), line = list(width = 1.5),
                contours = list(coloring = "lines", showlabels = TRUE, start = min(cLev), end = max(cLev), size = diff(cLev)[1],
                                labelfont = list(size = 11, color = "black"))) %>%
    layout(xaxis = list(tickvals = xP, ticktext = axLab(xV), title = "Transposon jump rate"),
           yaxis = list(tickvals = yP, ticktext = axLab(yV), title = "Transposon copy rate"))
})
nCol = ceiling(sqrt(length(rV))); nRow = ceiling(length(rV) / nCol)
fIg = subplot(pAn, nrows = nRow, shareX = TRUE, shareY = TRUE, titleX = TRUE, titleY = TRUE, margin = c(.03, .03, .06, .06)) %>%
  layout(coloraxis = list(colorscale = "Viridis", cmin = 0, cmax = 1,
                          colorbar = list(title = list(text = "Transposon-free<br>hosts"), tickformat = ".0%")),
         margin = list(t = 40, r = 20), showlegend = FALSE)
fIg = plotly_build(fIg)$x
lY = fIg$layout
lY$annotations = lapply(seq_along(rV), function(i){ # panel titles, placed from the axes of each panel's heatmap trace
  tr = fIg$data[[2 * i - 1]]
  xa = lY[[sub("^x", "xaxis", tr$xaxis)]]; ya = lY[[sub("^y", "yaxis", tr$yaxis)]]
  list(text = paste0("<b>recombination rate ", axLab(rV[i]), "</b>"), x = mean(xa$domain), y = ya$domain[2],
       xref = "paper", yref = "paper", xanchor = "center", yanchor = "bottom", showarrow = FALSE)
})
fIg = list(data = fIg$data, layout = lY, config = list(displaylogo = FALSE, responsive = TRUE,
           toImageButtonOptions = list(format = "png", filename = basename(oUt), scale = 2)))
toJ = function(x){jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = NA, force = TRUE)}
dAt = list(groups = grp, gens = gens, recom = rV, xLab = axLab(xV), yLab = axLab(yV), logTotal = opt$logTotal, v = vAl)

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
 h1{font-size:20px;margin:0 0 4px} p{margin:4px 0;font-size:14px;color:#57606a}
 .ctl{display:flex;flex-wrap:wrap;gap:16px;align-items:center;margin:12px 0;font-size:14px}
 .ctl input[type=range]{width:min(420px,70vw)} select{font-size:14px;max-width:90vw}
 #plot{width:100%}
</style></head><body>',
'<h1>Transposon outcomes by jump, copy and recombination rate</h1>',
paste0('<p>Colour: share of hosts with no transposons. Lines: ', zLab, '. Both are means over finished replicates; hover a cell for values.</p>'),
paste0('<p>', sUm, ' Made ', format(Sys.time(), "%Y-%m-%d %H:%M"), '.</p>'),
'<div class="ctl"><label id="gWrap">Parameters <select id="grp"></select></label>',
'<label>Generation <input type="range" id="gen" min="0" step="1"> <b id="genLab"></b></label></div>',
'<div id="plot"></div>',
'<script>',
esc(paste0('const FIG = ', toJ(fIg), ';')),
esc(paste0('const DAT = ', toJ(dAt), ';')),
'const el = document.getElementById("plot"), gS = document.getElementById("grp"), gR = document.getElementById("gen"), gL = document.getElementById("genLab");
DAT.groups = [].concat(DAT.groups); DAT.gens = [].concat(DAT.gens); DAT.recom = [].concat(DAT.recom);
DAT.groups.forEach((g, i) => { const o = document.createElement("option"); o.value = i; o.textContent = g; gS.appendChild(o); });
if (DAT.groups.length < 2) document.getElementById("gWrap").style.display = "none";
gR.max = DAT.gens.length - 1; gR.value = DAT.gens.length - 1;
const nR = DAT.recom.length, fmt = new Intl.NumberFormat("en", {maximumFractionDigits: 0});
const zt = v => v === null ? null : (DAT.logTotal ? Math.log10(v + 1) : v);
function cellText(c, i, j) {
  const head = "jump rate " + DAT.xLab[j] + "<br>copy rate " + DAT.yLab[i] + "<br>";
  if (c.n[i][j] === null) return head + "no finished runs yet";
  if (c.free[i][j] === null) return head + "no value: " + c.n[i][j] + " finished run(s), all host-eliminated";
  return head + "transposon-free hosts: " + (100 * c.free[i][j]).toFixed(1) + "%<br>total transposons: " + fmt.format(c.tot[i][j]) +
    "<br>finished runs: " + c.n[i][j] + (c.nh[i][j] > 0 ? " (" + c.nh[i][j] + " host-eliminated, left out)" : "");
}
function draw() {
  const g = +gS.value, t = +gR.value, Z = [], T = [], idx = [];
  gL.textContent = DAT.gens[t];
  for (let r = 0; r < nR; r++) {
    const c = DAT.v[g][t][r];
    Z.push(c.free, c.tot.map(row => row.map(zt)));
    T.push(c.free.map((row, i) => row.map((_, j) => cellText(c, i, j))), null);
    idx.push(2 * r, 2 * r + 1);
  }
  Plotly.restyle(el, {z: Z, text: T}, idx);
}
FIG.layout.height = Math.max(420, 330 * Math.ceil(nR / Math.ceil(Math.sqrt(nR))) + 80);
Plotly.newPlot(el, FIG.data, FIG.layout, FIG.config).then(draw);
gS.addEventListener("change", draw); gR.addEventListener("input", draw);',
'</script></body></html>')
writeLines(hTml, paste0(oUt, ".html"))
cat(date(), ": done:", paste0(oUt, c(".html", ".pdf", "_cells.csv", "_runs.csv"), collapse = ", "), "\n")
