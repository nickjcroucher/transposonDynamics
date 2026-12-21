#!/bin/env Rscript
# author: ph-u
# script: setScenario.r
# desc: set scenario into a csv file
# in: Rscript setScenario.r
# out: raw/template-tpn.csv, raw/template-host.csv, raw/scenario.csv (local) and raw/scenario.csv.gz (tracked in git),
#      and the run lists data/rerun.csv (every run), data/rerun-evolving.csv (its all-evolving runs, 1000
#      generations), data/rerun-main.csv (all the rest, 200 generations) and data/rerun-xmas.csv (the special
#      batches of src_ind/christmasRun.sh)
# arg: 0
# date: 20260707,20260721,20261215 (rerun-main.csv: the main batch without its all-evolving runs),
#       20261221 (rerun-xmas.csv: homologousAutoRecom 0 and 1 beside the 0.5 already run)

pRt = 1

##### Set transposon simulation scenarios #####
cat(date(),": set transposon table\n")
gEne = ""
lOc = 0
pAr = list(
  generation = 0,
  valid = T,
  uniqID = "",
  size = 1000,
  jumpRate = c(10^-(1:5),0),
  jumpH1 = c("fixed", "charlesworth", "evolving"),
  copyRate = c(10^-(1:5),0),
  copyH1 = c("fixed", "charlesworth", "evolving"),
  copyDir = c("both", "terminus", "origin")
)

a = data.frame(gene = rep(gEne, each = length(lOc)), location = rep(lOc, length(gEne)))
for(i in 1:length(pAr)){
  a = cbind(a, rep(pAr[[i]], each = nrow(a)))
};rm(i)

colnames(a)[-(1:2)] = names(pAr)

## Set transposon uniqID
cat(date(),": set transposon tags\n")
uID.len = ceiling(log(nrow(a) + 5)/log(length(LETTERS))) # avoid special strings: NA, NAN, inf, TRUE, FALSE
uID.set = as.data.frame(cbind(LETTERS, rep(LETTERS, each = length(LETTERS))))
if(uID.len > 2){for(i in 3:uID.len){
   uID.set = cbind(uID.set, rep(LETTERS, each = nrow(uID.set)))
};rm(i)}
aa = apply(uID.set,1,paste0, collapse = "")
aa = aa[!(aa %in% c("NA", "NAN", "INF", "TRUE", "FALSE"))]
a$uniqID = aa[seq_len(nrow(a))]; rm(aa)

if(pRt>0){write.csv(a, "../raw/template-tpn.csv", row.names = F, quote = F)}

##### Set cell simulation scenarios #####
cat(date(),": set host cell table\n")
rEcom = c(10^-(1:5),0)
rEcH1 = c("switch", "homeostatic")
pAr = list(
  cell = c("haploid", "diploid"),
  essentialGeneMaxFitness = c(0, .01, .1),
  homologousAutoRecom = (seq_len(11)-1)/10,
  hAReomH1 = c("fixed", "evolving"),
  transposonEffect = c(T,F),
  asymmetricRecom = c(T,F), # whether longer genes affect probability of being selected as a gene donor
  genotoxic = 0:4 # number of genotoxic events
)

a0 = data.frame(recom = rep(rEcom, each = length(rEcH1)), recomH1 = rep(rEcH1, length(rEcom)))
for(i in 1:length(pAr)){
  a0 = cbind(a0, rep(pAr[[i]], each = nrow(a0)))
};rm(i)

colnames(a0)[-(1:2)] = names(pAr)
row.names(a0) = NULL
if(pRt>0){write.csv(a0, "../raw/template-host.csv", row.names = F, quote = F)}

##### Set overall scenario to do simulation #####
cat(date(),": set scenario table\n")
sCe = data.frame(transposon = a$uniqID, host = rep(row.names(a0), each = nrow(a)))
if(pRt>0){write.csv(sCe, "../raw/scenario.csv", row.names = F, quote = F) # plain copy for local runs (git-ignored: over GitHub's 100 MB limit)
  system2("gzip", c("-9", "-n", "-k", "-f", "../raw/scenario.csv"))} # raw/scenario.csv.gz is the tracked copy; simulate.r, ana_contour.r and the container read it directly

##### f: Set rerun scenarios #####
sceSet = function(jp = 0, jH = "fixed", cp = 0, cH = "fixed", cD = "both", rc = 0, rH = "switch", cT = "haploid", eSs = .1, hAR = 0, hH = "fixed", tE = FALSE, aR = TRUE, gT = 0, tpn = a, host = a0, sce = sCe){
  tpn = tpn$uniqID[which(tpn$jumpRate %in% jp & tpn$jumpH1 %in% jH & tpn$copyRate %in% cp & tpn$copyH1 %in% cH & tpn$copyDir %in% cD)]
  host = row.names(host)[which(a0$recom %in% rc & a0$recomH1 %in% rH & a0$cell %in% cT & a0$essentialGeneMaxFitness %in% eSs & a0$homologousAutoRecom %in% hAR & a0$hAReomH1 %in% hH & a0$transposonEffect %in% tE & a0$asymmetricRecom %in% aR & a0$genotoxic %in% gT)]
  x = which(sce$transposon %in% tpn & sce$host %in% host)
  x = as.data.frame(cbind(rep(seq_len(10), each = length(x)), x))
  return(x)
}
# tPn = a$uniqID[which(a$jumpRate == 0 & a$jumpH1 == "fixed" & a$copyRate == 0 & a$copyH1 == "fixed" & a$copyDir == "both")]
# hOst = row.names(a0)[which(a0$recom == 0 & a0$recomH1 == "switch" & a0$cell == "haploid" & a0$homologousAutoRecom %in% c(0, 1) & a0$hAReomH1 == "fixed" & a0$transposonEffect == F & a0$genotoxic == 0)]
# res = which(sCe$transposon %in% tPn & sCe$host %in% hOst) #data.frame(transposon = rep(tPn, each = length(hOst)), host = hOst)
# res = as.data.frame(cbind(rep(seq_len(10), each = length(res)), res))

##### Set scenarios #####
res = sceSet(jp = unique(a$jumpRate), jH = unique(a$jumpH1), cp = unique(a$copyRate), cH = unique(a$copyH1), rc = unique(a0$recom), cT = unique(a0$cell), eSs = unique(a0$essentialGeneMaxFitness), hAR = c(0, .5, 1), hH = unique(a0$hAReomH1), aR = unique(a0$asymmetricRecom))
if(pRt>0){write.table(unique(res), "../data/rerun.csv", sep = ",", row.names = F, col.names = F, quote = F)}

##### Run lists of parts of the main batch, and of the special batches #####
## 1 The runs of data/rerun.csv whose three rate hypotheses all evolve: simulate.r gives them 1000 generations
##   instead of 200, and ana_contour.r maps one run length at a time, so they are mapped on their own
##   (ana_contour.r rerun=../data/rerun-evolving.csv).
evo = sceSet(jp = unique(a$jumpRate), jH = "evolving", cp = unique(a$copyRate), cH = "evolving", rc = unique(a0$recom), cT = unique(a0$cell), eSs = unique(a0$essentialGeneMaxFitness), hAR = c(0, .5, 1), hH = "evolving", aR = unique(a0$asymmetricRecom))
if(pRt>0){write.table(unique(evo), "../data/rerun-evolving.csv", sep = ",", row.names = F, col.names = F, quote = F)}

## 1b Everything else in data/rerun.csv: 200 generations, so these runs fit a short queue as they are, while the
##    all-evolving ones above need either a long queue or the chunking of tpnMassRun.nf --budget. Running the two
##    lists as separate batches (src_ind/christmasRun.sh) is what lets each go to the queue that suits it.
kEy = function(x){paste(x[,1], x[,2], sep = ",")}
mAin = unique(res)[!(kEy(unique(res)) %in% kEy(unique(evo))),]
if(pRt>0){write.table(mAin, "../data/rerun-main.csv", sep = ",", row.names = F, col.names = F, quote = F)}

## 2 Special batches of src_ind/christmasRun.sh: no gene recombination, across every jump and copy rate, all three
##   hypotheses fixed, haploid hosts, every other parameter at its default, over homologousAutoRecom 0, 0.5 and 1
##   (host rows 1643, 2003, 2363): no self-recombination, half, and always. The two batches run this same list and
##   differ only in their gene fitness table (src/gFitness_special.r), so their results are kept apart by batch
##   (data/sum/<batch>) rather than by run list. So the two batches are six sets of runs: 36 transposon rows x 3
##   host rows x 10 replicates = 1080 runs each. The 0.5 third was run first; tpnMassRun.nf skips what data/sum/
##   <batch>/done.csv already holds, so the longer list can be given to the same batch to add the other two.
xmas = sceSet(jp = unique(a$jumpRate), cp = unique(a$copyRate), rc = 0, hAR = c(0, .5, 1))
if(pRt>0){write.table(unique(xmas), "../data/rerun-xmas.csv", sep = ",", row.names = F, col.names = F, quote = F)}
