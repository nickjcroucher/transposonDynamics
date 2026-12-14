#!/bin/env Rscript
# author: ph-u
# script: sumScenario.r
# desc: summarize scenarios
# in: Rscript sumScenario.r
# out: <stdout>
# arg: 0
# date: 20261130

reRun = read.csv("../data/rerun.csv", header = F)
sCe = read.csv("../raw/scenario.csv.gz", header = T)
tpn = read.csv("../raw/template-tpn.csv", header = T)
hst = read.csv("../raw/template-host.csv", header = T)
colnames(tpn)[5] = "transposon"
sCe$sce = row.names(sCe)
a = merge(sCe, tpn)
hst$host = row.names(hst)
a = merge(a, hst)
colnames(reRun) = c("rep", "sce")
reRun = reRun[which(reRun$rep == 1),]
a = merge(reRun, a)
i0 = c(); for(i in seq_len(ncol(a))){if(length(unique(a[,i])) %in% c(1,NA)){i0 = c(i0,i)}};rm(i)
a = a[,-i0];rm(i0)
print(a)

