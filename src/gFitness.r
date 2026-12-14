#!/bin/env Rscript
# author: ph-u
# script: gFitness.r
# desc: quantify gene fitness
# in: Rscript gFitness.r [../path/2/input.csv] [../path/2/tnseq.csv]
# out: data/gFitness.r
# arg: 2
# date: 20260811

argv = (commandArgs(T))
if(length(argv) < 2){argv=c("../raw/input.csv", "../data/tnseq.csv")}

source("func.r")
host.0 = host.0[which(host.0$cell=="haploid")[1],] # tnseq.csv is S. pneumoniae D39 (the haploid reference genome)
# library(glmmTMB)
inFile = gIn()

a = read.csv(argv[2], header = T)
a$count[is.na(a$count)] = 0
a$length = inFile$gene$length[match(a$locus_tag, substr(inFile$gene$locus_tag, 2, nchar(inFile$gene$locus_tag)))]
a$density = a$count/a$length

##### Essential genes definition #####
a$expNum = round(mean(a$density) * a$length, 0)
a$pois = apply(a, 1, FUN = function(x){poisson.test(as.numeric(x[2]), r = as.numeric(x[5]), alternative = "less")$p.value})
a$p.adj = p.adjust(a$pois, method = "BH")

# a0 = quantile(a$p.adj, probs = ifelse(xIn("essential gene scheme") == "strict", .1, ifelse(xIn("essential gene scheme") == "core", .5, .25)))

##### Fitness definition #####
a$fitness = a$p.adj

# a$fitness = 1
# for(i in seq_len(nrow(a))){
#   i0 = rpois(10, a$length[i])
#   if(is.na(a$count[i])){a$count[i] = mean(i0)}
#   if(t.test(rnorm(10, a$count[i], .0001), i0)$p.value < .05){
#     a$fitness[i] = min(a$count[i]/mean(i0), 1)
#   }
# };rm(i, i0)

# g0 = glmmTMB(count ~ length + locus_tag, data = a, family = poisson(link = "identity"), ziformula = ~1)
# g0 = as.data.frame(summary(g0)$coefficient$cond)
# g0$gene = gsub("locus_tag","",row.names(g0))
# g0$gene[1] = a$locus_tag[1]
# a$fitness = g0$Estimate[match(a$locus_tag, g0$gene)]
# a$fitness = a$fitness - a$fitness[1]
# a$fitness = reZero(a$fitness, new0 = min(a$fitness, na.rm = T), new1 = max(a$fitness, na.rm = T))*2
# a$fitness[is.na(a$fitness)] = 1
# a$fitness[a$count==0] = 0

write.csv(a[,c("locus_tag", "fitness")], "../data/gFitness.csv", row.names = F, quote = F)
