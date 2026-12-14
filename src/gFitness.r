#!/bin/env Rscript
# author: ph-u
# script: gFitness.r
# desc: quantify gene fitness
# in: Rscript gFitness.r [../path/2/input.csv] [../path/2/tnseq.csv] [haploid|diploid]
# out: data/<ref>-gFitness.csv, <ref> = the 'ref genome <cell>' value of input.csv before its first '.'
#      (e.g. ../data/GCA_000014365-gFitness.csv); func.r's gIn() reads the table of the simulated host's cell type
# arg: 2-3; without the cell type, the one whose GFF shares the most locus tags with tnseq.csv is used
# date: 20260811, 20261214

argv = (commandArgs(T))
if(length(argv) < 2){argv=c("../raw/input.csv", "../data/tnseq.csv")}

source("func.r")
a = read.csv(argv[2], header = T)
if(length(argv) < 3){ # cell type whose reference GFF holds most of the Tn-seq locus tags
  cL = unique(host.0$cell); gffs = grep("gff$", f.all, value = TRUE)
  nHit = sapply(cL, function(i){f = gffs[grepl(refTag(i), basename(gffs), fixed = TRUE)]; if(length(f) != 1){return(0)}
    sum(unique(a$locus_tag) %in% sub(";.*", "", sub(".*locus_tag=", "", grep("locus_tag=", readLines(f), value = TRUE))))})
  if(max(nHit) == 0){stop("no reference GFF holds the locus tags of ", argv[2], call. = FALSE)}
  argv[3] = cL[which.max(nHit)]; cat(date(), ": locus tags in each cell type's GFF:", paste(cL, nHit, sep = "=", collapse = ", "), "; using", argv[3], "\n")
}
host.0 = host.0[which(host.0$cell == argv[3])[1],]
if(nrow(host.0) == 0 || is.na(host.0$cell)){stop("no host of cell type ", argv[3], call. = FALSE)}
# library(glmmTMB)
inFile = gIn()

a$count[is.na(a$count)] = 0
a$length = inFile$gene$length[match(a$locus_tag, substr(inFile$gene$locus_tag, 2, nchar(inFile$gene$locus_tag)))]
a = a[which(a$length > 0),] # genes nested at the start of another have length 0 in gIn() (e.g. yeast Ty TYA): no insertion can land there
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

write.csv(a[,c("locus_tag", "fitness")], fitFile(), row.names = F, quote = F)
cat(date(), ": gene fitness of", argv[3], "hosts ->", fitFile(), "\n")
