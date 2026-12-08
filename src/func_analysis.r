#!/bin/env Rscript
# author: ph-u
# script: func_analysis.r
# desc: self-defined functions for analyses on the transposon ecology simulations
# in: source("func_analysis.r")
# out: NA
# arg: NA
# date: 20260703

#for(i in c("vegan", "fossil", "gganimate", "ggplot2", "ggtern")){suppressPackageStartupMessages(library(i, character.only = T))};rm(i)
#source("func.r")
src.url = "https://raw.githubusercontent.com/ph-u/snippet_ph-u/refs/heads/master/"
source(paste0(src.url, "colour.r"))
library(beeswarm); suppressPackageStartupMessages({library(ggplot2); library(mgcv)}) # mgcv: spline fits in gSpline()

##### f: Decode transposon annotation (from func.r) #####
#tPn.io = function(x, ref = f.tpn){
#  if(class(x)=="data.frame"){
#    x$paste = apply(x,1,function(x0){paste(x0, collapse = "!")})
#    return(gsub(" ", "", paste(x$paste, collapse = ";")))
#  }
#  if(length(grep(";",x))>0){
#    x = read.table(text = strsplit(x, ";")[[1]], sep = "!")
#    colnames(x) = colnames(ref)
#    return(x)
#  }
#  if(length(grep("!",x))>0){
#    x = strsplit(x, "!")[[1]]
#    names(x) = colnames(ref)
#    return(x)
#  }
#  if(length(x)==ncol(ref)){return(gsub(" ", "", paste(x, collapse = "!")))}
#  stop("Provided ",length(x)," value(s) but ",ncol(ref)," values are needed: ",paste(colnames(ref), collapse = ", "),".")
#}

##### f: Calculate percentage contribution of source #####
# famRoot = function(p1 = "1!0.5;2!0.3;3!0.2", p2 = "1!0.5;2!0.3;3!0.2"){
#   p1 = read.table(text = strsplit(p1, ";")[[1]], sep = "!")
#   p2 = read.table(text = strsplit(p2, ";")[[1]], sep = "!")
#   p1[,2] = (p1[,2] + p2[,2])/2
#   return(paste(p1[,1], p1[,2], sep = "!", collapse = ";"))
# }

##### f: Reconstruct family tree #####
fAmily = function(tree.df, state = "haploid"){
  nGen = nrow(tree.df); nPop = ncol(tree.df)
  par = array(0, c(2, nPop, nGen))
  for(i in seq_len(nGen)){par[,,i] = matrix(as.integer(unlist(strsplit(unlist(tree.df[i,], use.names=FALSE), ";"), use.names=FALSE)), nrow = 2)}
  src = sort(unique(as.vector(par[,,1]))); K = length(src)
  out = matrix(0, nGen, K)
  if(state=="haploid"){
    P = matrix(0, K, nPop); j = seq_len(nPop)
    for(k in 1:2){ idx = cbind(match(par[k,,1], src), j); P[idx] = P[idx] + .5 }
    out[1,] = rowSums(P)
    if(nGen > 1){ for(i in 2:nGen){
      P = (P[, par[1,,i] - ifelse(par[1,,i] > nPop, nPop, 0), drop=F] + P[, par[2,,i] - ifelse(par[2,,i] > nPop, nPop, 0), drop=F])/2
      out[i,] = rowSums(P)
    }}
    as.data.frame(out)
  }else{
    out[1,] = tabulate(P <- match(as.numeric(t(par[,,1])), src), nbins = K)
    if(nGen > 1){for(i in 2:nGen){ out[i,] = tabulate(P <- P[as.numeric(t(par[,,i]))], nbins = K) }}
    as.data.frame(out/dim(par)[1])
  }
}

##### Get mode ##### https://www.geeksforgeeks.org/r-language/mean-median-and-mode-in-r-programming/
get_mode <- function(v) {
  uniqv <- unique(v)
  uK = tabulate(match(v, uniqv))
  return(c(uniqv[which.max(uK)], max(uK)))
}

##### f: Spline per genotype over generations, shaded by binned share #####
# val: gEn x (2*hPop) values per chromosome copy (columns as in rec.Fitness); gTyp: same-shape founder genotype IDs traced through rec.offspring
# Generations where a genotype has no carrier score 0, so every spline spans the x-axis and drops to 0 on extinction.
# Smoothness by GCV (ggplot default REML fails when a genotype has zero variance, e.g. constant transposon count).
# Shading: per generation and genotype, share of that genotype's carriers in each of nBin value bins (carriers only), alpha 0.1-0.5.
gSpline = function(val, gTyp, ylab, title, xmax = gEn.max, col = cBp, nBin = 40){
  nG = nrow(gTyp)
  a.ct = data.frame(generation = rep(seq_len(nG)-1, ncol(gTyp)), value = as.numeric(val), genotype = factor(as.numeric(gTyp), levels = sort(unique(gTyp[1,]))))
  bH = max(a.ct$value, 1e-9) / nBin # bin height
  a.sh = aggregate(n ~ generation + genotype + bin, data = data.frame(a.ct[, c("generation", "genotype")], bin = pmin(floor(a.ct$value / bH), nBin - 1), n = 1), FUN = sum)
  a.sh$share = a.sh$n / ave(a.sh$n, a.sh$generation, a.sh$genotype, FUN = sum)
  a.sh$value = (a.sh$bin + .5) * bH
  i0 = expand.grid(generation = seq_len(nG)-1, genotype = levels(a.ct$genotype))
  i0 = i0[!(paste(i0$generation, i0$genotype) %in% paste(a.ct$generation, a.ct$genotype)),]
  if(nrow(i0) > 0){ a.ct = rbind(a.ct, data.frame(generation = i0$generation, value = 0, genotype = factor(i0$genotype, levels = levels(a.ct$genotype)))) }
  k = min(10, nG) # spline basis size (knots on distinct generations)
  ggplot(a.ct, aes(x = generation, y = value, colour = genotype)) +
    geom_tile(data = a.sh, aes(fill = genotype, alpha = share), width = 1, height = bH, colour = NA) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cr", k = k), method.args = list(method = "GCV.Cp"), se = FALSE) +
    scale_colour_manual(values = setNames(rep_len(col, nlevels(a.ct$genotype)), levels(a.ct$genotype)), aesthetics = c("colour", "fill"), drop = TRUE) + # same colour order as the genealogy plot
    scale_alpha_continuous(range = c(.1, .5), limits = c(0, 1), name = "Share of genotype\nin bin") +
    scale_y_continuous(expand = expansion(mult = c(0, .05))) + coord_cartesian(xlim = c(0, xmax), ylim = c(0, NA)) + theme_bw() + theme(plot.title = element_text(size = 10)) + # y clipped at 0: hides spline overshoot without refitting
    labs(y = ylab, x = "Generation", title = title)
}
