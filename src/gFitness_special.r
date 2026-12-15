#!/bin/env Rscript
# author: ph-u
# script: gFitness_special.r
# desc: the two gene fitness tables of the special batches (src_ind/christmasRun.sh), derived from the measured table
#       of gFitness.r so that gene fitness is the only difference between those batches and the main one:
#         flat  every gene of the reference GFF at fitness 1   -> no gene is ever essential
#         full  the measured table with no gene at 0 and no gene of the GFF missing; a zero or a missing gene takes
#               the smallest fitness above 0 in the measured table (gIn() reads a missing gene as fitness 0, so a
#               gene left out of the table would be essential after all)
# in: Rscript gFitness_special.r [../data/input.csv] [haploid|diploid]
#     without a cell type, every cell type of the host template that has a measured table
# out: <dir of gene fitness>/<ref>-gFitness-flat.csv and <ref>-gFitness-full.csv, per cell type
#      (<ref> = the 'ref genome <cell>' value of input.csv before its first '.'. christmasRun.sh writes
#       data/input-xmas1.csv and data/input-xmas2.csv, whose 'gene fitness' line points at these names)
# arg: 0-2 (default: ../data/input.csv, every cell type)
# date: 20261215

argv = commandArgs(T)
if(length(argv) < 1){argv = "../data/input.csv"}

source("func.r")
cElls = if(length(argv) > 1){argv[2]}else{unique(host.0$cell)}
hOst = host.0

for(cl in cElls){
  host.0 = hOst[which(hOst$cell == cl)[1],]
  if(nrow(host.0) == 0 || is.na(host.0$cell)){stop("no host of cell type ", cl, call. = FALSE)}
  fIt = fitFile()
  if(!file.exists(fIt)){
    if(length(argv) > 1){stop("measured gene fitness table ", fIt, " not found: run gFitness.r first", call. = FALSE)}
    cat(date(), ": ", cl, ": no measured table ", fIt, " - skipped\n", sep = ""); next
  }

  ## Every gene of the reference genome (the rows gIn() keeps)
  gFf = gffClean()
  gEne = sort(unique(gFf$locus_tag[which(gFf$type != "region" & !is.na(gFf$locus_tag))]))
  a = read.csv(fIt, header = TRUE)
  mIn = min(a$fitness[a$fitness > 0])

  ## 1 flat: no gene is essential
  f1 = sub("\\.csv$", "-flat.csv", fIt)
  write.csv(data.frame(locus_tag = gEne, fitness = 1), f1, row.names = FALSE, quote = FALSE)

  ## 2 full: every gene present, none at 0
  b = data.frame(locus_tag = gEne, fitness = a$fitness[match(gEne, a$locus_tag)])
  nAdd = sum(is.na(b$fitness)); nZero = sum(b$fitness == 0, na.rm = TRUE)
  b$fitness[is.na(b$fitness) | b$fitness == 0] = mIn
  f2 = sub("\\.csv$", "-full.csv", fIt)
  write.csv(b, f2, row.names = FALSE, quote = FALSE)

  cat(date(), ": ", cl, " genes ", length(gEne), " (measured ", nrow(a), ")\n",
      "  ", f1, ": every gene at fitness 1\n",
      "  ", f2, ": ", nAdd, " genes added and ", nZero, " zeros raised to ", signif(mIn, 4), " (smallest fitness above 0)\n", sep = "")
};rm(cl)
host.0 = hOst
