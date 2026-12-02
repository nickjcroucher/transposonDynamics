#!/bin/env Rscript
# author: ph-u
# script: pfam_analysis.r
# desc: pfam CL0219 domain analysis
# in: Rscript pfam_analysis.r
# out: <stdout>
# arg: 0
# date: 20261123

# BSUB -G ph17g
# BSUB -o ../work/pfam-%J-%I.o
# BSUB -e ../work/pfam-%J-%I.e
# BSUB -q normal
# BSUB -M 50000
# BSUB -R "select[mem>50000] rusage[mem=50000] span[hosts=1]"
# BSUB -J "pfam"

##### env #####
src.url = "https://raw.githubusercontent.com/ph-u/snippet_ph-u/refs/heads/master/"
source(paste0(src.url, "eta.r"))
suppressPackageStartupMessages(library(arrow))
suppressPackageStartupMessages(library(dplyr))
library(ggplot2)

##### data import #####
cat(date(),": Data import\n")
if(!file.exists("../pfam-data/fileIn.rda")){
  f0 = list.files("../CL0219-pfam/scripts/tables/", full.names = TRUE)
  d.clan_families = read.table(f0[grep("clan_families", f0)], sep = "\t", header = TRUE) # 8.6 KB
  d.proteome_citations = read.table(f0[grep("proteome_citations", f0)], sep = "\t", comment.char = "", quote = "", header = TRUE) # 36 MB
  d.proteomes = read.table(f0[grep("proteomes", f0)], sep = "\t", comment.char = "", quote = "", header = TRUE) # 153 MB
  d.taxonomy_lineage = read.table(f0[grep("taxonomy_lineage", f0)], sep = "\t", comment.char = "", quote = "", header = TRUE) # 36 MB
  d.matches = read.delim(gzfile(f0[grep("matches", f0)])) # 14 MB
  d.protein_proteome = read.delim(gzfile(f0[grep("protein_proteome", f0)])) # 9.8 MB

  ##### Metadata export #####
  if(!file.exists("../pfam-data/acc.txt")){
    write.table(unique(d.proteomes$genome_assembly), "../pfam-data/acc.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
  }

  ##### NCBI metadata import #####
  cat(date(),": Data (parquet format metadata) import\n")
  # d.meta = read.table("../pfam-data/ncbi_metadata/assembly_metadata.tsv", sep = "\t", comment.char = "", quote = "", header = TRUE, fill = TRUE) # 41 GB, terminated
  if(!dir.exists("../pfam-data/metadata_parquet")){
    d.meta = open_dataset("../pfam-data/ncbi_metadata/assembly_data_report.jsonl", format = "json")
    write_dataset(d.meta, "../pfam-data/metadata_parquet", format = "parquet")
  }
  d.meta = open_dataset("../pfam-data/metadata_parquet")

  ## Get field names
  field_paths <- function(type, path) {
    if (inherits(type, "StructType")) {
      unlist(lapply(names(type), function(nm)
        field_paths(type$GetFieldByName(nm)$type, paste0(path, "$", nm))))
    } else if (inherits(type, "ListType")) {
      field_paths(type$value_type, paste0(path, "[]"))   # [] marks a repeated (list) field
    } else {
      sprintf("%s <%s>", path, type$ToString())
    }
  }

  sch   <- d.meta$schema
  paths <- unlist(lapply(names(sch), function(nm) field_paths(sch$GetFieldByName(nm)$type, nm)))

  #length(paths)        # number of fields
  #writeLines(paths)    # e.g. assemblyInfo$biosample$geoLocName <string>
  #grep("geo|isolation|paired", paths, value = TRUE, ignore.case = TRUE)   # search

  cat(date(),": Parquet data import\n")
  m <- d.meta |>
    transmute(
      accession       = accession,
      pairedAccession = assembly_info$paired_assembly$accession,
      taxid           = assembly_info$biosample$description$organism$tax_id,
      organismName    = assembly_info$biosample$description$organism$organism_name,
      host            = assembly_info$biosample$host,
      hostDisease     = assembly_info$biosample$host_disease,
      geoLocName      = assembly_info$biosample$geo_loc_name,
      isolate         = assembly_info$biosample$isolate,
      isolationSource = assembly_info$biosample$isolation_source,
      srcType         = assembly_info$biosample$source_type,
      cultivar        = assembly_info$biosample$cultivar
    ) |> collect()

  # first matching attribute value per assembly (NA if absent)
  # pick_attr <- function(a, keys) {
  #   if (is.null(a) || NROW(a) == 0) return(NA_character_)
  #   v <- a$value[a$name %in% keys]
  #   if (length(v)) v[1] else NA_character_
  # }

  #cat(date(),": Parquet data extraction\n")
  #m <- data.frame(
  #  GCA             = ifelse(startsWith(m$accession, "GCA_"), m$accession, m$pairedAccession),
  #  GCF             = ifelse(startsWith(m$accession, "GCF_"), m$accession, m$pairedAccession),
  #  country         = trimws(sub(":.*$", "", m$geoLocName)),
  #  sample_source   = m$isolationSource,
  #  sampling_method = vapply(m$attrs, pick_attr, character(1), keys = c("collection_method", "samp_collect_method", "samp_collect_device"))
  #)
  save(d.clan_families, d.proteome_citations, d.proteomes, d.taxonomy_lineage, d.matches, d.protein_proteome, d.meta, sch, paths, m, file = "../pfam-data/fileIn.rda", compress = "xz")
}
load("../pfam-data/fileIn.rda")
d.cat = read.csv("../pfam-data/CL0219_category.csv", header = FALSE)
colnames(d.cat) = c("pfam_acc", "GPT", "Claude")

## Data merging
cat(date(),": Data merging\n")
d0 = unique(as.data.frame(m[,c(1,3,7,9,10)]));rm(m)
d0$upid = d.proteomes$upid[match(d0$accession, d.proteomes$genome_assembly)]
d0$protein_count = d.proteomes$protein_count[match(d0$accession, d.proteomes$genome_assembly)]; rm(d.proteomes)

d.protein_proteome = d.protein_proteome[which(d.protein_proteome$pfam_acc %in% d.cat[,1]),-(4:6)]
d.protein_proteome$GPT = d.cat$GPT[match(d.protein_proteome$pfam_acc, d.cat$pfam_acc)]
d1 = as.data.frame(table(d.protein_proteome[,c(3,5)])); rm(d.protein_proteome)

for(i in seq_len(length(unique(d.cat[,2])))){
  d0[,unique(d.cat[,2])[i]] = d1$Freq[match(paste(d0$upid,unique(d.cat[,2])[i]), paste(d1$upid,d1$GPT))]
  d0[is.na(d0[,unique(d.cat[,2])[i]]),unique(d.cat[,2])[i]] = 0
};rm(i,d1)
d0 = d0[which(d0$protein_count >= 500),]

# d0 = d.protein_proteome[which(d.protein_proteome$pfam_acc %in% d.cat[,1]),-(4:6)]; rm(d.protein_proteome)
# d0 = merge(d0, d.cat[,-3], all.x = TRUE); rm(d.cat)
# d0 = merge(d0, d.clan_families[-c(2,4)], all.x = TRUE); rm(d.clan_families)
# d0 = merge(d0, d.proteome_citations[-c(3,5,6)], all.x = TRUE); rm(d.proteome_citations)
# d0 = merge(d0, d.proteomes, all.x = TRUE); rm(d.proteomes)
# d0 = merge(d0, d.taxonomy_lineage, all.x = TRUE); rm(d.taxonomy_lineage)
# d0 = merge(d0, d.matches, all.x = TRUE); rm(d.matches)
# colnames(m)[1] = "genome_assembly"
# d0 = merge(d0, m, all.x = TRUE); rm(m)
# d0 = d0[which(d0$genome_assembly!=""),]
#
# cat(date(),": Geolocation mapping\n")
# d.name = strsplit(d0$geoLocName, ":")
# t.ori = Sys.time()
# for(i in seq_len(length(d.name))){
#   cat(eTa(t.ori, i, length(d.name), ""), "     \r")
#   d0$geoLocName[i] = d.name[[i]][1]
# };rm(i,d.name);cat("\n")

cat(date(),": Superkingdom mapping\n")
d0$superkingdom = d.taxonomy_lineage$superkingdom[match(d0$taxid, d.taxonomy_lineage$taxon_id)]
d0$superkingdom[d0$superkingdom==""] = NA
d0 = d0[!is.na(d0$superkingdom),]
d0$superkingdom[d0$superkingdom %in% c("Bacteria", "Archaea")] = "Prokaryotes"

d0[,9] = d0[,9]/d0[,7]
d0[,8] = d0[,8]/d0[,7]
colnames(d0) = gsub(" ", "_", colnames(d0))

# d0$protein_count = 1/d0$protein_count
# d1 = aggregate(protein_count ~ organism_id + protein + GPT + superkingdom, data = d0, FUN = sum)

##### Protein distribution by taxonomy & domain identity #####
d1 = suppressWarnings(data.frame(d0[,-c(8:9)], type = rep(unique(d.cat[,2]), each = nrow(d0)), ratio = c(d0[,8], d0[,9])))
d2 = aggregate(ratio ~ superkingdom + type, data = d1, FUN = sum)
x0 = matrix(d2[,3], nrow = length(unique(d2$superkingdom))); row.names(x0) = unique(d2$superkingdom); colnames(x0) = unique(d2$GPT)
print(x0);print(chisq.test(x0))

g0 = ggplot(data = d1, aes(x = type, y = ratio, fill = superkingdom)) +
  geom_violin(position="dodge", alpha=0.5) +
  scale_y_continuous(trans = "log10") +
  theme_bw()  +
  xlab("Domain Identity") +
  ylab("Aggregated domain count normalized by proteome size")
ggsave("../pfam-data/pfam-violin.jpeg", plot = g0, width = 14, height = 14, units = "cm")

print(pairwise.wilcox.test(d1$protein_count, paste(d1$superkingdom, d1$GPT), p.adjust.method = "BH"))

save(d0, d1, x0, d.meta, d.taxonomy_lineage, file = "../pfam-data/dataMerge.rda", compress = "xz")
d.high = d0[which(d0$Transposase >= .1 | d0$Reverse_transcriptase >= .1),]
write.csv(d.high, "../pfam-data/20261202_highDensity.csv", row.names = F, quote = T)

cat(date(),": Done\n")
