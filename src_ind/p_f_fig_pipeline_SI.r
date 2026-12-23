#!/usr/bin/env Rscript
# p_f_fig_pipeline_SI.r — detailed two-panel overview for the Supplementary Information
#   a  TraDIS2counts Nextflow pipeline, every process with its key settings and output folder,
#      plus the downstream scripts of this repository that turn gene counts into gene fitness w
#   b  transposon ecology model (simulate.r + func.r), every step of one generation
# Companion of p_f_fig_pipeline.r (main-text figure, kept unchanged); same fonts, palette and glyphs.
# Run from src_ind/:  Rscript p_f_fig_pipeline_SI.r [outDir]
# Writes <outDir>/fig_pipeline_SI.pdf (vector) and .png (600 dpi).

suppressMessages({ library(grid); library(ragg) })
args   <- commandArgs(trailingOnly = TRUE)
outDir <- if (length(args) > 0) args[1] else "../res"
FONT   <- "Arial"
W      <- 180; H <- 320  # mm; final height is set from the content (two passes)

# ---- palette (Okabe-Ito), as in p_f_fig_pipeline.r --------------------------------
oi <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", red = "#D55E00", purple = "#CC79A7", grey = "#7F7F7F", black = "#000000")
tint <- function(col, f = 0.82) { m <- grDevices::col2rgb(col) / 255; grDevices::rgb(t(m + (1 - m) * f)) }
INK <- "#222222"; MUTE <- "#6B6B6B"

# ---- helpers (mm, origin bottom-left) -----------------------------------------
mm  <- function(x) unit(x, "native")
arr <- function(l = 1.3) arrow(angle = 22, length = unit(l, "mm"), type = "closed")
path <- function(xs, ys, col = INK, lty = 1, lwd = 0.7, head = TRUE)
  grid.lines(mm(xs), mm(ys), arrow = if (head) arr() else NULL,
             gp = gpar(col = col, fill = col, lwd = lwd, lty = lty, linejoin = "round"))
txt <- function(x, y, lab, size = 5.4, col = INK, face = "plain", hjust = 0.5, vjust = 0.5, lh = 1.18)
  grid.text(lab, mm(x), mm(y), hjust = hjust, vjust = vjust,
            gp = gpar(fontsize = size, col = col, fontface = face, fontfamily = FONT, lineheight = lh))
panelLab <- function(x, y, lab) txt(x, y, lab, size = 10, face = "bold", hjust = 0, vjust = 1)

LH <- 2.62  # mm per body line at 5.4 pt (as rendered by cairo/ragg)
# Process box: numbered badge + bold title, left-aligned body, optional output folder line.
# Returns its geometry so arrows can attach to it.
step <- function(x, top, w, num, title, body = NULL, col = oi["grey"], out = NULL,
                 stack = FALSE, lty = 1, fill = tint(col)) {
  lines <- if (is.null(body)) character(0) else strsplit(body, "\n")[[1]]
  n <- length(lines) + !is.null(out)
  h <- 4.6 + n * LH + 0.9
  y <- top - h / 2
  if (stack) for (k in 2:1)
    grid.roundrect(mm(x + 1.0 * k), mm(y - 1.0 * k), mm(w), mm(h), r = unit(1, "mm"),
                   gp = gpar(fill = tint(col, 0.9), col = col, lwd = 0.5))
  grid.roundrect(mm(x), mm(y), mm(w), mm(h), r = unit(1, "mm"),
                 gp = gpar(fill = fill, col = col, lwd = 0.8, lty = lty))
  l <- x - w / 2
  tx <- l + 1.8
  if (!is.null(num)) {
    grid.circle(mm(l + 2.9), mm(top - 2.5), r = unit(1.65, "mm"), gp = gpar(fill = col, col = NA))
    txt(l + 2.9, top - 2.5, num, size = 4.8, col = "white", face = "bold")
    tx <- l + 5.4
  }
  txt(tx, top - 2.5, title, size = 6, face = "bold", hjust = 0)
  if (length(lines))
    txt(l + 1.8, top - 4.6, paste(lines, collapse = "\n"), hjust = 0, vjust = 1)
  if (!is.null(out))
    txt(l + 1.8, top - 4.6 - length(lines) * LH - 0.05, out, size = 5, col = MUTE, face = "italic",
        hjust = 0, vjust = 1)
  list(x = x, y = y, top = top, bot = top - h, l = l, r = x + w / 2, h = h)
}
doc <- function(x, y, w, h, lab, col = INK, size = 5.4, lty = 1) {  # input / output file
  f <- 1.8
  xs <- c(x - w/2, x + w/2 - f, x + w/2, x + w/2, x - w/2)
  ys <- c(y + h/2, y + h/2, y + h/2 - f, y - h/2, y - h/2)
  grid.polygon(mm(xs), mm(ys), gp = gpar(fill = "white", col = col, lwd = 0.8, lty = lty))
  grid.lines(mm(c(x + w/2 - f, x + w/2 - f, x + w/2)), mm(c(y + h/2, y + h/2 - f, y + h/2 - f)),
             gp = gpar(col = col, lwd = 0.5))
  txt(x, y, lab, size = size)
  list(x = x, y = y, top = y + h/2, bot = y - h/2, l = x - w/2, r = x + w/2)
}
diamond <- function(x, y, w, h, lab, col) {
  grid.polygon(mm(c(x - w/2, x, x + w/2, x)), mm(c(y, y + h/2, y, y - h/2)),
               gp = gpar(fill = "white", col = col, lwd = 0.8))
  txt(x, y, lab, size = 5.4, face = "bold")
  list(x = x, y = y, top = y + h/2, bot = y - h/2, l = x - w/2, r = x + w/2)
}
yn <- function(x, y, lab, hjust = 0) txt(x, y, lab, size = 4.8, col = MUTE, face = "italic", hjust = hjust)
conn <- function(x, y, lab, col = INK) {  # off-page style connector
  grid.circle(mm(x), mm(y), r = unit(1.8, "mm"), gp = gpar(fill = "white", col = col, lwd = 0.8))
  txt(x, y, lab, size = 5.2, face = "bold", col = col)
}
stopMark <- function(x, y, lab = NULL, hjust = 0, dx = 2.2, dy = 0) {
  grid.circle(mm(x), mm(y), r = unit(1.3, "mm"), gp = gpar(fill = INK, col = NA))
  grid.rect(mm(x), mm(y), mm(1.4), mm(0.45), gp = gpar(fill = "white", col = NA))
  if (!is.null(lab)) txt(x + dx, y + dy, lab, size = 5, hjust = hjust)
}
header <- function(x0, x1, y, lab, col) {
  grid.roundrect(mm((x0 + x1)/2), mm(y), mm(x1 - x0), mm(5), r = unit(1, "mm"),
                 gp = gpar(fill = col, col = NA))
  txt((x0 + x1)/2, y, lab, size = 6.4, face = "bold", col = "white")
}

draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
  grid.rect(gp = gpar(fill = "white", col = NA))

  # =============================================================================
  # a  TraDIS2counts
  # =============================================================================
  panelLab(0, H, "a")
  c1 <- 22; c2 <- 68; c3 <- 114; c4 <- 159
  w1 <- 36; w2 <- 44; w3 <- 40; w4 <- 40
  g  <- 3.2            # vertical gap between boxes
  ST <- 2.2            # extra drop below stacked boxes

  # --- inputs ---------------------------------------------------------------
  sd <- step(c1, H - 3, w1, "S1", "satay_download.sh",
             "ENA runs of SATAY (yeast) libraries\nmd5 + read-count checks\nprepends tag GATTCATCAG",
             "#444444", out = "optional; this repository", lty = "22", fill = "white")
  fq <- doc(c2, H - 10, w2 - 2, 9, "reads/<id>/<id>_L*_R1.fastq.gz\ndata/metadata.tsv")
  fa <- doc(c3, H - 10, w3 - 6, 9, "assemblies/<strain>.fasta")
  path(c(sd$r, fq$l), c(fq$y, fq$y), lty = "22")

  # --- read QC (column 1) ---------------------------------------------------
  top1 <- H - 25
  b1 <- step(c1, top1, w1, "1", "SEQKIT_STATS", "reads, bases and lengths per lane",
             oi["sky"], out = "00_summary/", stack = TRUE)
  b2 <- step(c1, b1$bot - g - ST, w1, "2", "FASTQC", "per-lane base quality, adapters",
             oi["sky"], out = "01_raw_read_qc/fastqc/", stack = TRUE)
  b3 <- step(c1, b2$bot - g - ST, w1, "3", "TAG_CHECK",
             "first 10⁵ reads per lane\ntag at read start: exact, ≤ 1 mismatch\n10 commonest 25-bp read starts",
             oi["sky"], out = "01_raw_read_qc/tag_check/", stack = TRUE)
  busY <- H - 20.5
  path(c(fq$l + 4, fq$l + 4, 1.4, 1.4), c(fq$bot, busY, busY, b3$y), head = FALSE)
  for (b in list(b1, b2, b3)) path(c(1.4, b$l), c(b$y, b$y))

  # --- trimming (column 2) --------------------------------------------------
  b4 <- step(c2, top1, w2, "4", "FASTP_TRIM_3PRIME",
             "lanes streamed in, no merged copy\n3′ adapter AGATCGGAAGAGC\n3′ window quality ≥ 20; length ≥ 30 bp\n5′ end (tag) kept; no deduplication",
             oi["blue"], out = "02_trimming/", stack = TRUE)
  path(c(c2, c2), c(fq$bot, b4$top))

  # --- reference + annotation (column 3) ------------------------------------
  b5 <- step(c3, top1, w3, "5", "PREPARE_REFERENCE",
             "headers cut to first word\nnames unique, file-name safe\ncontig length + GC table\noptional native Tn-end search",
             oi["orange"], out = "03_reference/")
  path(c(c3, c3), c(fa$bot, b5$top))
  b6 <- step(c3, b5$bot - g, w3, "6", "BAKTA", "Bakta 1.12.2, database v6.0\ncontig names kept",
             oi["orange"], out = "04_annotation/bakta/")
  path(c(c3, c3), c(b5$bot, b6$top))
  db <- doc(c4, b6$y + 1.5, 26, 6, "Bakta DB v6.0")
  path(c(db$l, b6$r), c(db$y, db$y))
  b7 <- step(c3, b6$bot - g, w3, "7", "EXTRACT_GFF", "GFF3 header + contig checks\nfeature counts by type",
             oi["orange"], out = "04_annotation/gff3/")
  path(c(c3, c3), c(b6$bot, b7$top))
  b8 <- step(c3, b7$bot - g, w3, "8", "SPLIT_EMBL", "one EMBL file per contig\nEMBL ↔ FASTA one-to-one check",
             oi["orange"], out = "04_annotation/embl_per_contig/")
  path(c(b6$r, 136.6, 136.6, b8$r), c(b6$bot + 1.6, b6$bot + 1.6, b8$y, b8$y))

  # --- Bio-Tradis (column 2) ------------------------------------------------
  b9 <- step(c2, b4$bot - g - ST - 2, w2, "9", "BACTERIA_TRADIS",
             "Bio-Tradis 1.4.5; keeps reads starting\nwith tag GATTCATCAG (≤ 1 mismatch)\ntag removed; SMALT, identity y = 1\n-e: multi-mappers placed at random",
             oi["green"], out = "05_bio_tradis/  (BAM, insertion plots)", stack = TRUE)
  path(c(c2, c2), c(b4$bot - ST, b9$top))
  path(c(b5$l, 92, 92, b9$r), c(b5$y, b5$y, b9$y, b9$y))

  # --- mapping + insertion QC (column 1) ------------------------------------
  b10 <- step(c1, b3$bot - g - ST - 3, w1, "10", "BAM_QC",
              "tag-matched %, mapped %\nMAPQ 0 %, 5′-clipped reads", oi["sky"], out = "00_summary/", stack = TRUE)
  b11 <- step(c1, b10$bot - g - ST, w1, "11", "INSERTION_QC",
              "unique insertion sites (UIS)\nbp per UIS; single-read sites\nread share of the 100 busiest sites",
              oi["sky"], out = "06_insertion_sites/", stack = TRUE)
  bx <- 43.2
  path(c(b9$l, bx, bx), c(b9$y + 3, b9$y + 3, b11$y), head = FALSE)
  for (b in list(b10, b11)) path(c(bx, b$r + 2.3), c(b$y, b$y))

  # --- gene counts (columns 2-3) --------------------------------------------
  gTop <- min(b9$bot - ST, b8$bot) - g - 1
  gx <- (c2 - w2/2 + c3 + w3/2) / 2; gw <- (c3 + w3/2) - (c2 - w2/2)
  b12 <- step(gx, gTop, gw, "12", "GENE_INSERT_SITES",
              "tradis_gene_insert_sites -j, looped over contigs; each sample, and all samples of a strain pooled\n3′ 10 % of each gene ignored (trim3 = 0.1)\nper gene: read_count, ins_count (UIS), ins_index = UIS / gene length",
              oi["red"], out = "07_gene_counts/", stack = TRUE)
  path(c(c2, c2), c(b9$bot - ST, b12$top))
  path(c(c3, c3), c(b8$bot, b12$top))
  b13 <- step(c2, b12$bot - g - ST, w2, "13", "ESSENTIALITY",
              "tradis_essentiality.R: two-component\nfit of ins_index→ essential, ambiguous\nskipped if library not saturated",
              oi["red"], out = "08_essentiality/", stack = TRUE)
  b14 <- step(c3, b12$bot - g - ST, w3, "14", "COUNT_MATRIX",
              "gene × sample tables per strain:\nread_count, ins_count, ins_index",
              oi["red"], out = "07_gene_counts/<strain>/")
  path(c(c2, c2), c(b12$bot - ST, b13$top))
  path(c(c3, c3), c(b12$bot - ST, b14$top))

  # --- reports (column 1) ---------------------------------------------------
  b15 <- step(c1, b11$bot - g - ST - 2, w1, "15", "REPORTS",
              "MERGE_TABLES: summary tables\nMULTIQC 1.33: one HTML report\nSOFTWARE_VERSIONS: tools, images",
              oi["purple"], out = "00_summary/, pipeline_info/")
  qx <- 1.4
  path(c(qx, qx), c(b10$y, b15$y), col = oi["grey"], lty = "22", head = FALSE)
  for (b in list(b10, b11)) path(c(b$l, qx), c(b$y, b$y), col = oi["grey"], lty = "22", head = FALSE)
  path(c(qx, b15$l), c(b15$y, b15$y), col = oi["grey"], lty = "22")

  # --- downstream: this repository (column 4) -------------------------------
  txt(c4 - w4/2, gTop + 3, "this repository", size = 5.4, face = "italic", col = MUTE, hjust = 0)
  s2 <- step(c4, gTop, w4, "S2", "Gene counts → tnseq",
             "bacteria: locus_tag, count → tnseq.csv\nyeast: satay_tnseq.sh — SGD genes,\n3′ 10 % trimmed, 16 nuclear\nchromosomes joined, nested genes out",
             "#444444", out = "data/<stem>.csv + .gff", lty = "22", fill = "white")
  path(c(b12$r, s2$l), c(s2$y, s2$y))
  s3 <- step(c4, s2$bot - g, w4, "S3", "gFitness.r",
             "expected = mean density × length\none-sided Poisson test (count < exp.)\nBenjamini–Hochberg adjustment\nw = adjusted P (low = essential)\ncell type: the GFF holding the counts' tags",
             "#444444", out = "data/<ref>-gFitness.csv  (w → panel b)", lty = "22", fill = "white")
  path(c(c4, c4), c(s2$bot, s3$top))

  aBottom <- min(b15$bot, b13$bot - ST, s3$bot)

  # =============================================================================
  # b  transposon model
  # =============================================================================
  bTop <- aBottom - 4
  panelLab(0, bTop, "b")
  hY <- bTop - 7.5
  L  <- c(0, 45, 90, 135); CW <- 41.5
  X  <- L + CW / 2
  header(L[1], L[1] + CW, hY, "Set-up and record", oi["grey"])
  header(L[2], L[2] + CW, hY, "Reproduction", oi["blue"])
  header(L[3], L[3] + CW, hY, "Transposon activity", oi["orange"])
  header(L[4], L[4] + CW, hY, "Recombination", oi["green"])
  t0 <- hY - 4.5; gb <- 2.6

  # --- column 1: set-up + record --------------------------------------------
  in1 <- doc(X[1] - 10.5, t0 - 5.2, 20, 10, "raw/ input.csv, seed.csv,\nscenario.csv.gz,\n*-tpn, *-host", size = 4.6)
  in2 <- doc(X[1] + 10.5, t0 - 5.2, 20, 10, "data/ per cell type:\n<ref>.gff,\n<ref>-gFitness.csv (w)", size = 4.6)
  m1 <- step(X[1], in1$bot - gb, CW, "1", "Load (func.r)",
             "5 arguments: input, seeds, i, scenarios, j\nseed i; scenario j = Tn type(s) × host type\ngenotoxic generations spread evenly")
  path(c(in1$x, in1$x), c(in1$bot, m1$top)); path(c(in2$x, in2$x), c(in2$bot, m1$top))
  m2 <- step(X[1], m1$bot - gb, CW, "2", "Genome (gIn)",
             "cell type's GFF; chromosomes end to end\ncircular; each gene owns the gap in front\nw from <ref>-gFitness.csv; missing w → 0\n(no table: every w = 1); essential scheme:\nstrict | relaxed (below 25th percentile → 0)\n| core (below median → 0)")
  m3 <- step(X[1], m2$bot - gb, CW, "3", "Initial population",
             "genome variants: Tn ~ Poisson(mean), ≥ 1\nrandom sites, never in genes with w < 0.01\nhaploid: copy 1 = copy 0; diploid: two variants\nN hosts; repair rate from host template")
  m4 <- step(X[1], m3$bot - gb - 2.5, CW, "4", "Record generation t",
             "Tn strings, genealogy, recombined genes,\nTn counts, fitness shares, repair rates\nevery plotEvery gen.: tPn--*.rda + (P)\nthat save also resumes a chunked run",
             fill = tint(oi["grey"], 0.86))
  for (p in list(c(m1$bot, m2$top), c(m2$bot, m3$top), c(m3$bot, m4$top))) path(c(X[1], X[1]), p)
  d1 <- diamond(X[1], m4$bot - gb - 4.2, 24, 8.4, "t = G ?", oi["grey"])
  path(c(X[1], X[1]), c(m4$bot, d1$top))
  path(c(d1$r, d1$r + 5.2), c(d1$y, d1$y), col = oi["grey"], lty = "22"); yn(d1$r + 0.6, d1$y + 1.3, "yes")
  stopMark(d1$r + 6.5, d1$y, "end", dx = 2)
  conn(X[1], d1$bot - 4.5, "A"); path(c(X[1], X[1]), c(d1$bot, d1$bot - 2.7)); yn(X[1] + 1.2, d1$bot - 1.2, "no")
  # loop-back connector into Record
  conn(L[1] + 3, m4$top + 1.2, "L"); path(c(L[1] + 4.8, X[1] - 3, X[1] - 3), c(m4$top + 1.2, m4$top + 1.2, m4$top))

  # --- column 2: reproduction ------------------------------------------------
  conn(X[2], t0 - 2, "A")
  r1 <- step(X[2], t0 - 5.5, CW, "5", "Fitness per chromosome copy",
             "per Tn: w of its gene (1 if intergenic)\n− size / genome length × transposonEffect, ≥ 0\nW = product over its Tn (1 without Tn)", oi["blue"])
  path(c(X[2], X[2]), c(t0 - 3.8, r1$top))
  r2 <- step(X[2], r1$bot - gb, CW, "6", "Breaks",
             "unrepaired gap last gen. (tpnFail) → W = 0\nhaploid: both strands lose it at one site\n(double-strand break, no NHEJ) → host W = 0", oi["blue"])
  d2 <- diamond(X[2], r2$bot - gb - 4.2, 24, 8.4, "all W = 0 ?", oi["blue"])
  path(c(X[2], X[2]), c(r1$bot, r2$top)); path(c(X[2], X[2]), c(r2$bot, d2$top))
  path(c(d2$r, d2$r + 5.2), c(d2$y, d2$y), col = oi["grey"], lty = "22"); yn(d2$r + 0.6, d2$y + 1.3, "yes")
  stopMark(d2$r + 6.5, d2$y, NULL)
  txt(d2$r + 6.5, d2$y - 3.4, "host\neliminated", size = 4.8, lh = 1)
  r3 <- step(X[2], d2$bot - gb - 1.5, CW, "7", "Wright–Fisher sampling",
             "share of each of 2N genomes = W / ΣW\nN parents sampled by share (rec.Fitness)\nhaploid: one copy, duplicated; diploid: two", oi["blue"])
  path(c(X[2], X[2]), c(d2$bot, r3$top)); yn(X[2] + 1.2, d2$bot - 0.9, "no")
  r4 <- step(X[2], r3$bot - gb, CW, "8", "Inherit",
             "genealogy: parent genome IDs\nrepair rate = mean of the two parents;\nhAReomH1 evolving: × |N(1, 0.01)|", oi["blue"])
  path(c(X[2], X[2]), c(r3$bot, r4$top))
  conn(X[2], r4$bot - 4.5, "B"); path(c(X[2], X[2]), c(r4$bot, r4$bot - 2.7))

  # --- column 3: transposon activity ----------------------------------------
  conn(X[3], t0 - 2, "B")
  d3 <- diamond(X[3], t0 - 9.5, 24, 8.4, "any Tn left ?", oi["orange"])
  path(c(X[3], X[3]), c(t0 - 3.8, d3$top))
  path(c(d3$r, d3$r + 5.2), c(d3$y, d3$y), col = oi["grey"], lty = "22"); yn(d3$r + 0.6, d3$y + 1.3, "no")
  stopMark(d3$r + 6.5, d3$y, NULL)
  txt(d3$r + 6.5, d3$y - 3.4, "Tn\neliminated", size = 4.8, lh = 1)
  a1 <- step(X[3], d3$bot - gb - 1.5, CW, "9", "Rates",
             "jumpH1, copyH1: fixed | charlesworth\n(÷ host Tn count) | evolving (× |N(1, 0.01)|)\ngenotoxic gen.: jumps silenced or boosted", oi["orange"])
  path(c(X[3], X[3]), c(d3$bot, a1$top)); yn(X[3] + 1.2, d3$bot - 0.9, "yes")
  a2 <- step(X[3], a1$bot - gb, CW, "10", "Draw events (valid Tn only)",
             "jump?, copy? ~ Bernoulli(rate)\nrepair ~ Bernoulli(homologousAutoRecom)\ncopies ~ Poisson(1), ≥ 1", oi["orange"])
  a3 <- step(X[3], a2$bot - gb, CW, "11", "Jump (cut-and-paste)",
             "new site uniform over both copies\nrepaired + template has Tn there → kept\n(haploid: complementary strand always has)\nelse source cleared; unrepaired → tpnFail", oi["orange"])
  a4 <- step(X[3], a3$bot - gb, CW, "12", "Copy (copy-and-paste)",
             "random sites, kept only if copyDir allows\n(both | to terminus | to origin)", oi["orange"])
  a5 <- step(X[3], a4$bot - gb, CW, "13", "Overlap check (tPn.x)",
             "a Tn hit by a later insertion → invalid", oi["orange"])
  for (p in list(c(a1$bot, a2$top), c(a2$bot, a3$top), c(a3$bot, a4$top), c(a4$bot, a5$top)))
    path(c(X[3], X[3]), p)
  conn(X[3], a5$bot - 4.5, "C"); path(c(X[3], X[3]), c(a5$bot, a5$bot - 2.7))

  # --- column 4: recombination + harmonise ----------------------------------
  conn(X[4], t0 - 2, "C")
  RB <- L[4] + CW + 1.4   # skip bus on the right
  d4 <- diamond(X[4], t0 - 9.5, 24, 8.4, "recom > 0 ?", oi["green"])
  path(c(X[4], X[4]), c(t0 - 3.8, d4$top))
  c1b <- step(X[4], d4$bot - gb - 1.5, CW, "14", "Machinery check",
              "skip host if both copies carry an insertion\nin one recombination gene (or its gap)", oi["green"])
  path(c(X[4], X[4]), c(d4$bot, c1b$top)); yn(X[4] + 1.2, d4$bot - 0.9, "yes")
  c2b <- step(X[4], c1b$bot - gb, CW, "15", "Hotspot genes",
              "seeds ~ Poisson(λ), at most 2n genes\nλ = recom × 2n / 5000 × mean gene len.\n× (1 + Tn bp / genome len.) unless switch", oi["green"])
  c3b <- step(X[4], c2b$bot - gb, CW, "16", "Blocks",
              "grow into neighbours while U(0, 1) ≤\nΣ 2^(−distance / 1 kb); circular (gRc.prob)", oi["green"])
  c4b <- step(X[4], c3b$bot - gb, CW, "17", "Donor",
              "haploid: another host and copy; with\nasymmetricRecom its chance falls with the\nlength it carries, else all are equal\ndiploid: own homologue (gene conversion)", oi["green"])
  c5b <- step(X[4], c4b$bot - gb, CW, "18", "Transfer",
              "recipient Tn in block → donor Tn\nbreaks inside the block cleared", oi["green"])
  for (p in list(c(c1b$bot, c2b$top), c(c2b$bot, c3b$top), c(c3b$bot, c4b$top), c(c4b$bot, c5b$top)))
    path(c(X[4], X[4]), p)
  hm <- step(X[4], c5b$bot - gb - 1.2, CW, "19", "Harmonise",
             "merge Tn records; re-check overlaps (tPn.x)", oi["grey"], fill = tint(oi["grey"], 0.86))
  path(c(X[4], X[4]), c(c5b$bot, hm$top))
  path(c(d4$r, RB, RB, hm$r), c(d4$y, d4$y, hm$y, hm$y), col = INK)
  yn(d4$r + 0.6, d4$y + 1.3, "no")
  path(c(c2b$r, RB), c(c2b$y, c2b$y), head = FALSE); yn(c2b$r + 0.2, c2b$y + 1.4, "0", hjust = 0)
  conn(X[4], hm$bot - 4.5, "L"); path(c(X[4], X[4]), c(hm$bot, hm$bot - 2.7))
  txt(X[4] + 3, hm$bot - 4.5, "t + 1", size = 5.4, hjust = 0, face = "bold")

  # --- analysis + end (under columns 2-3) -----------------------------------
  an <- step(X[2], r4$bot - 11, CW, "P", "sim_summary.r (from 4)",
             "genealogy; initial-host lineages\nShannon diversity of fitness shares\nTn copy number; Tn age; genes hit by w\n→ ana--*.pdf, ana--*.rda",
             oi["grey"], lty = "22", fill = "white")
  en <- step(X[3], a5$bot - 11, CW, NULL, "End of run",
             "print warnings; full result = no → keep\n~11 evenly spaced generations, save .rda\nlog: ‘simulation completed’, or ‘simulation\npaused’ at a wall-clock budget (next job\ncarries on from the last save)", INK, fill = "white")
  stopMark(en$r - 2.6, en$top - 2.5, NULL)

  # glyph/shape key, under the lowest element
  low <- min(an$bot, en$bot, hm$bot - 6.3, d1$bot - 6.3)
  ky <- en$bot + 2
  kx <- L[4] + 3
  grid.circle(mm(kx + 1.6), mm(ky), r = unit(1.6, "mm"), gp = gpar(fill = oi["grey"], col = NA))
  txt(kx + 4, ky, "step", size = 5, hjust = 0)
  conn(kx + 13, ky, "A"); txt(kx + 15.5, ky, "connector", size = 5, hjust = 0)
  stopMark(kx + 29, ky, "end", dx = 2)

  popViewport()
  low - 2
}

dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
f <- file.path(outDir, "fig_pipeline_SI")
cairo_pdf(tempfile(fileext = ".pdf"), family = FONT); H <- H - draw(); invisible(dev.off())   # pass 1: trim height to content
cat(sprintf("page: %.0f x %.0f mm\n", W, H))
cairo_pdf(paste0(f, ".pdf"), width = W / 25.4, height = H / 25.4, family = FONT); invisible(draw()); invisible(dev.off())
agg_png(paste0(f, ".png"), width = W, height = H, units = "mm", res = 600); invisible(draw()); invisible(dev.off())
cat("wrote", paste0(f, c(".pdf", ".png")), sep = "\n")
