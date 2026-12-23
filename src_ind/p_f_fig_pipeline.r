#!/usr/bin/env Rscript
# p_f_fig_pipeline.r — two-panel overview figure
#   a  TraDIS2counts Nextflow pipeline (raw Tn-seq reads -> gene counts -> gene fitness)
#   b  transposon ecology model (simulate.r), one generation as a cycle
# Run from src_ind/:  Rscript p_f_fig_pipeline.r [outDir]
# Writes <outDir>/fig_pipeline.pdf (vector, fonts embedded by cairo) and .png (600 dpi).
# Colours: Okabe & Ito (2008) colour-blind-safe palette. Font: Arial (sans serif).

suppressMessages({ library(grid); library(ragg) })
args   <- commandArgs(trailingOnly = TRUE)
outDir <- if (length(args) > 0) args[1] else "../res"
FONT   <- "Arial"
W      <- 180; H <- 132  # mm, double-column journal width

# ---- palette (Okabe-Ito) ----------------------------------------------------
oi <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", red = "#D55E00", purple = "#CC79A7", grey = "#7F7F7F", black = "#000000")
tint <- function(col, f = 0.82) {  # mix with white for box fills
  m <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(m + (1 - m) * f))
}
INK <- "#222222"

# ---- drawing helpers (all coordinates in mm, origin bottom-left) -------------
mm <- function(x) unit(x, "native")
box <- function(x, y, w, h, lab, col = oi["grey"], stack = FALSE, face = "plain",
                size = 6.5, fill = tint(col), r = 1.2, lty = 1, txtcol = INK) {
  if (stack) for (k in 2:1)  # stacked shadows = one task per sample
    grid.roundrect(mm(x + 1.1 * k), mm(y - 1.1 * k), mm(w), mm(h), r = unit(r, "mm"),
                   gp = gpar(fill = tint(col, 0.9), col = col, lwd = 0.6))
  grid.roundrect(mm(x), mm(y), mm(w), mm(h), r = unit(r, "mm"),
                 gp = gpar(fill = fill, col = col, lwd = 0.9, lty = lty))
  if (!is.null(lab))
    grid.text(lab, mm(x), mm(y), gp = gpar(fontsize = size, fontface = face, col = txtcol,
                                            fontfamily = FONT, lineheight = 0.95))
}
doc <- function(x, y, w, h, lab, col = INK) {  # input file: folded-corner sheet
  f <- 2
  xs <- c(x - w/2, x + w/2 - f, x + w/2, x + w/2, x - w/2)
  ys <- c(y + h/2, y + h/2, y + h/2 - f, y - h/2, y - h/2)
  grid.polygon(mm(xs), mm(ys), gp = gpar(fill = "white", col = col, lwd = 0.9))
  grid.lines(mm(c(x + w/2 - f, x + w/2 - f, x + w/2)), mm(c(y + h/2, y + h/2 - f, y + h/2 - f)),
             gp = gpar(col = col, lwd = 0.6))
  grid.text(lab, mm(x), mm(y), gp = gpar(fontsize = 6.5, col = INK, fontfamily = FONT))
}
arr <- arrow(angle = 22, length = unit(1.4, "mm"), type = "closed")
path <- function(xs, ys, col = INK, lty = 1, lwd = 0.8, head = TRUE)
  grid.lines(mm(xs), mm(ys), arrow = if (head) arr else NULL,
             gp = gpar(col = col, fill = col, lwd = lwd, lty = lty, linejoin = "round"))
txt <- function(x, y, lab, size = 6, col = INK, face = "plain", hjust = 0.5, vjust = 0.5, rot = 0)
  grid.text(lab, mm(x), mm(y), hjust = hjust, vjust = vjust, rot = rot,
            gp = gpar(fontsize = size, col = col, fontface = face, fontfamily = FONT))
panelLab <- function(x, y, lab) txt(x, y, lab, size = 10, face = "bold", hjust = 0, vjust = 1)

# glyph primitives for panel b: chromosome bar, gene block, transposon (Tn) triangle
chrom <- function(x0, x1, y, col = "#B5B5B5", lwd = 2.6)
  grid.segments(mm(x0), mm(y), mm(x1), mm(y), gp = gpar(col = col, lwd = lwd, lineend = "butt"))
gene <- function(x0, x1, y, col = "#5A5A5A")
  grid.rect(mm((x0 + x1)/2), mm(y), mm(x1 - x0), mm(0.95), gp = gpar(fill = col, col = NA))
tn <- function(x, y, col = oi["red"], fill = col, s = 1.5, lty = 1)
  grid.polygon(mm(c(x - s/2, x + s/2, x)), mm(c(y + 0.55, y + 0.55, y + 0.55 + s * 0.95)),
               gp = gpar(fill = fill, col = col, lwd = 0.6, lty = lty))
curveArr <- function(x0, y0, x1, y1, curv = -0.6, col = INK, lty = 1, lwd = 0.8, head = TRUE)
  grid.curve(mm(x0), mm(y0), mm(x1), mm(y1), curvature = curv, square = FALSE, ncp = 12,
             arrow = if (head) arrow(angle = 22, length = unit(1.2, "mm"), type = "closed") else NULL,
             gp = gpar(col = col, fill = col, lwd = lwd, lty = lty))
stopMark <- function(x, y, lab, hjust = 0.5, dx = 0, dy = -2.6) {  # model end point
  grid.circle(mm(x), mm(y), r = unit(1.3, "mm"), gp = gpar(fill = INK, col = NA))
  grid.rect(mm(x), mm(y), mm(1.4), mm(0.45), gp = gpar(fill = "white", col = NA))
  txt(x + dx, y + dy, lab, size = 5.8, hjust = hjust)
}

draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H)))
  grid.rect(gp = gpar(fill = "white", col = NA))

  # =========================== a  TraDIS2counts ===============================
  panelLab(0, H - 0.5, "a")
  Q <- 12; R <- 38; Fc <- 72; bw <- 24; bh <- 9
  yIn <- 121; y1 <- 105; y2 <- 89; y3 <- 73; y4 <- 55; y5 <- 37; y6 <- 18

  # inputs
  doc(R, yIn, 18, 8, "FASTQ"); doc(Fc, yIn, 18, 8, "FASTA")
  path(c(R, R), c(yIn - 4, y1 + bh/2 + 1.1))                       # reads -> fastp
  path(c(R - 9, Q, Q), c(yIn, yIn, y1 + 7 + 0.2))                  # reads -> QC
  path(c(Fc, Fc), c(yIn - 4, y1 + bh/2))                           # fasta -> prep

  # read QC (per sample), trimming, reference
  box(Q, y1, 20, 14, "SeqKit\nFastQC\nTag check", oi["sky"], stack = TRUE)
  box(R, y1, bw, bh, "fastp\n3′ trim", oi["blue"], stack = TRUE)
  box(Fc, y1, bw, bh, "Reference\nprep", oi["orange"])
  box(Fc, y2, bw, bh, "Bakta", oi["orange"], face = "bold")
  box(Fc, y3, bw, bh, "EMBL / GFF3", oi["orange"])
  path(c(Fc, Fc), c(y1 - bh/2, y2 + bh/2))
  path(c(Fc, Fc), c(y2 - bh/2, y3 + bh/2))

  # Bio-Tradis mapping (per sample)
  box(R, y3, bw, 11, "Bio-Tradis\ntag filter\nSMALT map", oi["green"], stack = TRUE)
  path(c(R, R), c(y1 - bh/2 - 2.2, y3 + 5.5))                      # fastp -> Bio-Tradis
  path(c(Fc - bw/2, 55, 55, R + bw/2 + 0.1), c(y1, y1, y3, y3))     # ref -> Bio-Tradis

  # mapping / insertion QC
  box(Q, y4, 20, bh, "BAM QC\nInsertion QC", oi["sky"], stack = TRUE)
  path(c(R - bw/2, Q + 4, Q + 4), c(y3, y3, y4 + bh/2 + 0.1))

  # gene-level counts (per sample + pooled per strain)
  gx <- (R + Fc) / 2; gw <- Fc - R + bw
  box(gx, y4, gw, bh, "Insertions per gene", oi["red"], stack = TRUE, face = "bold")
  path(c(R, R), c(y3 - 5.5 - 2.2, y4 + bh/2))
  path(c(Fc, Fc), c(y3 - bh/2, y4 + bh/2))

  box(R, y5, bw, bh, "Essentiality", oi["red"], stack = TRUE)
  box(Fc, y5, bw, bh, "Gene × sample\nmatrix", oi["red"])
  path(c(R, R), c(y4 - bh/2 - 2.2, y5 + bh/2))
  path(c(Fc, Fc), c(y4 - bh/2 - 2.2, y5 + bh/2))

  # reports: QC outputs collected by MultiQC (dashed = report, not data)
  box(Q, y6, 20, bh, "MultiQC", oi["purple"], face = "bold")
  path(c(Q - 5, Q - 5), c(y1 - 7 - 2.2, y4 + bh/2 + 0.2), col = oi["grey"], lty = "22", head = FALSE)
  path(c(Q - 5, Q - 5), c(y4 - bh/2 - 2.2, y6 + bh/2), col = oi["grey"], lty = "22")

  # hand-over to the model: gene fitness w
  box(Fc, y6, bw, bh, "gFitness.r", "#444444", fill = "white", face = "bold")
  path(c(Fc, Fc), c(y5 - bh/2, y6 + bh/2))

  # =========================== b  transposon model ============================
  ox <- 96                                   # panel b x-offset
  X  <- function(x) ox + x
  panelLab(X(-2), H - 0.5, "b")

  # model inputs; w arrives from panel a
  doc(X(12), yIn, 14, 8, "w"); doc(X(42), yIn, 14, 8, "GFF"); doc(X(72), yIn, 16, 8, "θ")
  path(c(Fc + bw/2, 89, 89, X(12) - 7 - 0.2), c(y6, y6, yIn, yIn), lwd = 0.9)
  # initial population
  ipY <- 102; ipH <- 15
  for (s in c(12, 42, 72)) path(c(X(s), X(s), X(s)), c(yIn - 4, yIn - 5, ipY + ipH/2))
  box(X(42), ipY, 84, ipH, NULL, oi["grey"], fill = "#F4F4F4")
  # three hosts, each with chromosome copies 0 and 1
  hostGlyph <- function(cx, cy, tpos0, tpos1, dip = FALSE) {
    grid.roundrect(mm(cx), mm(cy), mm(20), mm(9), r = unit(2.5, "mm"),
                   gp = gpar(fill = "white", col = "#9A9A9A", lwd = 0.6))
    for (k in 0:1) {
      yy <- cy + 1.6 - k * 3.6
      chrom(cx - 8, cx + 8, yy)
      gene(cx - 6, cx - 3, yy); gene(cx + 1, cx + 5, yy)
      for (p in list(tpos0, tpos1)[[k + 1]]) tn(cx + p, yy)
    }
  }
  hostGlyph(X(14), ipY, c(-4.5, 3), c(-4.5, 3))
  hostGlyph(X(38), ipY, c(-1), c(-1))
  hostGlyph(X(62), ipY, c(-6, 2.5, 6), c(-6, 2.5, 6))
  txt(X(80), ipY, "× N", size = 7)

  # generation cycle: Record (top) -> Reproduction (right) -> Tn activity (bottom)
  #                   -> Recombination (left) -> Record
  cx <- 42; cy <- 51
  sw <- 30; sh <- 21
  P <- list(rec = c(cx, 80), rep = c(69, cy), act = c(cx, 22), rcb = c(15, cy))
  stage <- function(p, title, col) {
    box(X(p[1]), p[2], sw, sh, NULL, col)
    txt(X(p[1]), p[2] + sh/2 - 2.8, title, size = 6.6, face = "bold")
  }
  path(c(X(42), X(42)), c(ipY - ipH/2, P$rec[2] + sh/2))

  # Record
  stage(P$rec, "Record", oi["grey"])
  rx <- X(P$rec[1]); ry <- P$rec[2] - 2.5
  grid.lines(mm(c(rx - 9, rx - 9, rx + 9)), mm(c(ry + 5, ry - 5, ry - 5)),
             gp = gpar(col = INK, lwd = 0.6))
  grid.lines(mm(rx - 9 + c(0, 3, 6, 9, 12, 15, 18)), mm(ry - 5 + c(1.5, 2.2, 4.4, 5.1, 7.3, 8.2, 9.2)),
             gp = gpar(col = oi["red"], lwd = 1))
  grid.lines(mm(rx - 9 + c(0, 3, 6, 9, 12, 15, 18)), mm(ry - 5 + c(6, 5.2, 5.6, 4.3, 3.8, 3.9, 3.1)),
             gp = gpar(col = oi["blue"], lwd = 1, lty = "22"))
  txt(rx + 9, ry - 6.3, "t", size = 5.8, hjust = 1)

  # Reproduction (Wright-Fisher, fitness-proportional)
  stage(P$rep, "Reproduction", oi["blue"])
  qx <- X(P$rep[1]); qy <- P$rep[2] - 1
  chrom(qx - 11, qx + 11, qy + 2.6); gene(qx - 6, qx + 1, qy + 2.6); tn(qx - 2.5, qy + 2.6)
  txt(qx - 8.5, qy + 4.3, "w", size = 5.8, face = "italic")
  txt(qx, qy - 3.6, expression(italic(W) == prod(italic(w)[g], g)), size = 6.2)

  # Transposon activity: jump (cut-and-paste) and copy
  stage(P$act, "Transposon", oi["orange"])
  ax <- X(P$act[1]); ay <- P$act[2]
  y_j <- ay - 1; y_c <- ay - 7
  # jump: the source site drawn with a gap (a diploid whose template holds nothing there keeps the gap; a prokaryote repairs from the complementary strand, which always carries the element)
  chrom(ax - 7.5, ax - 3.5, y_j); chrom(ax - 2.5, ax + 13, y_j)
  tn(ax - 3, y_j, col = oi["red"], fill = NA, lty = "22")
  tn(ax + 8.5, y_j)
  curveArr(ax - 2.2, y_j + 2.4, ax + 7.9, y_j + 2.4, curv = -0.45)
  txt(ax - 8.3, y_j + 0.2, "jump", size = 5.4, hjust = 1, col = oi["grey"])
  # copy: source keeps it
  chrom(ax - 7.5, ax + 13, y_c)
  tn(ax - 3, y_c); tn(ax + 8.5, y_c)
  curveArr(ax - 2.2, y_c + 2.4, ax + 7.9, y_c + 2.4, curv = -0.45, lty = "22")
  txt(ax - 8.3, y_c + 0.2, "copy", size = 5.4, hjust = 1, col = oi["grey"])

  # Recombination: donor block replaces recipient's segment
  stage(P$rcb, "Recombination", oi["green"])
  bx <- X(P$rcb[1]); by <- P$rcb[2] - 2
  grid.rect(mm(bx + 1.5), mm(by - 1.5), mm(9), mm(9.4),
            gp = gpar(fill = tint(oi["green"], 0.55), col = NA))
  chrom(bx - 11, bx + 11, by + 1.8)                    # recipient
  chrom(bx - 11, bx + 11, by - 4.6, col = "#D0D0D0")   # donor
  tn(bx - 7.5, by + 1.8); tn(bx + 2.8, by + 1.8, col = oi["red"], fill = NA, lty = "22")
  tn(bx + 0.2, by - 4.6)
  path(c(bx + 0.2, bx + 0.2), c(by - 2.4, by + 1.4), lwd = 0.7)

  # cycle arrows (clockwise)
  curveArr(X(P$rec[1] + sw/2 + 0.5), P$rec[2], X(P$rep[1]), P$rep[2] + sh/2 + 0.5, curv = -0.45, lwd = 1)
  curveArr(X(P$rep[1]), P$rep[2] - sh/2 - 0.5, X(P$act[1] + sw/2 + 0.5), P$act[2], curv = -0.45, lwd = 1)
  curveArr(X(P$act[1] - sw/2 - 0.5), P$act[2], X(P$rcb[1]), P$rcb[2] - sh/2 - 0.5, curv = -0.45, lwd = 1)
  curveArr(X(P$rcb[1]), P$rcb[2] + sh/2 + 0.5, X(P$rec[1] - sw/2 - 0.5), P$rec[2], curv = -0.45, lwd = 1)
  txt(X(cx), cy + 1.5, "t → t + 1", size = 7, face = "bold")
  txt(X(cx), cy - 3, "N constant", size = 5.6, col = oi["grey"])

  # end points
  path(c(X(P$rec[1] + sw/2), X(74.3)), c(P$rec[2] + 5, P$rec[2] + 5), col = oi["grey"], lty = "22")
  stopMark(X(76), P$rec[2] + 5, "t = G")
  path(c(X(P$rep[1] + 8), X(P$rep[1] + 8)), c(P$rep[2] - sh/2, 31), col = oi["grey"], lty = "22")
  stopMark(X(P$rep[1] + 8), 29.3, expression(paste("all ", italic(W) == 0)), dy = -2.8)
  path(c(X(P$act[1] + sw/2), X(73.5)), c(P$act[2] - 6, P$act[2] - 6), col = oi["grey"], lty = "22")
  stopMark(X(75.2), P$act[2] - 6, "no Tn", dy = -2.6)

  # glyph key
  ky <- 7
  chrom(X(0), X(6), ky); txt(X(7), ky, "chromosome", size = 5.6, hjust = 0)
  gene(X(24), X(28), ky); txt(X(29), ky, "gene", size = 5.6, hjust = 0)
  tn(X(37), ky - 1.1); txt(X(39), ky, "Tn", size = 5.6, hjust = 0)
  tn(X(46), ky - 1.1, fill = NA, lty = "22"); txt(X(48), ky, "lost", size = 5.6, hjust = 0)

  popViewport()
}

dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
f <- file.path(outDir, "fig_pipeline")
cairo_pdf(paste0(f, ".pdf"), width = W / 25.4, height = H / 25.4, family = FONT); draw(); invisible(dev.off())
agg_png(paste0(f, ".png"), width = W, height = H, units = "mm", res = 600); draw(); invisible(dev.off())
cat("wrote", paste0(f, c(".pdf", ".png")), sep = "\n")
