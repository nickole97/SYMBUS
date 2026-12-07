#!/usr/bin/env Rscript
# plot_phylo_workflow.R — methods slide: how the genus-level trees were built and compared with the host tree.
# Same visual style as her original diagram (white rounded boxes with a coloured underside), two rows (snake layout).
# MAG counts are read from GTDB-Tk; core-ortholog counts are those of the canonical trees (snod_v5, gilli_v3).
suppressMessages({ library(dplyr); library(ggplot2); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
OUT <- "~/Desktop/Ch2/New/committee_figures/phylo_workflow_slide.png"
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
gt <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE)
n_snod <- sum(grepl("g__Snodgrassella;", gt$classification)); n_gill <- sum(grepl("g__Gilliamella;", gt$classification))

PAL <- WORKFLOW_PAL

W <- 2.3; H <- 1.05; X <- c(1.3, 4.8, 8.3, 11.8); Y1 <- 4.6; Y2 <- 1.9
box <- data.frame(
  x = c(X[1], X[2], X[3], X[4], X[4], X[3], X[2], X[1]),
  y = c(Y1, Y1, Y1, Y1, Y2, Y2, Y2, Y2),
  lab = c("MAGs +\nreference genomes", "Predicted\nproteins", "Single-copy\ncore orthologs", "Trimmed\nalignments",
          "Supermatrix", "Bacterial\nphylogenies", "Co-diversification\ntest", "Host\nphylogeny"),
  col = unname(PAL[c("data", "build", "build", "build", "build", "build", "test", "host")]))
rrect <- function(x, y, w, h, r = 0.16, id) {          # rounded rectangle as polygon
  a <- seq(0, pi / 2, length.out = 12); cx <- x + c(1, -1, -1, 1) * (w / 2 - r); cy <- y + c(1, 1, -1, -1) * (h / 2 - r)
  data.frame(px = unlist(lapply(1:4, function(i) cx[i] + r * cos(a + (i - 1) * pi / 2))),
             py = unlist(lapply(1:4, function(i) cy[i] + r * sin(a + (i - 1) * pi / 2))), id = id)
}
under <- bind_rows(lapply(seq_len(nrow(box)), function(i) rrect(box$x[i], box$y[i] - 0.14, W, H, id = i) %>% mutate(col = box$col[i])))
top   <- bind_rows(lapply(seq_len(nrow(box)), function(i) rrect(box$x[i], box$y[i], W, H, id = i)))
g <- 0.1
arr <- rbind(
  data.frame(x = X[1:3] + W / 2 + g, xend = X[2:4] - W / 2 - g, y = Y1, yend = Y1),             # row 1, rightwards
  data.frame(x = X[4], xend = X[4], y = Y1 - H / 2 - 0.25, yend = Y2 + H / 2 + g),              # down
  data.frame(x = X[4:3] - W / 2 - g, xend = X[3:2] + W / 2 + g, y = Y2, yend = Y2),             # row 2, leftwards
  data.frame(x = X[1] + W / 2 + g, xend = X[2] - W / 2 - g, y = Y2, yend = Y2))                 # host -> test
tool <- data.frame(x = c((X[1:3] + X[2:4]) / 2, X[4] + 0.2, (X[4] + X[3]) / 2),
                   y = c(Y1 + 0.22, Y1 + 0.22, Y1 + 0.22, (Y1 + Y2) / 2 - 0.1, Y2 + 0.22),
                   lab = c("Prodigal", "OrthoFinder", "MAFFT\n+ trimAl", "concatenate", "IQ-TREE 2"),
                   hj = c(0.5, 0.5, 0.5, 0, 0.5), vj = c(0, 0, 0, 0.5, 0))
sc <- GENUS_PAL[["Snodgrassella"]]; gc_ <- GENUS_PAL[["Gilliamella"]]
note <- data.frame(
  x = c(X[1], X[3], X[3], X[2], X[1]), y = c(Y1, Y1, Y2, Y2, Y2) - H / 2 - 0.3,
  lab = c(sprintf("<span style='color:%s'>*Snodgrassella*: %d MAGs</span><br><span style='color:%s'>*Gilliamella*: %d MAGs</span>", sc, n_snod, gc_, n_gill),
          sprintf("in ~90 %% of genomes<br><span style='color:%s'>533 genes</span> · <span style='color:%s'>959 genes</span>", sc, gc_),
          "maximum likelihood<br>1,000 ultrafast bootstraps", "Hommola test,<br>node by node", "13 mitochondrial<br>genes"))
p <- ggplot() +
  geom_polygon(data = under, aes(px, py, group = id, fill = col), colour = "grey10", linewidth = 0.6) +
  geom_polygon(data = top, aes(px, py, group = id), fill = "white", colour = "grey10", linewidth = 0.6) +
  geom_text(data = box, aes(x, y, label = lab), family = FONT, fontface = "bold", size = 5.6, lineheight = 0.95) +
  geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.9, colour = "grey10", arrow = arrow(length = unit(8, "pt"), type = "closed")) +
  geom_text(data = tool, aes(x, y, label = lab, hjust = hj, vjust = vj), family = FONT, fontface = "bold", size = 4.4, colour = "grey20", lineheight = 0.95) +
  geom_richtext(data = note, aes(x, y, label = lab), vjust = 1, family = FONT, size = 4.2, colour = "grey30", fill = NA, label.colour = NA, lineheight = 1.15) +
  scale_fill_identity() + coord_fixed(xlim = c(0, 13.4), ylim = c(0.15, 5.3), expand = FALSE) + theme_void()
ggsave(OUT, p, width = 13.33, height = 5.15, dpi = 220, bg = "white", device = ragg::agg_png)
message("Saved ", OUT)
