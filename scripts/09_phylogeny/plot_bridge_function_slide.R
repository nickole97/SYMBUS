#!/usr/bin/env Rscript
# plot_bridge_function_slide.R — transition from strain populations to function (same style as the Ch2 takeaway).
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
suppressMessages(library(ggplot2))
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
acc <- CHAPTER_PAL[["ch3"]]
txt <- function(p, x, y, label, size, colour = "grey10", face = "plain", parse = FALSE)
  p + annotate("text", x = x, y = y, label = label, hjust = 0, size = size, colour = colour, fontface = face, family = FONT, parse = parse, lineheight = 1.05)
p <- ggplot() + coord_cartesian(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void()
p <- txt(p, 0.8, 6.2, 'italic("Snodgrassella")*bold(" populations differ between hosts and countries.")', 9.8, parse = TRUE)
p <- txt(p, 0.8, 5.15, "But do these bacteria also differ in what they can do?", 10.4, acc, "bold")
p <- txt(p, 0.8, 3.95, "To find out, I am analyzing:", 7.6, "grey25")
cols <- list(list(x = 0.8, head = "Gene functions", tool = "KofamScan"), list(x = 5.0, head = "Metabolic pathways", tool = "MinPath"),
             list(x = 9.2, head = "Carbohydrate enzymes", tool = "dbCAN"))
for (k in cols) {
  p <- p + annotate("segment", x = k$x, xend = k$x + 3.4, y = 3.25, yend = 3.25, colour = acc, linewidth = 2.5)
  p <- txt(p, k$x, 2.75, k$head, 7.6, face = "bold")
  p <- txt(p, k$x, 2.2, k$tool, 6.2, "grey45")
}
p <- txt(p, 0.8, 0.75, 'plain("In progress. A first look, comparing ")*italic("Snodgrassella")*plain(" lineages:")', 6.4, "grey25", parse = TRUE)
ggsave("~/Desktop/Ch2/New/committee_figures/bridge_function_slide.png", p, width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
