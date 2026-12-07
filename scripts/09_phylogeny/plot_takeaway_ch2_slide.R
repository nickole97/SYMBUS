#!/usr/bin/env Rscript
# plot_takeaway_ch2_slide.R — Chapter 2 takeaway that opens Chapter 3, as a two-step build (same positions in both).
# Numbers: plot_species_sharing_bars.R (13/24 unnamed, 5 shared); host split ages: Williams et al. 2022.
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
suppressMessages({ library(ggplot2); library(ggtext) })
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
txt <- function(p, x, y, label, size, colour = "grey10", face = "plain", hj = 0)
  p + annotate("richtext", x = x, y = y, label = label, hjust = hj, size = size, colour = colour, fontface = face, family = FONT, fill = NA, label.colour = NA, label.padding = unit(0, "pt"), lineheight = 1.15)
pill <- function(p, x, y, label, fill) txt(p + annotate("point", x = x, y = y, size = 24, colour = fill), x, y, label, 7, "white", "bold", 0.5)
base <- ggplot() + coord_cartesian(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void()
p <- pill(base, 1.05, 6.55, "Ch2", CHAPTER_PAL[["ch2"]])
p <- txt(p, 1.75, 6.55, "Who is there and how are they related?", 8.6, face = "bold")
items <- list(
  list(y = 5.0, head = "New diversity",            body = "13 of 24 species have no GTDB name<br>Only 5 are in both countries"),
  list(y = 3.15, head = "Time since colonization", body = "*Snodgrassella*: ~10 Ma, different species<br>~3 Ma, same species"),
  list(y = 1.3, head = "Co-diversification",       body = "A signal in one clade,<br>not across the genus"))
for (i in items) {
  p <- p + annotate("segment", x = 0.65, xend = 0.65, y = i$y - 0.7, yend = i$y + 0.55, colour = CHAPTER_PAL[["ch2"]], linewidth = 2.5)
  p <- txt(p, 0.95, i$y + 0.33, i$head, 7.2, CHAPTER_PAL[["ch2"]], "bold")
  p <- txt(p, 0.95, i$y - 0.34, i$body, 6.3, "grey15")
}
q <- p + annotate("segment", x = 6.75, xend = 7.75, y = 3.15, yend = 3.15, colour = "grey55", linewidth = 2, arrow = arrow(length = unit(16, "pt"), type = "closed"))
q <- pill(q, 8.7, 5.0, "Ch3", CHAPTER_PAL[["ch3"]])
q <- txt(q, 8.25, 3.15, sprintf("Where the species<br>is the same,<br><span style='color:%s'>are its populations<br>the same too?</span>", CHAPTER_PAL[["ch3"]]), 11, face = "bold")
for (s in list(list(p, "1"), list(q, "2")))
  ggsave(sprintf("~/Desktop/Ch2/New/committee_figures/takeaway_ch2_step%s.png", s[[2]]), s[[1]], width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
