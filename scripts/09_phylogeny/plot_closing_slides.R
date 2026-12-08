#!/usr/bin/env Rscript
# plot_closing_slides.R — closing slides with the layout of slide 5: questions (5) -> answers (25) -> next steps (26).
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
suppressMessages(library(ggplot2))
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
txt <- function(x, y, label, size, colour = "grey25", face = "plain")
  annotate("text", x = x, y = y, label = label, hjust = 0, size = size, colour = colour, fontface = face, family = FONT, parse = grepl("italic\\(", label))
slide <- function(file, title, cells, footer = NULL, note = NULL) {
  p <- ggplot() + coord_cartesian(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void() + txt(0.55, 6.85, title, 10, "grey5", "bold")
  cols <- list(list(x = 0.55, ch = "Chapter 2", col = CHAPTER_PAL[["ch2"]]), list(x = 7.0, ch = "Chapter 3", col = CHAPTER_PAL[["ch3"]]))
  for (k in cols) p <- p + txt(k$x, 5.95, k$ch, 6.4, k$col, "bold") + annotate("segment", x = k$x, xend = k$x + 5.8, y = 5.6, yend = 5.6, colour = k$col, linewidth = 1.8)
  for (cl in cells) { p <- p + txt(cl$x, cl$y, cl$head, 7.6, "grey10", "bold")
    for (i in seq_along(cl$lines)) p <- p + txt(cl$x, cl$y - 0.12 - 0.42 * i, cl$lines[i], 6.2) }
  if (!is.null(note)) p <- p + txt(0.55, 1.2, note, 7.6, "grey10", "bold")
  if (!is.null(footer)) { p <- p + annotate("rect", xmin = 0.55, xmax = 12.8, ymin = 0.4, ymax = 1.45, fill = "grey95")
    p <- p + txt(0.85, 1.12, footer[1], 6.2, "grey10") + txt(0.85, 0.72, footer[2], 6.2, "grey10", "bold") }
  ggsave(file, p, width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
}
cell <- function(x, y, head, ...) list(x = x, y = y, head = head, lines = c(...))
OUT <- "~/Desktop/Ch2/New/committee_figures/"
slide(paste0(OUT, "closing_25_learned.png"), "What have I learned so far?", list(
  cell(0.55, 4.95, "Species",  "Few are shared: 5 of 24", "13 of 24 have no GTDB name"),
  cell(0.55, 3.15, "Lineage",  "A co-diversification signal in one", 'italic("Snodgrassella")*" clade, not across the genus"'),
  cell(7.0,  4.95, "Strain",   "Mostly one strain per bee", "Populations differ between hosts and countries"),
  cell(7.0,  3.15, "Function", "Preliminary: lineages differ in the", "functions they carry")),
  footer = c('"In "*italic("Snodgrassella")*", differences build up with time:"', "~10 Ma, different species  ·  ~3 Ma, same species, different populations"))
slide(paste0(OUT, "closing_26_next.png"), "Next steps", list(
  cell(0.55, 4.95, "Lineage",  '"Finish the "*italic("Gilliamella")*" analysis"', "Check which other genera can be tested"),
  cell(7.0,  4.95, "Strain",   "Extend to all shared species", "Strain-level phylogenies", "Within-bee diversity by country"),
  cell(7.0,  2.75, "Function", "Genome-wide, controlling for MAG completeness", "New vs known species, US vs Colombia", "Do populations of a shared species differ?",
       "Gene loss and host specialization (gggenomes)", "What it means for bacteria and host")),
  note = "And write! (one manuscript)")
