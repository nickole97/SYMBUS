#!/usr/bin/env Rscript
# plot_timeline_slide.R — PhD timeline to graduation (June 2027), same visual style as her earlier schedule.
# x unit = one quarter: 0 Fall 2026, 1 Winter 2027, 2 Spring 2027, 3 Summer 2027.
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
suppressMessages(library(ggplot2))
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
C <- TIMELINE_PAL
X0 <- 4.9; QW <- 2.0; qx <- function(q) X0 + q * QW
rows <- c("Ch1: resubmitted (Proceedings B)", "Ch2: phylogenies, remaining genera", "Ch3: strain analysis", "Ch3: functional analysis",
          "Writing (Ch2 + Ch3, one manuscript)", "Dissertation defense", "Defense comments into manuscript", "Paper submission (Ch2 + Ch3)", "Graduation (June)")
ry <- setNames(seq(5.05, by = -0.47, length.out = length(rows)), rows)
bars <- data.frame(row = rows[c(2, 3, 4, 4, 5, 5, 7)], from = c(0.08, 0.08, 0.08, 1.02, 0.4, 1.02, 2.6), to = c(0.97, 0.97, 0.97, 1.92, 0.98, 2.4, 3.05),
                   col = c("progress", "progress", "progress", "future", "progress", "future", "future"))
stars <- data.frame(row = rows[c(1, 6, 8, 9)], at = c(0.3, 2.5, 3.1, 2.92), col = c("done", "defense", "future", "defense"))
star <- function(x, y, r, fill) { a <- seq(pi / 2, pi / 2 + 2 * pi, length.out = 11)[-11]; rr <- rep(c(r, r * 0.45), 5)
  annotate("polygon", x = x + rr * cos(a), y = y + rr * sin(a), fill = fill) }
txt <- function(x, y, label, size, colour = "grey10", face = "plain", hj = 0.5)
  annotate("text", x = x, y = y, label = label, hjust = hj, size = size, colour = colour, fontface = face, family = FONT)
pill <- function(x1, x2, y, fill, lw) annotate("segment", x = x1, xend = x2, y = y, yend = y, colour = fill, linewidth = lw, lineend = "round")
p <- ggplot() + coord_fixed(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void() +
  txt(0.55, 6.95, "Schedule", 11, face = "bold", hj = 0) +
  pill(qx(0) + 0.16, qx(3) - 0.2, 6.2, C[["year"]], 9) + txt(qx(1.5), 6.2, "5th year", 6.2, "white", "bold")
q <- c("Fall 2026", "Winter 2027", "Spring 2027", "Summer 2027"); qc <- C[c("q_mid", "q_dark", "q_mid", "q_light")]
for (i in 1:4) p <- p + pill(qx(i - 1) + 0.14, qx(i) - 0.14, 5.7, qc[[i]], 8) + txt(qx(i - 0.5), 5.7, q[i], 5.2, "white", "bold")
for (k in 0:4) p <- p + annotate("segment", x = qx(k), xend = qx(k), y = 1.05, yend = 5.4, colour = "grey60", linewidth = 0.35, linetype = "dotted")
for (y in c(ry + 0.235, ry[length(ry)] - 0.235)) p <- p + annotate("segment", x = 0.55, xend = qx(4), y = y, yend = y, colour = "grey85", linewidth = 0.35, linetype = "dashed")
for (r in rows) p <- p + txt(X0 - 0.2, ry[[r]], r, 4.7, hj = 1)
for (i in seq_len(nrow(bars))) p <- p + pill(qx(bars$from[i]) + 0.05, qx(bars$to[i]) - 0.05, ry[[bars$row[i]]], C[[bars$col[i]]], 4.6)
for (i in seq_len(nrow(stars))) p <- p + star(qx(stars$at[i]), ry[[stars$row[i]]], 0.2, C[[stars$col[i]]])
leg <- data.frame(x = c(0.7, 3.0, 5.3, 7.6), lab = c("Submitted", "In progress", "Future plan", "Dissertation"), col = c("done", "progress", "future", "defense"))
for (i in 1:4) { if (leg$col[i] %in% c("done", "defense")) p <- p + star(leg$x[i] + 0.2, 0.5, 0.19, C[[leg$col[i]]]) else p <- p + pill(leg$x[i], leg$x[i] + 0.42, 0.5, C[[leg$col[i]]], 5.5)
  p <- p + txt(leg$x[i] + 0.65, 0.5, leg$lab[i], 4.7, face = "bold", hj = 0) }
ggsave("~/Desktop/Ch2/New/committee_figures/timeline_slide.png", p, width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
