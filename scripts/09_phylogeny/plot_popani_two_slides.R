#!/usr/bin/env Rscript
# plot_popani_two_slides.R — the two popANI results as twin slides (legend left, heatmap centre, two big numbers right).
# Reuses panels and legends of plot_popani_slide.R (evaluated up to the point where it assembles its own figure).
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
src <- readLines("plot_popani_slide.R"); eval(parse(text = src[seq_len(grep("^pp <- \\(pA \\| pB\\)", src) - 1)]))
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
rt <- function(label, x, y, size, col = "grey8", face = "bold") data.frame(label = label, x = x, y = y, size = size, col = col, face = face)
# plain geom_text (plotmath for the italic species names): gridtext spaces words wrongly with this registered font
text_layer <- function(d) { p <- ggplot() + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()
  for (i in seq_len(nrow(d))) p <- p + annotate("text", x = d$x[i], y = d$y[i], label = d$label[i], parse = grepl("italic\\(", d$label[i]), hjust = 0, vjust = 1,
                                                size = d$size[i] / ggplot2::.pt, colour = d$col[i], fontface = d$face[i], family = FONT)
  p }
num <- function(k, pairs) { g <- prep_popani(k)$grid %>% filter(a_s != b_s, !is.na(popANI), a_lab < b_lab, pair %in% pairs); sprintf("%.3f", median(g$popANI)) }
one <- function(file, k, sp, q, a, within, between, lab_w, lab_b) {
  hm <- panel(k, NULL, NULL) + labs(title = NULL, caption = NULL) + theme(legend.position = "none")
  acc <- CHAPTER_PAL[["ch3"]]
  tx <- rbind(rt(q, 0.04, 0.955, 29), rt(a, 0.04, 0.855, 25, acc), rt(sprintf('italic("%s")', sp), 0.265, 0.745, 19, "grey8", "plain"),
              rt(num(k, within), 0.715, 0.66, 60, "grey10"), rt(lab_w, 0.718, 0.525, 18, "grey25", "plain"),
              rt(num(k, between), 0.715, 0.39, 60, acc), rt(lab_b, 0.718, 0.255, 18, "grey25", "plain"),
              rt("median popANI; darker = more similar", 0.718, 0.09, 12, "grey45", "plain"))
  ragg::agg_png(path.expand(file), width = 13.33, height = 7.5, units = "in", res = 200, background = "white")
  f <- ggdraw() + draw_plot(hm, 0.245, 0.03, 0.43, 0.68) +
    draw_grob(l_pop, x = 0.045, y = 0.56, width = 0.16, height = 0.16) + draw_plot(legs, 0.04, 0.09, 0.18, 0.43) + draw_plot(text_layer(tx), 0, 0, 1, 1)
  print(f); invisible(grDevices::dev.off())
}
OUT <- "~/Desktop/Ch2/New/committee_figures/"
one(paste0(OUT, "popani_communis_slide.png"), "snod_communis", "S. communis", "Do different hosts share the same populations?",
    'bold("In ")*italic("S. communis")*bold(", they differ between host subgenera")', c("Pyro-Pyro", "Thor-Thor"), "Pyro-Thor", "within a subgenus", "between subgenera")
one(paste0(OUT, "popani_alvi_slide.png"), "snod", "S. alvi_D", "And across countries?",
    'bold("In ")*italic("S. alvi_D")*bold(", Colombian populations are distinct")', c("CO-CO", "US-US"), "CO-US", "within a country", "between countries")
