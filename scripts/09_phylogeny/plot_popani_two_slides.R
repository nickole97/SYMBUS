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
# host legend per slide: only the species present in that matrix, with the host tree pruned to them (same positions on both slides)
host_legend <- function(k) {
  here <- SP_DF %>% filter(species %in% prep_popani(k)$td$species) %>% distinct(species, .keep_all = TRUE) %>% arrange(match(species, HOST_ORDER))
  rows <- list(); y <- 0
  for (sg in names(SUBGENUS_PAL)[names(SUBGENUS_PAL) %in% here$subgenus]) {
    y <- y - 1; rows[[length(rows) + 1]] <- data.frame(y = y, kind = "hdr", txt = sg, sp = NA, col = SUBGENUS_PAL[[sg]])
    s <- here %>% filter(subgenus == sg)
    for (j in seq_len(nrow(s))) { y <- y - 1
      rows[[length(rows) + 1]] <- data.frame(y = y, kind = "sp", sp = s$species[j], col = SP_PAL[[s$species[j]]],
        txt = sprintf('italic("B. %s")%s', s$species[j], ifelse(s$country[j] == "Colombia", '*"*"', ""))) }
    y <- y - 0.25
  }
  rows <- bind_rows(rows); hdr <- rows %>% filter(kind == "hdr"); spr <- rows %>% filter(kind == "sp")
  tr <- ape::keep.tip(ht, here$species); segs <- list()
  walk <- function(node) {   # returns the node's position and depth, drawing the bracket to its children on the way
    if (node <= ape::Ntip(tr)) return(list(x = -0.08, y = spr$y[match(tr$tip.label[node], spr$sp)], d = 0))
    ch <- lapply(tr$edge[tr$edge[, 1] == node, 2], walk); d <- max(sapply(ch, `[[`, "d")) + 1; x <- -0.08 - 0.45 * d
    ys <- sapply(ch, `[[`, "y")
    for (cc in ch) segs[[length(segs) + 1]] <<- data.frame(x = cc$x, xend = x, y = cc$y, yend = cc$y)
    segs[[length(segs) + 1]] <<- data.frame(x = x, xend = x, y = min(ys), yend = max(ys))
    list(x = x, y = mean(ys), d = d) }
  invisible(walk(ape::Ntip(tr) + 1)); segs <- bind_rows(segs)
  foot <- if (any(here$country == "Colombia")) "* Colombian; all others US" else "All bees from the US"
  ggplot() +
    annotate("text", x = 0, y = 0.2, label = "Host species", hjust = 0, size = 4.6, fontface = "bold", family = FONT) +
    geom_segment(data = segs, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.5, colour = "grey20", lineend = "square") +
    geom_text(data = hdr, aes(x = 0, y = y, label = txt), colour = hdr$col, hjust = 0, size = 4.3, fontface = "bold", family = FONT) +
    geom_tile(data = spr, aes(x = 0.36, y = y), fill = spr$col, width = 0.72, height = 0.72) +
    geom_text(data = spr, aes(x = 0.95, y = y, label = txt), parse = TRUE, hjust = 0, size = 4.1, family = FONT) +
    annotate("text", x = 0, y = min(rows$y) - 1.1, label = foot, hjust = 0, size = 3.6, colour = "grey30", family = FONT) +
    coord_fixed(xlim = c(-1.8, 6.2), ylim = c(-10, 0.6), clip = "off") + theme_void()
}
one <- function(file, k, sp, q, a, within, between, lab_w, lab_b) {
  hm <- panel(k, NULL, NULL) + labs(title = NULL, caption = NULL) + theme(legend.position = "none")
  acc <- CHAPTER_PAL[["ch3"]]
  tx <- rbind(rt(q, 0.04, 0.955, 29), rt(a, 0.04, 0.855, 25, acc), rt(sprintf('italic("%s")', sp), 0.265, 0.745, 19, "grey8", "plain"),
              rt(num(k, within), 0.715, 0.66, 60, "grey10"), rt(lab_w, 0.718, 0.525, 18, "grey25", "plain"),
              rt(num(k, between), 0.715, 0.39, 60, acc), rt(lab_b, 0.718, 0.255, 18, "grey25", "plain"),
              rt("median popANI; darker = more similar", 0.718, 0.09, 12, "grey45", "plain"))
  ragg::agg_png(path.expand(file), width = 13.33, height = 7.5, units = "in", res = 200, background = "white")
  f <- ggdraw() + draw_plot(hm, 0.245, 0.03, 0.43, 0.68) +
    draw_grob(l_pop, x = 0.045, y = 0.56, width = 0.16, height = 0.16) + draw_plot(host_legend(k), 0.04, 0.09, 0.18, 0.43) + draw_plot(text_layer(tx), 0, 0, 1, 1)
  print(f); invisible(grDevices::dev.off())
}
OUT <- "~/Desktop/Ch2/New/committee_figures/"
one(paste0(OUT, "popani_communis_slide.png"), "snod_communis", "S. communis", "Do different hosts share the same populations?",
    'bold("In ")*italic("S. communis")*bold(", they differ between host subgenera")', c("Pyro-Pyro", "Thor-Thor"), "Pyro-Thor", "within a subgenus", "between subgenera")
one(paste0(OUT, "popani_alvi_slide.png"), "snod", "S. alvi_D", "And across countries?",
    'bold("In ")*italic("S. alvi_D")*bold(", Colombian populations are distinct")', c("CO-CO", "US-US"), "CO-US", "within a country", "between countries")
