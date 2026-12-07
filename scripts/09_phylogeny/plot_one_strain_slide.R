#!/usr/bin/env Rscript
# plot_one_strain_slide.R — illustrative slide: most bees carry one strain per species (Floria). Bee drawing by Nickole.
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
suppressMessages({ library(ggplot2); library(ggtext); library(grid) })
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
d <- read.delim("../13_strain_richness/floria_all_annotated.tsv")
d <- d[d$genus %in% c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium"), ]
n_res <- sum(!is.na(d$strains)); n_multi <- sum(d$strains >= 2, na.rm = TRUE); stopifnot(all(d$species[which(d$strains >= 2)] == "Snodgrassella alvi_D"))
bee <- jpeg::readJPEG(path.expand("~/Desktop/Ch2/New/committee_figures/assets/bee_drawing.jpg"))
asp <- dim(bee)[1] / dim(bee)[2]
add_bee <- function(p, x0, y0, w, cols) {
  h <- w * asp; cx <- x0 + 0.50 * w; cy <- y0 + 0.47 * h; r <- 0.22 * w
  a <- seq(0, 2 * pi, length.out = 100)
  rods <- data.frame(dx = c(-0.55, -0.05, 0.50, -0.45, 0.10, 0.48), dy = c(0.30, 0.50, 0.22, -0.28, -0.02, -0.40), ang = c(70, 15, 120, 20, 80, 45), col = cols)
  L <- 0.16 * r; t <- rods$ang * pi / 180
  rods <- transform(rods, x = cx + dx * r - L * cos(t), xe = cx + dx * r + L * cos(t), y = cy + dy * r - L * sin(t), ye = cy + dy * r + L * sin(t))
  p + annotation_raster(bee, x0, x0 + w, y0, y0 + h, interpolate = TRUE) +
    annotate("polygon", x = cx + r * cos(a), y = cy + r * sin(a), fill = "white", colour = STRAIN_ICON_PAL[["ring"]], linewidth = 4) +
    annotate("segment", x = rods$x, xend = rods$xe, y = rods$y, yend = rods$ye, colour = rods$col, linewidth = w * 1.7, lineend = "round")
}
txt <- function(p, x, y, label, size, colour = "grey10", face = "plain", hj = 0.5)
  p + annotate("richtext", x = x, y = y, label = label, hjust = hj, size = size, colour = colour, fontface = face, family = FONT, fill = NA, label.colour = NA, label.padding = unit(0, "pt"), lineheight = 1.2)
a1 <- STRAIN_ICON_PAL[["first"]]; a2 <- STRAIN_ICON_PAL[["second"]]
p <- ggplot() + coord_fixed(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void()
p <- add_bee(p, 1.3, 1.25, 5.0, rep(a1, 6))
p <- add_bee(p, 8.6, 1.9, 3.2, c(a1, a2, a1, a2, a2, a1))
p <- txt(p, 0.6, 6.75, "Most bees carry a single strain of each species", 10.5, face = "bold", hj = 0)
p <- txt(p, 3.8, 0.95, sprintf("**1 strain**<br>%d of %d cases", n_res - n_multi, n_res), 7.6, a1)
p <- txt(p, 10.2, 1.3, sprintf("2 strains<br>%d cases, all *S. alvi_D*", n_multi), 6, "grey30")
p <- txt(p, 0.6, 0.25, sprintf("Floria; case = one bee × one bacterial species. Strains could be resolved in %d of %d cases.", n_res, nrow(d)), 3.9, "grey45", hj = 0)
ggsave("~/Desktop/Ch2/New/committee_figures/one_strain_slide.png", p, width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
