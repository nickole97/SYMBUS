#!/usr/bin/env Rscript
# plot_host_species_tree.R — host mitogenome species tree coloured with BEE_SP_PAL (shape = country: circle CO, triangle US).
suppressMessages({ library(ape); library(dplyr); library(ggplot2); library(ggtree) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
OUT <- "~/Desktop/Ch2/New/committee_figures/host_tree_species_colors"
t <- ladderize(read.tree("host_mito_tree/01_rooted/host_tree_bombus_species.nwk"))
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(label = trimws(species_id), subgenus = trimws(subgenus), country) %>% distinct(label, .keep_all = TRUE)
d <- data.frame(label = t$tip.label) %>% left_join(md, by = "label")
stopifnot(all(t$tip.label %in% names(BEE_SP_PAL)), !any(is.na(d$subgenus)))
p <- ggtree(t, linewidth = 0.6)
tip <- p$data %>% filter(isTip) %>% left_join(d, by = "label") %>%
  mutate(name = paste0("B. ", sub("_", " ", label)), col = unname(BEE_SP_PAL[label]), shp = ifelse(country == "Colombia", 21, 24))
xm <- max(tip$x)
band <- tip %>% group_by(subgenus) %>% summarise(y0 = min(y) - 0.4, y1 = max(y) + 0.4, .groups = "drop")
p <- p +
  geom_segment(data = tip, aes(x = x, xend = xm + 0.008, y = y, yend = y), linetype = "dotted", colour = "grey70", inherit.aes = FALSE) +
  geom_point(data = tip, aes(x = xm + 0.018, y = y), shape = tip$shp, fill = tip$col, colour = "grey20", stroke = 0.4, size = 4.6, inherit.aes = FALSE) +
  geom_text(data = tip, aes(x = xm + 0.032, y = y, label = name), hjust = 0, size = 4.2, fontface = "italic", inherit.aes = FALSE) +
  geom_segment(data = band, aes(x = xm + 0.21, xend = xm + 0.21, y = y0, yend = y1), colour = SUBGENUS_PAL[band$subgenus], linewidth = 2.4, inherit.aes = FALSE) +
  geom_text(data = band, aes(x = xm + 0.222, y = (y0 + y1) / 2, label = subgenus), hjust = 0, size = 4.4, fontface = "bold", colour = SUBGENUS_PAL[band$subgenus], inherit.aes = FALSE) +
  geom_treescale(x = 0, y = -0.6, width = 0.05, fontsize = 3.2) +
  annotate("point", x = c(0.11, 0.20), y = -0.6, shape = c(21, 24), fill = "white", size = 3.8) +
  annotate("text", x = c(0.118, 0.208), y = -0.6, label = c("Colombia", "US"), hjust = 0, size = 3.6) +
  coord_cartesian(xlim = c(0, xm + 0.33), ylim = c(-1, nrow(tip) + 0.6), clip = "off") + theme_void()
for (f in c("png", "pdf")) ggsave(paste0(OUT, ".", f), p, width = 9, height = 8, dpi = 220, bg = "white")
message("Saved ", OUT, ".{png,pdf}")
