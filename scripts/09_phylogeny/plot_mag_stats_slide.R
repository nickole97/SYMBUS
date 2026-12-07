#!/usr/bin/env Rscript
# plot_mag_stats_slide.R — committee summary slide: four big numbers (bees, MAGs, species, % species without a GTDB name).
# Same sources and filters as plot_mag_pipeline.R / plot_species_sharing_bars.R. Writes a version with and without title.
suppressMessages({ library(dplyr); library(ggplot2); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
OUT <- "~/Desktop/Ch2/New/committee_figures/mag_stats_slide"
# Droid Sans = the font of her slide deck (downloaded from Google Fonts, not installed). It has no italic: Noto Sans Italic stands in.
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
ck  <- read.delim("00_metadata/checkm_mag_quality.tsv", stringsAsFactors = FALSE)
gt  <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome), genus = sub(";.*", "", sub(".*;g__", "", classification)), sp = sub(".*;s__", "", classification))
cdb <- read.csv("00_metadata/drep95_Cdb.csv", stringsAsFactors = FALSE) %>% transmute(mag_id = sub("[.]fa$", "", genome), cl = secondary_cluster)
G5  <- c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium")
spp <- gt %>% filter(genus %in% G5) %>% inner_join(cdb, by = "mag_id") %>% group_by(cl) %>% summarise(unnamed = all(sp == ""), .groups = "drop")
n_mag <- sum(ck$completeness >= 70 & ck$contamination < 10 & ck$mag != "NV059__38")
# NV059__38 passes CheckM and is in the selection list but was never copied to 06_MAGs_selected (140 files, checked on cluster 2026-12-07)
pct <- round(100 * mean(spp$unnamed))
message(sprintf("bees %d | MAGs %d | species %d | unnamed %d (%d %%) | bees with a MAG %d", nrow(md), n_mag, nrow(spp), sum(spp$unnamed), pct, n_distinct(gt$sample_id)))

d <- data.frame(x = 0:3 + 0.02,
  num = c(nrow(md), n_mag, nrow(spp), paste0(pct, "%")),
  lab = c(sprintf("bumblebee gut metagenomes<br>%d *Bombus* species<br>US and Colombia", n_distinct(sub("_.*", "", trimws(md$species_id)))),
          "metagenome-assembled<br>genomes (MAGs)",
          "bacterial species in the<br>five main symbiont genera<br>(95 % ANI)",
          "of those species have<br>no species name in GTDB"))
foot <- sprintf("MAGs: completeness at least 70 %%, contamination under 10 %%; recovered from %d of %d bees.", n_distinct(gt$sample_id), nrow(md))
slide <- function(title) {
  p <- ggplot(d) +
    geom_segment(aes(x = x, xend = x + 0.9, y = 1, yend = 1), colour = STAT_SCALE, linewidth = 1.8) +
    geom_text(aes(x, 0.9, label = num), hjust = 0, vjust = 1, size = 22, colour = STAT_SCALE, family = FONT, fontface = "bold") +
    geom_richtext(aes(x, 0.53, label = lab), hjust = 0, vjust = 1, size = 5.4, colour = "grey20", lineheight = 1.15, fill = NA, label.colour = NA, label.padding = unit(0, "pt"), family = FONT) +
    coord_cartesian(xlim = c(0, 3.95), ylim = c(0.08, 1.06), expand = FALSE) +
    labs(title = title, caption = foot) + theme_void(base_family = FONT) +
    theme(plot.title = element_text(size = 25, face = "bold", colour = "grey10", lineheight = 1.05, margin = margin(b = 28)), plot.title.position = "plot",
          plot.caption = element_text(size = 12, colour = "grey45", hjust = 0), plot.caption.position = "plot", plot.margin = margin(30, 36, 22, 36))
  p
}
ggsave(paste0(OUT, ".png"), slide("Metagenomic data enabled recovery of gut symbiont diversity\nacross bumblebees through MAGs"), width = 13.33, height = 5.4, dpi = 200, bg = "white", device = ragg::agg_png)
ggsave(paste0(OUT, "_notitle.png"), slide(NULL), width = 13.33, height = 3.9, dpi = 200, bg = "white", device = ragg::agg_png)
message("Saved ", OUT, ".png and ", OUT, "_notitle.png")
