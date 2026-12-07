#!/usr/bin/env Rscript
# plot_mag_pipeline.R — committee bridge slide: bees -> bins -> MAGs -> five main genera -> species.
# Every count is computed from the same files as plot_species_sharing_bars.R, so the slides cannot drift apart.
# Quality filter = CheckM >= 70 % completeness, < 10 % contamination (6a_select_mags.sh); species = dRep 95 % ANI clusters
# (dRep only clusters genomes >= 75 % complete).
suppressMessages({ library(dplyr); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
OUT <- "~/Desktop/Ch2/New/committee_figures/mag_pipeline_slide"
md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
ck  <- read.delim("00_metadata/checkm_mag_quality.tsv", stringsAsFactors = FALSE)
gt  <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome), genus = sub(";.*", "", sub(".*;g__", "", classification)))
cdb <- read.csv("00_metadata/drep95_Cdb.csv", stringsAsFactors = FALSE) %>% transmute(mag_id = sub("[.]fa$", "", genome), cl = secondary_cluster)
G5  <- c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium")

sel   <- ck %>% filter(completeness >= 70, contamination < 10, mag != "NV059__38")
# NV059__38 passes CheckM and is in the selection list but was never copied to 06_MAGs_selected (140 files, checked on cluster 2026-12-07)
hq    <- sum(sel$completeness >= 90 & sel$contamination < 5)
main  <- gt %>% filter(genus %in% G5)
n_sp  <- n_distinct(cdb$cl[cdb$mag_id %in% main$mag_id])
n_bee <- nrow(md); n_host <- n_distinct(sub("_.*", "", trimws(md$species_id))); n_bee_mag <- n_distinct(gt$sample_id)
message(sprintf("bees %d (%d species; %d with a MAG) | bins %d | MAGs %d (%d >=90/<5) | classified %d | main genera %d | species %d",
                n_bee, n_host, n_bee_mag, nrow(ck), nrow(sel), hq, nrow(gt), nrow(main), n_sp))

d <- data.frame(
  x    = 1:5,
  num  = c(n_bee, nrow(ck), nrow(sel), nrow(main), n_sp),
  unit = c("bees", "bins", "MAGs", "MAGs", "species"),
  how  = c(sprintf("%d *Bombus* species<br>US and Colombia", n_host),
           "assembly and binning\nbee by bee",
           sprintf("at least 70 %% complete\nunder 10 %% contaminated\nfrom %d bees", n_bee_mag),
           "five main\nsymbiont genera\n(GTDB-Tk)",
           "MAGs grouped at\n95 % ANI (dRep)"),
  fill = PIPELINE_BLUES, txt = "grey10")   # blue scale around the sharing light blue (Nickole 2026-12-06)
w <- 0.38
p <- ggplot(d) +
  geom_rect(aes(xmin = x - w, xmax = x + w, ymin = 0, ymax = 1, fill = fill)) +
  geom_text(aes(x, 0.63, label = num, colour = txt), size = 13, fontface = "bold") +
  geom_text(aes(x, 0.22, label = unit, colour = txt), size = 6) +
  geom_segment(data = d[-5, ], aes(x = x + w + 0.04, xend = x + 1 - w - 0.04, y = 0.5, yend = 0.5), colour = "grey40", linewidth = 0.8,
               arrow = arrow(length = unit(7, "pt"), type = "closed")) +
  ggtext::geom_richtext(aes(x, -0.08, label = gsub("\n", "<br>", how)), vjust = 1, size = 4.6, colour = "grey25", lineheight = 1.1, fill = NA, label.colour = NA) +
  scale_fill_identity() + scale_colour_identity() +
  coord_cartesian(xlim = c(0.55, 5.45), ylim = c(-0.68, 1.08), expand = FALSE) + theme_void()
for (fmt in c("png", "pdf")) ggsave(paste0(OUT, ".", fmt), p, width = 12, height = 3.5, dpi = 220, bg = "white")
message("Saved ", OUT, ".{png,pdf}")
