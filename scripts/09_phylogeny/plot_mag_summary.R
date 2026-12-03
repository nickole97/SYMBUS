#!/usr/bin/env Rscript
# plot_mag_summary.R — how many MAGs per host species and per subgenus, by bacterial genus and quality.
# Quality tiers: "good" = in MagsToUse.tsv (124 MAGs; observed completeness >= 85.2 %, contamination <= 4.5 %),
# "medium only" = the other 16 of the 140 selected MAGs (>= 70 % / < 10 %). CheckM values: 00_metadata/checkm_mag_quality.tsv.
# Output: New/committee_figures/mag_summary_by_host.{png,pdf} + 00_metadata/mag_counts_by_{species,subgenus}.tsv
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R")
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
good <- readLines("00_metadata/mags_good_quality_124.txt")
genus_pal <- c(Snodgrassella = "#E15759", Gilliamella = "#4E79A7", Schmidhempelia = "#59A14F", Apibacter = "#B07AA1",
               Bifidobacterium = "#F28E2B", Bombiscardovia = "#FFBE7D", Apilactobacillus = "#8CD17D", Bombilactobacillus = "#D4A6C8",
               Lactobacillus = "#A0CBE8", Fructobacillus = "#FF9D9A", Enterobacter = "#9D7660", Arsenophonus = "#F1CE63", "unclassified genus" = "#BAB0AC")
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
m <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag = user_genome, sample_id = sub("__.*", "", user_genome),
            genus = sub(";.*", "", sub(".*;g__", "", classification)), genus = ifelse(genus == "", "unclassified genus", genus),
            quality = ifelse(user_genome %in% good, "good", "medium only")) %>%
  inner_join(md, by = "sample_id") %>% mutate(genus = factor(genus, names(genus_pal)), quality = factor(quality, c("good", "medium only")))
bees <- md %>% group_by(species, subgenus) %>% summarise(bees = n(), bees_with_mag = n_distinct(sample_id[sample_id %in% m$sample_id]), .groups = "drop")

panel <- function(key, title) {
  d <- m %>% count(row = .data[[key]], subgenus, genus, quality)
  tot <- m %>% group_by(row = .data[[key]]) %>% summarise(good = sum(quality == "good"), all = n(), .groups = "drop")
  rows <- md %>% distinct(row = .data[[key]], subgenus) %>% mutate(subgenus = factor(subgenus, sub_order)) %>% arrange(subgenus, row)
  lev <- rev(rows$row)
  d <- d %>% mutate(row = factor(row, lev), subgenus = factor(subgenus, sub_order))
  tot <- rows %>% left_join(tot, by = "row") %>% mutate(across(c(good, all), ~coalesce(.x, 0L)), row = factor(row, lev),
                                                       lab = ifelse(all == good, as.character(good), sprintf("%d (+%d)", good, all - good)))
  ggplot(d, aes(x = n, y = row)) +
    geom_col(aes(fill = genus, alpha = quality), colour = "white", linewidth = 0.2, width = 0.75) +
    geom_text(data = tot, aes(x = all, y = row, label = lab), hjust = -0.15, size = 3.4, inherit.aes = FALSE) +
    facet_grid(subgenus ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = genus_pal, name = "MAG genus (GTDB-Tk)", drop = TRUE, guide = guide_legend(ncol = 1, label.theme = element_text(face = "italic", size = 10))) +
    scale_alpha_manual(values = c(good = 1, "medium only" = 0.35), name = "Quality", drop = FALSE) +
    scale_y_discrete(labels = function(x) if (key == "species") parse(text = sprintf("italic('B. %s')", x)) else x) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = title, x = "# MAGs", y = NULL) + theme_minimal(base_size = 13) +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), panel.spacing.y = unit(4, "pt"))
}
pS <- panel("species", "Per host species"); pG <- panel("subgenus", "Per subgenus") + theme(strip.text.y.left = element_blank())
pp <- (pS | pG) + plot_layout(widths = c(1, 1), guides = "collect") +
  plot_annotation(title = sprintf("%d MAGs from %d of %d bees: %d good quality, %d medium quality only", nrow(m), n_distinct(m$sample_id), nrow(md), sum(m$quality == "good"), sum(m$quality != "good")),
                  subtitle = "Labels: good-quality MAGs (+ medium-quality only). Good = MagsToUse.tsv (completeness >= 85 %, contamination < 5 %); medium = >= 70 % / < 10 %.",
                  theme = theme(plot.title = element_text(size = 15), plot.subtitle = element_text(size = 11, colour = "grey30")))
out <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/mag_summary_by_host"
ggsave(paste0(out, ".png"), pp, width = 15, height = 9, dpi = 200, bg = "white"); ggsave(paste0(out, ".pdf"), pp, width = 15, height = 9, bg = "white")
for (key in c("species", "subgenus")) {
  t <- m %>% count(row = .data[[key]], genus, quality) %>% pivot_wider(names_from = c(genus, quality), values_from = n, values_fill = 0)
  write.table(t, sprintf("00_metadata/mag_counts_by_%s.tsv", key), sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(bees, "00_metadata/bees_with_mags_by_species.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved ", out, ".png")
