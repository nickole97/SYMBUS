#!/usr/bin/env Rscript
# plot_host_overview_panels.R — Prasad-2025-style overview (their Fig. 1) for our bees:
#   [A] host mitogenome tree (one tip per species, or subgenera collapsed) with subgenus colour strip
#   [B] bees sampled per country (Colombia / US) and number of collecting areas
#   [C] MAGs recovered per host, stacked by bacterial genus (GTDB-Tk, all 139 classified MAGs)
#   [D] prevalence of each bacterial genus per host: fraction of bees in which >= 1 inStrain reference
#       genome of that genus is detected (breadth >= 0.5 on the 31 dereplicated genomes, 12 genera)
# Usage: Rscript plot_host_overview_panels.R            -> both levels
# Output: New/committee_figures/host_overview_{species,subgenus}.{png,pdf}
suppressMessages({ library(ape); library(dplyr); library(tidyr); library(ggtree); library(ggplot2); library(aplot) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures"
BREADTH_MIN <- 0.5
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country, area = trimws(area))
gt <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome),
            genus = sub(";.*", "", sub(".*;g__", "", classification)), genus = ifelse(genus == "", "unclassified genus", genus))
gi <- read.delim("~/Desktop/Ch2/inStrain/all_genome_info.tsv", stringsAsFactors = FALSE) %>% mutate(sample = as.character(sample)) %>%
  left_join(gt %>% select(mag_id, genus), by = c("genome" = "mag_id"))
stopifnot(!any(is.na(gi$genus)))
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
# genus colours: ColorBrewer "Paired" (Nickole's choice, 2026-12-02). The two focal genera take the strong members
# of the red and blue pairs (Snodgrassella red, Gilliamella blue = the genus signature hues); the rest the other pairs.
genus_pal <- c(Snodgrassella = "#E31A1C", Gilliamella = "#1F78B4", Schmidhempelia = "#33A02C", Apibacter = "#6A3D9A",
               Bifidobacterium = "#FF7F00", Bombiscardovia = "#FDBF6F", Apilactobacillus = "#B2DF8A", Bombilactobacillus = "#CAB2D6",
               Lactobacillus = "#A6CEE3", Fructobacillus = "#FB9A99", Enterobacter = "#B15928", Arsenophonus = "#FFFF99",
               "unclassified genus" = "#D9D9D9")

one <- function(level) {
  key <- if (level == "species") "species" else "subgenus"
  tr <- read.tree(if (level == "species") "host_mito_tree/01_rooted/host_tree_bombus_species.nwk" else "host_mito_tree/01_rooted/host_tree_subgenera.nwk")
  md$row <- md[[key]]
  # ── A. tree ──
  td <- md %>% distinct(row, subgenus) %>% mutate(lab = if (level == "species") sprintf("<i>B. %s</i>", row) else sprintf("**%s**", row))
  p0 <- ggtree(tr, linewidth = 0.5) %<+% td
  pA <- p0 + geom_tippoint(aes(fill = subgenus), shape = 21, size = 3, colour = "grey20", stroke = 0.3) +
    tiplab_md(p0, "lab", offset = max(node.depth.edgelength(tr)) * 0.04, size = 3.1) +
    scale_fill_manual(values = SUBGENUS_PAL, breaks = sub_order, name = "Host subgenus") +
    geom_treescale(x = 0, y = 1.2, width = 0.02, fontsize = 2.6, linesize = 0.4, label = "0.02 subs/site") +
    theme_tree() + theme(legend.position = if (level == "species") "left" else "none") + xlim(0, max(node.depth.edgelength(tr)) * 1.9)
  # ── B. bees per country ──
  cnt <- md %>% group_by(row, country) %>% summarise(n = n(), areas = n_distinct(area), .groups = "drop") %>%
    mutate(txt = sprintf("%d bees\n(%d areas)", n, areas), country = factor(country, c("Colombia", "US")))   # row stays character: aplot aligns it to the tree tips
  pB <- ggplot(cnt, aes(x = country, y = row)) +
    geom_tile(aes(fill = n), colour = "white", linewidth = 0.6) + geom_text(aes(label = txt), size = 2.4, lineheight = 0.9) +
    scale_fill_gradient(low = "#F4F4F4", high = "#BFC8D2", guide = "none") + scale_x_discrete(position = "top", drop = FALSE) +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(face = "bold"))
  # ── C. MAGs per host, stacked by genus ──
  mg <- gt %>% inner_join(md %>% select(sample_id, row), by = "sample_id") %>% count(row, genus, name = "n") %>%
    mutate(genus = factor(genus, names(genus_pal)))
  pC <- ggplot(mg, aes(x = n, y = row, fill = genus)) + geom_col(width = 0.8, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = genus_pal, name = "MAG genus (GTDB-Tk)", drop = FALSE, guide = guide_legend(ncol = 2, label.theme = element_text(face = "italic", size = 8))) +
    labs(x = "# MAGs", y = NULL) + theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "right")
  # ── D. prevalence heatmap ──
  det <- gi %>% filter(breadth >= BREADTH_MIN) %>% distinct(sample, genus) %>% inner_join(md %>% select(sample_id, row), by = c("sample" = "sample_id"))
  nb <- md %>% count(row, name = "n_bees")
  prev <- expand_grid(row = unique(md$row), genus = unique(gi$genus)) %>%
    left_join(det %>% count(row, genus, name = "n_det"), by = c("row", "genus")) %>% left_join(nb, by = "row") %>%
    mutate(n_det = coalesce(n_det, 0L), prev = n_det / n_bees)
  gorder <- prev %>% group_by(genus) %>% summarise(m = mean(prev)) %>% arrange(-m) %>% pull(genus)
  prev <- prev %>% mutate(genus = factor(genus, gorder))
  pD <- ggplot(prev, aes(x = genus, y = row, fill = prev)) + geom_tile(colour = "white", linewidth = 0.6) +
    scale_fill_gradient(low = "white", high = "#08519C", limits = c(0, 1), name = "Prevalence") +
    labs(x = NULL, y = NULL, caption = sprintf("Prevalence = fraction of bees of the host in which >= 1 inStrain reference\ngenome of the genus is detected (breadth >= %.1f; 31 dereplicated genomes, %d genera).", BREADTH_MIN, n_distinct(gi$genus))) +
    theme_minimal(base_size = 10) +
    theme(axis.text.y = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 8.5), panel.grid = element_blank(), legend.position = "right",
          plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey30"))
  # aplot + ggplot2 4.0: insert_right() onto a ggtree base drops the data; build from the heatmap and insert leftwards
  pp <- pD %>% insert_left(pC, width = 0.5) %>% insert_left(pB, width = 0.28) %>% insert_left(pA, width = 0.85)
  h <- if (level == "species") 10 else 6.5
  out <- file.path(OUT, paste0("host_overview_", level))
  ggsave(paste0(out, ".png"), pp, width = 18, height = h, dpi = 200, bg = "white")
  ggsave(paste0(out, ".pdf"), pp, width = 18, height = h, bg = "white")
  write.table(prev %>% select(row, genus, n_bees, n_det, prev), paste0("00_metadata/genus_prevalence_by_", level, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message("Saved ", out, ".png")
}
one("species"); one("subgenus")
