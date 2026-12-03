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
            genus = sub(";.*", "", sub(".*;g__", "", classification)),
            genus = ifelse(genus %in% c("", "Enterobacter", "Arsenophonus", "Fructobacillus"), "other / unclassified", genus))   # 1-MAG genera + unclassified pooled (10 categories)
gi <- read.delim("~/Desktop/Ch2/inStrain/all_genome_info.tsv", stringsAsFactors = FALSE) %>% mutate(sample = as.character(sample)) %>%
  left_join(gt %>% select(mag_id, genus), by = c("genome" = "mag_id"))
stopifnot(!any(is.na(gi$genus)))
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
# genus colours: Observable 10 (Nickole's choice 2026-12-03; see old.observablehq.com/blog/crafting-data-colors),
# 1-MAG genera and unclassified pooled into one grey so that only 10 categories remain.
genus_pal <- c(Snodgrassella = "#ff725c", Gilliamella = "#4269d0", Schmidhempelia = "#3ca951", Apibacter = "#a463f2",
               Bifidobacterium = "#efb118", Bombiscardovia = "#9c6b4e", Apilactobacillus = "#6cc5b0", Bombilactobacillus = "#ff8ab7",
               Lactobacillus = "#97bbf5", "other / unclassified" = "#9498a0")

one <- function(level) {
  key <- if (level == "species") "species" else "subgenus"
  tr <- read.tree(if (level == "species") "host_mito_tree/01_rooted/host_tree_bombus_species.nwk" else "host_mito_tree/01_rooted/host_tree_subgenera.nwk")
  md$row <- md[[key]]
  # ── A. tree: each subgenus clade shaded in its colour, name written at the top-right of the block (no legend) ──
  td <- md %>% distinct(row, subgenus) %>% mutate(lab = if (level == "species") sprintf("<i>B. %s</i>", row) else sprintf("<span style='color:%s'>**%s**</span>", colorspace::darken(SUBGENUS_PAL[row], 0.15), row))
  # tips: filled grey = sampled in the US, hollow = sampled in Colombia (each species comes from one country;
  # collapsed subgenera with both countries stay filled)
  ctry <- md %>% group_by(row) %>% summarise(col_only = all(country == "Colombia"), .groups = "drop")
  td <- td %>% left_join(ctry, by = "row") %>% mutate(tipfill = ifelse(col_only, "grey82", "grey35"))
  p0 <- ggtree(tr, linewidth = 0.5) %<+% td
  xmax <- max(node.depth.edgelength(tr)); xlim_tree <- xmax * (if (level == "species") 1.6 else 1.35)
  clades <- td %>% group_by(subgenus) %>% summarise(tips = list(row), .groups = "drop") %>%
    mutate(node = sapply(tips, function(tp) if (length(tp) == 1) which(tr$tip.label == tp) else getMRCA(tr, tp)))
  yr <- p0$data %>% filter(isTip) %>% group_by(subgenus) %>% summarise(ytop = max(y), ybot = min(y), .groups = "drop")   # subgenus already attached by %<+%
  clades <- clades %>% left_join(yr, by = "subgenus") %>% arrange(desc(ytop))   # tree order, so grey bands alternate between neighbours
  pA <- p0
  for (i in seq_len(nrow(clades)))
    pA <- pA + geom_hilight(node = clades$node[i], fill = c("grey88", "grey95")[(i %% 2) + 1], alpha = 1, extend = xlim_tree, to.bottom = TRUE)   # hue is reserved for bacterial genera in this figure
  # subgenus colour kept as a thin strip at the right edge of each grey block (bee colour guide, small ink)
  pA <- pA + annotate("rect", xmin = xlim_tree * 0.985, xmax = xlim_tree, ymin = yr$ybot[match(clades$subgenus, yr$subgenus)] - 0.5,
                      ymax = clades$ytop + 0.5, fill = SUBGENUS_PAL[clades$subgenus])
  pA <- pA + geom_tippoint(aes(fill = tipfill), shape = 21, size = 2.8, colour = "grey25", stroke = 0.6, show.legend = FALSE) +
    tiplab_md(p0, "lab", offset = xmax * 0.04, size = 3.9) +
    scale_fill_identity() +
    geom_treescale(x = xmax * 0.03, y = 1.2, width = 0.02, fontsize = 3.3, linesize = 0.4, label = "0.02 subs/site") +
    theme_tree() + theme(legend.position = "none") + xlim(0, xlim_tree)
  # deepest split of Bombus (Williams et al. 2026): long-tongued/long-faced vs short-tongued/medium-faced
  tips_of <- function(sgs) td$row[td$subgenus %in% sgs]
  n_lt <- getMRCA(tr, tips_of(c("Psithyrus", "Thoracobombus"))); n_st <- getMRCA(tr, tips_of(c("Pyrobombus", "Cullumanobombus")))
  pA <- pA + geom_label2(aes(subset = node == n_lt, label = "LT/LG"), hjust = 1.15, size = 2.7, label.padding = unit(0.12, "lines"), fontface = "bold", fill = "#DCE9F5", label.size = 0) +
    geom_label2(aes(subset = node == n_st, label = "ST/MG"), hjust = 1.15, size = 2.7, label.padding = unit(0.12, "lines"), fontface = "bold", fill = "#FBE7C6", label.size = 0)
  if (level == "species")
    pA <- pA + annotate("text", x = xlim_tree * 0.975, y = clades$ybot - 0.38, label = clades$subgenus, hjust = 1, vjust = 0, size = 4.1, fontface = "bold",
                        colour = colorspace::darken(SUBGENUS_PAL[clades$subgenus], 0.15))
  # ── B. bees per country ──
  cnt <- md %>% group_by(row, country) %>% summarise(n = n(), areas = n_distinct(area), .groups = "drop") %>%
    mutate(txt = as.character(n), country = factor(ifelse(country == "Colombia", "COL", country), c("COL", "US")))   # row stays character: aplot aligns it to the tree tips
  pB <- ggplot(cnt, aes(x = country, y = row)) +
    geom_tile(aes(fill = n), colour = "white", linewidth = 0.6) + geom_text(aes(label = txt), size = 3.9) +
    scale_fill_gradient(low = "#F4F4F4", high = "#BFC8D2", guide = "none") + scale_x_discrete(position = "top", drop = FALSE) +
    labs(x = NULL, y = NULL, title = "# bees") + theme_minimal(base_size = 13) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(face = "bold"), plot.title = element_text(size = 12, hjust = 0.5, colour = "grey30"),
          plot.margin = margin(5, 2, 5, 2))
  # ── C. MAGs per host, stacked by genus ──
  mg <- gt %>% inner_join(md %>% select(sample_id, row), by = "sample_id") %>% count(row, genus, name = "n") %>%
    mutate(genus = factor(genus, names(genus_pal)))
  pC <- ggplot(mg, aes(x = n, y = row, fill = genus)) + geom_col(width = 0.8, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = genus_pal, name = "MAG genus (GTDB-Tk)", drop = FALSE, guide = guide_legend(ncol = 1, label.theme = element_text(face = "italic", size = 10.5))) +
    labs(x = "# MAGs", y = NULL) + theme_minimal(base_size = 13) +
    theme(axis.text.y = element_blank(), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "right", plot.margin = margin(5, 2, 5, 2))
  # ── D. prevalence heatmap ──
  det <- gi %>% filter(breadth >= BREADTH_MIN) %>% distinct(sample, genus) %>% inner_join(md %>% select(sample_id, row), by = c("sample" = "sample_id"))
  nb <- md %>% count(row, name = "n_bees")
  prev <- expand_grid(row = unique(md$row), genus = unique(gi$genus)) %>%
    left_join(det %>% count(row, genus, name = "n_det"), by = c("row", "genus")) %>% left_join(nb, by = "row") %>%
    mutate(n_det = coalesce(n_det, 0L), prev = n_det / n_bees)
  gorder <- prev %>% group_by(genus) %>% summarise(m = mean(prev)) %>% arrange(-m) %>% pull(genus)
  prev <- prev %>% mutate(genus = factor(genus, gorder))
  pD <- ggplot(prev, aes(x = genus, y = row, fill = prev)) + geom_tile(colour = "white", linewidth = 0.6) +
    scale_fill_gradient(low = "grey97", high = "#252422", limits = c(0, 1), guide = "none") +
    labs(x = NULL, y = NULL, caption = sprintf("Prevalence = fraction of bees of the host\nin which >= 1 inStrain reference genome of\nthe genus is detected (breadth >= %.1f;\n31 dereplicated genomes; 1-MAG genera pooled).", BREADTH_MIN)) +
    theme_minimal(base_size = 13) +
    theme(axis.text.y = element_blank(), axis.text.x = element_text(angle = 70, hjust = 1, vjust = 1, face = "italic", size = 11), panel.grid = element_blank(), legend.position = "none",
          plot.caption = element_text(hjust = 0, size = 9.5, colour = "grey30"), plot.margin = margin(5, 5, 5, 2))
  # aplot + ggplot2 4.0: insert_right() onto a ggtree base drops the data; build from the heatmap and insert leftwards
  # heatmap is the base (width 1): larger side panels make its cells taller than wide
  # horizontal prevalence colour bar, inset just above the heatmap (aplot would otherwise collect it on the right)
  leg <- cowplot::get_legend(ggplot(data.frame(x = 1, y = 1, v = c(0, 1)), aes(x, y, fill = v)) + geom_tile() +
    scale_fill_gradient(low = "grey97", high = "#252422", limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), name = "Prevalence",
                        guide = guide_colourbar(direction = "horizontal", title.position = "left", title.vjust = 0.1, label.position = "top",
                                                barwidth = unit(2.4, "cm"), barheight = unit(0.3, "cm"))) +
    theme_minimal(base_size = 12) + theme(legend.position = "top"))
  pp <- pD %>% insert_left(pC, width = 1.4) %>% insert_left(pB, width = 0.45) %>% insert_left(pA, width = 2.0)
  h <- if (level == "species") 10 else 6.5
  pp <- cowplot::ggdraw(aplot::as.patchwork(pp)) +
    cowplot::draw_grob(leg, x = 0.655, y = 1 - 0.5 / h, width = 0.2, height = 0.5 / h, hjust = 0, vjust = 0)
  out <- file.path(OUT, paste0("host_overview_", level))
  ggsave(paste0(out, ".png"), pp, width = 16, height = h, dpi = 200, bg = "white")
  ggsave(paste0(out, ".pdf"), pp, width = 16, height = h, bg = "white")
  write.table(prev %>% select(row, genus, n_bees, n_det, prev), paste0("00_metadata/genus_prevalence_by_", level, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message("Saved ", out, ".png")
}
one("species"); one("subgenus")
