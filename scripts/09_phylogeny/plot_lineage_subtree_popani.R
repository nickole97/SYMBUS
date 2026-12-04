#!/usr/bin/env Rscript
# plot_lineage_subtree_popani.R — "story 2" figure: the isthmus at strain level.
# Left: subtree of ONE bacterial lineage pulled from the genus core-genome tree (no
# re-inference), tips coloured by host species, shape = country. Right, aligned to the
# tips: inStrain popANI between the bees that carry those MAGs (compare run on the
# lineage's reference genome; QC as in instrain_strain_diversity.Rmd: breadth >= 0.5,
# cov >= 4x in both samples, >= 50 % of the genome compared).
# Usage: Rscript plot_lineage_subtree_popani.R [snod|gilli|snod_communis]   (default: snod gilli)
# `by` in cfg: how bee pairs are grouped for the medians ("country": CO-CO / US-US / CO-US; "subgenus": for lineages found in one country)
suppressMessages({ library(ape); library(dplyr); library(tidyr); library(ggtree); library(ggplot2); library(aplot) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
QC_MIN_BREADTH <- 0.5; QC_MIN_COV <- 4; QC_MIN_PCT <- 0.5
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>% mutate(sample_id = as.character(sample_id))
gw  <- read.delim("~/Desktop/Ch2/inStrain/all_samples_genomeWide_compare.tsv", stringsAsFactors = FALSE) %>%
  mutate(name1 = sub("\\.sorted\\.bam$", "", name1), name2 = sub("\\.sorted\\.bam$", "", name2))
gi  <- read.delim("~/Desktop/Ch2/inStrain/all_genome_info.tsv", stringsAsFactors = FALSE) %>% mutate(sample = as.character(sample))
md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
bee_pal <- { x <- read.csv("~/Desktop/Ch2/paleta_abejorros.csv"); setNames(x$color_hex, x$especie) }

cfg <- list(
  snod  = list(tree = "snod_v5", file = "snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile", outgroup = c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"),
               lineage = "S. alvi_D", ref = "202006191520__22_sub", genus = "Snodgrassella", out = "00_metadata/collapsed/snod_alviD_subtree_popANI"),
  gilli = list(tree = "gilli_v3", file = "gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile", outgroup = "Pasteurella_dagmatis",
               lineage = "G. apicola_C", ref = "202006160733__202006160733_metabat.4", genus = "Gilliamella", out = "00_metadata/collapsed/gilli_apicolaC_subtree_popANI"),
  snod_communis = list(tree = "snod_v5", file = "snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile", outgroup = c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"),
               lineage = "S. communis", ref = "202206071041G__39", genus = "Snodgrassella", out = "00_metadata/collapsed/snod_communis_subtree_popANI", by = "subgenus",
               title = "one species in two US subgenera (Pyrobombus, Thoracobombus): are the strain populations host-specific?"))
which <- commandArgs(trailingOnly = TRUE); if (!length(which)) which <- c("snod", "gilli")

for (k in which) {
  c <- cfg[[k]]; by <- if (is.null(c$by)) "country" else c$by
  ttl <- if (is.null(c$title)) "same species on both sides of the isthmus, separate strain populations" else c$title
  a <- ann %>% filter(tree == c$tree) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  t <- root(read.tree(c$file), outgroup = c$outgroup, resolve.root = TRUE)
  tips <- a$tip_label_in_tree[a$ani_cluster == c$lineage]
  st <- keep.tip(t, tips)
  td <- a %>% filter(tip_label_in_tree %in% tips) %>% left_join(md %>% select(sample_id, species, subgenus), by = "sample_id") %>%
    transmute(label = tip_label_in_tree, code = label_in_plot, sample_id, species, subgenus, country,
              region = ifelse(country == "Colombia", "CO", "US"),
              grp = if (by == "country") region else substr(subgenus, 1, 4))   # unit for the pair medians
  # ── popANI matrix among these MAGs' samples (QC'd) ──
  ok <- gi %>% filter(genome == c$ref, breadth >= QC_MIN_BREADTH, coverage >= QC_MIN_COV) %>% pull(sample)
  pa <- gw %>% filter(genome == c$ref, percent_compared >= QC_MIN_PCT, name1 %in% ok, name2 %in% ok) %>% select(name1, name2, popANI)
  pa <- bind_rows(pa, pa %>% rename(name1 = name2, name2 = name1))
  grid <- expand_grid(a_lab = td$label, b_lab = td$label) %>%
    left_join(td %>% select(a_lab = label, a_s = sample_id, a_r = grp), by = "a_lab") %>%
    left_join(td %>% select(b_lab = label, b_s = sample_id, b_r = grp), by = "b_lab") %>%
    left_join(pa, by = c("a_s" = "name1", "b_s" = "name2")) %>%
    mutate(popANI = ifelse(a_s == b_s, 1, popANI),
           pair = ifelse(a_r == b_r, paste(a_r, a_r, sep = "-"), paste(pmin(a_r, b_r), pmax(a_r, b_r), sep = "-")))
  med <- grid %>% filter(a_s != b_s, !is.na(popANI), a_lab < b_lab) %>% group_by(pair) %>% summarise(med = median(popANI), n = n(), .groups = "drop")
  medtxt <- paste(sprintf("%s median %.4f (n %d)", med$pair, med$med, med$n), collapse = " · ")
  n_na <- td$label[!td$sample_id %in% ok]
  message(k, ": ", Ntip(st), " MAGs; samples without QC'd popANI: ", length(n_na), "; ", medtxt)
  # ── tree panel ──
  st$node.label <- sapply(st$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
  p <- ggtree(st, linewidth = 0.5) %<+% td +
    geom_nodelab(size = 2.3, hjust = 1.3, colour = "grey45") +
    geom_tippoint(aes(fill = species, shape = country), size = 3.2, colour = "grey20", stroke = 0.4) +
    geom_tiplab(aes(label = code), size = 3, offset = max(node.depth.edgelength(st)) * 0.03) +
    scale_fill_manual(values = bee_pal, name = "Host species", guide = guide_legend(override.aes = list(shape = 21), label.theme = element_text(face = "italic", size = 9))) +
    scale_shape_manual(values = c(Colombia = 21, US = 24), name = "Country") +
    labs(title = bquote(italic(.(c$lineage)) * ": " * .(ttl)),   # species name in italics (genus implied by the initial)
         subtitle = sprintf("Left: %s subtree taken from the genus core-genome tree (%s; UFboot >= 70 shown).\nRight: inStrain popANI between the bees carrying these MAGs (reference %s; QC breadth >= %.1f, cov >= %dx, >= %d %% compared).\n%s",
                            c$lineage, c$tree, c$ref, QC_MIN_BREADTH, QC_MIN_COV, QC_MIN_PCT * 100, medtxt)) +
    theme_tree2() + theme(legend.position = "left", plot.title.position = "plot") +
    xlab("branch length: aa substitutions per site") + xlim(0, max(node.depth.edgelength(st)) * 1.45)
  # ── heatmap panel (x ordered as the tree, labels = codes) ──
  ord <- get_taxa_name(p); codes <- setNames(td$code, td$label)
  m <- ggplot(grid, aes(x = factor(a_lab, ord), y = b_lab)) +
    geom_tile(aes(fill = popANI), colour = "white", linewidth = 0.3) +
    scale_fill_gradientn(colours = c("#FDE725", "#5DC863", "#21908C", "#3B528B", "#440154"), limits = c(0.975, 1), oob = scales::squish,
                         na.value = "grey90", name = "popANI", breaks = c(0.975, 0.98, 0.985, 0.99, 0.995, 1), labels = c("<= 0.975", "0.980", "0.985", "0.990", "0.995", "1")) +
    scale_x_discrete(labels = codes) +
    labs(x = NULL, y = NULL, caption = "Grey = pair not compared (one bee below QC, or < 50 % of the genome compared). Diagonal = 1. Tip codes: species_country_NN.") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5), axis.text.y = element_blank(),
          panel.grid = element_blank(), legend.position = "right")
  pp <- m %>% insert_left(p, width = 1.3)
  h <- max(7, 0.33 * Ntip(st) + 3)
  ggsave(paste0(c$out, ".png"), pp, width = 15, height = h, dpi = 200)
  ggsave(paste0(c$out, ".pdf"), pp, width = 15, height = h)
  write.table(med, paste0(c$out, "_medians.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message("Saved ", c$out, ".png")
}
