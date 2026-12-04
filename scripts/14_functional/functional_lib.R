# functional_lib.R — shared loaders for the KO-based functional figures (committee, Dec 2026).
# KO matrix: KofamScan mapper counts per MAG (121 annotated MAGs); binarised at > 0.
# Lineages: mag_tree_annotation.tsv (ani_cluster), the same units as the tree-host matrices.
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(stringr) })
PHY <- "/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"
source(file.path(PHY, "00_metadata/subgenus_palette.R")); source(file.path(PHY, "00_metadata/label_helpers.R"))
ko_raw <- read.table("~/Desktop/Ch2/ko_matrix_all.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
ko_bin <- (ko_raw > 0) * 1L
ann <- read.delim(file.path(PHY, "00_metadata/mag_tree_annotation.tsv"), stringsAsFactors = FALSE)
ORIGIN_PAL <- c("Colombian, deep" = "black", "Colombian, nested" = "grey55", "known species / US lineages" = "white")
# lineage table for one genus tree: MAGs with KO annotation, origin as in plot_tree_host_matrix.R
lineages <- function(tree_name, deep, nested) {
  a <- ann %>% filter(tree == tree_name, !ani_cluster %in% c("reference", "outgroup")) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  miss <- a$tip_label_in_tree[!a$tip_label_in_tree %in% rownames(ko_bin)]
  a %>% filter(tip_label_in_tree %in% rownames(ko_bin)) %>%
    transmute(mag = tip_label_in_tree, lineage = ani_cluster, host_species, host_subgenus, country,
              origin = case_when(lineage %in% deep ~ "Colombian, deep", lineage %in% nested ~ "Colombian, nested", TRUE ~ "known species / US lineages")) %>%
    { attr(., "missing") <- miss; . }
}
# KEGG BRITE ko00001 parser (from snodgrassella_functional.Rmd)
parse_kegg_brite <- function(keg_file = "~/Desktop/Ch2/ko00001.keg") {
  lines <- readLines(keg_file); cur_A <- cur_B <- cur_C <- NA_character_; out <- vector("list", 5000); idx <- 0L
  for (l in lines) {
    if (startsWith(l, "A")) { cur_A <- trimws(sub("^A[0-9]* ?", "", l)); cur_B <- cur_C <- NA_character_ }
    else if (startsWith(l, "B")) { cur_B <- trimws(sub("^B +[0-9]* ?", "", l)); cur_C <- NA_character_ }
    else if (startsWith(l, "C")) cur_C <- sub(" \\[PATH:.*\\]$", "", trimws(sub("^C +[0-9]* ?", "", l)))
    else if (startsWith(l, "D")) { ko <- regmatches(l, regexpr("K[0-9]{5}", l))
      if (length(ko) == 1) { idx <- idx + 1L; out[[idx]] <- data.frame(ko = ko, category = cur_A, subcategory = cur_B, pathway = cur_C, stringsAsFactors = FALSE) } }
  }
  bind_rows(out[seq_len(idx)])
}
# sequential heatmap ramp in the Snodgrassella family: white -> blush -> rose -> Snod red -> wine (same contrast steps as the purple
# ramp of ko_functional_overview.Rmd §15: white, #E8B4E8, #C966D6, #8B2E8B, #3d3195), 2026-12-04
SNOD_RAMP <- c("#FFFFFF", "#F0B8BC", "#E15759", "#9B2C3F", "#76204E")
# lightness profile copied from the purple ramp (L 100 / 79 / 59 / 37 / 28): big steps at the low end, a flat top so that
# 67 % vs 100 % do not look like different categories; Snod red sits at the midpoint, the top drifts to berry as the purple drifts to violet
