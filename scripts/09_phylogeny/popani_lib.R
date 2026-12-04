# popani_lib.R — shared data prep for the popANI figures (sourced by plot_lineage_subtree_popani.R and plot_popani_slide.R)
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


# per-lineage prep: subtree, tip table, QC'd popANI grid, medians per pair class
prep_popani <- function(k) {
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
  ord <- get_taxa_name(ggtree(st))
  list(c = c, by = by, ttl = ttl, a = a, st = st, td = td, grid = grid, med = med, medtxt = medtxt, ok = ok, n_na = n_na, ord = ord)
}
