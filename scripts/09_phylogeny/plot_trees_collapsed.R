#!/usr/bin/env Rscript
# plot_trees_collapsed.R — slide versions of the canonical trees (Snodgrassella
# v5, Gilliamella v3). Every ANI cluster / GTDB species with >= 2 MAGs that is
# monophyletic is reduced to ONE tip (its terminal branch = the clade's stem),
# drawn as a triangle sized by the number of MAGs and labelled with lineage,
# n MAGs and host species per country. References and singleton MAGs stay.
# Branch lengths are drawn ^0.35 (as in the full plots). Output: 00_metadata/collapsed/.
suppressMessages({ library(ape); library(dplyr); library(ggtree); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE)
dir.create("00_metadata/collapsed", showWarnings = FALSE)
abbr <- c(Colombia = "CO", US = "US")

one_tree <- function(treefile, tree_name, outgroups, title, subtitle, out_png, h = 8) {
  t <- root(read.tree(treefile), outgroup = outgroups, resolve.root = TRUE)
  a <- ann %>% filter(tree == tree_name) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  a <- a[match(t$tip.label, a$tip_label_in_tree), ]; stopifnot(!any(is.na(a$tip_label_in_tree)))
  a$is_mag <- !a$ani_cluster %in% c("reference", "outgroup")
  groups <- a %>% filter(is_mag) %>% group_by(ani_cluster) %>% filter(n() >= 2) %>%
    summarise(tips = list(tip_label_in_tree), n = n(),
              hosts = { d <- cur_data(); paste(sapply(split(d$host_species, d$country), function(x) paste(sort(unique(x)), collapse = ", ")) %>%
                        { paste0(., " (", abbr[names(.)], ")") }, collapse = "; ") },
              .groups = "drop")
  keep_rep <- character(0); drop <- character(0); stem_len <- list()
  for (i in seq_len(nrow(groups))) {
    tips <- groups$tips[[i]]
    if (!is.monophyletic(t, tips)) { message("  not monophyletic, left open: ", groups$ani_cluster[i]); next }
    m <- getMRCA(t, tips); stem_len[[tips[1]]] <- t$edge.length[t$edge[, 2] == m]
    keep_rep <- c(keep_rep, tips[1]); drop <- c(drop, tips[-1])
  }
  t2 <- drop.tip(t, drop)
  for (rep in names(stem_len)) t2$edge.length[t2$edge[, 2] == which(t2$tip.label == rep)] <- stem_len[[rep]]
  # tip table
  d <- a %>% filter(tip_label_in_tree %in% t2$tip.label) %>%
    mutate(rep_of = ifelse(tip_label_in_tree %in% keep_rep, ani_cluster, NA)) %>%
    left_join(groups %>% select(ani_cluster, n, hosts), by = c("rep_of" = "ani_cluster")) %>%
    transmute(label = tip_label_in_tree,
              type  = case_when(!is.na(rep_of) ~ "Lineage (collapsed)", ani_cluster == "outgroup" ~ "Outgroup",
                                ani_cluster == "reference" ~ "Reference genome", TRUE ~ "Single MAG"),
              n     = ifelse(is.na(n), 1, n),
              text  = case_when(!is.na(rep_of) ~ sprintf("%s  ·  %d MAGs  ·  %s", rep_of, n, hosts),
                                is_mag ~ sprintf("%s  [%s, %s (%s)]", label_in_plot, ani_cluster, host_species, abbr[country]),
                                TRUE ~ sprintf("%s  [%s]", sub(";.*", "", gtdb_classification), host_species)),
              bold  = !is.na(rep_of))
  t2$edge.length <- t2$edge.length^0.35
  t2$node.label  <- sapply(t2$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
  p <- ggtree(t2, linewidth = 0.4) %<+% d +
    geom_nodelab(size = 2.2, hjust = 1.3, colour = "grey45") +
    geom_tippoint(aes(shape = type, size = n), fill = "steelblue", colour = "grey20", stroke = 0.4) +
    geom_tiplab(aes(label = text, fontface = ifelse(bold, "bold", "plain")), size = 3, offset = 0.12) +
    scale_shape_manual(values = c("Lineage (collapsed)" = 24, "Single MAG" = 21, "Reference genome" = 22, "Outgroup" = 25), name = NULL) +
    scale_size_continuous(range = c(2.5, 8), breaks = c(1, 5, 10, 20), name = "MAGs") +
    labs(title = title, subtitle = subtitle) +
    theme_tree2() + theme(legend.position = "bottom") + xlab("branch length ^0.35 (display transform; original units = aa substitutions per site)") +
    xlim(0, max(node.depth.edgelength(t2)) * 2.3)
  ggsave(out_png, p, width = 13, height = h, dpi = 200)
  ggsave(sub("\\.png$", ".pdf", out_png), p, width = 13, height = h)
  message("Saved ", out_png, "  (", Ntip(t2), " tips after collapsing)")
}
one_tree("snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile", "snod_v5", c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"),
         expression(italic("Snodgrassella") ~ "core-genome phylogeny (v5), lineages collapsed"),
         "533 core genes · 62 taxa · IQ-TREE2, UFboot >= 70 shown · triangles = ANI clusters / GTDB species with >= 2 MAGs · branches ^0.35",
         "00_metadata/collapsed/snod_v5_collapsed.png", h = 7)
one_tree("gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile", "gilli_v3", "Pasteurella_dagmatis",
         expression(italic("Gilliamella") ~ "core-genome phylogeny (v3), lineages collapsed"),
         "959 core genes · 57 taxa · IQ-TREE2, UFboot >= 70 shown · triangles = ANI clusters / GTDB species with >= 2 MAGs · branches ^0.35",
         "00_metadata/collapsed/gilli_v3_collapsed.png", h = 9)
