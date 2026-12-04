#!/usr/bin/env Rscript
#!/usr/bin/env Rscript
# plot_lineage_subtree_popani.R — "story 2" figure: the isthmus at strain level.
# Left: subtree of ONE bacterial lineage pulled from the genus core-genome tree (no
# re-inference), tips coloured by host species, shape = country. Right, aligned to the
# tips: inStrain popANI between the bees that carry those MAGs (compare run on the
# lineage's reference genome; QC as in instrain_strain_diversity.Rmd: breadth >= 0.5,
# cov >= 4x in both samples, >= 50 % of the genome compared).
# Usage: Rscript plot_lineage_subtree_popani.R [snod|gilli|snod_communis]   (default: snod gilli)
# `by` in cfg: how bee pairs are grouped for the medians ("country": CO-CO / US-US / CO-US; "subgenus": for lineages found in one country)
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("popani_lib.R")
which <- commandArgs(trailingOnly = TRUE); if (!length(which)) which <- c("snod", "gilli")

for (k in which) {
  d <- prep_popani(k); list2env(d, environment())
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
