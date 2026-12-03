#!/usr/bin/env Rscript
# plot_trees_circular.R — circular ("fan") versions of the three big trees, for the slides:
#   host mitogenome tree, one tip per bee (113 tips)      -> circular/host_tree_samples_circular.png
#   Snodgrassella core-genome tree v5 (62 taxa)           -> circular/snod_v5_circular.png
#   Gilliamella core-genome tree v3 (57 taxa)             -> circular/gilli_v3_circular.png
# Colours = host subgenus (SUBGENUS_PAL); shape = country; bacterial branch lengths ^0.35 as in the
# other bacterial figures; UFboot shown when < 95 (host) / >= 70 (bacteria). Species names italic.
suppressMessages({ library(ape); library(dplyr); library(ggtree); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/circular"; dir.create(OUT, showWarnings = FALSE)
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
subgenus_of <- c(setNames(md$subgenus, md$species), pascuorum = "Thoracobombus", impatiens = "Pyrobombus", occidentalis = "Bombus s. str.", terrestris = "Bombus s. str.")
subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
# plotmath label: italic species + plain rest (geom_tiplab(parse = TRUE) rotates correctly in circular layouts)
pm <- function(sp, rest) sprintf("italic('%s')~'%s'", sp, rest)

# ── 1. host tree, one tip per bee ──
tr <- read.tree("host_mito_tree/01_rooted/host_tree_bombus_samples.nwk")
td <- tibble(label = tr$tip.label) %>% left_join(md, by = c("label" = "sample_id")) %>% mutate(lab = pm(species, label))
tr$node.label <- sapply(tr$node.label, function(x) { u <- suppressWarnings(as.numeric(x)); if (!is.na(u) && u < 95) as.character(u) else "" })
p1 <- ggtree(tr, layout = "fan", open.angle = 12, linewidth = 0.35) %<+% td +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 1.8) +
  geom_tiplab(aes(label = lab), parse = TRUE, size = 2.5, offset = 0.004) +
  geom_nodelab(size = 1.7, hjust = 1.2, colour = "grey45") +
  scale_colour_manual(values = SUBGENUS_PAL, breaks = c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias"), name = "Host subgenus") +
  scale_shape_manual(values = c(Colombia = 16, US = 17), name = "Country") +
  geom_treescale(x = 0, y = 0, width = 0.05, fontsize = 2.8, linesize = 0.4, label = "0.05 subs/site") +
  labs(title = expression(italic("Bombus") ~ "host mitogenome tree, one tip per bee"),
       subtitle = "13 mt CDS, IQ-TREE 3, rooted on <i>Euglossa</i> (outgroups dropped); UFboot shown when < 95; branch lengths = substitutions per site") +
  theme(legend.position = c(0.06, 0.9), plot.title.position = "plot", plot.subtitle = element_markdown(), plot.margin = margin(5, 40, 5, 40))
ggsave(file.path(OUT, "host_tree_samples_circular.png"), p1, width = 13, height = 13, dpi = 200, bg = "white")
ggsave(file.path(OUT, "host_tree_samples_circular.pdf"), p1, width = 13, height = 13, bg = "white")

# ── 2–3. bacterial trees ──
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE)
bact <- function(treefile, tree_name, outgroups, genus, out) {
  t <- root(read.tree(treefile), outgroup = outgroups, resolve.root = TRUE)
  a <- ann %>% filter(tree == tree_name) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  a <- a[match(t$tip.label, a$tip_label_in_tree), ]; stopifnot(!any(is.na(a$tip_label_in_tree)))
  a <- a %>% mutate(is_mag = !ani_cluster %in% c("reference", "outgroup"),
                    host = ifelse(is_mag, paste("Bombus", host_species), host_species),
                    sp   = sub("^Bombus ", "", host),
                    group = case_when(grepl("^Apis", host) ~ "Apis", host == "Stingless bee" ~ "Meliponini",
                                      sp %in% names(subgenus_of) ~ unname(subgenus_of[sp]), TRUE ~ "other"),
                    kind = case_when(is_mag ~ "MAG", ani_cluster == "outgroup" ~ "outgroup", TRUE ~ "reference genome"),
                    ctry = ifelse(country %in% c("Colombia", "US"), country, "reference / outgroup"),
                    lineage = ifelse(is_mag, ani_cluster, sub(";.*", "", gtdb_classification)),
                    lab = ifelse(is_mag, paste0('"', label_in_plot, ' [" * ', md_to_plotmath(ani_cluster), ' * "]"'),
                                 paste0(md_to_plotmath(lineage), ' * " [" * ', md_to_plotmath(host_species), ' * "]"')))
  t$edge.length <- t$edge.length^0.35
  t$node.label <- sapply(t$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
  d <- a %>% transmute(label = tip_label_in_tree, group, kind, ctry, lab, is_mag)
  p <- ggtree(t, layout = "fan", open.angle = 15, linewidth = 0.4) %<+% d +
    geom_tippoint(aes(fill = group, shape = ctry), size = 2.6, colour = "grey20", stroke = 0.3) +
    geom_tiplab(aes(label = lab, colour = is_mag), parse = TRUE, size = 2.4, offset = 0.06, show.legend = FALSE) +
    geom_nodelab(size = 1.9, hjust = 1.2, colour = "grey45") +
    scale_fill_manual(values = SUBGENUS_PAL, breaks = c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias", "Bombus s. str.", "Apis", "Meliponini", "other"),
                      name = "Host group", guide = guide_legend(override.aes = list(shape = 21))) +
    scale_shape_manual(values = c(Colombia = 21, US = 24, "reference / outgroup" = 22), name = "Origin") +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey45")) +
    geom_treescale(x = 0, y = 0, width = 0.5, fontsize = 2.8, linesize = 0.4, label = "0.5 (aa subs/site ^0.35)") +
    labs(title = bquote(italic(.(genus)) ~ "core-genome tree (" * .(tree_name) * "), circular"),
         subtitle = "Branch lengths ^0.35 (display transform; original units = aa substitutions per site); UFboot >= 70 shown. Tip = MAG (black label) or reference genome (grey) [lineage]") +
    theme(legend.position = "bottom", legend.box = "horizontal", plot.title.position = "plot", plot.margin = margin(5, 40, 5, 40))
  ggsave(file.path(OUT, paste0(out, ".png")), p, width = 13, height = 13, dpi = 200, bg = "white")
  ggsave(file.path(OUT, paste0(out, ".pdf")), p, width = 13, height = 13, bg = "white")
}
bact("snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile", "snod_v5", c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"), "Snodgrassella", "snod_v5_circular")
bact("gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile", "gilli_v3", "Pasteurella_dagmatis", "Gilliamella", "gilli_v3_circular")
message("done")
