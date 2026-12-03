#!/usr/bin/env Rscript
# plot_species_shared.R — "which symbiont species are there, and are they shared across the isthmus?"
#  [A] Euler diagram per genus: species / lineages found in Colombia vs the US (names inside)
#  [B] bipartite network per genus: host species (left, coloured by subgenus, filled = US / light = Colombia)
#      linked to symbiont species / lineages (right; black = new deep, grey = new nested, white = known);
#      edge width = MAGs. Output: New/committee_figures/species_shared_{euler,bipartite}.{png,pdf}
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggforce); library(igraph); library(ggraph); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
bee_pal <- bee_species_pal()   # per-species colours (colour distance ~ phylogenetic distance)
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
  filter(tree %in% c("snod_v5", "gilli_v3"), !ani_cluster %in% c("reference", "outgroup")) %>%
  distinct(tree, mag_id, ani_cluster, host_species, country) %>% mutate(genus = ifelse(tree == "snod_v5", "Snodgrassella", "Gilliamella"))
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
subgenus_of <- setNames(trimws(md$subgenus), trimws(md$species_id)); subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
origin <- c(C2 = "deep", C4 = "deep", "G-C2" = "deep", C1 = "nested", C3 = "nested", "G-C3" = "nested")
orig_fill <- c(deep = "black", nested = "grey55", known = "white")
d <- ann %>% mutate(subgenus = unname(subgenus_of[host_species]), origin = coalesce(origin[ani_cluster], "known"))

# ── A. Euler: Colombia vs US, per genus ──
euler_panel <- function(g) {
  x <- d %>% filter(genus == g) %>% distinct(ani_cluster, country, origin)
  sets <- split(x$ani_cluster, x$country); co <- sets$Colombia; us <- sets$US
  shared <- intersect(co, us); co_only <- setdiff(co, us); us_only <- setdiff(us, co)
  # two circles, proportional-ish: radius ~ sqrt(n)
  r <- sqrt(c(length(co), length(us))) * 0.42; dd <- 0.55 * (r[1] + r[2])   # overlap grows with shared count
  dd <- dd * (1 - 0.5 * length(shared) / max(1, min(length(co), length(us))))
  circ <- data.frame(x0 = c(-dd / 2, dd / 2), y0 = 0, r = r, set = c("Colombia", "US"))
  lab_md <- function(v) if (!length(v)) "" else paste(sapply(v, function(s) { o <- origin[s]; o <- ifelse(is.na(o), "known", o)
    sprintf("%s%s%s", ifelse(o != "known", "**", ""), ital_sp(s), ifelse(o != "known", "**", "")) }), collapse = "<br>")
  ggplot() + geom_circle(data = circ, aes(x0 = x0, y0 = y0, r = r, fill = set), alpha = 0.35, colour = "grey30", linewidth = 0.5) +
    scale_fill_manual(values = c(Colombia = "#F4A582", US = "#92C5DE"), name = NULL) +
    annotate("richtext", x = -dd / 2 - r[1] * 0.45, y = 0, label = lab_md(co_only), size = 3.6, fill = NA, label.colour = NA, lineheight = 1.15) +
    annotate("richtext", x = 0, y = 0, label = lab_md(shared), size = 3.6, fill = NA, label.colour = NA, fontface = "plain", lineheight = 1.15) +
    annotate("richtext", x = dd / 2 + r[2] * 0.45, y = 0, label = lab_md(us_only), size = 3.6, fill = NA, label.colour = NA, lineheight = 1.15) +
    annotate("text", x = c(-dd / 2, dd / 2), y = r + 0.18, label = sprintf("%s · %d", c("Colombia", "US"), c(length(co), length(us))), fontface = "bold", size = 4.2) +
    annotate("text", x = 0, y = -max(r) - 0.22, label = sprintf("%d shared · %d only Colombia · %d only US", length(shared), length(co_only), length(us_only)), size = 3.6, colour = "grey30") +
    coord_equal() + labs(title = sprintf("<i>%s</i>", g)) + theme_void() + theme(legend.position = "none", plot.title = element_markdown(size = 15, hjust = 0.5))
}
pA <- (euler_panel("Snodgrassella") | euler_panel("Gilliamella")) +
  plot_annotation(title = "Which symbiont species are there, and are they shared across the isthmus?",
                  subtitle = "Species = FastANI 95 % lineages recovered as MAGs. Bold = new lineages (no described species at >= 95 % ANI).",
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 11, colour = "grey30")))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler.png", pA, width = 13, height = 6, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler.pdf", pA, width = 13, height = 6, bg = "white")

# ── B. bipartite network: host species <-> symbiont species ──
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
bip_panel <- function(g) {
  e <- d %>% filter(genus == g) %>% count(host_species, subgenus, country, ani_cluster, origin, name = "n")
  hosts <- e %>% distinct(host_species, subgenus, country) %>% mutate(subgenus = factor(subgenus, sub_order)) %>%
    arrange(subgenus, country, host_species) %>% mutate(id = paste0("h:", host_species), type = "host")
  syms <- e %>% group_by(ani_cluster, origin) %>% summarise(n = sum(n), nh = n_distinct(host_species), .groups = "drop") %>%
    arrange(factor(origin, c("known", "nested", "deep")), desc(nh), desc(n)) %>% mutate(id = paste0("s:", ani_cluster), type = "symbiont")
  nodes <- bind_rows(hosts %>% transmute(id, type, lbl = host_species, subgenus = as.character(subgenus), country, origin = NA_character_),
                     syms %>% transmute(id, type, lbl = ani_cluster, subgenus = NA, country = NA, origin))
  edges <- e %>% transmute(from = paste0("h:", host_species), to = paste0("s:", ani_cluster), n)
  gr <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
  # manual layout: hosts in column x = 0 (spread), symbionts in column x = 1
  nh <- nrow(hosts); ns <- nrow(syms)
  lay <- bind_rows(hosts %>% transmute(id, x = 0, y = rev(seq(0, 1, length.out = nh))),
                   syms %>% transmute(id, x = 1, y = rev(seq(0, 1, length.out = max(ns, 2)))[seq_len(ns)]))
  lay <- lay[match(V(gr)$name, lay$id), ]
  nodes <- nodes[match(V(gr)$name, nodes$id), ] %>%
    mutate(fill = ifelse(type == "host", unname(bee_pal[lbl]), unname(orig_fill[origin])),
           stroke = ifelse(type == "host" & country == "Colombia", 1.6, 0.5),            # thick ring = Colombian species
           lab = ifelse(type == "host", sprintf("<i>B. %s</i>", lbl), ifelse(origin == "known", ital_sp(lbl), sprintf("**%s**", lbl))))
  ggraph(gr, layout = "manual", x = lay$x, y = lay$y) +
    geom_edge_link(aes(edge_width = n), colour = "grey55", alpha = 0.55, lineend = "round") + scale_edge_width(range = c(0.6, 5), breaks = c(1, 5, 10), limits = c(1, 20), name = "MAGs") +
    geom_node_point(aes(x = x, y = y), shape = 21, size = 5.2, fill = nodes$fill, colour = "grey15", stroke = nodes$stroke) +
    geom_richtext(data = cbind(lay, lab = nodes$lab, type = nodes$type), aes(x = x + ifelse(type == "host", -0.03, 0.03), y = y, label = lab, hjust = ifelse(type == "host", 1, 0)),
                  size = 3.6, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
    annotate("text", x = c(0, 1), y = 1.08, label = c("Host species", sprintf("%s species / lineages", g)), fontface = "bold", size = 4) +
    coord_cartesian(xlim = c(-0.6, 1.6), ylim = c(-0.04, 1.12), clip = "off") + theme_void() + theme(legend.position = "bottom")
}
pB <- (bip_panel("Snodgrassella") | bip_panel("Gilliamella")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
pB <- pB + plot_annotation(title = "Which hosts carry which symbiont species?",
                           subtitle = "Host nodes: species colour guide (similar colours = closer relatives), thick ring = Colombian species.\nSymbiont nodes: white = known species, grey = new lineage nested in a known species, black = new deep lineage. Edge width = MAGs.",
                           theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 10.5, colour = "grey30")))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.png", pB, width = 15, height = 8.5, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.pdf", pB, width = 15, height = 8.5, bg = "white")
message("done")
