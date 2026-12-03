#!/usr/bin/env Rscript
# plot_species_by_country.R — "which bacterial species are there, and are they shared?" (no tree).
# Rows = Snodgrassella / Gilliamella species or lineages (FastANI 95 % clusters); columns = Colombia | US;
# one point per host subgenus (colour), size + number = MAGs. Left tag = lineage origin (deep / nested / known).
# Output: New/committee_figures/species_by_country.{png,pdf}
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
  filter(tree %in% c("snod_v5", "gilli_v3"), !ani_cluster %in% c("reference", "outgroup")) %>%
  distinct(tree, mag_id, ani_cluster, host_species, country) %>%
  mutate(genus = ifelse(tree == "snod_v5", "Snodgrassella", "Gilliamella"))
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
subgenus_of <- setNames(trimws(md$subgenus), trimws(md$species_id)); subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
origin <- c(C2 = "deep", C4 = "deep", "G-C2" = "deep", C1 = "nested", C3 = "nested", "G-C3" = "nested")
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
d <- ann %>% mutate(subgenus = unname(subgenus_of[host_species]), origin = coalesce(origin[ani_cluster], "known")) %>%
  count(genus, ani_cluster, origin, country, subgenus, name = "n")
panel <- function(g) {
  x <- d %>% filter(genus == g)
  tot <- x %>% group_by(ani_cluster, origin) %>% summarise(n = sum(n), both = n_distinct(country) == 2, .groups = "drop") %>%
    arrange(factor(origin, c("known", "nested", "deep")), desc(both), desc(n))
  lev <- rev(tot$ani_cluster)
  x <- x %>% mutate(row = factor(ani_cluster, lev), country = factor(country, c("Colombia", "US")), subgenus = factor(subgenus, sub_order)) %>%
    group_by(row, country) %>% arrange(subgenus, .by_group = TRUE) %>%
    mutate(k = n(), xpos = as.numeric(country) + (row_number() - (k + 1) / 2) * 0.38) %>% ungroup()   # manual dodge, one slot per subgenus
  lab <- tot %>% mutate(row = factor(ani_cluster, lev),
                        pm = ifelse(origin != "known", sprintf('bold("%s")', ani_cluster), md_to_plotmath(ani_cluster)),
                        tagcol = c(known = "white", nested = "grey55", deep = "black")[origin])
  ggplot(x, aes(x = xpos, y = row)) +
    annotate("rect", xmin = 0.5, xmax = 2.5, ymin = seq(0.5, length(lev) - 0.5, by = 2), ymax = seq(1.5, length(lev) + 0.5, by = 2), fill = "grey95") +
    geom_point(aes(size = n, fill = subgenus), shape = 21, colour = "grey20", stroke = 0.4) +
    geom_text(data = filter(x, n >= 3), aes(label = n), size = 3.3, colour = "white", fontface = "bold") +
    geom_text(data = filter(x, n < 3), aes(label = n), size = 3.1, colour = "grey25", nudge_x = 0.13, hjust = 0) +
    geom_point(data = lab, aes(x = 0.3, y = row, fill = tagcol), shape = 22, size = 4.5, colour = "grey20", inherit.aes = FALSE, show.legend = FALSE) +
    scale_fill_manual(values = c(SUBGENUS_PAL, white = "white", grey55 = "grey55", black = "black"), breaks = sub_order, name = "Host subgenus",
                      guide = guide_legend(override.aes = list(size = 4))) +
    scale_size_area(max_size = 11, breaks = c(1, 5, 10), limits = c(1, 20), name = "MAGs") +
    scale_y_discrete(labels = setNames(lapply(lab$pm, function(e) parse(text = e)[[1]]), lab$ani_cluster)) +
    scale_x_continuous(position = "top", breaks = 1:2, labels = c("Colombia", "US"), limits = c(0.1, 2.6)) +
    labs(title = sprintf("<i>%s</i>", g), x = NULL, y = NULL) + theme_minimal(base_size = 13) +
    theme(axis.text.y = element_text(size = 12), axis.text.x = element_text(face = "bold", size = 13), plot.title = element_markdown(size = 16),
          panel.grid = element_blank(), legend.position = "right")
}
pS <- panel("Snodgrassella"); pG <- panel("Gilliamella")
tagleg <- data.frame(tag = factor(c("known species", "new lineage, nested in a known species", "new lineage, deep (no close relative)"),
                                  c("known species", "new lineage, nested in a known species", "new lineage, deep (no close relative)")), f = c("white", "grey55", "black"))
pT <- ggplot(tagleg, aes(x = 1, y = tag, fill = f)) + geom_point(shape = 22, size = 4.5, colour = "grey20") + scale_fill_identity() + theme_void() +
  geom_text(aes(label = tag), hjust = 0, nudge_x = 0.15, size = 3.8) + xlim(0.9, 4) + theme(plot.margin = margin(0, 0, 0, 20))
pp <- (pS | pG) + plot_layout(guides = "collect") & theme(legend.position = "right")
pp <- pp / pT + plot_layout(heights = c(1, 0.12)) +
  plot_annotation(title = "Which symbiont species are there, and are they shared across the isthmus?",
                  subtitle = "Rows = species / FastANI 95 % lineages recovered as MAGs; point = MAGs per host subgenus and country (number inside). Bold = lineages found only in Colombia.",
                  theme = theme(plot.title = element_text(size = 17), plot.subtitle = element_text(size = 11.5, colour = "grey30")))
out <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_by_country"
ggsave(paste0(out, ".png"), pp, width = 15, height = 7.5, dpi = 200, bg = "white"); ggsave(paste0(out, ".pdf"), pp, width = 15, height = 7.5, bg = "white")
message("Saved ", out, ".png")
