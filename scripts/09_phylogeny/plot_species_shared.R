#!/usr/bin/env Rscript
# plot_species_shared.R — "which symbiont species are there, and are they shared across the isthmus?"
#  [A] Euler diagram per genus: species / lineages found in Colombia vs the US (names inside)
#  [B] bipartite network per genus: host species (left, coloured by subgenus, filled = US / light = Colombia)
#      linked to symbiont species / lineages (right; black = new deep, grey = new nested, white = known);
#      edge width = MAGs. Output: New/committee_figures/species_shared_{euler,bipartite}.{png,pdf}
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggforce); library(igraph); library(ggraph); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
  filter(tree %in% c("snod_v5", "gilli_v3"), !ani_cluster %in% c("reference", "outgroup")) %>%
  distinct(tree, mag_id, ani_cluster, host_species, country) %>% mutate(genus = ifelse(tree == "snod_v5", "Snodgrassella", "Gilliamella"))
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
subgenus_of <- setNames(trimws(md$subgenus), trimws(md$species_id)); subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
origin <- c(C2 = "deep", C4 = "deep", "G-C2" = "deep", C1 = "nested", C3 = "nested", "G-C3" = "nested")
orig_fill <- c(deep = "black", nested = "grey55", known = "white")
CO_TONE <- SUBGENUS_CO_TONE   # from subgenus_palette.R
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
#   same 12 host rows in both panels (hosts without MAGs of a genus shown faint); symbiont order by barycentre of
#   their hosts (fewer crossings); Bézier edges; circles = hosts (subgenus colour, pale = Colombia), squares = symbionts
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
all_hosts <- d %>% distinct(host_species, subgenus, country) %>% mutate(subgenus = factor(subgenus, sub_order)) %>%
  arrange(subgenus, country, host_species) %>% mutate(y = rev(seq(0, 1, length.out = n())))   # Colombian species first within each subgenus
bip_panel <- function(g) {
  e <- d %>% filter(genus == g) %>% count(host_species, ani_cluster, origin, name = "n")
  hosts <- all_hosts %>% mutate(present = host_species %in% e$host_species, id = paste0("h:", host_species))
  # barycentre ordering of symbionts: mean y of their hosts, weighted by MAGs
  bary <- e %>% left_join(hosts %>% select(host_species, y), by = "host_species") %>% group_by(ani_cluster, origin) %>%
    summarise(by = weighted.mean(y, n), n = sum(n), .groups = "drop") %>% arrange(desc(by))
  # fixed display order (agreed 2026-12-03); anything not listed falls back to the barycentre order
  fixed <- list(Snodgrassella = c("S. alvi_D", "S. communis", "S. alvi_C", "C1", "C3", "C2", "C4", "S. sp024103515"),
                Gilliamella  = c("G. apicola_C", "G-C1", "G. bombi", "G. apicola_A", "G-C3", "G-C2", "G. apicola_M", "G. apicola_H"))[[g]]
  bary <- bary %>% mutate(rank = match(ani_cluster, fixed)) %>% arrange(is.na(rank), rank)
  syms <- bary %>% mutate(id = paste0("s:", ani_cluster), y = rev(seq(0, 1, length.out = max(n(), 2)))[seq_len(n())])
  nodes <- bind_rows(hosts %>% transmute(id, type = "host", lbl = host_species, subgenus = as.character(subgenus), country, origin = NA_character_, present, y),
                     syms %>% transmute(id, type = "symbiont", lbl = ani_cluster, subgenus = NA, country = NA, origin, present = TRUE, y))
  edges <- e %>% transmute(from = paste0("h:", host_species), to = paste0("s:", ani_cluster), n)
  gr <- graph_from_data_frame(edges, vertices = nodes %>% select(id, everything()), directed = FALSE)
  nodes <- nodes[match(V(gr)$name, nodes$id), ] %>%
    mutate(x = ifelse(type == "host", 0, 1),
           fill = ifelse(type == "host", unname(SUBGENUS_PAL[subgenus]), unname(orig_fill[origin])),
           fill = ifelse(type == "host" & country == "Colombia", unname(CO_TONE[subgenus]), fill),   # Colombia: lighter, saturated variant of the subgenus colour
           fill = ifelse(!present, "grey85", fill), edge_col = ifelse(present, "grey25", "grey65"),
           lab = ifelse(type == "host", sprintf("<i>B. %s</i>", lbl), ifelse(origin == "known", ital_sp(lbl), sprintf("**%s**", lbl))),
           labcol = ifelse(present, "black", "grey55"))
  ggraph(gr, layout = "manual", x = nodes$x, y = nodes$y) +
    geom_edge_diagonal(aes(edge_width = n), colour = "grey35", alpha = 0.55, lineend = "round", strength = 1, n = 200, flipped = TRUE) +
    scale_edge_width(range = c(0.7, 5), breaks = c(1, 5, 10), limits = c(1, 20), guide = "none") +
    geom_node_point(data = filter(nodes, type == "host"), aes(x = x, y = y), shape = 21, size = 5.2, fill = filter(nodes, type == "host")$fill, colour = filter(nodes, type == "host")$edge_col, stroke = 0.5) +
    geom_node_point(data = filter(nodes, type == "symbiont"), aes(x = x, y = y), shape = 22, size = 5.2, fill = filter(nodes, type == "symbiont")$fill, colour = "grey25", stroke = 0.5) +
    geom_richtext(data = nodes, aes(x = x + ifelse(type == "host", -0.06, 0.06), y = y, label = lab, hjust = ifelse(type == "host", 1, 0)),
                  colour = nodes$labcol, size = 3.7, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
    annotate("richtext", x = c(0, 1), y = 1.09, label = c("**Host species**", sprintf("***%s*** **species / lineages**", g)), size = 4.2, fill = NA, label.colour = NA) +
    coord_cartesian(xlim = c(-0.65, 1.65), ylim = c(-0.04, 1.13), clip = "off") + theme_void()
}
# graphic legends (built from dummy plots, one box per variable)
leg_of <- function(p) cowplot::get_legend(p + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 11), legend.text = element_text(size = 10),
                                                    legend.background = element_rect(fill = "white", colour = "grey80"), legend.margin = margin(4, 8, 4, 8), legend.key = element_blank(), legend.title.position = "top",
                                                    legend.key.spacing.y = unit(1, "pt"), legend.key.spacing.x = unit(6, "pt"), legend.key.size = unit(12, "pt")))
l1 <- leg_of(ggplot(data.frame(s = factor(sub_order[sub_order %in% all_hosts$subgenus], sub_order)), aes(1, 1, fill = s)) + geom_point(shape = 21, size = 4.5) +
               scale_fill_manual(values = SUBGENUS_PAL, name = "Host subgenus", guide = guide_legend(nrow = 2)))
l2 <- leg_of(ggplot(data.frame(c = factor(c("US (full tone)", "Colombia (pale tone)"), c("US (full tone)", "Colombia (pale tone)"))), aes(1, 1, fill = c)) + geom_point(shape = 21, size = 4.5) +
               scale_fill_manual(values = c("US (full tone)" = SUBGENUS_PAL[["Thoracobombus"]], "Colombia (pale tone)" = CO_TONE[["Thoracobombus"]]), name = "Origin", guide = guide_legend(nrow = 2)))
l3 <- leg_of(ggplot(data.frame(o = factor(c("known species", "new lineage, nested", "new lineage, deep"), c("known species", "new lineage, nested", "new lineage, deep"))), aes(1, 1, fill = o)) + geom_point(shape = 22, size = 4.5) +
               scale_fill_manual(values = c("known species" = "white", "new lineage, nested" = "grey55", "new lineage, deep" = "black"), name = "Symbiont status", guide = guide_legend(nrow = 3)))
l4 <- leg_of(ggplot(data.frame(w = c(1, 5, 10), y = 1:3), aes(x = 1, xend = 2, y = y, yend = y, linewidth = w)) + geom_segment(colour = "grey35") +
               scale_linewidth(range = c(0.7, 5), breaks = c(1, 5, 10), limits = c(1, 20), name = "MAGs per link", guide = guide_legend(nrow = 3)))
legs <- patchwork::wrap_plots(cowplot::ggdraw(l1), cowplot::ggdraw(l2), cowplot::ggdraw(l3), cowplot::ggdraw(l4), nrow = 1, widths = c(1.6, 1, 1.1, 0.8)) & theme(plot.margin = margin(0, 0, 0, 0))
pB <- (bip_panel("Snodgrassella") | bip_panel("Gilliamella")) / legs + plot_layout(heights = c(1, 0.11)) +
  plot_annotation(title = "Which hosts carry which symbiont species?",
                  subtitle = "Same 12 host rows in both panels (faint = no MAG of that genus). Line width = MAGs.",
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 11, colour = "grey30")))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.png", pB, width = 15, height = 9, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.pdf", pB, width = 15, height = 9, bg = "white")
message("done")
