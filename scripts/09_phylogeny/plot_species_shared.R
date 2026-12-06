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
CO_TONE <- SUBGENUS_CO_TONE   # from subgenus_palette.R
# bacterial genus colours (Observable 10 set used in the host overview) — small ink only: panel titles and underline
GEN_COL <- c(Snodgrassella = "#ff725c", Gilliamella = "#4269d0", Schmidhempelia = "#3ca951", Apibacter = "#a463f2", Bifidobacterium = "#efb118")
d <- ann %>% mutate(subgenus = unname(subgenus_of[host_species]), origin = coalesce(origin[ani_cluster], "known"))
# other genera: species units = dRep 95 % ANI clusters (07_dRep_95_correct/Cdb.csv); label = GTDB species if assigned,
# else a genus-letter code (e.g. A-C1); status: known = GTDB species, new = no species (no nested/deep call without a tree)
cdb <- read.csv("00_metadata/drep95_Cdb.csv", stringsAsFactors = FALSE) %>% transmute(mag_id = sub("[.]fa$", "", genome), cl = secondary_cluster)
gt  <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome), genus = sub(";.*", "", sub(".*;g__", "", classification)), gsp = sub(".*;s__", "", classification))
md_sp <- md %>% transmute(sample_id = as.character(sample_id), host_species = trimws(species_id), country)
other <- gt %>% inner_join(cdb, by = "mag_id") %>% inner_join(md_sp, by = "sample_id") %>% filter(genus %in% c("Apibacter", "Schmidhempelia", "Bifidobacterium")) %>%
  group_by(genus) %>% mutate(code = paste0(substr(genus, 1, 1), "-C", match(cl, sort(unique(cl[gsp == ""])))),   # codes only for unnamed clusters
                             ani_cluster = ifelse(gsp == "", code, sub("^(\\w)\\w* ", "\\1. ", gsp)), origin = ifelse(gsp == "", "new", "known")) %>% ungroup() %>%
  mutate(subgenus = unname(subgenus_of[host_species])) %>% select(genus, mag_id, ani_cluster, host_species, country, subgenus, origin)
d <- bind_rows(d, other)
orig_fill <- c(deep = "black", nested = "grey55", known = "white", new = "grey55")

# ── A. Euler: Colombia vs US, per genus ──
euler_panel <- function(g) {
  x <- d %>% filter(genus == g) %>% distinct(ani_cluster, country, origin)
  sets <- split(x$ani_cluster, x$country); co <- sets$Colombia; us <- sets$US
  shared <- intersect(co, us); co_only <- setdiff(co, us); us_only <- setdiff(us, co)
  # two circles, proportional-ish: radius ~ sqrt(n)
  r <- pmax(sqrt(c(length(co), length(us))) * 0.42, 0.25); dd <- 0.55 * (r[1] + r[2])   # overlap grows with shared count
  dd <- dd * (1 - 0.5 * length(shared) / max(1, min(length(co), length(us))))
  if (!length(shared)) dd <- r[1] + r[2] + 0.12                                        # disjoint circles when nothing is shared
  circ <- data.frame(x0 = c(-dd / 2, dd / 2), y0 = 0, r = r, set = c("Colombia", "US"))
  orig_all <- d %>% distinct(ani_cluster, origin) %>% { setNames(.$origin, .$ani_cluster) }
  lab_md <- function(v) if (!length(v)) "" else paste(sapply(v, function(s) { o <- orig_all[s]; o <- ifelse(is.na(o), "known", o)
    sprintf("%s%s%s", ifelse(o != "known", "**", ""), ital_sp(s), ifelse(o != "known", "**", "")) }), collapse = "<br>")
  ggplot() + geom_circle(data = circ, aes(x0 = x0, y0 = y0, r = r, fill = set), alpha = 0.55, colour = "grey25", linewidth = 0.6) +
    scale_fill_manual(values = c(Colombia = "grey88", US = "grey65"), name = NULL) +   # country in greys (US full, Colombia light, as in the network): red/blue are the Snod/Gilli signature colours
    annotate("richtext", x = -dd / 2 - r[1] * 0.45, y = 0, label = lab_md(co_only), size = 3.6, fill = NA, label.colour = NA, lineheight = 1.15) +
    annotate("richtext", x = 0, y = 0, label = lab_md(shared), size = 3.6, fill = NA, label.colour = NA, fontface = "plain", lineheight = 1.15) +
    annotate("richtext", x = dd / 2 + r[2] * 0.45, y = 0, label = lab_md(us_only), size = 3.6, fill = NA, label.colour = NA, lineheight = 1.15) +
    annotate("text", x = c(-dd / 2, dd / 2), y = r + 0.18, label = sprintf("%s · %d", c("Colombia", "US"), c(length(co), length(us))), fontface = "bold", size = 4.2) +
    annotate("text", x = 0, y = -max(r) - 0.22, label = sprintf("%d shared · %d only Colombia · %d only US", length(shared), length(co_only), length(us_only)), size = 3.6, colour = "grey30") +
    annotate("segment", x = -dd / 2 - r[1], xend = dd / 2 + r[2], y = max(r) + 0.42, yend = max(r) + 0.42, colour = GEN_COL[[g]], linewidth = 2.2, lineend = "round") +
    coord_equal(clip = "off") + labs(title = sprintf("<span style='color:%s'><i>%s</i></span>", colorspace::darken(GEN_COL[[g]], 0.15), g)) + theme_void() +
    theme(legend.position = "none", plot.title = element_markdown(size = 15, hjust = 0.5, face = "bold"))
}
pA <- (euler_panel("Snodgrassella") | euler_panel("Gilliamella")) +
  plot_annotation(title = "Which symbiont species are there, and are they shared across the isthmus?",
                  subtitle = "Species = FastANI 95 % lineages recovered as MAGs. Bold = new lineages (no described species at >= 95 % ANI).",
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 11, colour = "grey30")))
pA5 <- (euler_panel("Snodgrassella") | euler_panel("Gilliamella") | euler_panel("Schmidhempelia") | euler_panel("Apibacter") | euler_panel("Bifidobacterium")) +
  plot_annotation(title = "Few symbiont species cross the isthmus; Colombia adds new lineages",
                  subtitle = "Species = 95 % ANI clusters recovered as MAGs (core-genome lineages for Snodgrassella / Gilliamella, dRep clusters for the rest). Bold = no described species at 95 % ANI.",
                  theme = theme(plot.title = element_text(size = 17), plot.subtitle = element_text(size = 11, colour = "grey30")))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler_all.png", pA5, width = 22, height = 5.5, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler_all.pdf", pA5, width = 22, height = 5.5, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler.png", pA, width = 13, height = 6, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_euler.pdf", pA, width = 13, height = 6, bg = "white")

# ── B. bipartite network: host species <-> symbiont species ──
#   same 12 host rows in both panels (hosts without MAGs of a genus shown faint); symbiont order by barycentre of
#   their hosts (fewer crossings); Bézier edges; circles = hosts (subgenus colour, pale = Colombia), squares = symbionts
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
all_hosts <- d %>% distinct(host_species, subgenus, country) %>% mutate(subgenus = factor(subgenus, sub_order)) %>%
  arrange(subgenus, country, host_species) %>% mutate(y = rev(seq(0, 1, length.out = n())))   # Colombian species first within each subgenus
bip_panel <- function(g, dy = 0.0135) {   # dy = square half-height in data units; tuned per figure aspect so squares stay square
  e <- d %>% filter(genus == g) %>% count(host_species, ani_cluster, origin, name = "n")
  hosts <- all_hosts %>% mutate(present = host_species %in% e$host_species, id = paste0("h:", host_species))
  # barycentre ordering of symbionts: mean y of their hosts, weighted by MAGs
  bary <- e %>% left_join(hosts %>% select(host_species, y), by = "host_species") %>% group_by(ani_cluster, origin) %>%
    summarise(by = weighted.mean(y, n), n = sum(n), .groups = "drop") %>% arrange(desc(by))
  # fixed display order (agreed 2026-12-03); anything not listed falls back to the barycentre order
  fixed <- list(Snodgrassella = c("S. alvi_D", "S. communis", "S. alvi_C", "C1", "C3", "C2", "C4", "S. sp024103515"),
                Gilliamella  = c("G. apicola_C", "G-C1", "G. bombi", "G. apicola_A", "G-C3", "G-C2", "G. apicola_M", "G. apicola_H"))[[g]]
  if (is.null(fixed)) fixed <- character(0)
  bary <- bary %>% mutate(rank = match(ani_cluster, fixed)) %>% arrange(is.na(rank), rank)
  syms <- bary %>% mutate(id = paste0("s:", ani_cluster), y = rev(seq(0, 1, length.out = max(n(), 2)))[seq_len(n())])
  nodes <- bind_rows(hosts %>% transmute(id, type = "host", lbl = host_species, subgenus = as.character(subgenus), country, origin = NA_character_, present, y),
                     syms %>% transmute(id, type = "symbiont", lbl = ani_cluster, subgenus = NA, country = NA, origin, present = TRUE, y))
  edges <- e %>% transmute(from = paste0("h:", host_species), to = paste0("s:", ani_cluster), n)
  gr <- graph_from_data_frame(edges, vertices = nodes %>% select(id, everything()), directed = FALSE)
  nodes <- nodes[match(V(gr)$name, nodes$id), ] %>%
    mutate(x = ifelse(type == "host", 0, 1),
           fill = ifelse(type == "host", unname(SUBGENUS_PAL[subgenus]), unname(orig_fill[origin])),
           shp = ifelse(type == "host" & country == "Colombia", 21, 24),   # country by shape (as in the earlier matrices): Colombia circle, US triangle; same subgenus tone for both
           fill = ifelse(!present, "grey85", fill), edge_col = ifelse(present, "grey25", "grey65"),
           lab = ifelse(type == "host", sprintf("<i>B. %s</i>", lbl), ifelse(origin == "known", ital_sp(lbl), sprintf("**%s**", lbl))),
           labcol = ifelse(present, "black", "grey55"))
  sy <- filter(nodes, type == "symbiont"); dx <- 0.03                      # half-sides in data units (~0.1 in square at 15 x 9 in)
  sq <- bind_rows(lapply(seq_len(nrow(sy)), function(i) data.frame(id = sy$id[i], fill = sy$fill[i],
          x = sy$x[i] + c(-dx, dx, dx, -dx), y = sy$y[i] + c(-dy, -dy, dy, dy))))
  ggraph(gr, layout = "manual", x = nodes$x, y = nodes$y) +
    geom_edge_diagonal(aes(edge_width = n), colour = "grey35", alpha = 0.55, lineend = "round", strength = 1, n = 200, flipped = TRUE) +
    scale_edge_width(range = c(0.8, 6), breaks = c(1, 5, 10), limits = c(1, 20), guide = "none") +
    geom_node_point(data = filter(nodes, type == "host"), aes(x = x, y = y), shape = filter(nodes, type == "host")$shp, size = ifelse(filter(nodes, type == "host")$shp == 24, 6.4, 7),
                    fill = filter(nodes, type == "host")$fill, colour = filter(nodes, type == "host")$edge_col, stroke = 0.5) +
    ggforce::geom_shape(data = sq, aes(x = x, y = y, group = id), fill = sq$fill, colour = "grey25", linewidth = 0.5, radius = unit(2.6, "pt")) +   # rounded squares
    geom_richtext(data = nodes, aes(x = x + ifelse(type == "host", -0.075, 0.075), y = y, label = lab, hjust = ifelse(type == "host", 1, 0)),
                  colour = nodes$labcol, size = 4.8, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
    annotate("richtext", x = c(0, 1), y = 1.09, label = c("**Host species**", sprintf("***%s*** **species / lineages**", g)), size = 5.2, fill = NA, label.colour = NA) +
    coord_cartesian(xlim = c(-0.75, 1.75), ylim = c(-0.04, 1.13), clip = "off") + theme_void()
}
# graphic legends (built from dummy plots, one box per variable)
leg_of <- function(p) cowplot::get_legend(p + theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 11), legend.text = element_text(size = 10),
                                                    legend.background = element_rect(fill = "white", colour = "grey80"), legend.margin = margin(4, 8, 4, 8), legend.key = element_blank(), legend.title.position = "top",
                                                    legend.key.spacing.y = unit(1, "pt"), legend.key.spacing.x = unit(6, "pt"), legend.key.size = unit(12, "pt")))
l1 <- leg_of(ggplot(data.frame(s = factor(sub_order[sub_order %in% all_hosts$subgenus], sub_order)), aes(1, 1, fill = s)) + geom_point(shape = 21, size = 4.5) +
               scale_fill_manual(values = SUBGENUS_PAL, name = "Host subgenus", guide = guide_legend(nrow = 2)))
l2 <- leg_of(ggplot(data.frame(c = factor(c("US", "Colombia"), c("US", "Colombia"))), aes(1, 1, shape = c)) + geom_point(size = 4.5, fill = "grey55", colour = "grey25", stroke = 0.5) +
               scale_shape_manual(values = c(US = 24, Colombia = 21), name = "Host country", guide = guide_legend(nrow = 2)))
l3 <- leg_of(ggplot(data.frame(o = factor(c("known species", "new lineage, nested", "new lineage, deep"), c("known species", "new lineage, nested", "new lineage, deep"))), aes(1, 1, fill = o)) + geom_point(shape = 22, size = 4.5) +
               scale_fill_manual(values = c("known species" = "white", "new lineage, nested" = "grey55", "new lineage, deep" = "black"), name = "Symbiont status", guide = guide_legend(nrow = 3)))
l4 <- leg_of(ggplot(data.frame(w = c(1, 5, 10), y = 1:3), aes(x = 1, xend = 2, y = y, yend = y, linewidth = w)) + geom_segment(colour = "grey35") +
               scale_linewidth(range = c(0.7, 5), breaks = c(1, 5, 10), limits = c(1, 20), name = "MAGs per link", guide = guide_legend(nrow = 3)))
legs <- patchwork::wrap_plots(cowplot::ggdraw(l1), cowplot::ggdraw(l2), cowplot::ggdraw(l3), cowplot::ggdraw(l4), nrow = 1, widths = c(1.6, 1, 1.1, 0.8)) & theme(plot.margin = margin(0, 0, 0, 0))
pB <- (bip_panel("Snodgrassella") | bip_panel("Gilliamella")) / legs + plot_layout(heights = c(1, 0.11)) +
  plot_annotation(title = "Which hosts carry which symbiont species?",
                  subtitle = sprintf("Same %d host rows in both panels (faint = no MAG of that genus). Line width = MAGs.", nrow(all_hosts)),
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 11, colour = "grey30")))
pO <- (bip_panel("Apibacter") | bip_panel("Schmidhempelia")) / legs + plot_layout(heights = c(1, 0.11)) +
  plot_annotation(title = "Which hosts carry which symbiont species? Apibacter and Schmidhempelia",
                  subtitle = "Species units = dRep 95 % ANI clusters (no core-genome tree yet): white = GTDB-named species, grey = new lineage (no nested/deep call). Same host rows as the Snodgrassella / Gilliamella figure.",
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 11, colour = "grey30")))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite_other.png", pO, width = 15, height = 9, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite_other.pdf", pO, width = 15, height = 9, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.png", pB, width = 15, height = 9, dpi = 200, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite.pdf", pB, width = 15, height = 9, bg = "white")
message("done")

# ── B2. Snodgrassella only, two-level symbiont status (known vs new; deep/nested explained later in the talk) ──
orig_fill <- c(deep = "grey40", nested = "grey40", known = "white", new = "grey40")
# hand-built legend column: three boxes of equal width, left-aligned (Host = subgenus + country; Symbiont status; MAGs per link)
lw_of <- function(n) 0.8 + (n - 1) / 19 * (6 - 0.8)          # same mapping as scale_edge_width(range = c(0.8, 6), limits = c(1, 20))
sg_in <- sub_order[sub_order %in% all_hosts$subgenus]
rows <- list(); y <- 0; add <- function(...) { rows[[length(rows) + 1]] <<- data.frame(..., y = y, stringsAsFactors = FALSE) }
box_top <- c(); box_bot <- c()
# box 1: Host
box_top <- c(box_top, y); add(kind = "title", lab = "Host", key = NA, fill = NA); y <- y - 0.72
add(kind = "sub", lab = "subgenus", key = NA, fill = NA); y <- y - 0.6
for (sg in sg_in) { add(kind = "pt", lab = sg, key = "21", fill = unname(SUBGENUS_PAL[sg])); y <- y - 0.52 }
y <- y - 0.1; add(kind = "sub", lab = "country", key = NA, fill = NA); y <- y - 0.6
add(kind = "pt", lab = "US", key = "24", fill = "grey60"); y <- y - 0.52
add(kind = "pt", lab = "Colombia", key = "21", fill = "grey60"); box_bot <- c(box_bot, y - 0.45); y <- y - 0.9
# box 2: Symbiont status
box_top <- c(box_top, y); add(kind = "title", lab = "Symbiont status", key = NA, fill = NA); y <- y - 0.522
add(kind = "pt", lab = "known species", key = "22", fill = "white"); y <- y - 0.52
add(kind = "pt", lab = "new lineage", key = "22", fill = "grey40"); box_bot <- c(box_bot, y - 0.45); y <- y - 0.9
# box 3: MAGs per link
box_top <- c(box_top, y); add(kind = "title", lab = "MAGs per link", key = NA, fill = NA); y <- y - 0.522
for (n in c(1, 5, 10)) { add(kind = "seg", lab = as.character(n), key = as.character(n), fill = NA); y <- y - 0.52 }
box_bot <- c(box_bot, y + 0.52 - 0.45)
L <- do.call(rbind, rows)
bx <- data.frame(top = box_top + 0.45, bot = box_bot)
pts <- subset(L, kind == "pt")
legcol <- ggplot() +
  geom_rect(data = bx, aes(xmin = 0, xmax = 1, ymin = bot, ymax = top), fill = "white", colour = "grey75", linewidth = 0.5) +
  geom_text(data = subset(L, kind == "title"), aes(x = 0.07, y = y, label = lab), hjust = 0, fontface = "bold", size = 4.1) +
  geom_text(data = subset(L, kind == "sub"), aes(x = 0.07, y = y, label = lab), hjust = 0, fontface = "italic", size = 3.6, colour = "grey35") +
  geom_point(data = pts, aes(x = 0.13, y = y), shape = as.integer(pts$key), fill = pts$fill, colour = "grey25", size = ifelse(pts$key == "24", 4.3, 4.6), stroke = 0.5) +
  geom_segment(data = subset(L, kind == "seg"), aes(x = 0.08, xend = 0.19, y = y, yend = y), linewidth = lw_of(as.numeric(subset(L, kind == "seg")$key)), colour = "grey35", alpha = 0.7) +
  geom_text(data = subset(L, kind %in% c("pt", "seg")), aes(x = 0.25, y = y, label = lab), hjust = 0, size = 3.7) +
  scale_x_continuous(limits = c(-0.02, 1.02), expand = c(0, 0)) + scale_y_continuous(expand = c(0.01, 0)) + theme_void()
pS <- (bip_panel("Snodgrassella", dy = 0.0157) | (plot_spacer() / legcol / plot_spacer() + plot_layout(heights = c(0.3, 1, 0.38)))) + plot_layout(widths = c(1, 0.24))
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite_snod.png", pS, width = 12, height = 8.5, dpi = 220, bg = "white")
ggsave("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_shared_bipartite_snod.pdf", pS, width = 12, height = 8.5, bg = "white")
message("done snod")
