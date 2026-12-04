#!/usr/bin/env Rscript
# plot_tree_host_matrix.R — "story 1" figure: the collapsed genus tree with the Colombian
# lineages highlighted (deep vs nested) and, aligned to the tips, a host matrix
# (rows = tree tips, columns = host species grouped by subgenus; point size = n MAGs,
# colour = host group, square = reference-genome host). One figure for Snodgrassella v5, one for
# Gilliamella v3. Collapse rule = plot_trees_collapsed.R (ANI cluster / GTDB species with
# >= 2 MAGs and monophyletic -> one tip). Output: 00_metadata/collapsed/<tree>_host_matrix.{png,pdf}
suppressMessages({ library(ape); library(dplyr); library(tidyr); library(ggtree); library(ggplot2); library(aplot) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
ann <- read.delim("00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE)
md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
subgenus_of <- c(setNames(trimws(md$subgenus), trimws(md$species_id)), pascuorum = "Thoracobombus", impatiens = "Pyrobombus",
                 occidentalis = "Bombus s. str.", terrestris = "Bombus s. str.", pratorum = "Pyrobombus")
subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
abbr <- c(Colombia = "CO", US = "US")
grp_order <- c("Pyrobombus", "Cullumanobombus", "Thoracobombus", "Bombias", "Bombus s. str.", "Apis", "Meliponini", "other")
source("00_metadata/subgenus_palette.R"); grp_pal <- SUBGENUS_PAL
grp_pal[["Meliponini"]] <- "grey45"; grp_pal[["other"]] <- "grey70"   # figure-local: reference hosts in neutral shades, Apis stays black
source("00_metadata/label_helpers.R")

ital_sp_lines <- function(txt) gsub("\\b([SG]\\. [a-z][A-Za-z0-9_]*)", "<i>\\1</i>", txt, perl = TRUE)
host_group <- function(h) {
  sp <- sub("^Bombus ", "", h)
  case_when(grepl("^Apis", h) ~ "Apis", h == "Stingless bee" ~ "Meliponini",
            sp %in% names(subgenus_of) ~ unname(subgenus_of[sp]), TRUE ~ "other")
}

SLIDE <- "slide" %in% commandArgs(trailingOnly = TRUE)   # Rscript plot_tree_host_matrix.R slide -> *_slide.png: Bombus hosts only, outgroups dropped, no notes, larger text
TX <- if (SLIDE) 1.3 else 1
one <- function(treefile, tree_name, outgroups, deep, nested, title, subtitle, out_png, h, xf_slide = 2.7, method = NULL) {
  # xf_slide: x-range factor of the tree panel in slide mode (room for tip labels; depends on label length per genus)
  # method: one-line methods note, printed small and grey as the caption in slide mode
  t <- root(read.tree(treefile), outgroup = outgroups, resolve.root = TRUE)
  a <- ann %>% filter(tree == tree_name) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  if (SLIDE) t <- drop.tip(t, union(outgroups, a$tip_label_in_tree[a$ani_cluster == "outgroup"]))   # slide: no outgroups at all (rooting + annotated)
  a <- a[match(t$tip.label, a$tip_label_in_tree), ]; stopifnot(!any(is.na(a$tip_label_in_tree)))
  a$is_mag <- !a$ani_cluster %in% c("reference", "outgroup")
  a$host   <- ifelse(a$is_mag, paste("Bombus", a$host_species), a$host_species)
  # ── collapse lineages (same rule as plot_trees_collapsed.R) ──
  groups <- a %>% filter(is_mag) %>% group_by(ani_cluster) %>% filter(n() >= 2) %>% summarise(tips = list(tip_label_in_tree), n = n(), .groups = "drop")
  keep_rep <- character(0); drop <- character(0); stem_len <- list()
  for (i in seq_len(nrow(groups))) {
    tips <- groups$tips[[i]]
    if (!is.monophyletic(t, tips)) { message("  not monophyletic, left open: ", groups$ani_cluster[i]); next }
    m <- getMRCA(t, tips); stem_len[[tips[1]]] <- t$edge.length[t$edge[, 2] == m]
    keep_rep <- c(keep_rep, tips[1]); drop <- c(drop, tips[-1])
  }
  t2 <- drop.tip(t, drop)
  for (rep in names(stem_len)) t2$edge.length[t2$edge[, 2] == which(t2$tip.label == rep)] <- stem_len[[rep]]
  rep_of <- setNames(a$ani_cluster[match(keep_rep, a$tip_label_in_tree)], keep_rep)
  # ── tip table ──
  d <- a %>% filter(tip_label_in_tree %in% t2$tip.label) %>%
    mutate(rep_of = unname(rep_of[tip_label_in_tree]),
           lineage = ifelse(is_mag, ani_cluster, sub(";.*", "", gtdb_classification)),
           n_mags  = ifelse(!is.na(rep_of), groups$n[match(rep_of, groups$ani_cluster)], ifelse(is_mag, 1, 0)),
           origin  = case_when(ani_cluster %in% deep ~ "Colombian, deep", ani_cluster %in% nested ~ "Colombian, nested",
                               is_mag ~ "known species / US lineages", ani_cluster == "outgroup" ~ "outgroup", TRUE ~ "reference"),
           type    = case_when(!is.na(rep_of) ~ "lineage (collapsed)", is_mag ~ "single MAG", ani_cluster == "outgroup" ~ "outgroup", TRUE ~ "reference genome"),
           text    = case_when(!is.na(rep_of) ~ sprintf("**%s (%d MAGs)**", ital_sp(rep_of), n_mags),
                               is_mag ~ sprintf("%s [%s]", label_in_plot, ital_sp(ani_cluster)),
                               TRUE ~ sprintf("%s [%s]", ital_sp(lineage), ital_sp(host_species))),
           txtcol  = ifelse(is_mag, "black", "grey45")) %>%
    transmute(label = tip_label_in_tree, lineage, n_mags, origin, type, text, txtcol, bold = !is.na(rep_of))
  # ── host matrix: for collapsed tips count all MAGs of the lineage ──
  mat <- bind_rows(
    a %>% filter(is_mag, ani_cluster %in% rep_of) %>% transmute(row = names(rep_of)[match(ani_cluster, rep_of)], host, country),
    a %>% filter(is_mag, !ani_cluster %in% rep_of) %>% transmute(row = tip_label_in_tree, host, country),
    a %>% filter(!is_mag, tip_label_in_tree %in% t2$tip.label) %>% transmute(row = tip_label_in_tree, host, country = "Reference")) %>%
    mutate(country = ifelse(country %in% c("Colombia", "US"), country, "Reference")) %>%
    count(row, host, country, name = "n") %>%
    mutate(group = factor(host_group(host), grp_order))
  if (SLIDE) mat <- mat %>% filter(grepl("^Bombus", host))                     # slide: Bombus host columns only
  host_levels <- mat %>% distinct(host, group) %>% arrange(group, host) %>% pull(host)
  mat$host <- factor(mat$host, host_levels)
  # ── tree panel ──
  t2$edge.length <- t2$edge.length^0.35
  t2$node.label  <- sapply(t2$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
  # lineage origin in greyscale (ordered: deep > nested > known) so that colour belongs to the host panel only
  origin_pal <- c("Colombian, deep" = "black", "Colombian, nested" = "grey55", "known species / US lineages" = "white", reference = "grey85", outgroup = "white")
  p0 <- ggtree(t2, linewidth = 0.45) %<+% d
  p <- p0 +
    geom_nodelab(size = 2.8 * TX, hjust = 1.3, colour = "grey45") +
    geom_tippoint(aes(shape = type, size = n_mags, fill = origin), colour = "grey20", stroke = 0.4) +
    tiplab_md(p0, "text", offset = 0.12, size = 3.9 * TX, colour_col = "txtcol") +
    scale_fill_manual(values = origin_pal, name = "Lineage origin", guide = guide_legend(override.aes = list(shape = 21, size = 4))) +
    scale_shape_manual(values = c("lineage (collapsed)" = 24, "single MAG" = 21, "reference genome" = 22, outgroup = 25), name = NULL, guide = if (SLIDE) "none" else "legend") +
    scale_size_continuous(range = c(2.5, 8), breaks = c(1, 5, 10, 20), guide = "none") +
    labs(title = NULL, subtitle = NULL) +
    (if (SLIDE) theme_tree() else theme_tree2()) + theme(legend.position = "bottom", legend.box = "horizontal", plot.title.position = "plot", plot.subtitle = element_markdown(size = 11.5, lineheight = 1.15), legend.text = element_text(size = 11), legend.title = element_text(size = 12)) +
    xlab(if (SLIDE) NULL else "branch length ^0.35 (display transform)") + xlim(0, max(node.depth.edgelength(t2)) * (if (SLIDE) xf_slide else 2.15))
  if (SLIDE) p <- p +   # Prasad-style: no axis, a small scale bar top-left (1 unit of the ^0.35-transformed branch length)
    annotate("segment", x = 0, xend = 1, y = Ntip(t2) + 0.7, yend = Ntip(t2) + 0.7, colour = "grey30", linewidth = 0.5) +
    annotate("text", x = 0, y = Ntip(t2) + 0.7, hjust = 0, vjust = 1.5, size = 2.9 * TX, colour = "grey40", label = "1   (branch length ^0.35)")
  # highlight the deep Colombian clade(s)
  for (cl in list(deep)) {
    tips_cl <- d$label[d$lineage %in% cl & d$type != "reference genome"]
    if (length(tips_cl) >= 2) p <- p + geom_hilight(node = getMRCA(t2, tips_cl), fill = "grey50", alpha = 0.15, extend = 0.02)
  }
  # ── matrix panel ──
  # subgenus strip above the columns
  strip <- mat %>% distinct(host, group) %>% mutate(x = as.integer(host)) %>% group_by(group) %>% summarise(xmin = min(x) - 0.5, xmax = max(x) + 0.5, .groups = "drop") %>%
    arrange(xmin) %>% mutate(band = c("grey97", "grey90")[(row_number() %% 2) + 1],
           lab = ifelse(group %in% names(SUBGENUS_PAL)[1:5], ifelse(xmax - xmin < 8, paste0(substr(group, 1, 4), "."), as.character(group)), ""))   # short name on narrow bands
  # subgenus names in a thin strip above the matrix (own panel, x aligned by aplot)
  # country is not encoded in the matrix (point shapes clashed with the tree tip shapes; no host species was sampled in
  # both countries, so country is a property of the column and is stated in the slide notes instead)
  hh <- mat %>% distinct(host, group) %>% left_join(strip %>% select(group, band), by = "group")
  hdr <- ggplot(hh, aes(x = host, y = 1)) + geom_tile(fill = hh$band, width = 1, height = 1) +
    annotate("text", x = (strip$xmin + strip$xmax) / 2, y = 1, label = strip$lab, colour = colorspace::darken(grp_pal[as.character(strip$group)], 0.15), fontface = "bold", size = 3.4 * TX) +
    theme_void() + coord_cartesian(clip = "off")
  m <- ggplot(mat, aes(x = host, y = row)) +
    annotate("rect", xmin = strip$xmin, xmax = strip$xmax, ymin = -Inf, ymax = Inf, fill = strip$band) +   # bands under the points
    geom_point(aes(size = n, colour = group, shape = ifelse(country == "Reference", "reference genome (host of isolation)", "MAGs")), stroke = 0.8) +
    geom_text(aes(label = ifelse(n > 1, n, "")), size = 3 * TX, colour = "white", fontface = "bold") +
    scale_colour_manual(values = grp_pal, name = "Host group", guide = if (SLIDE) "none" else "legend") +
    scale_shape_manual(values = c("MAGs" = 16, "reference genome (host of isolation)" = 15), name = NULL) +
    scale_size_continuous(range = c(2.5, 8), breaks = c(1, 5, 10, 20), name = "MAGs") +
    scale_x_discrete(labels = function(x) axis_sp(sub("^Bombus ", "B. ", x))) +
    labs(x = NULL, y = NULL, caption = if (SLIDE) NULL else "Matrix: number of MAGs of each lineage (row) recovered from each host (column); reference genomes show the host they were isolated from.") +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 10.5 * TX), axis.text.y = element_blank(),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "white"), legend.position = if (SLIDE) "bottom" else "right")
  if (SLIDE) m <- m + scale_y_discrete(limits = rev(get_taxa_name(p)))   # keep every tip as a row even when its hosts were filtered out
  pp <- m %>% insert_top(hdr, height = 0.045) %>% insert_left(p, width = if (SLIDE) 1.5 else 1.1)
  if (SLIDE) { out_png <- sub("\\.png$", "_slide.png", out_png); title <- NULL; subtitle <- NULL }
  pp <- aplot::as.patchwork(pp) + patchwork::plot_annotation(title = title, subtitle = if (is.null(subtitle)) NULL else gsub("\n", "<br>", ital_sp_lines(subtitle)),
          theme = theme(plot.title = element_text(size = 17), plot.subtitle = element_markdown(size = 11.5, lineheight = 1.15)))
  if (SLIDE) pp <- (pp + patchwork::plot_layout(guides = "collect") &   # one compact legend row, left-aligned under the tree; methods note bottom-right
    theme(legend.position = "bottom", legend.box = "horizontal", legend.justification = "left", legend.box.just = "left",
          legend.title = element_text(size = 11 * TX), legend.text = element_text(size = 10 * TX), legend.spacing.x = unit(4, "pt"), legend.key.spacing.x = unit(3, "pt"))) +
    patchwork::plot_annotation(caption = method, theme = theme(plot.caption = element_text(size = 8.5 * TX, colour = "grey40", hjust = 1, lineheight = 1.1)))
  W <- if (SLIDE) 16 else 19
  ggsave(out_png, pp, width = W, height = h, dpi = 200, bg = "white")
  ggsave(sub("\\.png$", ".pdf", out_png), pp, width = W, height = h, bg = "white")
  message("Saved ", out_png, "  (", Ntip(t2), " tips; ", length(host_levels), " host columns)")
}

one("snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile", "snod_v5", c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"),
    deep = c("C2", "C4"), nested = c("C1", "C3"),
    expression(italic("Snodgrassella") ~ "lineages and their hosts"),
    paste0("Core-genome tree v5 (533 genes, 62 taxa); lineages with >= 2 MAGs collapsed to one triangle.\n",
           "Tip shade = lineage origin (our classification):\n",
           "**BLACK** Colombian, deep: only Colombian MAGs, below the FastANI floor (< ~78 %) to every known\n",
           "species -> C2 + C4, the deepest split of the genus.\n",
           "**GREY** Colombian, nested: only Colombian MAGs, sister to or inside a known species\n",
           "-> C1 (90 % ANI to S. communis), C3 (with S. sp024103515).\n",
           "**WHITE** known species / US lineages: matches a described species (ANI >= 95 %), MAGs from\n",
           "the US or both countries -> S. alvi_D, S. communis, S. alvi_C."),
    "00_metadata/collapsed/snod_v5_host_matrix.png", h = 8.5, xf_slide = 1.65,
    method = "Core-genome ML tree: 533 single-copy orthologues, 127,575 aa, 62 taxa; IQ-TREE 2.4, partitioned ModelFinder, 1000 UFBoot (shown when >= 70).\nSpecies = 95 % ANI (dRep); lineages with >= 2 MAGs collapsed to one triangle.")
one("gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile", "gilli_v3", "Pasteurella_dagmatis",
    deep = c("G-C2"), nested = c("G-C3"),
    expression(italic("Gilliamella") ~ "lineages and their hosts"),
    paste0("Core-genome tree v3 (959 genes, 57 taxa); lineages with >= 2 MAGs collapsed to one triangle.\n",
           "Tip shade = lineage origin (our classification):\n",
           "**BLACK** Colombian, deep: only Colombian MAGs, no close relative among known species\n",
           "-> G-C2 (87 % ANI to G-C1).\n",
           "**GREY** Colombian, nested: only Colombian MAGs, sister to or inside a known species\n",
           "-> G-C3 (94.6 % ANI to G. bombi, at the species boundary).\n",
           "**WHITE** known species / US lineages: matches a described species (ANI >= 95 %), MAGs from\n",
           "the US or both countries -> G. apicola_C, G-C1, G. bombi, ..."),
    "00_metadata/collapsed/gilli_v3_host_matrix.png", h = 10.5, xf_slide = 2.1,
    method = "Core-genome ML tree: 959 single-copy orthologues, 284,592 aa, 57 taxa; IQ-TREE 2.4, partitioned ModelFinder, 1000 UFBoot (shown when >= 70).\nSpecies = 95 % ANI (dRep); lineages with >= 2 MAGs collapsed to one triangle.")
