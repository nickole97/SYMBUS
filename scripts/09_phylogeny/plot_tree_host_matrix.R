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

# host list for a collapsed group of references: genus abbreviated when > 1 host, each species name italicised on its own
hosts_fmt <- function(h) {
  h <- unique(h)
  sp <- grepl("^[A-Z][a-z]+ [a-z]+( [a-z]+)?$", h) & !h %in% c("Stingless bee", "Unknown")
  if (length(h) > 1) {                                       # "A. florea, andreniformis, cerana"; "A. mellifera, A. m. iberiensis"
    w <- strsplit(h, " "); prev <- NULL
    for (i in seq_along(h)) { if (!sp[i]) next; g <- w[[i]][1]; e <- w[[i]][-1]
      if (!is.null(prev) && prev[1] == g) { if (length(e) > 1 && e[1] == prev[2]) h[i] <- paste(substr(g, 1, 1), ". ", substr(e[1], 1, 1), ". ", e[2], sep = "") else h[i] <- paste(e, collapse = " ") }
      else h[i] <- paste0(substr(g, 1, 1), ". ", paste(e, collapse = " "))
      prev <- c(g, e[1]) }
  }
  paste(ifelse(sp, sprintf("<i>%s</i>", h), h), collapse = ", ")
}
ital_sp_lines <- function(txt) gsub("\\b([SG]\\. [a-z][A-Za-z0-9_]*)", "<i>\\1</i>", txt, perl = TRUE)
host_group <- function(h) {
  sp <- sub("^Bombus ", "", h)
  case_when(grepl("^Apis", h) ~ "Apis", h == "Stingless bee" ~ "Meliponini",
            sp %in% names(subgenus_of) ~ unname(subgenus_of[sp]), TRUE ~ "other")
}

SLIDE <- "slide" %in% commandArgs(trailingOnly = TRUE)   # Rscript plot_tree_host_matrix.R slide -> *_slide.png: Bombus hosts only, outgroups dropped, no notes, larger text
HOMMOLA <- "hommola" %in% commandArgs(trailingOnly = TRUE)   # ... slide hommola -> *_slide_hommola.png: same figure + Hommola R at every tested node (cophylogeny/<tree>/hommola_nodes.tsv)
CARTOON <- "cartoon" %in% commandArgs(trailingOnly = TRUE)   # ... slide cartoon -> *_tree_cartoon.png: tree only, collapsed lineages drawn as clade wedges (length = depth inside the lineage, height ~ sqrt(n genomes))
NATIVE <- "native" %in% commandArgs(trailingOnly = TRUE)     # ... slide native -> *_tree_native.png: same, but with ggtree's own collapse(mode = "max") on the full tree
PIE <- "pie" %in% commandArgs(trailingOnly = TRUE)           # ... slide native pie -> *_tree_native_pie.png: one pie per tip (host species tones) instead of the tile matrix
SG <- "sg" %in% commandArgs(trailingOnly = TRUE)             # ... slide native sg -> *_tree_native_sg.png: tile matrix by host subgenus x country (5 columns) instead of host species
PIE2 <- "pie2" %in% commandArgs(trailingOnly = TRUE)         # ... slide native pie2 -> *_tree_native_pie2.png: two pie columns (Colombia | US), slices = host subgenus, plain subgenus colours
TX <- if (SLIDE) 1.3 else 1
one <- function(treefile, tree_name, outgroups, deep, nested, title, subtitle, out_png, h, xf_slide = 2.7, method = NULL, ani_file = NULL) {
  # ani_file: FastANI all-vs-all (query, ref, ANI, ...); reference genomes with >= 95 % ANI to a lineage's MAGs are treated as
  #           members of that lineage (monophyly test + collapse), so a same-species reference sitting inside a clade no longer blocks the triangle
  # xf_slide: x-range factor of the tree panel in slide mode (room for tip labels; depends on label length per genus)
  # method: one-line methods note, printed small and grey as the caption in slide mode
  t <- root(read.tree(treefile), outgroup = outgroups, resolve.root = TRUE)
  a <- ann %>% filter(tree == tree_name) %>% distinct(tip_label_in_tree, .keep_all = TRUE)
  if (SLIDE) t <- drop.tip(t, union(outgroups, a$tip_label_in_tree[a$ani_cluster == "outgroup"]))   # slide: no outgroups at all (rooting + annotated)
  a <- a[match(t$tip.label, a$tip_label_in_tree), ]; stopifnot(!any(is.na(a$tip_label_in_tree)))
  a$is_mag <- !a$ani_cluster %in% c("reference", "outgroup")
  a$host   <- ifelse(a$is_mag, paste("Bombus", a$host_species), a$host_species)
  # ── collapse lineages (rule of plot_trees_collapsed.R, plus same-species references) ──
  groups <- a %>% filter(is_mag) %>% group_by(ani_cluster) %>% filter(n() >= 2) %>% summarise(tips = list(tip_label_in_tree), n = n(), .groups = "drop")
  ref_in <- list()                                                             # cluster -> reference tips with >= 95 % ANI to its MAGs
  if (!is.null(ani_file)) {
    ani <- read.delim(ani_file, header = FALSE)[, 1:3]; names(ani) <- c("q", "r", "ani")
    ani$q <- sub("\\.(fa|fna|fasta)$", "", basename(ani$q)); ani$r <- sub("\\.(fa|fna|fasta)$", "", basename(ani$r))
    refs <- a$tip_label_in_tree[!a$is_mag & a$ani_cluster == "reference"]
    ref_sp <- setNames(sub(";.*", "", a$gtdb_classification), a$tip_label_in_tree)          # e.g. "G. apicola", "Gilliamella sp.", "S. communis"
    name_ok <- function(ref, cl) { r <- ref_sp[[ref]]; r == cl || grepl(" sp\\.$", r) || r == sub("_[A-Z]+$", "", cl) }   # same name, unnamed, or same species sans GTDB suffix
    for (i in seq_len(nrow(groups))) {
      hit <- ani %>% filter(q %in% groups$tips[[i]], r %in% refs) %>% group_by(r) %>% summarise(ani = max(ani), .groups = "drop") %>% filter(ani >= 95)
      if (!nrow(hit)) next
      ok <- sapply(hit$r, name_ok, cl = groups$ani_cluster[i])
      if (any(!ok)) message("  ", groups$ani_cluster[i], ": reference >= 95 % but named otherwise, NOT merged: ", paste(sprintf("%s = %s (%.1f %%)", hit$r[!ok], ref_sp[hit$r[!ok]], hit$ani[!ok]), collapse = ", "))
      hit <- hit[ok, ]
      if (nrow(hit)) { ref_in[[groups$ani_cluster[i]]] <- hit$r; message("  ", groups$ani_cluster[i], ": reference(s) within species, collapsed with it: ", paste(sprintf("%s (%.1f %%)", hit$r, hit$ani), collapse = ", ")) }
    }
  }
  keep_rep <- character(0); drop <- character(0); stem_len <- list(); absorbed <- character(0); clade_tips <- list()   # representative tip -> all tips it stands for
  for (i in seq_len(nrow(groups))) {
    cl <- groups$ani_cluster[i]; tips <- c(groups$tips[[i]], ref_in[[cl]])
    if (!is.monophyletic(t, tips)) {                                           # a same-species reference breaks monophyly -> collapse the MAGs alone
      if (length(ref_in[[cl]])) { message("  ", cl, ": with its reference(s) not monophyletic, collapsing MAGs only"); ref_in[[cl]] <- NULL; tips <- groups$tips[[i]] }
      if (!is.monophyletic(t, tips)) { message("  not monophyletic, left open: ", cl); next }
    }
    m <- getMRCA(t, tips); stem_len[[tips[1]]] <- t$edge.length[t$edge[, 2] == m]
    keep_rep <- c(keep_rep, tips[1]); drop <- c(drop, tips[-1]); clade_tips[[tips[1]]] <- tips
    if (length(ref_in[[cl]])) absorbed <- c(absorbed, setNames(rep(tips[1], length(ref_in[[cl]])), ref_in[[cl]]))   # ref tip -> representative tip
  }
  # ── collapse groups of reference genomes that are one species (>= 95 % ANI to each other, monophyletic) ──
  ref_groups <- list()
  if (!is.null(ani_file)) {
    refs_left <- setdiff(refs, names(absorbed))
    pr <- ani %>% filter(q %in% refs_left, r %in% refs_left, q != r, ani >= 95)
    if (nrow(pr)) {
      comp <- igraph::components(igraph::graph_from_data_frame(pr[, c("q", "r")], directed = FALSE, vertices = data.frame(name = refs_left)))$membership
      for (k in unique(comp)) {
        mem <- names(comp)[comp == k]; if (length(mem) < 2) next
        if (!is.monophyletic(t, mem)) { message("  reference species not monophyletic, left open: ", paste(mem, collapse = ", ")); next }
        m <- getMRCA(t, mem); stem_len[[mem[1]]] <- t$edge.length[t$edge[, 2] == m]
        drop <- c(drop, mem[-1]); ref_groups[[mem[1]]] <- mem; clade_tips[[mem[1]]] <- mem
        message("  reference species collapsed: ", ref_sp[[mem[1]]], " x", length(mem), " [", paste(unique(a$host_species[match(mem, a$tip_label_in_tree)]), collapse = ", "), "]")
      }
    }
  }
  ref_rep <- setNames(rep(names(ref_groups), lengths(ref_groups)), unlist(ref_groups))       # member ref tip -> representative tip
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
           n_ref   = ifelse(!is.na(rep_of), sapply(tip_label_in_tree, function(x) sum(absorbed == x)), 0L),
           n_grp   = sapply(tip_label_in_tree, function(x) length(ref_groups[[x]])),
           hosts   = sapply(tip_label_in_tree, function(x) if (length(ref_groups[[x]])) hosts_fmt(a$host_species[match(ref_groups[[x]], a$tip_label_in_tree)]) else NA),
           lineage = sapply(seq_along(tip_label_in_tree), function(i) { g <- ref_groups[[tip_label_in_tree[i]]]; if (!length(g)) return(lineage[i])
                       nm <- unique(ref_sp[g]); named <- nm[!grepl(" sp\\.$", nm)]; if (length(named)) named[1] else nm[1] }),   # prefer a named species for the group label
           ref_hosts = sapply(tip_label_in_tree, function(x) { r <- names(absorbed)[absorbed == x]; if (length(r)) hosts_fmt(a$host_species[match(r, a$tip_label_in_tree)]) else NA }),
           text    = case_when(!is.na(rep_of) & n_ref > 0 ~ sprintf("**%s (%d MAGs + %d ref)** [%s]", ital_sp(rep_of), n_mags, n_ref, ref_hosts),   # host of the absorbed reference(s)
                               !is.na(rep_of) ~ sprintf("**%s (%d MAGs)**", ital_sp(rep_of), n_mags),
                               n_grp > 0 ~ sprintf("%s (%d refs) [%s]", ital_sp(lineage), n_grp, hosts),
                               is_mag ~ sprintf("%s [%s]", label_in_plot, ital_sp(ani_cluster)),
                               TRUE ~ sprintf("%s [%s]", ital_sp(lineage), ital_sp(host_species))),
           txtcol  = ifelse(is_mag, "black", "grey45")) %>%
    transmute(label = tip_label_in_tree, lineage, n_mags, origin, type, text, txtcol, bold = !is.na(rep_of))
  # ── host matrix: for collapsed tips count all MAGs of the lineage ──
  mat <- bind_rows(
    a %>% filter(is_mag, ani_cluster %in% rep_of) %>% transmute(row = names(rep_of)[match(ani_cluster, rep_of)], host, country),
    a %>% filter(is_mag, !ani_cluster %in% rep_of) %>% transmute(row = tip_label_in_tree, host, country),
    a %>% filter(!is_mag, tip_label_in_tree %in% t2$tip.label, !tip_label_in_tree %in% names(ref_groups)) %>% transmute(row = tip_label_in_tree, host, country = "Reference"),
    a %>% filter(tip_label_in_tree %in% names(absorbed)) %>% transmute(row = unname(absorbed[tip_label_in_tree]), host, country = "Reference"),   # same-species refs -> lineage row
    a %>% filter(tip_label_in_tree %in% names(ref_rep)) %>% transmute(row = unname(ref_rep[tip_label_in_tree]), host, country = "Reference")) %>%  # collapsed reference species -> one row
    mutate(country = ifelse(country %in% c("Colombia", "US"), country, "Reference")) %>%
    count(row, host, country, name = "n") %>%
    mutate(n = ifelse(country == "Reference", 1L, n)) %>%                        # reference squares: presence only, never a count (size scale = MAGs)
    mutate(group = factor(host_group(host), grp_order))
  if (SLIDE) mat <- mat %>% filter(grepl("^Bombus", host))                     # slide: Bombus host columns only
  host_levels <- mat %>% distinct(host, group) %>% arrange(group, host) %>% pull(host)
  mat$host <- factor(mat$host, host_levels)
  if (NATIVE) {   # ggtree::collapse() on the full tree: each lineage keeps one row, triangle = clade drawn to its deepest tip
    # lineage key (Nickole 2026-12-06): two levels only, as in the host-symbiont network — black = new lineage, white = known species; references grey
    opal <- c("Colombian, deep" = "black", "Colombian, nested" = "black", "known species / US lineages" = "white", reference = "grey85", outgroup = "white")
    tn <- t; tn$edge.length <- tn$edge.length^0.35
    tn$node.label <- sapply(tn$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
    D <- dist.nodes(tn); nodes <- sapply(clade_tips, function(x) getMRCA(tn, x))
    inside <- unique(unlist(lapply(nodes, function(n) setdiff(phangorn::Descendants(tn, n, "all"), n))))
    pn <- ggtree(tn, linewidth = 0.45)
    # shrink each clade vertically before collapsing: keeps ggtree's own wedge shape, height ~ sqrt(n) (same scale as the cartoon mode)
    for (i in seq_along(nodes)) { n <- length(clade_tips[[i]]); pn <- scaleClade(pn, nodes[i], scale = min(1, 2.4 * (0.14 + 0.11 * sqrt(n)) / (n - 1))) }
    yr <- range(pn$data$y[pn$data$isTip])                                              # full extent after scaling (collapsed tips become NA afterwards)
    ymid <- sapply(seq_along(nodes), function(i) mean(range(pn$data$y[match(clade_tips[[i]], pn$data$label)])))   # label at the middle of the wedge base
    for (i in seq_along(nodes)) pn <- collapse(pn, nodes[i], mode = "max", fill = opal[[d$origin[d$label == names(nodes)[i]]]], colour = "grey20", linewidth = 0.4)
    pd <- pn$data
    lab <- bind_rows(tibble(label = names(nodes), node = unname(nodes), depth = mapply(function(n, x) max(D[n, match(x, tn$tip.label)]), nodes, clade_tips)),
                     tibble(label = setdiff(d$label, names(nodes))) %>% mutate(node = match(label, tn$tip.label), depth = 0)) %>%
      left_join(pd %>% select(node, x, y), by = "node") %>% left_join(d, by = "label") %>%
      mutate(y = ifelse(label %in% names(nodes), ymid[match(label, names(nodes))], y))
    # native-mode labels (Nickole 2026-12-06): collapsed lineages drop "+ n ref" and the host (the R cell shows it); single reference
    # genomes drop the host; single MAGs read as GTDB species (host) since they hit a described species. Apis reference groups keep their hosts.
    ai <- match(lab$label, a$tip_label_in_tree)
    lab <- lab %>% mutate(text = case_when(
      type == "lineage (collapsed)" ~ sub(" \\+ \\d+ ref\\)\\*\\* \\[.*\\]$", ")**", text),
      type == "reference genome" & !grepl("refs\\)", text) ~ sub(" \\[.*\\]$", "", text),
      type == "single MAG" ~ sprintf("%s (%s)", ital_sp(a$ani_cluster[ai]), ital_sp(paste0("B. ", a$host_species[ai]))),
      TRUE ~ text))
    # host in brackets -> second line, smaller and grey
    has_sub <- grepl(" \\[.*\\]$", lab$text)
    lab <- lab %>% mutate(sub = ifelse(has_sub, sub("^.*? (\\[.*\\])$", "\\1", text), NA), text = ifelse(has_sub, sub("^(.*?) \\[.*\\]$", "\\1", text), text))
    pn <- pn + geom_text(data = pd %>% filter(!isTip, !node %in% c(inside, nodes)), aes(x = x, y = y, label = label), size = 2.8 * TX, hjust = 1.3, vjust = -0.4, colour = "grey45") +
      geom_point(data = lab %>% filter(depth == 0), aes(x = x, y = y, shape = type, fill = origin), size = 2.8, colour = "grey20", stroke = 0.4) +
      ggtext::geom_richtext(data = lab, aes(x = x + depth + 0.1, y = y, label = text, colour = txtcol), hjust = 0, vjust = 0.5, size = 4.6, fill = NA, label.colour = NA,
                            label.padding = grid::unit(0, "pt"), show.legend = FALSE) +
      ggtext::geom_richtext(data = lab %>% filter(!is.na(sub)), aes(x = x + depth + 0.1, y = y - 0.42, label = sub), hjust = 0, vjust = 0.5, size = 3.6, colour = "grey45",
                            fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt")) +
      scale_colour_identity() +
      scale_shape_manual(values = c("single MAG" = 21, "reference genome" = 22), guide = "none") +
      theme_tree()
    if (PIE2) {   # two pies per tip, one per country column; slices = host subgenus (base colours); reference host = ring in the US column
      sgs <- c("Pyrobombus", "Cullumanobombus", "Thoracobombus", "Bombias"); tone <- SUBGENUS_PAL[sgs]
      xr <- max(lab$x + lab$depth); xc <- c(CO = xr * 1.72, US = xr * 1.72 + xr * 0.3)
      XL <- c(0, xc[["US"]] + xr * 0.85); YL <- c(yr[1] - 1.2, yr[2] + 2.4); kx <- (h / 12) * diff(XL) / diff(YL)
      rad <- function(n) 0.2 + 0.55 * sqrt(n / 22)
      pies <- mat %>% filter(country != "Reference") %>% mutate(c = ifelse(country == "Colombia", "CO", "US")) %>% count(row, c, group, wt = n, name = "n") %>%
        mutate(group = factor(as.character(group), sgs)) %>% arrange(row, c, group) %>% group_by(row, c) %>%
        mutate(tot = sum(n), k = n(), end = 2 * pi * cumsum(n) / tot, start = end - 2 * pi * n / tot, r = rad(tot), y = lab$y[match(row, lab$label)], xp = xc[c]) %>% ungroup()
      rings <- mat %>% filter(country == "Reference") %>% mutate(c = "US", y = lab$y[match(row, lab$label)], xp = xc[["US"]]) %>% group_by(row) %>%
        mutate(k = n(), end = 2 * pi * row_number() / k, start = end - 2 * pi / k) %>% ungroup() %>%
        mutate(rin = coalesce(pies$r[match(paste(row, "US"), paste(pies$row, pies$c))] + 0.07, 0.17), rout = rin + 0.11)
      arcs <- function(d, r0, r1, np = 24, centre = TRUE) bind_rows(lapply(seq_len(nrow(d)), function(i) { a <- seq(d$start[i], d$end[i], length.out = np)
        if (centre && r0[i] == 0) tibble(id = i, key = as.character(d$group[i]), px = d$xp[i] + c(0, r1[i] * sin(a)) * kx, py = d$y[i] + c(0, r1[i] * cos(a)))
        else tibble(id = i, key = as.character(d$group[i]), px = d$xp[i] + c(r1[i] * sin(a), r0[i] * sin(rev(a))) * kx, py = d$y[i] + c(r1[i] * cos(a), r0[i] * cos(rev(a)))) }))
      multi <- pies %>% filter(k > 1); single <- pies %>% filter(k == 1) %>% mutate(start = 0, end = 2 * pi)
      poly_p <- arcs(multi, rep(0, nrow(multi)), multi$r); poly_c <- arcs(single, rep(0, nrow(single)), single$r, np = 60, centre = FALSE); poly_r <- arcs(rings, rings$rin, rings$rout, centre = FALSE)
      tots <- pies %>% distinct(row, c, tot, r, y, xp) %>% mutate(r = ifelse(c == "US" & row %in% rings$row, r + 0.18, r), rx = r * kx)
      plain <- gsub("<[^>]+>|\\*\\*", "", lab$text); cex <- 4.6 * 72.27 / 25.4 / 12
      lab$wid <- sapply(seq_along(plain), function(i) strwidth(plain[i], units = "inches", cex = cex, font = if (lab$bold[i]) 2 else 1)) * 1.06 * diff(XL) / 11.1
      guide <- lab %>% filter(label %in% c(pies$row, rings$row)) %>% mutate(x1 = x + depth + 0.1 + wid + 0.12, x2 = xc[["CO"]] - kx * 0.75 - 0.05)
      lx <- xc[["US"]] + xr * 0.27; ly0 <- yr[2] - 2.6; st <- 0.85; sw <- 0.07 * xr
      leg <- tibble(sg = sgs, yl = ly0 - st * seq_along(sgs))
      pn <- pn +
        geom_segment(data = guide, aes(x = x1, xend = x2, y = y, yend = y), colour = "grey70", linetype = "13", linewidth = 0.45, inherit.aes = FALSE) +
        annotate("segment", x = mean(xc), xend = mean(xc), y = yr[1] - 0.8, yend = yr[2] + 1.0, colour = "grey85", linewidth = 0.4) +
        geom_polygon(data = poly_p, aes(x = px, y = py, group = id, fill = key), colour = "white", linewidth = 0.3, inherit.aes = FALSE) +
        geom_polygon(data = poly_c, aes(x = px, y = py, group = id, fill = key), colour = NA, inherit.aes = FALSE) +
        geom_polygon(data = poly_r, aes(x = px, y = py, group = id, fill = key), colour = "grey30", linewidth = 0.3, inherit.aes = FALSE) +
        geom_text(data = tots, aes(x = xp + rx + 0.06, y = y, label = tot), hjust = 0, size = 3.2 * TX, colour = "grey30", inherit.aes = FALSE) +
        annotate("text", x = xc, y = yr[2] + 1.5, label = c("Colombia", "US"), size = 3.6 * TX, fontface = "bold", colour = "grey30") +
        annotate("rect", xmin = lx - sw / 2, xmax = lx + sw / 2, ymin = leg$yl - 0.3, ymax = leg$yl + 0.3, fill = tone) +
        annotate("text", x = lx + sw, y = leg$yl, label = sgs, hjust = 0, size = 3.3 * TX, colour = "grey20") +
        annotate("text", x = lx - sw / 2, y = min(leg$yl) - st, label = "ring = host of a reference genome", hjust = 0, size = 2.9 * TX, colour = "grey45") +
        scale_fill_manual(values = c(opal, tone), guide = "none") +
        coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off")
      out <- sub("_host_matrix\\.png$", "_tree_native_pie2.png", out_png)
      ggsave(out, pn, width = 12, height = h, dpi = 200, bg = "white"); message("Saved ", out); return(invisible(NULL))
    }
    if (PIE) {   # one pie per tip: slices = host subgenus x country (Colombia = CO tone, US = base colour), radius ~ sqrt(n MAGs); reference host = ring
      key_of <- function(g, cty) paste(g, ifelse(cty == "Colombia", "CO", "US"))
      sgs <- c("Pyrobombus", "Cullumanobombus", "Thoracobombus", "Bombias")
      tone <- c(setNames(SUBGENUS_CO_TONE[sgs], paste(sgs, "CO")), setNames(SUBGENUS_PAL[sgs], paste(sgs, "US")))
      xr <- max(lab$x + lab$depth); xp <- xr * 1.74
      XL <- c(0, xp + xr * 0.95); YL <- c(yr[1] - 1, yr[2] + 2); kx <- (h / 12) * diff(XL) / diff(YL)   # x-radius correction so the pies are round
      rad <- function(n) 0.2 + 0.55 * sqrt(n / 22)
      pies <- mat %>% filter(country != "Reference") %>% mutate(key = key_of(group, country)) %>% count(row, key, wt = n, name = "n") %>%
        mutate(key = factor(key, names(tone))) %>% arrange(row, key) %>% group_by(row) %>%
        mutate(tot = sum(n), end = 2 * pi * cumsum(n) / tot, start = end - 2 * pi * n / tot, r = rad(tot), y = lab$y[match(row, lab$label)]) %>% ungroup()
      rings <- mat %>% filter(country == "Reference") %>% mutate(key = paste(group, "US"), y = lab$y[match(row, lab$label)]) %>% group_by(row) %>%
        mutate(k = n(), end = 2 * pi * row_number() / k, start = end - 2 * pi / k) %>% ungroup() %>%
        mutate(rin = coalesce(pies$r[match(row, pies$row)] + 0.07, 0.17), rout = rin + 0.11)   # reference host = ring around the pie (or alone when no MAGs)
      arc <- function(d, r0, r1) bind_rows(lapply(seq_len(nrow(d)), function(i) { a <- seq(d$start[i], d$end[i], length.out = 24)
        tibble(id = i, key = as.character(d$key[i]), px = xp + c(r1[i] * sin(a), r0[i] * sin(rev(a))) * kx, py = d$y[i] + c(r1[i] * cos(a), r0[i] * cos(rev(a)))) }))
      pies <- pies %>% group_by(row) %>% mutate(k = n()) %>% ungroup()
      circ <- pies %>% filter(k == 1) %>% mutate(start = 0, end = 2 * pi)
      poly_p <- arc(pies %>% filter(k > 1), rep(0, sum(pies$k > 1)), pies$r[pies$k > 1]); poly_r <- arc(rings, rings$rin, rings$rout)
      poly_c <- bind_rows(lapply(seq_len(nrow(circ)), function(i) { a <- seq(0, 2 * pi, length.out = 60)
        tibble(id = i, key = as.character(circ$key[i]), px = xp + circ$r[i] * sin(a) * kx, py = circ$y[i] + circ$r[i] * cos(a)) }))   # one host group -> plain disc, no seam
      plain <- gsub("<[^>]+>|\\*\\*", "", lab$text); cex <- 4.6 * 72.27 / 25.4 / 12   # richtext size (mm) -> cex vs 12 pt
      lab$wid <- sapply(seq_along(plain), function(i) strwidth(plain[i], units = "inches", cex = cex, font = if (lab$bold[i]) 2 else 1)) * 1.06 * diff(XL) / 11.6   # inches -> data units (12 in page, ~0.4 in margins)
      guide <- lab %>% filter(label %in% c(pies$row, rings$row)) %>% mutate(x1 = x + depth + 0.1 + wid + 0.12,
                                x2 = xp - kx * (coalesce(pies$r[match(label, pies$row)], 0) + ifelse(label %in% rings$row, 0.18, 0)) - 0.08)
      tots <- pies %>% distinct(row, tot, r, y) %>% mutate(r = ifelse(row %in% rings$row, r + 0.18, r), rx = r * kx)
      # legend: one row per subgenus, two swatches (CO | US); then the ring key
      lx <- xp + xr * 0.28; ly0 <- yr[2] + 0.3; st <- 0.9; sw <- 0.11 * xr
      leg <- tibble(sg = sgs, yl = ly0 - st * (seq_along(sgs))); has_co <- sgs %in% unique(mat$group[mat$country == "Colombia"])
      pn <- pn +
        geom_segment(data = guide, aes(x = x1, xend = x2, y = y, yend = y), colour = "grey70", linetype = "13", linewidth = 0.45, inherit.aes = FALSE) +
        geom_polygon(data = poly_p, aes(x = px, y = py, group = id, fill = key), colour = "white", linewidth = 0.3, inherit.aes = FALSE) +
        geom_polygon(data = poly_c, aes(x = px, y = py, group = id, fill = key), colour = NA, inherit.aes = FALSE) +
        geom_polygon(data = poly_r, aes(x = px, y = py, group = id, fill = key), colour = "grey30", linewidth = 0.3, inherit.aes = FALSE) +
        geom_text(data = tots, aes(x = xp + rx + 0.08, y = y, label = tot), hjust = 0, size = 3.4 * TX, colour = "grey30", inherit.aes = FALSE) +
        annotate("text", x = xp, y = yr[2] + 1.3, label = "Hosts (MAGs)", size = 3.6 * TX, fontface = "bold", colour = "grey30") +
        annotate("text", x = c(lx, lx + sw), y = ly0, label = c("CO", "US"), size = 3.1 * TX, colour = "grey40", fontface = "bold") +
        annotate("rect", xmin = lx - sw * 0.4, xmax = lx + sw * 0.4, ymin = leg$yl[has_co] - 0.33, ymax = leg$yl[has_co] + 0.33, fill = tone[paste(sgs[has_co], "CO")]) +
        annotate("text", x = lx, y = leg$yl[!has_co], label = "\u2013", size = 3.2 * TX, colour = "grey60") +
        annotate("rect", xmin = lx + sw * 0.6, xmax = lx + sw * 1.4, ymin = leg$yl - 0.33, ymax = leg$yl + 0.33, fill = tone[paste(sgs, "US")]) +
        annotate("text", x = lx + sw * 1.6, y = leg$yl, label = sgs, hjust = 0, size = 3.3 * TX, colour = "grey20") +
        annotate("text", x = lx - sw * 0.4, y = min(leg$yl) - st * 1.1, label = "ring = host of a reference genome", hjust = 0, size = 2.9 * TX, colour = "grey45") +
        scale_fill_manual(values = c(opal, tone), guide = "none") +
        coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off")
      out <- sub("_host_matrix\\.png$", "_tree_native_pie.png", out_png)
      ggsave(out, pn, width = 12, height = h, dpi = 200, bg = "white"); message("Saved ", out); return(invisible(NULL))
    }
    if (SG) {   # tile matrix by subgenus x country: columns CO (Cull, Thor) | US (Pyro, Thor, Bomb); cell = n MAGs; R = reference host
      sgs <- c("Pyrobombus", "Cullumanobombus", "Thoracobombus", "Bombias")
      tone <- c(setNames(SUBGENUS_CO_TONE[sgs], paste(sgs, "CO")), setNames(SUBGENUS_PAL[sgs], paste(sgs, "US")))
      cty <- function(x) ifelse(x == "Colombia", "CO", "US")
      hm <- mat %>% mutate(c = cty(country), ref = country == "Reference") %>% count(row, group, c, ref, wt = n, name = "n") %>%
        mutate(key = paste(group, c), y = lab$y[match(row, lab$label)], txt = ifelse(ref, "R", as.character(n)))
      cols <- tibble(key = c(paste(c("Cullumanobombus", "Thoracobombus"), "CO"), paste(c("Pyrobombus", "Thoracobombus", "Bombias"), "US"))) %>%
        filter(key %in% hm$key) %>% mutate(i = row_number(), c = sub(".* ", "", key), sg = sub(" .*", "", key))
      xr <- max(lab$x + lab$depth); x0 <- xr * 1.74; cw <- xr * 0.105
      cols <- cols %>% mutate(xc = x0 + (i - 0.5) * cw + ifelse(c == "US", cw * 0.25, 0))   # small gap between the two country blocks
      hm <- hm %>% inner_join(cols %>% select(key, xc), by = "key")
      blocks <- cols %>% group_by(c) %>% summarise(xmin = min(xc) - cw / 2, xmax = max(xc) + cw / 2, .groups = "drop") %>% mutate(lab = c(CO = "Colombia", US = "US")[c])
      ytop <- yr[2] + 1.2
      pn <- pn +
        annotate("rect", xmin = blocks$xmin, xmax = blocks$xmax, ymin = yr[1] - 0.8, ymax = ytop - 0.2, fill = c(CO = "grey95", US = "grey90")[blocks$c]) +
        geom_tile(data = hm, aes(x = xc, y = y, fill = key, alpha = ifelse(ref, 0.3, 1)), width = cw * 0.9, height = 0.8, colour = NA, inherit.aes = FALSE) +
        geom_text(data = hm, aes(x = xc, y = y, label = txt), size = 3.6 * TX, colour = ifelse(hm$ref, "grey30", "white"), fontface = "bold", inherit.aes = FALSE) +
        geom_text(data = cols, aes(x = xc, y = ytop - 0.1, label = sg), angle = 45, hjust = 0, vjust = 0.3, size = 3.3 * TX, colour = colorspace::darken(grp_pal[cols$sg], 0.15), fontface = "bold", inherit.aes = FALSE) +
        geom_text(data = blocks, aes(x = (xmin + xmax) / 2, y = yr[1] - 1.3, label = lab), size = 3.6 * TX, fontface = "bold", colour = "grey30", inherit.aes = FALSE) +
        annotate("text", x = max(blocks$xmax), y = yr[1] - 2.1, label = "R = host of a reference genome", hjust = 1, size = 2.9 * TX, colour = "grey45") +
        scale_alpha_identity() + scale_fill_manual(values = c(opal, tone), guide = "none") +
        coord_cartesian(xlim = c(0, max(blocks$xmax) + cw * 1.6), ylim = c(yr[1] - 2.4, ytop + 4.5), clip = "off")
      out <- sub("_host_matrix\\.png$", "_tree_native_sg.png", out_png)
      ggsave(out, pn, width = 11.5, height = h, dpi = 200, bg = "white"); message("Saved ", out); return(invisible(NULL))
    }
    # ── host matrix drawn on the tree: one tile per host species; cell = n MAGs on ONE grey ramp (plain heatmap);
    #    subgenus = coloured strip under the columns; country = shape under the species name (circle Colombia, triangle US); "R" = reference host ──
    xr <- max(lab$x + lab$depth); x0 <- xr * 1.74; cw <- xr * 0.07
    gcol <- GENUS_PAL[[if (grepl("^snod", tree_name)) "Snodgrassella" else "Gilliamella"]]          # heatmap in the genus hue (sequential, one hue)
    ramp <- c(colorspace::lighten(gcol, 0.88, space = "HLS"),                                     # index n + 1: 0 MAGs = faint tint, 8+ = darkest
              colorRampPalette(c(colorspace::lighten(gcol, 0.55, space = "HLS"), gcol, colorspace::darken(gcol, 0.45, space = "combined")))(8))
    # full grid (every tip row x every host column) so it reads as a heatmap; row bounds = midpoints between neighbouring rows
    ys <- sort(unique(lab$y)); gap <- diff(ys); lo <- c(ys[1] - gap[1] / 2, ys[-1] - gap / 2); hi <- c(ys[-length(ys)] + gap / 2, ys[length(ys)] + gap[length(gap)] / 2)
    rb <- tibble(y = ys, ymin = lo, ymax = hi)
    cty_of <- a %>% filter(is_mag) %>% distinct(host, country) %>% filter(country %in% c("Colombia", "US"))                      # country of each sampled host species
    gapw <- 0.45 * cw                                                                               # gap between subgenus blocks
    cols <- mat %>% distinct(host, group) %>% arrange(host) %>%
      mutate(gi = as.integer(factor(as.character(group), unique(as.character(group)))), xc = x0 + (as.integer(host) - 0.5) * cw + (gi - 1) * gapw,
             country = cty_of$country[match(host, cty_of$host)], shp = ifelse(is.na(country), NA, ifelse(country == "Colombia", 21, 24)))
    hm <- tidyr::expand_grid(row = intersect(lab$label, mat$row), host = factor(levels(mat$host), levels(mat$host))) %>%   # rows with a Bombus host only (no row for Apis / stingless-bee references)
      left_join(mat %>% group_by(row, host) %>% summarise(n = sum(n[country != "Reference"]), ref = any(country == "Reference"), .groups = "drop"), by = c("row", "host")) %>%
      mutate(n = coalesce(n, 0L), ref = coalesce(ref, FALSE), y = lab$y[match(row, lab$label)], xc = cols$xc[match(host, cols$host)],
             txt = ifelse(ref, "R", ifelse(n > 0, as.character(n), "")), col = ifelse(ref, "white", ramp[pmin(9, n + 1)]), tcol = ifelse(ref, "grey35", ifelse(n >= 4, "white", "grey15"))) %>%
      left_join(rb, by = "y")
    bands <- cols %>% group_by(group) %>% summarise(xmin = min(xc) - cw / 2, xmax = max(xc) + cw / 2, .groups = "drop") %>%
      mutate(narrow = xmax - xmin < 4.5 * cw, lab = ifelse(narrow, paste0(substr(group, 1, 4), "."), as.character(group)),
             lx = ifelse(narrow, xmin + cw * 0.1, (xmin + xmax) / 2), hj = ifelse(narrow, 0, 0.5))   # narrow bands: label left-aligned so it does not collide with the neighbour
    ytop <- yr[2] + 1.2; ystrip <- yr[1] - 0.95
    # dotted guide from the end of each label to its matrix row (rows with cells only); label width measured in inches -> data units
    XL <- c(0, x0 + nrow(cols) * cw + cw); plain <- gsub("<[^>]+>|\\*\\*", "", lab$text); cex <- 4.6 * 72.27 / 25.4 / 12
    lab$wid <- sapply(seq_along(plain), function(i) strwidth(plain[i], units = "inches", cex = cex, font = if (lab$bold[i]) 2 else 1)) * 1.06 * diff(XL) / 12.6
    guide <- lab %>% filter(label %in% hm$row[hm$n > 0 | hm$ref]) %>% mutate(x1 = x + depth + 0.1 + wid + 0.12, x2 = min(bands$xmin) - 0.06)
    pn <- pn +
      geom_segment(data = guide, aes(x = x1, xend = x2, y = y, yend = y), colour = "grey72", linetype = "13", linewidth = 0.45, inherit.aes = FALSE) +
      geom_rect(data = hm, aes(xmin = xc - cw / 2, xmax = xc + cw / 2, ymin = ymin, ymax = ymax), fill = hm$col, colour = "white", linewidth = 0.5, inherit.aes = FALSE) +
      geom_rect(data = hm %>% filter(ref), aes(xmin = xc - cw / 2 + 0.03, xmax = xc + cw / 2 - 0.03, ymin = ymin + 0.08, ymax = ymax - 0.08), fill = NA, colour = "grey55", linewidth = 0.4, inherit.aes = FALSE) +
      geom_text(data = hm, aes(x = xc, y = y, label = txt), size = 3.4 * TX, colour = hm$tcol, fontface = "bold", inherit.aes = FALSE) +
      geom_text(data = cols, aes(x = xc, y = ytop + 0.55, label = sub("^Bombus ", "", host)), angle = 60, hjust = 0, vjust = 0.3, size = 3.2 * TX, colour = "grey30", fontface = "italic", inherit.aes = FALSE) +
      geom_point(data = cols %>% filter(!is.na(shp)), aes(x = xc, y = ytop + 0.1), shape = cols$shp[!is.na(cols$shp)], size = 2.6, fill = "grey25", colour = "grey25", inherit.aes = FALSE) +
      annotate("rect", xmin = bands$xmin + cw * 0.05, xmax = bands$xmax - cw * 0.05, ymin = ystrip - 0.22, ymax = ystrip + 0.22, fill = grp_pal[as.character(bands$group)]) +
      geom_text(data = bands, aes(x = lx, y = ystrip - 0.85, label = lab), hjust = bands$hj, size = 3.2 * TX, fontface = "bold", colour = colorspace::darken(grp_pal[as.character(bands$group)], 0.15), inherit.aes = FALSE) +
      annotate("point", x = c(x0, x0 + 3.6 * cw), y = ystrip - 1.9, shape = c(21, 24), size = 2.6, fill = "grey25", colour = "grey25") +
      annotate("text", x = c(x0, x0 + 3.6 * cw) + cw * 0.4, y = ystrip - 1.9, label = c("Colombia", "US"), hjust = 0, size = 3 * TX, colour = "grey35") +
      annotate("text", x = max(bands$xmax), y = ystrip - 1.9, label = "R = host of a reference genome", hjust = 1, size = 2.8 * TX, colour = "grey45") +
      scale_fill_manual(values = opal, guide = "none") +
      annotate("rect", xmin = 0.03 * xr + c(0, 0.31, 0.65) * xr, xmax = 0.09 * xr + c(0, 0.31, 0.65) * xr, ymin = yr[1] - 2.2, ymax = yr[1] - 1.7, fill = c("black", "white", "grey85"), colour = "grey20", linewidth = 0.4) +   # lineage key, bottom-left
      annotate("text", x = 0.10 * xr + c(0, 0.31, 0.65) * xr, y = yr[1] - 1.95, label = c("new lineage", "known species", "reference genome"), hjust = 0, size = 3 * TX, colour = "grey25") +
      annotate("text", x = 0.03 * xr, y = yr[1] - 1.15, label = "Symbiont status", hjust = 0, size = 3.1 * TX, fontface = "bold", colour = "grey25") +
      coord_cartesian(xlim = c(0, max(cols$xc) + cw), ylim = c(yr[1] - 3.2, ytop + 3.5), clip = "off")
    pn <- pn + annotate("segment", x = 0, xend = 1, y = yr[2] + 1, yend = yr[2] + 1, colour = "grey30", linewidth = 0.5) +
      annotate("text", x = 0, y = yr[2] + 1, hjust = 0, vjust = 1.5, size = 2.9 * TX, colour = "grey40", label = "1   (branch length ^0.35)")
    out <- sub("_host_matrix\\.png$", "_tree_native.png", out_png)
    ggsave(out, pn, width = 13, height = h, dpi = 200, bg = "white"); message("Saved ", out); return(invisible(NULL))
  }
  # ── tree panel ──
  t2$edge.length <- t2$edge.length^0.35
  t2$node.label  <- sapply(t2$node.label, function(x) { u <- suppressWarnings(as.numeric(sub(".*/", "", x))); if (!is.na(u) && u >= 70) as.character(round(u)) else "" })
  # lineage origin in greyscale (ordered: deep > nested > known) so that colour belongs to the host panel only
  origin_pal <- c("Colombian, deep" = "black", "Colombian, nested" = "grey55", "known species / US lineages" = "white", reference = "grey85", outgroup = "white")
  p0 <- ggtree(t2, linewidth = 0.45) %<+% d
  if (CARTOON) {   # wedge per collapsed tip: apex at the lineage MRCA, length = deepest tip inside it (same ^0.35 transform), height ~ sqrt(n)
    tt <- t; tt$edge.length <- tt$edge.length^0.35; D <- dist.nodes(tt)
    wd <- tibble(label = names(clade_tips), n = lengths(clade_tips),
                 depth = sapply(clade_tips, function(x) max(D[getMRCA(t, x), match(x, t$tip.label)])), hw = 0.14 + 0.11 * sqrt(n))
    pd <- p0$data; to <- pd %>% filter(isTip) %>% arrange(y)
    rh <- ifelse(to$label %in% wd$label, pmax(1, 2 * wd$hw[match(to$label, wd$label)] + 0.45), 1)   # taller rows for wedges
    pd$y[match(to$node, pd$node)] <- cumsum(rh) - rh / 2
    inn <- pd$node[!pd$isTip]
    for (k in seq_len(Ntip(t2))) for (nd in inn) pd$y[pd$node == nd] <- mean(pd$y[pd$parent == nd & pd$node != nd])
    p0$data <- pd
    wd <- pd %>% filter(label %in% wd$label) %>% select(label, x, y, origin) %>% inner_join(wd, by = "label")
    wp <- wd %>% rowwise() %>% reframe(label, origin, px = c(x, x + depth, x + depth), py = c(y, y + hw, y - hw))
    tipd <- pd %>% filter(isTip) %>% left_join(wd %>% select(label, depth), by = "label") %>% mutate(xl = x + coalesce(depth, 0))
  }
  p <- p0 +
    geom_nodelab(size = 2.8 * TX, hjust = 1.3, colour = "grey45") +
    (if (CARTOON) list(
       geom_polygon(data = wp, aes(x = px, y = py, group = label, fill = origin), colour = "grey20", linewidth = 0.4, inherit.aes = FALSE),
       geom_point(data = tipd %>% filter(is.na(depth)), aes(x = x, y = y, shape = type, fill = origin), size = 2.8, colour = "grey20", stroke = 0.4, inherit.aes = FALSE),
       ggtext::geom_richtext(data = tipd, aes(x = xl + 0.1, y = y, label = text, colour = txtcol), hjust = 0, size = if (SLIDE) 4.6 else 3.9,
                             fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt"), inherit.aes = FALSE, show.legend = FALSE), scale_colour_identity())
     else list(geom_tippoint(aes(shape = type, size = n_mags, fill = origin), colour = "grey20", stroke = 0.4),
               tiplab_md(p0, "text", offset = 0.12, size = if (SLIDE) 4.6 else 3.9, colour_col = "txtcol"))) +
    scale_fill_manual(values = origin_pal, name = "Colombian lineage", breaks = c("Colombian, deep", "Colombian, nested"), labels = c("deep", "nested"),
                      guide = guide_legend(override.aes = list(shape = 22, size = 5))) +   # white tips (described species or US lineages) need no key
    scale_shape_manual(values = c("lineage (collapsed)" = 24, "single MAG" = 21, "reference genome" = 22, outgroup = 25), name = NULL, guide = if (SLIDE) "none" else "legend") +
    scale_size_continuous(range = c(2.5, 8), breaks = c(1, 5, 10, 20), guide = "none") +
    labs(title = NULL, subtitle = NULL) +
    (if (SLIDE) theme_tree() else theme_tree2()) + theme(legend.position = "bottom", legend.box = "horizontal", plot.title.position = "plot", plot.subtitle = element_markdown(size = 11.5, lineheight = 1.15), legend.text = element_text(size = 11), legend.title = element_text(size = 12)) +
    xlab(if (SLIDE) NULL else "branch length ^0.35 (display transform)") + xlim(0, (if (CARTOON) max(wp$px, node.depth.edgelength(t2)) else max(node.depth.edgelength(t2))) * (if (SLIDE) xf_slide else 2.35))
  if (SLIDE) p <- p +   # Prasad-style: no axis, a small scale bar top-left (1 unit of the ^0.35-transformed branch length)
    annotate("segment", x = 0, xend = 1, y = max(p0$data$y) + 0.7, yend = max(p0$data$y) + 0.7, colour = "grey30", linewidth = 0.5) +
    annotate("text", x = 0, y = max(p0$data$y) + 0.7, hjust = 0, vjust = 1.5, size = 2.9 * TX, colour = "grey40", label = "1   (branch length ^0.35)")
  # highlight the deep Colombian clade(s)
  for (cl in if (CARTOON) list() else list(deep)) {
    tips_cl <- d$label[d$lineage %in% cl & d$type != "reference genome"]
    if (length(tips_cl) >= 2) p <- p + geom_hilight(node = getMRCA(t2, tips_cl), fill = "grey50", alpha = 0.15, extend = 0.02)
  }
  # ── Hommola results on the collapsed tree (twin slide) ──
  hom_line <- NULL
  if (HOMMOLA) {
    hn <- read.delim(sprintf("cophylogeny/%s/hommola_nodes.tsv", tree_name)); ht <- read.delim(sprintf("cophylogeny/%s/hommola_node_tips.tsv", tree_name))
    to_rep <- setNames(t2$tip.label, t2$tip.label)                                    # tip in the full tree -> tip in the collapsed tree
    for (r in keep_rep) { cl <- rep_of[[r]]; to_rep[a$tip_label_in_tree[a$is_mag & a$ani_cluster == cl]] <- r }
    hm <- bind_rows(lapply(seq_len(nrow(hn)), function(i) {
      tips <- unique(to_rep[ht$mag_id[ht$node == hn$node[i]]]); tips <- tips[!is.na(tips)]
      if (length(tips) >= 2) tibble(node = getMRCA(t2, tips), tip = NA) else tibble(node = which(t2$tip.label == tips), tip = tips) })) %>%
      bind_cols(hn %>% select(n_mags, r, p, sig_strict)) %>%
      group_by(node) %>% slice_max(n_mags, n = 1, with_ties = FALSE) %>% ungroup()  # nested tested nodes that fall inside one collapsed lineage: keep the outermost
    # three classes for the talk: co-diversifying (Prasad criterion) red; correlated but below the R cutoff pink; tested, no signal grey
    cls <- function(r, p, strict) ifelse(strict, "red", ifelse(p < 0.01 & r >= 0.5, "pink", "grey"))
    cls_fill <- c(red = "#B2182B", pink = "#F4A6A6", grey = "grey88"); cls_size <- c(red = 6, pink = 4.2, grey = 3)
    xy <- p$data %>% select(node, x, y) %>% inner_join(hm, by = "node") %>%
      mutate(cls = cls(r, p, sig_strict), fill = cls_fill[cls], sz = cls_size[cls], lab = sprintf("R %.2f", r))
    inner <- xy %>% filter(is.na(tip)); at_tip <- xy %>% filter(!is.na(tip))
    # nodes inside a collapsed lineage: small point + "within lineage: R" as a sub-line under the lineage label
    inner <- inner %>% mutate(hj = ifelse(x < 0.25 * max(x), -0.2, 1.15))   # label to the right for nodes at the left edge (root)
    at_tip <- at_tip %>% mutate(xs = x + 0.17, ys = y - 0.42)
    p <- p +
      geom_point(data = inner, aes(x = x, y = y), fill = inner$fill, size = inner$sz, shape = 21, colour = "grey20", stroke = 0.5, inherit.aes = FALSE) +
      geom_text(data = inner, aes(x = x, y = y, label = lab), size = 3 * TX, hjust = inner$hj, vjust = -0.55, colour = "grey20", fontface = ifelse(inner$sig_strict, "bold", "plain"), inherit.aes = FALSE) +
      geom_point(data = at_tip, aes(x = xs, y = ys), fill = at_tip$fill, size = at_tip$sz * 0.7, shape = 21, colour = "grey20", stroke = 0.5, inherit.aes = FALSE) +
      geom_text(data = at_tip, aes(x = xs + 0.08, y = ys, label = paste("within lineage:", lab)), size = 2.7 * TX, hjust = 0, vjust = 0.5, colour = "grey30", fontface = ifelse(at_tip$sig_strict, "bold", "plain"), inherit.aes = FALSE)
    sm <- readLines(sprintf("cophylogeny/%s/hommola_summary.txt", tree_name))
    n_tested <- as.integer(sub(".* (\\d+) nodes tested.*", "\\1", sm[1])); n_sig <- as.integer(sub(".*: (\\d+) .*", "\\1", sm[2]))
    null_mean <- sub(".*mean ([0-9.]+), max.*", "\\1", sm[3]); emp_p <- sub(".*= ([0-9.]+)$", "\\1", sm[4])
    hom_line <- sprintf("Hommola test node by node (criteria of Prasad et al. 2025; nodes with >= 7 MAGs, >= 3 host species). RED = co-diversifying (R > 0.75, p < 0.01); PINK = correlated, below the R cutoff (p < 0.01, R >= 0.5); GREY = no signal.\n'within lineage' = node inside a collapsed triangle. %d of %d nodes co-diversify; expected %s under host-label shuffling (1000x), P = %s.",
                        n_sig, n_tested, null_mean, emp_p)
  }
  if (CARTOON) {   # tree only (matrix redesign pending)
    out <- sub("_host_matrix\\.png$", "_tree_cartoon.png", out_png)
    p <- p + theme(legend.position = "bottom", legend.justification = "left")
    ggsave(out, p, width = 10, height = h, dpi = 200, bg = "white"); message("Saved ", out); return(invisible(NULL))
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
  if (SLIDE) { out_png <- sub("\\.png$", if (HOMMOLA) "_slide_hommola.png" else "_slide.png", out_png); title <- NULL; subtitle <- NULL }
  if (!is.null(hom_line)) method <- paste(hom_line, method, sep = "\n")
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
           "**WHITE** all other lineages: a described species (ANI >= 95 %; MAGs from either country) or a lineage\n",
           "found in the US -> S. alvi_D, S. communis, S. alvi_C, S. sp024103515 (Colombian MAG, described species)."),
    "00_metadata/collapsed/snod_v5_host_matrix.png", h = 8.5, xf_slide = 2.4, ani_file = "~/Desktop/Ch2/snod_v5_allvsall.tsv",
    method = "Core-genome ML tree: 533 single-copy orthologues, 127,575 aa, 62 taxa; IQ-TREE 2.4, partitioned ModelFinder, 1000 UFBoot (shown when >= 70).\nSpecies = 95 % ANI (dRep); lineages with >= 2 MAGs collapsed to one triangle; reference genomes of one species collapsed to one tip.")
one("gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile", "gilli_v3", "Pasteurella_dagmatis",
    deep = c("G-C2"), nested = c("G-C3"),
    expression(italic("Gilliamella") ~ "lineages and their hosts"),
    paste0("Core-genome tree v3 (959 genes, 57 taxa); lineages with >= 2 MAGs collapsed to one triangle.\n",
           "Tip shade = lineage origin (our classification):\n",
           "**BLACK** Colombian, deep: only Colombian MAGs, no close relative among known species\n",
           "-> G-C2 (87 % ANI to G-C1).\n",
           "**GREY** Colombian, nested: only Colombian MAGs, sister to or inside a known species\n",
           "-> G-C3 (94.6 % ANI to G. bombi, at the species boundary).\n",
           "**WHITE** all other lineages: a described species (ANI >= 95 %; MAGs from either country) or a lineage\n",
           "found in the US -> G. apicola_C, G. apicola_M, G. bombi, G-C1 (US-only, no described species), ..."),
    "00_metadata/collapsed/gilli_v3_host_matrix.png", h = 10.5, xf_slide = 2.1, ani_file = "~/Desktop/Ch2/gilli_allvsall.tsv",
    method = "Core-genome ML tree: 959 single-copy orthologues, 284,592 aa, 57 taxa; IQ-TREE 2.4, partitioned ModelFinder, 1000 UFBoot (shown when >= 70).\nSpecies = 95 % ANI (dRep); lineages with >= 2 MAGs collapsed to one triangle; reference genomes of one species collapsed to one tip.")
