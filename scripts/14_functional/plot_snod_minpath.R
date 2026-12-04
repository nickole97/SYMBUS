#!/usr/bin/env Rscript
# plot_snod_minpath.R — MinPath pathway prevalence per Snodgrassella lineage (backup of the module panel; replaces
# ko_functional_overview.Rmd §15, which was per host species = per lineage, and kept eukaryote-only maps).
# MinPath (parsimony on KofamScan KOs) -> pathway present/absent per MAG; cell = fraction of the lineage's MAGs with
# the pathway. Eukaryote-only maps removed (05xxx, 04xxx except 04112/04122, 01524, 03008, 03013, 03050), as in the Rmd §11.
# Pathways shown: the TOP_N most variable across lineages. Output: New/committee_figures/snod_minpath_pathways.{png,pdf,tsv}
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/14_functional"); source("functional_lib.R")
TOP_N <- 20
mp <- read.table("~/Desktop/Ch2/minpath_matrix.tsv", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
colnames(mp) <- sub("^X", "", colnames(mp))
euk <- colnames(mp)[(startsWith(colnames(mp), "05")) | (startsWith(colnames(mp), "04") & !colnames(mp) %in% c("04112", "04122")) | colnames(mp) %in% c("01524", "03008", "03013", "03050")]
mp <- mp[, !colnames(mp) %in% euk]
kn <- read.table("~/Desktop/Ch2/KEGG-pathway.txt", sep = "\t", header = FALSE, col.names = c("pathway", "name"), quote = "") %>% mutate(pathway = sprintf("%05d", as.integer(pathway)))
li <- lineages("snod_v5", deep = c("C2", "C4"), nested = c("C1", "C3")) %>% filter(mag %in% rownames(mp))
ORDER <- c("S. communis", "C1", "S. alvi_C", "S. alvi_D", "S. sp024103515", "C2", "C4"); ORDER <- ORDER[ORDER %in% li$lineage]
prev <- sapply(split(li$mag, li$lineage), function(m) colMeans(mp[m, , drop = FALSE]))      # pathway x lineage
prev <- prev[, ORDER]
v <- apply(prev, 1, var); keep <- names(sort(v[v > 0], decreasing = TRUE))[1:min(TOP_N, sum(v > 0))]
pw_ord <- keep[hclust(dist(prev[keep, ]), "ward.D2")$order]                                  # pathways ordered by profile similarity
pname <- setNames(str_trunc(sub(" - .*", "", kn$name[match(keep, kn$pathway)]), 30), keep)
n_l <- li %>% count(lineage, origin, name = "n_mags")
df <- as.data.frame(as.table(prev[keep, , drop = FALSE])) %>% setNames(c("pathway", "lineage", "frac")) %>%
  mutate(pathway = as.character(pathway), lineage = factor(as.character(lineage), ORDER)) %>% left_join(n_l, by = "lineage") %>%
  mutate(module = factor(pathway, pw_ord), label = ifelse(n_mags > 1, sprintf("%.2f", frac), ifelse(frac > 0, "+", "")))
MODULES <- setNames(pw_ord, pw_ord)
n_by <- df %>% distinct(lineage, n_mags, origin)
# ── cladogram of the lineages: real topology of the snod_v5 core-genome tree, one representative MAG per lineage, no branch lengths ──
suppressMessages({ library(ape); library(ggtree); library(aplot); library(patchwork) })
tr <- read.tree(file.path(PHY, "snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile"))
tr <- root(tr, outgroup = c("Simonsiella_muelleri", "Rivihabitans_pingtungensis"), resolve.root = TRUE)
rep_tip <- li %>% group_by(lineage) %>% slice(1) %>% ungroup() %>% select(lineage, mag)
ct <- keep.tip(tr, rep_tip$mag); ct$tip.label <- rep_tip$lineage[match(ct$tip.label, rep_tip$mag)]; ct$edge.length <- NULL; ct$node.label <- NULL
td <- n_by %>% transmute(label = as.character(lineage), n_mags, origin, shape = ifelse(n_mags >= 2, "lineage (>= 2 MAGs)", "single MAG"),
                      md = ifelse(grepl("^S\\.", label), sprintf("<i>%s</i> (n = %d)", label, n_mags), sprintf("%s (n = %d)", label, n_mags)))
p0 <- ggtree(ct, branch.length = "none", linewidth = 0.5) %<+% td
p <- p0 + geom_tippoint(aes(fill = origin, shape = shape), size = 4, colour = "grey20", stroke = 0.4) +
  tiplab_md(p0, "md", offset = 0.45, size = 4.2) +
  scale_fill_manual(values = ORIGIN_PAL, name = "Colombian lineage", breaks = c("Colombian, deep", "Colombian, nested"), labels = c("deep", "nested"), guide = guide_legend(override.aes = list(shape = 22, size = 5), order = 1, nrow = 2)) +
  scale_shape_manual(values = c("lineage (>= 2 MAGs)" = 24, "single MAG" = 21), name = NULL, guide = guide_legend(order = 2, nrow = 2)) +
  xlim(0, max(node.depth(ct)) * 1.75) + theme_tree()
ORD <- rev(get_taxa_name(p))
SHORT <- pname
RED <- GENUS_PAL[["Snodgrassella"]]
m <- ggplot(df, aes(x = module, y = lineage)) +
  geom_tile(aes(fill = frac), colour = "white", linewidth = 1) +
  geom_text(aes(label = label, colour = frac > 0.55), size = 2.9, show.legend = FALSE) +
  scale_fill_gradient(low = "grey97", high = RED, limits = c(0, 1), labels = scales::percent, name = "MAGs with the\npathway   ") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_x_discrete(limits = pw_ord, labels = SHORT[pw_ord], position = "top") +
  scale_y_discrete(limits = ORD) +
  labs(x = NULL, y = NULL) + coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 10, colour = "grey10", angle = 50, hjust = 0, vjust = 0), axis.text.y = element_blank(),
        legend.key.width = unit(0.9, "cm"), plot.margin = margin(5, 70, 5, 5))
pp <- aplot::as.patchwork(m %>% insert_left(p, width = 0.42)) + plot_layout(guides = "collect") +
  plot_annotation(title = expression(italic("Snodgrassella") ~ "lineages: KEGG pathways inferred with MinPath"),
                  caption = sprintf("Cladogram: topology of the core-genome tree (one representative per lineage). Cell = fraction of the lineage's MAGs in which MinPath infers the pathway (KofamScan KOs, parsimony);\n+ = present in the single MAG. %d most variable pathways across lineages; %d eukaryote-only KEGG maps removed (MinPath ships an old map set).\n%d of 52 Snodgrassella MAGs annotated; missing: 2 S. communis, 1 C1, 1 C2 and both C3 MAGs (C3 absent).", length(keep), length(euk), nrow(li)),
                  theme = theme(plot.title = element_text(size = 17, face = "bold"), plot.caption = element_text(size = 9, colour = "grey40", hjust = 0, lineheight = 1.15))) &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top", legend.justification = "left", legend.spacing.y = unit(2, "pt"), legend.title = element_text(size = 11), legend.text = element_text(size = 10.5))
p_out <- pp + plot_annotation(theme = theme(plot.margin = margin(8, 150, 8, 8)))   # room for the angled labels of the last columns
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/snod_minpath_pathways"
ggsave(paste0(OUT, ".png"), p_out, width = 15, height = 8, dpi = 200, bg = "white"); ggsave(paste0(OUT, ".pdf"), p_out, width = 15, height = 8, bg = "white")
write.table(df %>% mutate(name = kn$name[match(pathway, kn$pathway)]) %>% select(pathway, name, lineage, origin, n_mags, frac) %>% arrange(pathway, lineage), paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved ", OUT, ".png")
