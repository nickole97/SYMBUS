#!/usr/bin/env Rscript
# plot_snod_modules.R — functional modules per Snodgrassella lineage (slide figure; from snodgrassella_functional.Rmd §4b).
# Cell = mean number of the module's KOs present per MAG of the lineage / module size. Hand-picked modules that
# separate lineages in the full pathway-completeness analysis; enterobactin = the siderophore result.
# Output: New/committee_figures/snod_functional_modules.{png,pdf}
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/14_functional"); source("functional_lib.R")
MODULES <- list(
  "Enterobactin siderophore (entA-F, entD)" = c("K00216","K01252","K02361","K02362","K02363","K02364","K12237","K04782","K24147"),
  "Urease (ureA-G)"                         = c("K01428","K01429","K01430","K03187","K03188","K03189","K03190"),
  "Polyamine synthesis (speA/B/D/E)"        = c("K01585","K01480","K01611","K00797"),
  "Type IV secretion (virB1-11, virD4)"     = sprintf("K%05d", 3194:3205),
  "Defence: R-M, toxin-antitoxin, CRISPR"   = c("K01156","K07171","K07452","K18829","K19147","K21498","K07213","K07012","K15342","K09951"),
  "Biofilm matrix (pel operon)"             = sprintf("K%05d", 11890:11903))
li <- lineages("snod_v5", deep = c("C2", "C4"), nested = c("C1", "C3"))
ORDER <- c("S. communis", "C1", "S. alvi_C", "S. alvi_D", "S. sp024103515", "C2", "C4")   # US/known -> derived -> crossed -> independent
ORDER <- ORDER[ORDER %in% li$lineage]
ko <- ko_bin[li$mag, ]
df <- bind_rows(lapply(names(MODULES), function(m) { kos <- intersect(MODULES[[m]], colnames(ko))
  tibble(mag = rownames(ko), module = m, n_present = if (length(kos)) rowSums(ko[, kos, drop = FALSE]) else 0, n_module = length(MODULES[[m]])) })) %>%
  left_join(li, by = "mag") %>% group_by(module, lineage) %>%
  summarise(n_mags = n(), mean_kos = mean(n_present), n_module = first(n_module), frac = mean(n_present / n_module), origin = first(origin), .groups = "drop") %>%
  mutate(lineage = factor(lineage, ORDER), module = factor(module, rev(names(MODULES))), label = sprintf("%d%%", round(100 * frac)))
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
SHORT <- c("Enterobactin siderophore (entA-F, entD)" = "Enterobactin\nsiderophore", "Urease (ureA-G)" = "Urease", "Polyamine synthesis (speA/B/D/E)" = "Polyamine\nsynthesis",
           "Type IV secretion (virB1-11, virD4)" = "Type IV\nsecretion", "Defence: R-M, toxin-antitoxin, CRISPR" = "Defence\n(R-M, TA, CRISPR)", "Biofilm matrix (pel operon)" = "Biofilm\n(pel operon)")
SHORT <- setNames(sprintf("%s\n(%d KOs)", SHORT, lengths(MODULES)[names(SHORT)]), names(SHORT))   # module size under each name
RED <- GENUS_PAL[["Snodgrassella"]]
m <- ggplot(df, aes(x = module, y = lineage)) +
  geom_tile(aes(fill = frac), colour = "grey80", linewidth = 0.5) +
  geom_text(aes(label = label, colour = frac > 0.6), size = 3.8, show.legend = FALSE) +
  scale_fill_gradientn(colours = SNOD_RAMP, limits = c(0, 1), labels = scales::percent, name = "module KOs\npresent") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_x_discrete(limits = names(MODULES), labels = SHORT[names(MODULES)], position = "top") +
  scale_y_discrete(limits = ORD) +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 10.5, colour = "grey10", lineheight = 0.95), axis.text.y = element_blank(),
        legend.key.width = unit(0.9, "cm"))
pp <- aplot::as.patchwork(m %>% insert_left(p, width = 0.42)) + plot_layout(guides = "collect") +
  plot_annotation(title = expression(italic("Snodgrassella") ~ "lineages differ in discrete functional modules"),
                  caption = sprintf("Cladogram: topology of the core-genome tree (one representative per lineage, no branch lengths). Cell = %% of the module's KOs present, averaged over the lineage's MAGs (KofamScan). \nModules: enterobactin entA-F + entD (9 KOs); urease ureA-G (7); polyamines speA/B/D/E (4); type IV secretion virB1-11 + virD4 (12); defence R-M, toxin-antitoxin, CRISPR (10); biofilm pel operon (14).\nMAGs 85-99 %% complete, so compare lineages, not cells. %d of 52 Snodgrassella MAGs annotated; missing: 2 S. communis, 1 C1, 1 C2 and both C3 MAGs (C3 absent).", nrow(li)),
                  theme = theme(plot.title = element_text(size = 17, face = "bold"), plot.caption = element_text(size = 9, colour = "grey40", hjust = 0, lineheight = 1.15))) &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top", legend.justification = "left", legend.spacing.y = unit(2, "pt"), legend.title = element_text(size = 11), legend.text = element_text(size = 10.5))
p_out <- pp
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/snod_functional_modules"
ggsave(paste0(OUT, ".png"), p_out, width = 13, height = 7, dpi = 200, bg = "white"); ggsave(paste0(OUT, ".pdf"), p_out, width = 13, height = 7, bg = "white")
write.table(df %>% select(module, lineage, origin, n_mags, mean_kos, n_module, frac) %>% arrange(module, lineage), paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved ", OUT, ".png")
