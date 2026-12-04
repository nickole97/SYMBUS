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
  mutate(lineage = factor(lineage, ORDER), module = factor(module, rev(names(MODULES))), label = sprintf("%.1f / %d", mean_kos, n_module))
n_by <- df %>% distinct(lineage, n_mags, origin)
xlab_expr <- sapply(as.character(n_by$lineage[order(n_by$lineage)]), function(l) { n <- n_by$n_mags[n_by$lineage == l]
  if (grepl("^S\\.", l)) sprintf('atop(italic("%s"), "n = %d")', l, n) else sprintf('atop("%s", "n = %d")', l, n) })
RED <- GENUS_PAL[["Snodgrassella"]]
p <- ggplot(df, aes(x = lineage, y = module)) +
  geom_tile(aes(fill = frac), colour = "white", linewidth = 1) +
  geom_text(aes(label = label, colour = frac > 0.55), size = 4, show.legend = FALSE) +
  # lineage origin strip above the columns (same greys as the tree figures)
  geom_tile(data = n_by, aes(x = lineage, y = length(MODULES) + 0.85), fill = ORIGIN_PAL[n_by$origin], colour = "grey40", width = 0.96, height = 0.32, inherit.aes = FALSE) +
  annotate("text", x = 0.35, y = length(MODULES) + 0.85, label = "lineage origin", hjust = 1, size = 3.3, colour = "grey30") +
  scale_fill_gradient(low = "grey97", high = RED, limits = c(0, 1), labels = scales::percent, name = "module KOs\npresent") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_x_discrete(labels = parse(text = xlab_expr), position = "bottom") +
  coord_cartesian(clip = "off") +
  labs(title = expression(italic("Snodgrassella") ~ "lineages differ in discrete functional modules"),
       caption = sprintf("Cell = mean KOs present per MAG / KOs in the module (KofamScan). MAGs 85-99 %% complete, so compare lineages, not cells. Origin strip: black = Colombian deep, grey = Colombian nested, white = known / US.\n%d of 52 Snodgrassella MAGs annotated; missing: 2 S. communis, 1 C1, 1 C2 and both C3 MAGs (C3 absent).", nrow(li)),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 11.5, colour = "grey10"), axis.text.y = element_text(size = 12.5, colour = "grey10"),
        plot.title = element_text(size = 17, face = "bold", margin = margin(b = 22)), plot.title.position = "plot",
        plot.caption = element_text(size = 9, colour = "grey40", hjust = 0, lineheight = 1.15, margin = margin(t = 12)), plot.caption.position = "plot",
        legend.position = "right", legend.title = element_text(size = 11.5), legend.text = element_text(size = 10.5), plot.margin = margin(10, 14, 8, 10))
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/snod_functional_modules"
ggsave(paste0(OUT, ".png"), p, width = 13, height = 6.4, dpi = 200, bg = "white"); ggsave(paste0(OUT, ".pdf"), p, width = 13, height = 6.4, bg = "white")
write.table(df %>% select(module, lineage, origin, n_mags, mean_kos, n_module, frac) %>% arrange(module, lineage), paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Saved ", OUT, ".png")
