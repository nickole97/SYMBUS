#!/usr/bin/env Rscript
# plot_species_richness_pcoa.R — Prasad-2025 Fig.1 D/G style, per host subgenus:
#   [left]  number of symbiont species detected per bee (boxplot + points; pairwise Wilcoxon, BH)
#   [right] PCoA of Sørensen (presence/absence) distances between bees; PERMANOVA (adonis2) by subgenus
# "Species" = the 31 dereplicated (95 % ANI) reference genomes of the inStrain run; a species is present in a bee
# when breadth >= 0.5. Bees with no species detected are kept in the boxplot (0) and dropped from the PCoA.
# Output: New/committee_figures/species_richness_pcoa.{png,pdf} + 00_metadata/species_per_bee.tsv
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(vegan); library(ggsignif) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
source("00_metadata/subgenus_palette.R")
BREADTH_MIN <- 0.5
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
gi <- read.delim("~/Desktop/Ch2/inStrain/all_genome_info.tsv", stringsAsFactors = FALSE) %>% mutate(sample = as.character(sample))
pa <- gi %>% mutate(present = as.integer(breadth >= BREADTH_MIN)) %>% select(sample, genome, present) %>%
  pivot_wider(names_from = genome, values_from = present, values_fill = 0L)
m <- as.matrix(pa[, -1]); rownames(m) <- pa$sample
# bees with no inStrain row at all (none expected) -> zeros
missing <- setdiff(md$sample_id, rownames(m)); if (length(missing)) m <- rbind(m, matrix(0L, length(missing), ncol(m), dimnames = list(missing, colnames(m))))
rich <- tibble(sample_id = rownames(m), n_species = rowSums(m)) %>% left_join(md, by = "sample_id")
write.table(rich, "00_metadata/species_per_bee.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
sub_order <- c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")
rich <- rich %>% mutate(subgenus = factor(subgenus, sub_order))
nlab <- rich %>% count(subgenus) %>% mutate(lab = sprintf("%s\n(n = %d)", c(Psithyrus = "Psithyrus", Thoracobombus = "Thoraco-\nbombus", Pyrobombus = "Pyro-\nbombus", Cullumanobombus = "Cullumano-\nbombus", Bombias = "Bombias")[as.character(subgenus)], n))

# ── D: richness per bee ──
big <- levels(droplevels(rich$subgenus[rich$subgenus %in% names(which(table(rich$subgenus) >= 5))]))
pw <- pairwise.wilcox.test(rich$n_species[rich$subgenus %in% big], droplevels(rich$subgenus[rich$subgenus %in% big]), p.adjust.method = "BH", exact = FALSE)
pwt <- as.data.frame(as.table(pw$p.value)) %>% filter(!is.na(Freq)) %>% transmute(a = as.character(Var1), b = as.character(Var2), p = Freq,
                                                                                  star = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))
write.table(pwt, "00_metadata/species_per_bee_pairwise_wilcoxon.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
ymax <- max(rich$n_species)
pD <- ggplot(rich, aes(x = subgenus, y = n_species)) +
  geom_boxplot(aes(fill = subgenus), outlier.shape = NA, width = 0.6, alpha = 0.85, colour = "grey25") +
  geom_jitter(width = 0.15, height = 0, size = 1.4, colour = "grey15", alpha = 0.8) +
  geom_signif(comparisons = Map(c, pwt$a, pwt$b), annotations = pwt$star, y_position = ymax + 1.2 + 1.3 * seq_len(nrow(pwt)), tip_length = 0.01, textsize = 3.6, vjust = 0.4) +
  scale_fill_manual(values = SUBGENUS_PAL, guide = "none") + scale_x_discrete(labels = setNames(nlab$lab, nlab$subgenus)) +
  labs(x = NULL, y = "# symbiont species / bee") + theme_classic(base_size = 13) + theme(axis.text.x = element_text(size = 10.5, lineheight = 0.9))

# ── G: PCoA on Sørensen distance (bees with >= 1 species) ──
keep <- rowSums(m) > 0; m2 <- m[keep, ]
dS <- vegdist(m2, method = "bray", binary = TRUE)                       # binary Bray-Curtis = Sørensen
pc <- cmdscale(dS, k = 2, eig = TRUE); ev <- pc$eig[pc$eig > 0]; pct <- 100 * pc$eig[1:2] / sum(ev)
sc <- tibble(sample_id = rownames(m2), PCo1 = pc$points[, 1], PCo2 = pc$points[, 2]) %>% left_join(md, by = "sample_id") %>% mutate(subgenus = factor(subgenus, sub_order))
set.seed(1); ad <- adonis2(dS ~ subgenus, data = sc, permutations = 999)
r2 <- ad$R2[1]; pv <- ad$`Pr(>F)`[1]
pG <- ggplot(sc, aes(PCo1, PCo2)) +
  geom_point(aes(fill = subgenus, shape = country), size = 3, colour = "grey20", stroke = 0.4, alpha = 0.9) +
  scale_fill_manual(values = SUBGENUS_PAL, breaks = sub_order, name = "Host subgenus", guide = guide_legend(override.aes = list(shape = 21, size = 4))) +
  scale_shape_manual(values = c(Colombia = 21, US = 24), name = "Country") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3, size = 3.8, lineheight = 1.1,
           label = sprintf("Sørensen distance\nPERMANOVA by subgenus\nR² = %.3f, p %s\n(n = %d bees)", r2, ifelse(pv < 0.001, "< 0.001", sprintf("= %.3f", pv)), nrow(sc))) +
  labs(x = sprintf("PCo1 (%.1f %%)", pct[1]), y = sprintf("PCo2 (%.1f %%)", pct[2])) + theme_classic(base_size = 13) + coord_equal()

pp <- (pD | pG) + plot_layout(widths = c(1, 1.15)) +
  plot_annotation(title = "Symbiont species richness and composition differ among host subgenera",
                  subtitle = sprintf("Species = 31 dereplicated (95 %% ANI) reference genomes; present in a bee when breadth >= %.1f.\nLeft: pairwise Wilcoxon, BH-adjusted (* < 0.05, ** < 0.01, *** < 0.001; subgenera with >= 5 bees). Right: bees with >= 1 species.", BREADTH_MIN),
                  theme = theme(plot.title = element_text(size = 16), plot.subtitle = element_text(size = 10.5, colour = "grey30")))
out <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_richness_pcoa"
ggsave(paste0(out, ".png"), pp, width = 14, height = 6.5, dpi = 200, bg = "white"); ggsave(paste0(out, ".pdf"), pp, width = 14, height = 6.5, bg = "white")
cat(sprintf("richness by subgenus (median):\n")); print(rich %>% group_by(subgenus) %>% summarise(n = n(), median = median(n_species), zero = sum(n_species == 0)))
print(pwt); cat(sprintf("PERMANOVA R2 %.3f p %.3f; PCo %.1f / %.1f %%\n", r2, pv, pct[1], pct[2]))
