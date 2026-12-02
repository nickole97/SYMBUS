#!/usr/bin/env Rscript
# 04_host_tree_lineage_matrix.R — "story 3" figure: host mitogenome tree (one tip per bee)
# with, aligned to the tips, a matrix bee x bacterial lineage showing what Floria found:
# 1 strain / 2 strains / detected but not reliably phased / not tested (inStrain coverage
# < 5x). A black dot marks the bee whose own MAG defines that lineage in the genus tree.
# Usage: Rscript 04_host_tree_lineage_matrix.R [Snodgrassella|Gilliamella]   (default Snodgrassella)
suppressMessages({ library(ape); library(dplyr); library(tidyr); library(ggtree); library(ggplot2); library(aplot) })
genus_arg <- commandArgs(trailingOnly = TRUE); GENUS <- if (length(genus_arg)) genus_arg[1] else "Snodgrassella"
tree_name <- c(Snodgrassella = "snod_v5", Gilliamella = "gilli_v3")[GENUS]
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/13_strain_richness")

fl  <- read.delim("floria_all_annotated.tsv", stringsAsFactors = FALSE) %>% filter(genus == GENUS) %>% mutate(sample = as.character(sample))
ann <- read.delim("../09_phylogeny/00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
  filter(tree == tree_name, !ani_cluster %in% c("reference", "outgroup")) %>% mutate(sample_id = as.character(sample_id))
md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
tr  <- read.tree("../09_phylogeny/host_mito_tree/01_rooted/host_tree_bombus_samples.nwk")

# lineage of each Floria reference genome
fl <- fl %>% left_join(ann %>% distinct(mag_id, ani_cluster), by = c("genome" = "mag_id")) %>%
  mutate(lineage = coalesce(ani_cluster, species),
         cell = case_when(status == "ok" & strains >= 2 ~ "2 strains", status == "ok" ~ "1 strain",
                          TRUE ~ "detected, not phased"))
samples <- sort(unique(fl$sample)); samples <- samples[samples %in% tr$tip.label]
lineages <- fl %>% distinct(lineage) %>% pull(lineage)
# order lineage columns as in the genus tree table (known species first, then clusters)
lin_order <- c(grep("^S\\.|^G\\.", lineages, value = TRUE), sort(grep("^C|^G-C", lineages, value = TRUE)))
lin_order <- unique(c(lin_order, lineages))
own <- ann %>% filter(sample_id %in% samples) %>% distinct(sample_id, ani_cluster) %>% mutate(own = TRUE)

grid <- expand_grid(sample = samples, lineage = lin_order) %>%
  left_join(fl %>% select(sample, lineage, cell, strains, instrain_coverage), by = c("sample", "lineage")) %>%
  left_join(own, by = c("sample" = "sample_id", "lineage" = "ani_cluster")) %>%
  mutate(cell = coalesce(cell, "not tested (cov < 5x)"), own = coalesce(own, FALSE),
         cell = factor(cell, c("2 strains", "1 strain", "detected, not phased", "not tested (cov < 5x)")),
         lineage = factor(lineage, lin_order))

# ── host tree pruned to the tested bees ──
t2 <- drop.tip(tr, setdiff(tr$tip.label, samples))
td <- tibble(label = t2$tip.label) %>% left_join(md, by = c("label" = "sample_id")) %>%
  mutate(lab = paste0("<i>", species, "</i>  ", label))
source("../09_phylogeny/00_metadata/subgenus_palette.R"); pal <- SUBGENUS_PAL
source("../09_phylogeny/00_metadata/label_helpers.R")
p0 <- ggtree(t2, linewidth = 0.4) %<+% td
p <- p0 +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 2.4) +
  tiplab_md(p0, "lab", offset = 0.012, size = 2.6) +
  scale_colour_manual(values = pal, name = "Host subgenus") + scale_shape_manual(values = c(Colombia = 16, US = 17), name = "Country") +
  labs(title = bquote("One strain per" ~ italic(.(GENUS)) ~ "species per bee, several" ~ italic(.(GENUS)) ~ "species per bee"),
       subtitle = sprintf("Left: host mitogenome tree (13 mt CDS, rooted on Euglossa) pruned to the %d bees with >= 1 %s genome at >= 5x coverage.\nRight: Floria strain count per bee x lineage; black dot = a MAG of that lineage was assembled from this bee.",
                          length(samples), GENUS)) +
  theme_tree2() + theme(legend.position = "left", plot.title.position = "plot") +
  xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(t2)) * 1.9)

cell_pal <- floria_cell_pal(GENUS)   # genus signature colour: Snod salmon/red, Gilli blue; dark = 2 strains
m <- ggplot(grid, aes(x = lineage, y = sample)) +
  geom_tile(aes(fill = cell), colour = "grey80", linewidth = 0.3) +
  # zero-size tiles carrying every level: draws nothing, but keeps every legend key coloured
  # (ggplot2 >= 3.5 leaves the key blank for a level absent from the data; Gilli has no 2-strain bee)
  geom_tile(data = tibble(lineage = factor(lin_order[1], lin_order), sample = samples[1], cell = factor(names(cell_pal), names(cell_pal))),
            aes(fill = cell), width = 0, height = 0) +
  geom_point(data = filter(grid, own), shape = 16, size = 1.6, colour = "black") +
  scale_fill_manual(values = cell_pal, name = "Floria result", drop = FALSE) +
  scale_x_discrete(labels = axis_sp) +
  labs(x = NULL, y = NULL, caption = "Floria: haplotype phasing on the inStrain BAMs; a count is reported only when >= 80 % of the genome phased and mean error <= 0.005.") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9), axis.text.y = element_blank(),
        panel.grid = element_blank(), legend.position = "right")
pp <- m %>% insert_left(p, width = 2.2)
out <- sprintf("../../../New/committee_figures/floria/host_tree_%s_lineage_matrix", tolower(GENUS))
h <- max(7, 0.22 * length(samples) + 2.5)
ggsave(paste0(out, ".png"), pp, width = 14, height = h, dpi = 200)
ggsave(paste0(out, ".pdf"), pp, width = 14, height = h)
message("Saved ", out, ".png  (", length(samples), " bees x ", length(lin_order), " lineages)")
print(grid %>% count(cell)); print(grid %>% filter(cell %in% c("1 strain", "2 strains")) %>% count(sample) %>% count(n, name = "bees"))
