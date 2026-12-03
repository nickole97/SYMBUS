#!/usr/bin/env Rscript
# Host mitogenome tree (collaborator, IQ-TREE 3): root, rename tips to sample_id,
# make a Bombus-only sample-level tree and a one-tip-per-species tree, and build the
# MAG -> sample -> host-tip link table needed for the cophylogeny test.
# Run from this directory. Metadata = bombus_sample_metadata_2026.csv (Williams 2008
# subgenera; NV048 = atratus since 2026-11-30, five Pyrobombus = centralis since 2026-12-02, see 11_cazyme_analysis/*_CHANGELOG.md).
suppressMessages({library(ape); library(dplyr); library(readr); library(ggtree); library(ggplot2)})

tr <- read.tree("00_from_collaborator/iqtree3_output.treefile")
md <- read_csv("../../11_cazyme_analysis/bombus_sample_metadata_2026.csv", show_col_types = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus),
            country, id_certainty)
dir.create("01_rooted", showWarnings = FALSE)

# ── 1. root on Euglossa (Euglossini = sister to Bombini + Meliponini + Apini) ──
out_tip <- grep("^Euglossa", tr$tip.label, value = TRUE)
tr_r <- root(tr, outgroup = out_tip, resolve.root = TRUE)
write.tree(tr_r, "01_rooted/host_tree_rooted_all.nwk")

# ── 2. tip table: which tips are our samples ───────────────────────────────────
tips <- tibble(tip = tr_r$tip.label) %>%
  mutate(is_sample = !grepl("_[A-Z]{2}[0-9]+\\.[0-9]$|_NC_[0-9]+\\.[0-9]$", tip),
         sample_id = ifelse(is_sample, sub(".*_", "", tip), NA),
         # vosnesenskii ids carry a trailing G in the tree AND in the metadata: keep it
         label_species = ifelse(is_sample, sub("^[A-Za-z]+_(.*)_[0-9A-Z]+$", "\\1", tip), NA)) %>%
  left_join(md, by = "sample_id")
# samples whose metadata species differs from the collaborator's tip label (re-identified; see CHANGELOG)
REID <- c("NV048", "202006140954", "202006191514", "202006191500", "202008071531", "202008071558")
stopifnot(all(tips$label_species[tips$is_sample & !tips$sample_id %in% REID] ==
              tips$species[tips$is_sample & !tips$sample_id %in% REID]))
message(sum(tips$is_sample), " sample tips; ", sum(!tips$is_sample), " reference tips")
write_tsv(tips, "01_rooted/host_tree_tip_table.tsv")

# ── 3. Bombus-only, sample-level tree (tips = sample_id) ──────────────────────
tr_b <- drop.tip(tr_r, tips$tip[!tips$is_sample])
tr_b$tip.label <- tips$sample_id[match(tr_b$tip.label, tips$tip)]
write.tree(tr_b, "01_rooted/host_tree_bombus_samples.nwk")

# ── 4. one tip per species: keep the sample with the shortest terminal branch ──
term <- tibble(sample_id = tr_b$tip.label,
               term_len = tr_b$edge.length[match(seq_along(tr_b$tip.label), tr_b$edge[, 2])]) %>%
  left_join(md, by = "sample_id")
rep <- term %>% group_by(species) %>% slice_min(term_len, n = 1, with_ties = FALSE) %>% ungroup()
tr_s <- drop.tip(tr_b, setdiff(tr_b$tip.label, rep$sample_id))
tr_s$tip.label <- rep$species[match(tr_s$tip.label, rep$sample_id)]
write.tree(tr_s, "01_rooted/host_tree_bombus_species.nwk")
write_tsv(rep %>% select(species, subgenus, country, representative_sample = sample_id, term_len),
          "01_rooted/host_tree_species_representatives.tsv")
message(Ntip(tr_s), " species in the species-level tree")

# ── 5. MAG -> sample -> host tip link table ────────────────────────────────────
annot <- read_tsv("../00_metadata/mag_tree_annotation.tsv", show_col_types = FALSE) %>%
  filter(tree %in% c("snod_v5", "gilli_v3"), !ani_cluster %in% c("reference", "outgroup")) %>%
  select(tree, mag_id, tip_label_in_tree, sample_id, ani_cluster, label_in_plot) %>%
  mutate(sample_id = as.character(sample_id)) %>%
  left_join(md, by = "sample_id") %>%
  mutate(host_tip_sample  = ifelse(sample_id %in% tr_b$tip.label, sample_id, NA),
         host_tip_species = ifelse(species %in% tr_s$tip.label, species, NA))
write_tsv(annot, "01_rooted/mag_host_links.tsv")
cat("\nMAGs per tree with / without a sample tip in the host tree:\n")
print(annot %>% group_by(tree) %>% summarise(n_mags = n(), with_sample_tip = sum(!is.na(host_tip_sample)),
                                             with_species_tip = sum(!is.na(host_tip_species)),
                                             n_host_species = n_distinct(species)))
cat("\nMAGs whose sample is not in the host tree:\n"); print(annot %>% filter(is.na(host_tip_sample)) %>% select(tree, mag_id, sample_id, species))

# ── 6. plots ──────────────────────────────────────────────────────────────────
source("../00_metadata/subgenus_palette.R"); pal <- SUBGENUS_PAL
source("../00_metadata/label_helpers.R")
tb <- tibble(label = tr_b$tip.label) %>% left_join(md, by = c("label" = "sample_id")) %>%
  mutate(lab = paste0("<i>", species, "</i>  ", label, ifelse(id_certainty == "revised_molecular", "  (re-ID)", "")))
p10 <- ggtree(tr_b, linewidth = 0.3) %<+% tb
p1 <- p10 +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 1.8) +
  tiplab_md(p10, "lab", offset = 0.006, size = 1.9) +
  geom_nodelab(aes(label = ifelse(!is.na(as.numeric(label)) & as.numeric(label) < 95, label, "")),
               size = 1.6, hjust = 1.2, colour = "grey40") +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(Colombia = 16, US = 17)) +
  geom_treescale(fontsize = 2.5, linesize = 0.4) +
  labs(title = "Bombus host phylogeny, 13 mitochondrial CDS (IQ-TREE 3), one tip per sample",
       subtitle = "Rooted on Euglossa; Apis and Meliponini dropped; UFboot shown only when < 95; re-ID labels from the corrected metadata (NV048 -> atratus; 5 Pyrobombus -> centralis)") +
  theme_tree2() + theme(legend.position = "right") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_b)) * 1.5)
ggsave("01_rooted/host_tree_bombus_samples.pdf", p1, width = 10, height = 16)
ggsave("01_rooted/host_tree_bombus_samples.png", p1, width = 10, height = 16, dpi = 200)
ts <- tibble(label = tr_s$tip.label) %>% left_join(rep, by = c("label" = "species"))
p2 <- ggtree(tr_s, linewidth = 0.5) %<+% ts +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 3) +
  geom_tiplab(aes(label = paste0("B. ", label)), size = 3.2, offset = 0.012, fontface = "italic") +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(Colombia = 16, US = 17)) +
  geom_treescale(fontsize = 2.5, linesize = 0.4) +
  labs(title = "Bombus host phylogeny, one tip per species (sample with shortest terminal branch)",
       subtitle = "13 mitochondrial CDS, IQ-TREE 3, rooted on Euglossa") +
  theme_tree2() + theme(legend.position = "right") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_s)) * 1.4)
ggsave("01_rooted/host_tree_bombus_species.pdf", p2, width = 8, height = 7)
ggsave("01_rooted/host_tree_bombus_species.png", p2, width = 8, height = 7, dpi = 200)
message("done")
