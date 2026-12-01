#!/usr/bin/env Rscript
# PROVISIONAL preview of the host tree with the re-identifications in
# 02_coi_blast/provisional_reid.tsv applied (labels only; topology untouched).
# Does NOT modify the metadata csv nor the canonical outputs in 01_rooted/.
# Once the lab confirms the IDs, apply them to bombus_sample_metadata_2026.csv
# (+ CHANGELOG) and rerun 01_root_and_link.R / 02_subgenus_tree.R instead.
suppressMessages({library(ape); library(dplyr); library(readr); library(ggtree); library(ggplot2)})

md <- read_csv("../../11_cazyme_analysis/bombus_sample_metadata_2026.csv", show_col_types = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
reid <- read_tsv("02_coi_blast/provisional_reid.tsv", show_col_types = FALSE) %>% mutate(sample_id = as.character(sample_id))
md <- md %>% left_join(reid %>% select(sample_id, species_new, subgenus_new, status), by = "sample_id") %>%
  mutate(reid = !is.na(species_new) & species_new != species,
         species_old = species,
         species  = ifelse(reid, species_new, species),
         subgenus = ifelse(reid, subgenus_new, subgenus))
dir.create("03_reid_preview", showWarnings = FALSE)
tr_b <- read.tree("01_rooted/host_tree_bombus_samples.nwk")

# ── monophyly check of every species after relabelling ───────────────────────
sp_of <- setNames(md$species, md$sample_id)
mono <- tibble(species = sort(unique(sp_of[tr_b$tip.label]))) %>% rowwise() %>%
  mutate(n = sum(sp_of[tr_b$tip.label] == species),
         monophyletic = if (n == 1) TRUE else is.monophyletic(tr_b, tr_b$tip.label[sp_of[tr_b$tip.label] == species])) %>% ungroup()
cat("Species not monophyletic after provisional re-ID:\n"); print(mono %>% filter(!monophyletic))
write_tsv(mono, "03_reid_preview/species_monophyly_after_reid.tsv")

# ── sample-level tree, re-ID tips flagged ────────────────────────────────────
pal <- c(Pyrobombus = "#0072B2", Thoracobombus = "#D55E00", Cullumanobombus = "#009E73",
         Bombias = "#CC79A7", Psithyrus = "#999999")
tb <- tibble(label = tr_b$tip.label) %>% left_join(md, by = c("label" = "sample_id")) %>%
  mutate(lab = ifelse(reid, sprintf("%s  %s   (was %s)", species, label, species_old), paste0(species, "  ", label)))
p1 <- ggtree(tr_b, linewidth = 0.3) %<+% tb +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 1.8) +
  geom_tiplab(aes(label = ifelse(reid, "", lab)), size = 1.9, offset = 0.002, colour = "black") +
  geom_tiplab(aes(label = ifelse(reid, lab, "")), size = 1.9, offset = 0.002, colour = "#D55E00", fontface = "bold") +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(Colombia = 16, US = 17)) +
  geom_treescale(fontsize = 2.5, linesize = 0.4) +
  labs(title = "PROVISIONAL: host tree with COI-barcode re-identifications applied (labels only)",
       subtitle = "Bold red labels = re-identified (NV048 -> atratus; 5 Pyrobombus -> centralis). Pending morphological check.") +
  theme_tree2() + theme(legend.position = "right") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_b)) * 1.5)
ggsave("03_reid_preview/host_tree_bombus_samples_REID.pdf", p1, width = 10, height = 16)
ggsave("03_reid_preview/host_tree_bombus_samples_REID.png", p1, width = 10, height = 16, dpi = 200)

# ── one tip per (corrected) species ──────────────────────────────────────────
term <- tibble(sample_id = tr_b$tip.label,
               term_len = tr_b$edge.length[match(seq_along(tr_b$tip.label), tr_b$edge[, 2])]) %>% left_join(md, by = "sample_id")
rep <- term %>% group_by(species) %>% slice_min(term_len, n = 1, with_ties = FALSE) %>% ungroup()
tr_s <- drop.tip(tr_b, setdiff(tr_b$tip.label, rep$sample_id)); tr_s$tip.label <- rep$species[match(tr_s$tip.label, rep$sample_id)]
write.tree(tr_s, "03_reid_preview/host_tree_bombus_species_REID.nwk")
write_tsv(rep %>% select(species, subgenus, country, representative_sample = sample_id, term_len, reid),
          "03_reid_preview/host_tree_species_representatives_REID.tsv")
ts <- tibble(label = tr_s$tip.label) %>% left_join(rep, by = c("label" = "species")) %>%
  mutate(new_sp = label %in% c("centralis"))
p2 <- ggtree(tr_s, linewidth = 0.5) %<+% ts +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 3) +
  geom_tiplab(aes(label = paste0("B. ", label, ifelse(new_sp, "  (new: ex huntii/mixtus/flavifrons)", ""))),
              size = 3.2, offset = 0.004, fontface = "italic") +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(Colombia = 16, US = 17)) +
  geom_treescale(fontsize = 2.5, linesize = 0.4) +
  labs(title = "PROVISIONAL: one tip per species after re-identification",
       subtitle = sprintf("%d species (mixtus gone, centralis added); 13 mt CDS, IQ-TREE 3, rooted on Euglossa", Ntip(tr_s))) +
  theme_tree2() + theme(legend.position = "right") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_s)) * 1.5)
ggsave("03_reid_preview/host_tree_bombus_species_REID.pdf", p2, width = 8.5, height = 7)
ggsave("03_reid_preview/host_tree_bombus_species_REID.png", p2, width = 8.5, height = 7, dpi = 200)
message(Ntip(tr_s), " species; done")
