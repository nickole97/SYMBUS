#!/usr/bin/env Rscript
# Overview of the full rooted host tree showing WHERE the root is:
# Euglossa (outgroup) kept as a tip, Apis and Meliponini collapsed to one triangle each
# (terminal edge = clade stem), Bombus shown at one tip per species (same representatives
# as 01_rooted/host_tree_species_representatives.tsv, current metadata labels).
suppressMessages({library(ape); library(dplyr); library(readr); library(ggtree); library(ggplot2)})

tr  <- read.tree("01_rooted/host_tree_rooted_all.nwk")            # 133 tips, rooted on Euglossa
tips <- read_tsv("01_rooted/host_tree_tip_table.tsv", show_col_types = FALSE)
rep  <- read_tsv("01_rooted/host_tree_species_representatives.tsv", show_col_types = FALSE) %>%
  mutate(representative_sample = as.character(representative_sample))

grp <- tips %>% mutate(group = case_when(
  is_sample ~ "Bombus",
  grepl("^Apis_", tip) ~ "Apis",
  grepl("^Euglossa_", tip) ~ "Euglossa",
  TRUE ~ "Meliponini"))
stopifnot(sum(grp$group == "Euglossa") == 1)

# collapse a clade to its first tip; terminal length := stem length of the clade's MRCA
collapse_clade <- function(tr, clade_tips, new_label) {
  node <- getMRCA(tr, clade_tips)
  desc <- tr$tip.label[phangorn::Descendants(tr, node, "tips")[[1]]]
  stopifnot(setequal(desc, clade_tips))                          # must be monophyletic
  stem <- tr$edge.length[tr$edge[, 2] == node]
  tr2 <- drop.tip(tr, setdiff(clade_tips, clade_tips[1]))
  i <- which(tr2$edge[, 2] == which(tr2$tip.label == clade_tips[1]))
  tr2$edge.length[i] <- stem
  tr2$tip.label[tr2$tip.label == clade_tips[1]] <- new_label
  tr2
}
n_apis <- sum(grp$group == "Apis"); n_meli <- sum(grp$group == "Meliponini")
tr2 <- collapse_clade(tr, grp$tip[grp$group == "Apis"],       sprintf("Apis (%d spp.)", n_apis))
tr2 <- collapse_clade(tr2, grp$tip[grp$group == "Meliponini"], sprintf("Meliponini (%d spp.)", n_meli))
# Bombus: keep the species representatives only, label by species
keep_b <- grp$tip[grp$is_sample & grp$sample_id %in% rep$representative_sample]
tr2 <- drop.tip(tr2, setdiff(grp$tip[grp$is_sample], keep_b))
lab <- tibble(tip = tr2$tip.label) %>% left_join(grp %>% select(tip, sample_id), by = "tip") %>%
  left_join(rep, by = c("sample_id" = "representative_sample")) %>%
  mutate(label = case_when(!is.na(species) ~ paste0("B. ", species),
                           grepl("^Euglossa", tip) ~ "Euglossa viridissima (outgroup)",
                           TRUE ~ tip),
         kind = case_when(!is.na(species) ~ "Bombus", grepl("^Euglossa", tip) ~ "outgroup", TRUE ~ "collapsed"),
         subgenus = ifelse(!is.na(species), subgenus, kind))
tr2$tip.label <- lab$label[match(tr2$tip.label, lab$tip)]
write.tree(tr2, "01_rooted/host_tree_overview_outgroups.nwk")

source("../00_metadata/subgenus_palette.R"); pal <- SUBGENUS_PAL
source("../00_metadata/label_helpers.R")
td <- lab %>% select(label, subgenus, kind, country) %>%
  mutate(md = case_when(kind == "Bombus" ~ sprintf("<i>%s</i>", label),
                        kind == "outgroup" ~ sub("^(Euglossa viridissima)", "<i>\\1</i>", label),
                        TRUE ~ sprintf("**%s**", sub("^Apis", "<i>Apis</i>", label))))
p0 <- ggtree(tr2, linewidth = 0.5) %<+% td
p <- p0 +
  geom_tippoint(aes(colour = subgenus, shape = kind), size = 3) +
  tiplab_md(p0, "md", offset = 0.014, size = 3) +
  geom_nodelab(aes(label = ifelse(!is.na(suppressWarnings(as.numeric(label))) & as.numeric(label) < 100, label, "")),
               size = 2.4, hjust = 1.3, colour = "grey40") +
  scale_colour_manual(values = pal, breaks = names(pal)[1:5], name = "Bombus subgenus") +
  scale_shape_manual(values = c(Bombus = 16, collapsed = 17, outgroup = 15),
                     labels = c(Bombus = "Bombus species", collapsed = "clade collapsed (stem length shown)", outgroup = "outgroup"), name = NULL) +
  geom_treescale(fontsize = 2.5, linesize = 0.4) +
  labs(title = "Where the root is: full host mitogenome tree with the outgroups",
       subtitle = sprintf("Rooted on Euglossa; Apis (%d) and Meliponini (%d) collapsed to their stems; Bombus one tip per species. UFboot shown only when < 100.", n_apis, n_meli)) +
  theme_tree2() + theme(legend.position = "right") + xlab("branch length: substitutions per site") +
  xlim(0, max(node.depth.edgelength(tr2)) * 1.35)
ggsave("01_rooted/host_tree_overview_outgroups.png", p, width = 10, height = 8, dpi = 200)
ggsave("01_rooted/host_tree_overview_outgroups.pdf", p, width = 10, height = 8)
message("done: ", Ntip(tr2), " tips")
