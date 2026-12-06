#!/usr/bin/env Rscript
# Subgenus-level view of the host mitogenome tree:
#  (a) species tree with subgenus clades collapsed to triangles (size = n species, label = n samples)
#  (b) mean patristic distance between subgenera (heatmap with numbers)
#  (c) comparison with Cameron, Hines & Williams 2007 (MrBayes, ~/Downloads/TreeFile.nex.con_BombusPhylogeny07):
#      same 22 species pruned from both trees, Robinson-Foulds distance + tanglegram.
suppressMessages({library(ape); library(dplyr); library(readr); library(tidyr); library(ggtree); library(ggplot2); library(phytools)})

md  <- read_csv("../../11_cazyme_analysis/bombus_sample_metadata_2026.csv", show_col_types = FALSE) %>%
  transmute(sample_id = as.character(sample_id), species = trimws(species_id), subgenus = trimws(subgenus), country)
tr_s <- read.tree("01_rooted/host_tree_bombus_species.nwk")   # one tip per species, rooted on Euglossa (dropped)
sp_md <- md %>% group_by(species) %>% summarise(subgenus = first(subgenus), n_samples = n(),
                                                countries = paste(sort(unique(country)), collapse = "+"), .groups = "drop")
source("../00_metadata/subgenus_palette.R"); pal <- SUBGENUS_PAL
source("../00_metadata/label_helpers.R")

# ── (a) collapse each subgenus to its MRCA; keep one representative tip, terminal edge = clade stem ──
sub_of <- setNames(sp_md$subgenus, sp_md$species)
tr_c <- tr_s
rep_tip <- c(); clade_info <- list()
for (sg in unique(sub_of[tr_s$tip.label])) {
  tips <- tr_s$tip.label[sub_of[tr_s$tip.label] == sg]
  if (length(tips) == 1) { rep_tip[sg] <- tips; clade_info[[sg]] <- tibble(subgenus = sg, n_species = 1); next }
  node <- getMRCA(tr_s, tips)
  desc <- tr_s$tip.label[phangorn::Descendants(tr_s, node, "tips")[[1]]]
  stopifnot(setequal(desc, tips))                     # subgenus must be monophyletic
  rep_tip[sg] <- tips[1]; clade_info[[sg]] <- tibble(subgenus = sg, n_species = length(tips), mrca = node)
}
ci <- bind_rows(clade_info) %>% left_join(sp_md %>% group_by(subgenus) %>%
        summarise(n_samples = sum(n_samples), species_list = paste(species, collapse = ", "), .groups = "drop"), by = "subgenus")
# drop all tips except representatives, then set each representative's terminal length to the clade stem length
keep <- unname(rep_tip)
tr_c <- drop.tip(tr_s, setdiff(tr_s$tip.label, keep))
for (sg in names(rep_tip)) {
  if (ci$n_species[ci$subgenus == sg] == 1) next
  stem <- tr_s$edge.length[tr_s$edge[, 2] == ci$mrca[ci$subgenus == sg]]
  i <- which(tr_c$edge[, 2] == which(tr_c$tip.label == rep_tip[sg]))
  tr_c$edge.length[i] <- stem
}
tr_c$tip.label <- names(rep_tip)[match(tr_c$tip.label, rep_tip)]
write.tree(tr_c, "01_rooted/host_tree_subgenera.nwk")
tc <- tibble(label = tr_c$tip.label) %>% left_join(ci, by = c("label" = "subgenus")) %>%
  mutate(lab = sprintf("%s · %d spp · %d samples<br><i>%s</i>", label, n_species, n_samples, species_list))
pa0 <- ggtree(tr_c, linewidth = 0.6) %<+% tc
pa <- pa0 +
  geom_tippoint(aes(fill = label, size = n_species), shape = 21, colour = "grey20", stroke = 0.4) +
  tiplab_md(pa0, "lab", offset = 0.012, size = 3) +
  geom_nodelab(size = 2.6, hjust = 1.3, colour = "grey40") +
  scale_fill_manual(values = pal, guide = "none") + scale_size_continuous(range = c(3, 9), name = "species") +
  geom_treescale(fontsize = 2.5, linesize = 0.4, x = 0, y = 0.4) +
  labs(title = "How the sampled <i>Bombus</i> subgenera relate (host mitogenome tree, subgenera collapsed)",
       subtitle = "13 mt CDS, IQ-TREE 3, rooted on <i>Euglossa</i>; circle = subgenus MRCA (size = n species), numbers = UFboot of the nodes joining subgenera") +
  theme_tree2() + theme(legend.position = "bottom", plot.subtitle = element_markdown(), plot.title = element_markdown()) + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_c)) * 2.6)
ggsave("01_rooted/host_tree_subgenera.png", pa, width = 10, height = 5, dpi = 200)
ggsave("01_rooted/host_tree_subgenera.pdf", pa, width = 10, height = 5)

# ── (a2) same collapse on the FULL rooted tree: Euglossa kept as the root tip, Apis and
#        Meliponini collapsed to their stems, Bombus subgenera collapsed as in (a); the two
#        colonizations of South America annotated (dates from Williams et al. 2022, Syst.
#        Biodivers.; our tree is not dated) with samples per country ──
collapse_clade <- function(tr, clade_tips, new_label) {   # clade -> one tip, terminal edge = clade stem
  if (length(clade_tips) == 1) { tr$tip.label[tr$tip.label == clade_tips] <- new_label; return(tr) }
  node <- getMRCA(tr, clade_tips)
  desc <- tr$tip.label[phangorn::Descendants(tr, node, "tips")[[1]]]
  stopifnot(setequal(desc, clade_tips))                                   # must be monophyletic
  stem <- tr$edge.length[tr$edge[, 2] == node]
  tr2 <- drop.tip(tr, setdiff(clade_tips, clade_tips[1]))
  tr2$edge.length[tr2$edge[, 2] == which(tr2$tip.label == clade_tips[1])] <- stem
  tr2$tip.label[tr2$tip.label == clade_tips[1]] <- new_label
  tr2
}
tr_all <- read.tree("01_rooted/host_tree_rooted_all.nwk")                 # 133 tips, rooted on Euglossa
tips_all <- read_tsv("01_rooted/host_tree_tip_table.tsv", show_col_types = FALSE) %>%
  mutate(sample_id = as.character(sample_id),
         group = case_when(is_sample ~ "Bombus", grepl("^Apis_", tip) ~ "Apis", grepl("^Euglossa_", tip) ~ "Euglossa", TRUE ~ "Meliponini"))
rep_sp <- read_tsv("01_rooted/host_tree_species_representatives.tsv", show_col_types = FALSE) %>%
  mutate(representative_sample = as.character(representative_sample))
n_apis <- sum(tips_all$group == "Apis"); n_meli <- sum(tips_all$group == "Meliponini")
tr_o <- collapse_clade(tr_all, tips_all$tip[tips_all$group == "Apis"], "Apis")
tr_o <- collapse_clade(tr_o, tips_all$tip[tips_all$group == "Meliponini"], "Meliponini")
tr_o <- collapse_clade(tr_o, tips_all$tip[tips_all$group == "Euglossa"], "Euglossa")
keep_b <- tips_all$tip[tips_all$is_sample & tips_all$sample_id %in% rep_sp$representative_sample]   # one sample per species
tr_o <- drop.tip(tr_o, setdiff(tips_all$tip[tips_all$is_sample], keep_b))
sid <- tips_all$sample_id[match(tr_o$tip.label, tips_all$tip)]
is_b <- !is.na(sid)
tr_o$tip.label[is_b] <- rep_sp$species[match(sid[is_b], rep_sp$representative_sample)]
for (sg in unique(sp_md$subgenus)) tr_o <- collapse_clade(tr_o, sp_md$species[sp_md$subgenus == sg], sg)
write.tree(tr_o, "01_rooted/host_tree_subgenera_outgroups.nwk")
cc <- md %>% group_by(subgenus) %>% summarise(n_CO = sum(country == "Colombia"), n_US = sum(country == "US"), .groups = "drop")
colon <- c(Cullumanobombus = "ancestor of the Colombian species reached South America ~10 Ma, via Mexico (Williams et al. 2022)",
           Thoracobombus   = "ancestor of the Colombian species reached South America**<br>**~3 Ma, via the Isthmus of Panama (Williams et al. 2022)")
tc2 <- tibble(label = tr_o$tip.label) %>% left_join(ci, by = c("label" = "subgenus")) %>% left_join(cc, by = c("label" = "subgenus")) %>%
  mutate(n_species = case_when(label == "Apis" ~ n_apis, label == "Meliponini" ~ n_meli, label == "Euglossa" ~ 1L, TRUE ~ as.integer(n_species)),
         note = ifelse(label %in% names(colon), paste0("<br>**→ ", colon[label], "**"), ""),
         lab2 = case_when(label == "Euglossa"  ~ "<i>Euglossa viridissima</i> · outgroup (root)",
                          label == "Apis"      ~ sprintf("<i>Apis</i> · %d spp · outgroup (clade collapsed)", n_apis),
                          label == "Meliponini" ~ sprintf("Meliponini (stingless bees) · %d spp · outgroup (clade collapsed)", n_meli),
                          TRUE ~ sprintf("%s · %d spp · %d samples (Colombia %d, US %d)<br><i>%s</i>%s", label, n_species, n_samples, n_CO, n_US, species_list, note)))
pa20 <- ggtree(tr_o, linewidth = 0.6) %<+% tc2
pa2 <- pa20 +
  geom_tippoint(aes(fill = label, size = n_species), shape = 21, colour = "grey20", stroke = 0.4) +
  tiplab_md(pa20, "lab2", offset = 0.012, size = 3) +
  geom_nodelab(aes(label = ifelse(label %in% c("Root", ""), "", label)), size = 2.6, hjust = 1.3, vjust = -0.4, colour = "grey40") +
  scale_fill_manual(values = pal, guide = "none") + scale_size_continuous(range = c(3, 9), name = "species in clade", breaks = c(1, 5, 10, 15)) +
  labs(title = "The sampled <i>Bombus</i> subgenera and the two colonizations of South America",
       subtitle = sprintf("Host mitogenome tree (13 mt CDS, IQ-TREE 3) rooted on <i>Euglossa</i>; <i>Apis</i> (%d spp) and Meliponini (%d spp) collapsed to their stems,<br><i>Bombus</i> subgenera collapsed to their MRCA. Circle size = species in the clade; numbers = UFboot.<br>Colonization ages from Williams et al. 2022 (Syst. Biodivers.), not from this tree; Pyrobombus, Bombias and Psithyrus were sampled only in the US.", n_apis, n_meli)) +
  theme_tree2() + theme(legend.position = "bottom", plot.title.position = "plot", plot.subtitle = element_markdown(lineheight = 1.2), plot.title = element_markdown()) + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_o)) * 2.2)
ggsave("01_rooted/host_tree_subgenera_colonizations.png", pa2, width = 12, height = 6.5, dpi = 200)
ggsave("01_rooted/host_tree_subgenera_colonizations.pdf", pa2, width = 12, height = 6.5)

# ── (a3) slide version of (a2): Bombus only, no title (goes on the slide), large text, 16:9,
#        LT/LG and ST/MG clade labels (Williams 2026 deepest split), per-country sample counts,
#        the two colonizations in bold, scale bar instead of axis ──
wrap_list <- function(x, n = 5) { v <- strsplit(x, ", ")[[1]]; paste(sapply(split(v, ceiling(seq_along(v) / n)), paste, collapse = ", "), collapse = ",<br>") }
tc3 <- tc2 %>% filter(!label %in% c("Apis", "Meliponini", "Euglossa")) %>%
  mutate(lab3 = sprintf("**%s** · %d spp · %d bees (Colombia %d · US %d)<br><i>%s</i>%s", label, n_species, n_samples, n_CO, n_US,
                        sapply(species_list, wrap_list), gsub(" \\(Williams et al. 2022\\)", "", note)))
n_lt <- getMRCA(tr_c, c("Psithyrus", "Thoracobombus")); n_st <- getMRCA(tr_c, c("Pyrobombus", "Cullumanobombus"))
pa30 <- ggtree(tr_c, linewidth = 0.8) %<+% tc3
xmax3 <- max(node.depth.edgelength(tr_c))
pa3 <- pa30 +
  geom_tippoint(aes(fill = label, size = n_species), shape = 21, colour = "grey20", stroke = 0.5) +
  tiplab_md(pa30, "lab3", offset = 0.011, size = 4.2, lineheight = 1.15) +
  geom_label2(aes(subset = node == n_lt, label = "LT/LG"), hjust = 1.15, size = 4.5, fontface = "bold", fill = "#DCE9F5", label.size = 0) +
  geom_label2(aes(subset = node == n_st, label = "ST/MG"), hjust = 1.15, size = 4.5, fontface = "bold", fill = "#FBE7C6", label.size = 0) +
  geom_nodelab(size = 3.5, hjust = -0.2, vjust = -0.5, colour = "grey45") +
  scale_fill_manual(values = pal, guide = "none") + scale_size_continuous(range = c(4, 11), guide = "none") +
  annotate("segment", x = 0, xend = 0.02, y = 0.5, yend = 0.5, linewidth = 0.7) +
  annotate("text", x = 0.025, y = 0.5, label = "0.02 substitutions per site", hjust = 0, size = 4, colour = "grey30") +
  annotate("richtext", x = 0, y = 5.75, hjust = 0, size = 3.6, colour = "grey40", fill = NA, label.colour = NA,
           label = "Host mitogenome tree (13 mt CDS, IQ-TREE 3), rooted on <i>Euglossa</i>, subgenera collapsed. Numbers = UFboot. LT/LG, ST/MG and colonization ages after Williams et al. (2022, 2026).") +
  theme_tree() + xlim(0, xmax3 * 2.15) + ylim(0.4, 5.9)
ggsave("01_rooted/host_tree_subgenera_slide.png", pa3, width = 13.33, height = 7.5, dpi = 220, bg = "white")
ggsave("01_rooted/host_tree_subgenera_slide.pdf", pa3, width = 13.33, height = 7.5, bg = "white")

# ── (b) mean patristic distance between subgenera ──
D <- cophenetic(tr_s)
pairs <- expand.grid(a = tr_s$tip.label, b = tr_s$tip.label, stringsAsFactors = FALSE) %>%
  mutate(d = D[cbind(a, b)], sa = sub_of[a], sb = sub_of[b]) %>% filter(a != b) %>%
  group_by(sa, sb) %>% summarise(mean_d = mean(d), .groups = "drop")
ord <- c("Bombias", "Psithyrus", "Thoracobombus", "Cullumanobombus", "Pyrobombus")
pairs <- pairs %>% mutate(sa = factor(sa, ord), sb = factor(sb, ord))
write_tsv(pairs %>% pivot_wider(names_from = sb, values_from = mean_d), "01_rooted/subgenus_patristic_distance.tsv")
pb <- ggplot(pairs, aes(sa, sb, fill = mean_d)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", mean_d)), size = 3.2) +
  scale_fill_gradient(low = "#F7FBFF", high = "#2171B5", name = "mean patristic\ndistance (subs/site)") +
  coord_equal() + labs(x = NULL, y = NULL, title = "Mean patristic distance between subgenera (species-level tree)") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank())
ggsave("01_rooted/subgenus_patristic_distance.png", pb, width = 7, height = 6, dpi = 200)

# ── (c) comparison with Cameron, Hines & Williams 2007 ──
f07 <- path.expand("~/Downloads/TreeFile.nex.con_BombusPhylogeny07")
if (file.exists(f07)) {
  t07 <- read.nexus(f07); if (inherits(t07, "multiPhylo")) t07 <- t07[[1]]
  # 2007 labels are truncated to 9 characters; map our species to them
  map07 <- c(atratus = "atratus", bifarius = "bifarius", bifarius_nearcticus = NA, fervidus = "fervidus",
             flavifrons_dimidiatus = NA, flavifrons_flavifrons = "flavifron", funebris = "funebris",
             griseocollis = "griseocol", hortulanus = "hortulanu", huntii = "huntii", insularis = "insularis", centralis = "centralis",
             mixtus = "mixtus", morrisoni = "morrisoni", nevadensis = "nevadensi", pensylvanicus = "pensylv1",
             robustus = "robustus", rubicundus = "rubicundu", rufocinctus = "rufocinct", sonorus = "sonorusAz",
             sylvicola = "sylvicola", vandykei = "vandykei", vosnesenskii = "vosnesens")
  map07 <- map07[!is.na(map07) & names(map07) %in% tr_s$tip.label]   # only species present in OUR current species tree
  stopifnot(all(map07 %in% t07$tip.label))
  t07p <- drop.tip(t07, setdiff(t07$tip.label, map07)); t07p$tip.label <- names(map07)[match(t07p$tip.label, map07)]
  t07p <- root(t07p, outgroup = "nevadensis", resolve.root = TRUE)   # Bombias basal in both
  ours <- drop.tip(tr_s, setdiff(tr_s$tip.label, names(map07)))
  ours <- root(ours, outgroup = "nevadensis", resolve.root = TRUE)
  rf <- phangorn::RF.dist(ours, t07p, normalize = TRUE, check.labels = TRUE)
  rf_raw <- phangorn::RF.dist(ours, t07p, normalize = FALSE)
  cat(sprintf("\nRobinson-Foulds vs Cameron et al. 2007 (%d shared species): %d differing splits, normalised %.2f\n",
              Ntip(ours), rf_raw, rf))
  # which clades of ours are absent in 2007 and vice versa
  split_set <- function(tr) { s <- prop.part(tr); lapply(s, function(i) sort(tr$tip.label[i])) }
  so <- split_set(ours); s7 <- split_set(t07p)
  key <- function(x) paste(x, collapse = "|")
  only_ours <- so[!sapply(so, key) %in% sapply(s7, key)]; only_07 <- s7[!sapply(s7, key) %in% sapply(so, key)]
  cat("\nClades in OUR tree not in 2007:\n"); for (x in only_ours) if (length(x) < Ntip(ours)) cat("  {", paste(x, collapse = ", "), "}\n")
  cat("\nClades in 2007 not in OURS:\n");     for (x in only_07)   if (length(x) < Ntip(ours)) cat("  {", paste(x, collapse = ", "), "}\n")
  co <- cophylo(ours, t07p, rotate = TRUE)
  pdf("01_rooted/tanglegram_vs_Cameron2007.pdf", width = 10, height = 8)
  plot(co, link.type = "curved", link.lwd = 2, link.col = make.transparent("#0072B2", 0.5), fsize = 0.8,
       mar = c(0.5, 0.5, 3, 0.5))
  title(sprintf("Our mitogenome tree (left) vs Cameron, Hines & Williams 2007 (right)  ·  RF = %d / %d splits", rf_raw, 2 * (Ntip(ours) - 3)), cex.main = 0.9, line = 1)
  mtext("branch lengths: substitutions per site (both trees)", side = 1, line = -0.5, cex = 0.8, col = "grey30")
  dev.off()
  png("01_rooted/tanglegram_vs_Cameron2007.png", width = 2000, height = 1600, res = 200)
  plot(co, link.type = "curved", link.lwd = 2, link.col = make.transparent("#0072B2", 0.5), fsize = 0.8,
       mar = c(0.5, 0.5, 3, 0.5))
  title(sprintf("Our mitogenome tree (left) vs Cameron, Hines & Williams 2007 (right)  ·  RF = %d / %d splits", rf_raw, 2 * (Ntip(ours) - 3)), cex.main = 0.9, line = 1)
  mtext("branch lengths: substitutions per site (both trees)", side = 1, line = -0.5, cex = 0.8, col = "grey30")
  dev.off()
} else message("2007 tree not found; skipping comparison")
message("done")
