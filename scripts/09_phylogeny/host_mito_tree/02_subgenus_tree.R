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
pal <- c(Pyrobombus = "#0072B2", Thoracobombus = "#D55E00", Cullumanobombus = "#009E73",
         Bombias = "#CC79A7", Psithyrus = "#999999")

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
  mutate(lab = sprintf("%s  ·  %d spp · %d samples\n%s", label, n_species, n_samples, species_list))
pa <- ggtree(tr_c, linewidth = 0.6) %<+% tc +
  geom_tippoint(aes(colour = label, size = n_species), shape = 17) +
  geom_tiplab(aes(label = lab), size = 3, offset = 0.012, lineheight = 0.9) +
  geom_nodelab(size = 2.6, hjust = 1.3, colour = "grey40") +
  scale_colour_manual(values = pal, guide = "none") + scale_size_continuous(range = c(3, 9), name = "species") +
  geom_treescale(fontsize = 2.5, linesize = 0.4, x = 0, y = 0.4) +
  labs(title = "How the sampled Bombus subgenera relate (host mitogenome tree, subgenera collapsed)",
       subtitle = "13 mt CDS, IQ-TREE 3, rooted on Euglossa; triangle = subgenus MRCA, numbers = UFboot of the nodes joining subgenera") +
  theme_tree2() + theme(legend.position = "bottom") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_c)) * 2.6)
ggsave("01_rooted/host_tree_subgenera.png", pa, width = 10, height = 5, dpi = 200)
ggsave("01_rooted/host_tree_subgenera.pdf", pa, width = 10, height = 5)

# ── (a2) same tree, annotated with the two colonizations of South America (dates from
#        Williams et al. 2022, Syst. Biodivers.; our tree is not dated) and samples per country ──
cc <- md %>% group_by(subgenus) %>% summarise(n_CO = sum(country == "Colombia"), n_US = sum(country == "US"), .groups = "drop")
colon <- c(Cullumanobombus = "reached South America ~10 Ma, via Mexico (Williams et al. 2022)",
           Thoracobombus   = "reached South America ~3 Ma, via the Isthmus of Panama (Williams et al. 2022)")
tc2 <- tc %>% left_join(cc, by = c("label" = "subgenus")) %>%
  mutate(lab2 = sprintf("%s  ·  %d spp  ·  %d samples  (Colombia %d, US %d)\n%s", label, n_species, n_samples, n_CO, n_US, species_list),
         note = ifelse(label %in% names(colon), paste0("\u2192 ", colon[label]), ""))
pa2 <- ggtree(tr_c, linewidth = 0.6) %<+% tc2 +
  geom_tippoint(aes(colour = label, size = n_species), shape = 17) +
  geom_tiplab(aes(label = lab2), size = 3, offset = 0.012, lineheight = 0.9) +
  geom_tiplab(aes(label = note), size = 3, offset = 0.012, vjust = 2.6, colour = "#B2182B", fontface = "bold") +
  geom_nodelab(size = 2.6, hjust = 1.3, colour = "grey40") +
  scale_colour_manual(values = pal, guide = "none") + scale_size_continuous(range = c(3, 9), name = "species") +
  labs(title = "The sampled Bombus subgenera and the two colonizations of South America",
       subtitle = "Host mitogenome tree (13 mt CDS, IQ-TREE 3, rooted on Euglossa), subgenera collapsed; UFboot at the nodes joining subgenera.\nColonization ages from Williams et al. 2022 (Syst. Biodivers.), not from this tree; Pyrobombus, Bombias and Psithyrus were sampled only in the US.") +
  theme_tree2() + theme(legend.position = "bottom") + xlab("branch length: substitutions per site") + xlim(0, max(node.depth.edgelength(tr_c)) * 2.6)
ggsave("01_rooted/host_tree_subgenera_colonizations.png", pa2, width = 11, height = 5.5, dpi = 200)
ggsave("01_rooted/host_tree_subgenera_colonizations.pdf", pa2, width = 11, height = 5.5)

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
             griseocollis = "griseocol", hortulanus = "hortulanu", huntii = "huntii", insularis = "insularis",
             mixtus = "mixtus", morrisoni = "morrisoni", nevadensis = "nevadensi", pensylvanicus = "pensylv1",
             robustus = "robustus", rubicundus = "rubicundu", rufocinctus = "rufocinct", sonorus = "sonorusAz",
             sylvicola = "sylvicola", vandykei = "vandykei", vosnesenskii = "vosnesens")
  map07 <- map07[!is.na(map07)]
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
