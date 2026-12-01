#!/usr/bin/env Rscript
# Hommola et al. (2009) cospeciation test, node-by-node, following Prasad et al. 2025
# (Nat Commun 16:9069; additional_analyses/scripts/12-phylogenies.py, scikit-bio
# hommola_cospeciation with 999 permutations) — ported to R.
#
#   Rscript 01_hommola.R snod_v5      # Snodgrassella (52 MAGs, 11 host species)
#   Rscript 01_hommola.R gilli_v3     # Gilliamella   (35 MAGs, 11 host species)
#   Rscript 01_hommola.R snod_v5 999  # optional 2nd arg = number of host-label shuffles (default 100)
#
# Inputs : symbiont ML tree (IQ-TREE), host species tree (host_mito_tree/01_rooted),
#          MAG -> host species links (host_mito_tree/01_rooted/mag_host_links.tsv).
# Method : for a node, take its MAG tips (references/outgroups are NOT counted — Prasad
#          keeps them as all-zero rows, which only pads the size filter), all pairs of
#          MAGs (i<j) give (host patristic distance, symbiont patristic distance); R =
#          Pearson correlation; p = permutation test shuffling the MAG labels (999 perms,
#          one-sided, (b+1)/(n+1)). Nodes tested: >= 7 MAGs from >= 3 host species.
#          Significant (strict, as in Prasad) : R > 0.75 and p < 0.01.
#          Second-order null: shuffle the host-species labels of the host tree 100 times,
#          rerun every node, count significant nodes -> expected number under no
#          co-diversification; empirical p = P(null count >= observed).
# Host unit = species (one tip per species, representative sample with the shortest
# terminal branch), as in Prasad. NV048 = B. atratus (re-identified 2026-11-30).
suppressMessages({library(ape); library(dplyr); library(readr); library(tidyr); library(ggtree); library(ggplot2); library(phytools)})
args <- commandArgs(trailingOnly = TRUE); tree_name <- if (length(args)) args[1] else "snod_v5"
set.seed(20261201)
NPERM <- 999; NSHUF <- if (length(args) > 1) as.integer(args[2]) else 100; MIN_MAGS <- 7; MIN_HOSTS <- 3; R_CUT <- 0.75; P_CUT <- 0.01
here <- normalizePath(".")
outdir <- file.path(here, tree_name); dir.create(outdir, showWarnings = FALSE)

# ── symbiont tree: root as in the plot scripts, keep MAG tips only ─────────────
if (tree_name == "snod_v5") {
  gm <- read.delim("../snod_phylo_v5/00_metadata/genome_metadata.tsv", stringsAsFactors = FALSE)
  tr <- read.tree("../snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile")
  excl <- intersect(gm$accession[gm$type == "EXCLUDE"], tr$tip.label); if (length(excl)) tr <- drop.tip(tr, excl)
  tr <- root(tr, node = getMRCA(tr, gm$genome_id[gm$type == "OUTGROUP"]), resolve.root = TRUE)
  genus_lab <- "Snodgrassella"
} else if (tree_name == "gilli_v3") {
  gm <- read.delim("../gilli_phylo_v3/00_metadata/genome_metadata.tsv", stringsAsFactors = FALSE)
  tr <- read.tree("../gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile")
  tr <- root(tr, outgroup = "Pasteurella_dagmatis", resolve.root = TRUE)
  genus_lab <- "Gilliamella"
} else stop("unknown tree")
# ── links (define the MAG set), MAG-only tree, host tree ──────────────────────
links <- read_tsv("../host_mito_tree/01_rooted/mag_host_links.tsv", show_col_types = FALSE) %>%
  filter(tree == tree_name) %>% select(mag_id, sample_id, host = species, subgenus, country, ani_cluster, label_in_plot)
mags <- links$mag_id
stopifnot(all(mags %in% tr$tip.label))
tr_m <- drop.tip(tr, setdiff(tr$tip.label, mags))          # MAG-only, still rooted
tr_m$node.label <- NULL
host_of <- setNames(links$host, links$mag_id)
th <- read.tree("../host_mito_tree/01_rooted/host_tree_bombus_species.nwk")
th <- drop.tip(th, setdiff(th$tip.label, unique(links$host)))
DH <- cophenetic(th); DP <- cophenetic(tr_m)

# ── Hommola test on a set of MAG tips ──────────────────────────────────────────
hommola <- function(tips, DH, DP, host_of, nperm = NPERM) {
  n <- length(tips); if (n < 3) return(c(r = NA, p = NA))
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  hp <- host_of[tips]
  dH <- DH[cbind(hp[ij[, 1]], hp[ij[, 2]])]
  dP <- DP[cbind(tips[ij[, 1]], tips[ij[, 2]])]
  if (sd(dH) == 0 || sd(dP) == 0) return(c(r = NA, p = NA))
  r <- cor(dH, dP)
  # permute symbiont identities (shuffle the MAG labels), as skbio does
  perm_r <- replicate(nperm, { s <- sample(tips); cor(dH, DP[cbind(s[ij[, 1]], s[ij[, 2]])]) })
  c(r = r, p = (sum(perm_r >= r) + 1) / (nperm + 1))
}

# ── node-by-node ───────────────────────────────────────────────────────────────
node_tips <- function(tr, node) tr$tip.label[phangorn::Descendants(tr, node, "tips")[[1]]]
internal <- (Ntip(tr_m) + 1):(Ntip(tr_m) + tr_m$Nnode)
run_all <- function(host_of, nperm = NPERM) {
  bind_rows(lapply(internal, function(nd) {
    tips <- node_tips(tr_m, nd); hosts <- unique(host_of[tips])
    if (length(tips) < MIN_MAGS || length(hosts) < MIN_HOSTS) return(NULL)
    hv <- hommola(tips, DH, DP, host_of, nperm)
    tibble(node = nd, n_mags = length(tips), n_hosts = length(hosts), r = hv["r"], p = hv["p"])
  }))
}
obs <- run_all(host_of) %>%
  mutate(sig_strict = r > R_CUT & p < P_CUT, sig_p05 = p < 0.05,
         hosts = sapply(node, function(nd) paste(sort(unique(host_of[node_tips(tr_m, nd)])), collapse = ", ")),
         clusters = sapply(node, function(nd) { cl <- links$ani_cluster[match(node_tips(tr_m, nd), links$mag_id)]
                                                paste(names(sort(table(cl), decreasing = TRUE)), collapse = ", ") }),
         subgenera = sapply(node, function(nd) paste(sort(unique(links$subgenus[match(node_tips(tr_m, nd), links$mag_id)])), collapse = ", ")))
write_tsv(obs %>% arrange(desc(n_mags)), file.path(outdir, "hommola_nodes.tsv"))
cat(sprintf("\n== %s: %d nodes tested (>= %d MAGs, >= %d hosts); %d significant strict (R > %.2f & p < %.2f); %d with p < 0.05\n",
            tree_name, nrow(obs), MIN_MAGS, MIN_HOSTS, sum(obs$sig_strict), R_CUT, P_CUT, sum(obs$sig_p05)))
print(obs %>% arrange(desc(n_mags)) %>% select(node, n_mags, n_hosts, r, p, sig_strict, clusters, subgenera), n = 50, width = 200)

# ── second-order null: shuffle host labels on the host tree ───────────────────
null_counts <- replicate(NSHUF, {
  sh <- setNames(sample(th$tip.label), th$tip.label)        # host label -> shuffled host label
  h2 <- sh[host_of]; names(h2) <- names(host_of)
  res <- run_all(h2, nperm = NPERM)
  c(strict = sum(res$r > R_CUT & res$p < P_CUT, na.rm = TRUE), p05 = sum(res$p < 0.05, na.rm = TRUE))
})
null_df <- tibble(shuffle = seq_len(NSHUF), n_sig_strict = null_counts["strict", ], n_sig_p05 = null_counts["p05", ])
write_tsv(null_df, file.path(outdir, "hommola_second_order_null.tsv"))
obs_strict <- sum(obs$sig_strict); obs_p05 <- sum(obs$sig_p05)
emp_p <- (sum(null_df$n_sig_strict >= obs_strict) + 1) / (NSHUF + 1)
summary_txt <- sprintf(paste0(
  "%s (%s): %d MAGs, %d host species, %d nodes tested\n",
  "observed significant nodes (R > %.2f & p < %.2f): %d  (p < 0.05 only: %d)\n",
  "second-order null (host labels shuffled %d times): mean %.2f, max %d significant nodes  (p < 0.05: mean %.2f)\n",
  "observed / expected = %s ; empirical P(null >= observed) = %.3f\n"),
  genus_lab, tree_name, Ntip(tr_m), Ntip(th), nrow(obs), R_CUT, P_CUT, obs_strict, obs_p05,
  NSHUF, mean(null_df$n_sig_strict), max(null_df$n_sig_strict), mean(null_df$n_sig_p05),
  ifelse(mean(null_df$n_sig_strict) > 0, sprintf("%.1f", obs_strict / mean(null_df$n_sig_strict)), "Inf"), emp_p)
cat("\n", summary_txt); writeLines(summary_txt, file.path(outdir, "hommola_summary.txt"))

# ── figures ────────────────────────────────────────────────────────────────────
pal_sg <- c(Pyrobombus = "#0072B2", Thoracobombus = "#D55E00", Cullumanobombus = "#009E73", Bombias = "#CC79A7", Psithyrus = "#999999")
tipdf <- tibble(label = tr_m$tip.label) %>% left_join(links, by = c("label" = "mag_id")) %>%
  mutate(lab = sprintf("%s  [%s]", label_in_plot, ani_cluster))
nodedf <- obs %>% transmute(node, r, p, sig_strict, lab = sprintf("R=%.2f\np=%.3f", r, p))
tr_sc <- tr_m; tr_sc$edge.length <- tr_sc$edge.length^0.35
p0 <- ggtree(tr_sc, linewidth = 0.35) %<+% tipdf
nodexy <- p0$data %>% filter(node %in% nodedf$node) %>% select(node, x, y) %>% left_join(nodedf, by = "node")
p1 <- p0 +
  geom_tippoint(aes(colour = subgenus, shape = country), size = 2.2) +
  geom_tiplab(aes(label = lab), size = 2.2, offset = 0.01) +
  scale_colour_manual(values = pal_sg) + scale_shape_manual(values = c(Colombia = 16, US = 17)) +
  geom_point(data = nodexy, aes(x = x, y = y, fill = r, size = sig_strict), shape = 21, inherit.aes = FALSE, colour = "black", stroke = 0.6) +
  geom_text(data = nodexy, aes(x = x, y = y, label = lab), inherit.aes = FALSE, size = 1.9, hjust = 1.15, vjust = -0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Hommola R") +
  scale_size_manual(values = c(`TRUE` = 5, `FALSE` = 2.8), labels = c(`TRUE` = "R > 0.75 & p < 0.01", `FALSE` = "not significant"), name = "node") +
  labs(title = sprintf("%s MAG tree: Hommola cospeciation test node by node", genus_lab),
       subtitle = sprintf("nodes with >= %d MAGs from >= %d host species; %d tested, %d significant; second-order null mean %.2f (host labels shuffled %dx)",
                          MIN_MAGS, MIN_HOSTS, nrow(obs), obs_strict, mean(null_df$n_sig_strict), NSHUF)) +
  theme_tree2() + theme(legend.position = "right") + xlim(0, max(node.depth.edgelength(tr_sc)) * 1.6)
ggsave(file.path(outdir, "hommola_tree_nodes.png"), p1, width = 11, height = 0.22 * Ntip(tr_m) + 3, dpi = 200)
ggsave(file.path(outdir, "hommola_tree_nodes.pdf"), p1, width = 11, height = 0.22 * Ntip(tr_m) + 3)

p2 <- ggplot(null_df, aes(n_sig_strict)) + geom_bar(fill = "grey70", width = 0.8) +
  geom_vline(xintercept = obs_strict, colour = "#B2182B", linewidth = 1) +
  annotate("text", x = obs_strict, y = Inf, label = sprintf("observed = %d", obs_strict), colour = "#B2182B", vjust = 1.5, hjust = -0.1, size = 3.5) +
  scale_x_continuous(breaks = 0:max(c(obs_strict, null_df$n_sig_strict))) +
  labs(title = sprintf("%s: significant co-diversifying nodes vs second-order null", genus_lab),
       subtitle = sprintf("%d host-label shuffles; expected %.2f, observed %d, P = %.3f", NSHUF, mean(null_df$n_sig_strict), obs_strict, emp_p),
       x = "significant nodes per shuffled run", y = "shuffles") + theme_minimal(base_size = 11)
ggsave(file.path(outdir, "hommola_null_hist.png"), p2, width = 6, height = 4, dpi = 200)

# tanglegram host species tree vs symbiont MAG tree
assoc <- as.matrix(links %>% transmute(host, mag_id))
th_plot <- th; tr_plot <- tr_m; tr_plot$tip.label <- tipdf$lab[match(tr_plot$tip.label, tipdf$label)]
assoc[, 2] <- tipdf$lab[match(assoc[, 2], tipdf$label)]
co <- cophylo(th_plot, tr_plot, assoc = assoc, rotate = TRUE)
link_cols <- pal_sg[links$subgenus[match(assoc[, 1], links$host)]]
pdf(file.path(outdir, "tanglegram_host_vs_symbiont.pdf"), width = 11, height = 0.22 * Ntip(tr_m) + 2)
plot(co, link.type = "curved", link.lwd = 1.2, link.col = make.transparent(link_cols, 0.6), fsize = c(0.8, 0.55), pts = FALSE)
title(sprintf("Bombus species (left) vs %s MAGs (right); link colour = host subgenus", genus_lab), cex.main = 0.9)
dev.off()
png(file.path(outdir, "tanglegram_host_vs_symbiont.png"), width = 2200, height = (0.22 * Ntip(tr_m) + 2) * 200, res = 200)
plot(co, link.type = "curved", link.lwd = 1.2, link.col = make.transparent(link_cols, 0.6), fsize = c(0.8, 0.55), pts = FALSE)
title(sprintf("Bombus species (left) vs %s MAGs (right); link colour = host subgenus", genus_lab), cex.main = 0.9)
dev.off()
message("done: ", outdir)
