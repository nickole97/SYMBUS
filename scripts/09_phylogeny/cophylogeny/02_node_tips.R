#!/usr/bin/env Rscript
# Export the MAG tips of every node tested by 01_hommola.R (same tree construction, same node ids),
# so other figures can place the Hommola results without re-running the test.
# Output: <tree>/hommola_node_tips.tsv (node, mag_id). Checks n_mags against hommola_nodes.tsv.
suppressMessages({library(ape); library(dplyr); library(readr)})
args <- commandArgs(trailingOnly = TRUE); tree_name <- if (length(args)) args[1] else "snod_v5"
if (tree_name == "snod_v5") {
  gm <- read.delim("../snod_phylo_v5/00_metadata/genome_metadata.tsv", stringsAsFactors = FALSE)
  tr <- read.tree("../snod_phylo_v5/07_iqtree/snod_phylo_v5.treefile")
  excl <- intersect(gm$accession[gm$type == "EXCLUDE"], tr$tip.label); if (length(excl)) tr <- drop.tip(tr, excl)
  tr <- root(tr, node = getMRCA(tr, gm$genome_id[gm$type == "OUTGROUP"]), resolve.root = TRUE)
} else if (tree_name == "gilli_v3") {
  tr <- read.tree("../gilli_phylo_v3/06_iqtree/gilli_phylo_v3.treefile")
  tr <- root(tr, outgroup = "Pasteurella_dagmatis", resolve.root = TRUE)
} else stop("unknown tree")
links <- read_tsv("../host_mito_tree/01_rooted/mag_host_links.tsv", show_col_types = FALSE) %>% filter(tree == tree_name)
tr_m <- drop.tip(tr, setdiff(tr$tip.label, links$mag_id)); tr_m$node.label <- NULL
nodes <- read_tsv(file.path(tree_name, "hommola_nodes.tsv"), show_col_types = FALSE)
out <- bind_rows(lapply(nodes$node, function(nd) tibble(node = nd, mag_id = tr_m$tip.label[phangorn::Descendants(tr_m, nd, "tips")[[1]]])))
chk <- out %>% count(node) %>% left_join(nodes %>% select(node, n_mags), by = "node")
stopifnot(all(chk$n == chk$n_mags))                      # node ids reproduce the test's tree
write_tsv(out, file.path(tree_name, "hommola_node_tips.tsv"))
message(tree_name, ": ", nrow(nodes), " nodes, tip sets match hommola_nodes.tsv")
