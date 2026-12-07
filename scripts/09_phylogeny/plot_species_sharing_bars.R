#!/usr/bin/env Rscript
# plot_species_sharing_bars.R — two sister committee slides, same style and genus order:
#   species_sharing_bars    : species (dRep 95 % ANI clusters) shared between US and Colombian bumblebees, per genus
#   species_gtdb_names_bars : species with / without a species-level name in GTDB, per genus (black = no name, white = named,
#                             the same convention as the collapsed trees: black = new lineage, white = known species)
# Numbers are computed here from dRep + GTDB + sample metadata (never typed in); TSVs with the tables are written next to the figures.
# Species = dRep secondary cluster. MAGs that dRep did not cluster (completeness < 75 %) are not species and are reported separately.
# "No GTDB species name" = s__ empty for every MAG of the cluster (no cluster mixes named and unnamed MAGs; checked).
# Usage: Rscript plot_species_sharing_bars.R [teal|violet|grey] [compare]
#   palette name -> candidate accent for the sharing figure (default teal); compare -> 3-panel image in the scratchpad
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
args <- commandArgs(trailingOnly = TRUE)
PAL  <- intersect(args, names(SHARING_PAL_CANDIDATES)); PAL <- if (length(PAL)) PAL[1] else "teal"
COMPARE <- "compare" %in% args
OUT <- "~/Desktop/Ch2/New/committee_figures/"
SC  <- "/private/tmp/claude-502/-Users-nickolevillabona-Desktop-Ch2/ba8ff9a8-f13c-4971-beb4-b47090bbdbce/scratchpad"

md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>% transmute(sample_id = as.character(sample_id), country)
cdb <- read.csv("00_metadata/drep95_Cdb.csv", stringsAsFactors = FALSE) %>% transmute(mag_id = sub("[.]fa$", "", genome), cl = secondary_cluster)
gt  <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome),
            genus = sub(";.*", "", sub(".*;g__", "", classification)), gtdb_sp = sub(".*;s__", "", classification))
G5 <- c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium")
x <- gt %>% filter(genus %in% G5) %>% left_join(cdb, by = "mag_id") %>% left_join(md, by = "sample_id")
stopifnot(!any(is.na(x$country)), all(x$country %in% c("Colombia", "US")))
uncl <- x %>% filter(is.na(cl)); message("MAGs in the five genera: ", nrow(x), "; not clustered by dRep (excluded): ", nrow(uncl), " -> ", paste(uncl$mag_id, collapse = ", "))

sp <- x %>% filter(!is.na(cl)) %>% group_by(genus, cl) %>%
  summarise(n_mags = n(), CO = any(country == "Colombia"), US = any(country == "US"), named = sum(gtdb_sp != ""), gtdb_species = paste(unique(gtdb_sp[gtdb_sp != ""]), collapse = "|"), .groups = "drop") %>%
  mutate(status = case_when(CO & US ~ "Shared", CO ~ "Only Colombia", TRUE ~ "Only US"), in_gtdb = named == n_mags,
         gtdb = ifelse(in_gtdb, "GTDB species name", "No GTDB species name"))
stopifnot(all(sp$named == 0 | sp$in_gtdb))   # no cluster mixes named and unnamed MAGs
tab <- sp %>% count(genus, status) %>% pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  mutate(Total = Shared + `Only Colombia` + `Only US`) %>% arrange(desc(Total), match(genus, G5))
tab2 <- sp %>% count(genus, gtdb) %>% pivot_wider(names_from = gtdb, values_from = n, values_fill = 0) %>%
  mutate(Total = `GTDB species name` + `No GTDB species name`) %>% arrange(match(genus, tab$genus))   # same genus order as the sharing figure
tot <- colSums(tab[, c("Shared", "Only Colombia", "Only US", "Total")]); tot2 <- colSums(tab2[, -1])
print(as.data.frame(tab)); print(tot); print(as.data.frame(tab2)); print(tot2); print(as.data.frame(sp %>% count(status, gtdb)))
write.table(tab, paste0(OUT, "species_sharing_bars.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tab2, paste0(OUT, "species_gtdb_names_bars.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sp %>% arrange(genus, status, cl), paste0(OUT, "species_sharing_bars_species.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ── shared bar style ──
# counts: data.frame(genus, class, n); lev = class order (first = bar start); pal = named fills; border = segment outline colour per class
bars <- function(counts, lev, pal, title, caption, xlab, border = NULL, title_on = TRUE) {
  d <- counts %>% mutate(class = factor(class, lev), genus = factor(genus, rev(tab$genus))) %>% arrange(genus, class) %>%
    group_by(genus) %>% mutate(x1 = cumsum(n), x0 = x1 - n) %>% ungroup() %>% mutate(yc = as.integer(genus), y0 = yc - 0.31, y1 = yc + 0.31)
  txtcol <- setNames(ifelse(colorspace::contrast_ratio(pal, "white") < 3, "grey15", "white"), names(pal))   # light fills get dark numbers
  if (is.null(border)) border <- setNames(rep("white", length(pal)), names(pal))
  ggplot(d) +
    geom_rect(aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = class, colour = class), linewidth = 0.6, key_glyph = "polygon") +
    geom_text(aes(x = (x0 + x1) / 2, y = yc, label = n), colour = txtcol[as.character(d$class)], size = 4.6, fontface = "bold") +
    scale_fill_manual(values = pal, breaks = lev, name = NULL, aesthetics = "fill") +
    scale_colour_manual(values = border, breaks = lev, name = NULL) +
    scale_x_continuous(breaks = seq(0, 8, 2), limits = c(0, max(tab$Total) + 0.3), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(breaks = seq_along(levels(d$genus)), expand = expansion(add = 0.45),   # "Genus (n species)": genus italic, total upright
                       labels = sapply(levels(d$genus), function(g) as.expression(bquote(italic(.(g)) ~ .(sprintf("(%d)", tab$Total[tab$genus == g])))))) +
    labs(x = xlab, y = NULL, title = if (title_on) title else NULL, caption = caption) +
    theme_classic(base_size = 14) +
    theme(axis.text.y = element_text(size = 13, colour = "black"), axis.text.x = element_text(colour = "black"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "top", legend.direction = "horizontal", legend.justification = "left", legend.key.size = unit(12, "pt"), legend.text = element_text(size = 12),
          plot.title = element_text(size = 15, face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 12, colour = "grey25", margin = margin(t = 8)), plot.caption.position = "plot")
}
XLAB <- "Species (dRep clusters, 95 % ANI)"

# 1. sharing
lev1 <- c("Shared", "Only Colombia", "Only US")
cap1 <- sprintf("Total: %d of %d species shared (%d %%) · %d only Colombia · %d only US", tot["Shared"], tot["Total"], round(100 * tot["Shared"] / tot["Total"]), tot["Only Colombia"], tot["Only US"])
fig1 <- function(pal_name, title_on = TRUE) bars(sp %>% count(genus, class = status), lev1, SHARING_PAL_CANDIDATES[[pal_name]],
                                                 "Few symbiont species are shared between US and Colombian bumblebees", cap1, XLAB, title_on = title_on)
# 2. GTDB names (tree convention: black = no name / new lineage, white = named / known species)
lev2 <- c("No GTDB species name", "GTDB species name")
cap2 <- sprintf("Total: %d of %d species without a GTDB species name (%d %%)", tot2["No GTDB species name"], tot2["Total"], round(100 * tot2["No GTDB species name"] / tot2["Total"]))
fig2 <- bars(sp %>% count(genus, class = gtdb), lev2, GTDB_NAME_PAL, "Most symbiont species in bumblebees have no species-level name in GTDB", cap2, XLAB,
             border = c("No GTDB species name" = "white", "GTDB species name" = "grey35"))

if (COMPARE) {
  library(patchwork)
  ps <- lapply(names(SHARING_PAL_CANDIDATES), function(nm) fig1(nm, title_on = FALSE) + labs(subtitle = nm) + theme(plot.subtitle = element_text(face = "bold", colour = "grey40")))
  f <- file.path(SC, "sharing_compare.png"); ggsave(f, patchwork::wrap_plots(ps, ncol = 1), width = 8.5, height = 4.2 * length(ps), dpi = 160, bg = "white"); message("Saved ", f)
} else {
  for (fmt in c("png", "pdf")) {
    ggsave(paste0(OUT, "species_sharing_bars.", fmt), fig1(PAL), width = 8.5, height = 4.6, dpi = 220, bg = "white")
    ggsave(paste0(OUT, "species_gtdb_names_bars.", fmt), fig2, width = 8.5, height = 4.6, dpi = 220, bg = "white")
  }
  message("Saved ", OUT, "species_sharing_bars (palette ", PAL, ") and species_gtdb_names_bars .{png,pdf,tsv}")
}
