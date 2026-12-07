#!/usr/bin/env Rscript
# plot_species_sharing_bars.R — two sister committee slides, same style and genus order:
#   species_sharing_bars    : species (dRep 95 % ANI clusters) shared between US and Colombian bumblebees, per genus
#   mag_novelty_bars        : MAGs of the five main genera, with / without a GTDB species at >= 95 % ANI (black = novel as in the
#                             collapsed trees, light grey = known). Replaces chunk mag_novelty of instrain_strain_diversity.Rmd.
# Numbers are computed here from dRep + GTDB + sample metadata (never typed in); TSVs with the tables are written next to the figures.
# Species = dRep secondary cluster. MAGs that dRep did not cluster (completeness < 75 %) are not species and are reported separately.
# Novel MAG = closest_genome_reference N/A in GTDB-Tk (no reference within the 95 % ANI radius), identical to "s__ empty" (checked: 49 = 49).
# Usage: Rscript plot_species_sharing_bars.R [teal|violet|grey] [compare]
#   palette name -> candidate accent for the sharing figure (default teal); compare -> 3-panel image in the scratchpad
# Every run also writes *_slide.{png,pdf}: no title or caption (they go in the slide text), legend kept, text ~30 % larger, 16:9.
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
mg <- gt %>% filter(genus %in% G5) %>% mutate(class = ifelse(gtdb_sp == "", names(NOVELTY_PAL)[1], names(NOVELTY_PAL)[2]))
message("MAGs classified by GTDB-Tk: ", nrow(gt), "; in the five main genera: ", nrow(mg), "; of these without a GTDB species: ", sum(mg$gtdb_sp == ""), " (all MAGs: ", sum(gt$gtdb_sp == ""), ")")
tab2 <- mg %>% count(genus, class) %>% pivot_wider(names_from = class, values_from = n, values_fill = 0) %>%
  mutate(Total = rowSums(across(-genus))) %>% arrange(desc(Total), genus)
tot <- colSums(tab[, c("Shared", "Only Colombia", "Only US", "Total")]); tot2 <- colSums(tab2[, -1])
print(as.data.frame(tab)); print(tot); print(as.data.frame(tab2)); print(tot2); print(as.data.frame(sp %>% count(status, gtdb)))   # printed for the talk: shared species are all named
write.table(tab, paste0(OUT, "species_sharing_bars.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tab2, paste0(OUT, "mag_novelty_bars.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sp %>% arrange(genus, status, cl), paste0(OUT, "species_sharing_bars_species.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ── shared bar style ──
# counts: data.frame(genus, class, n); lev = class order (first = bar start); pal = named fills; border = segment outline colour per class
# totals: named vector genus -> total (also sets the genus order, top to bottom); xstep = x-axis tick step
bars <- function(counts, lev, pal, title, caption, xlab, totals, xstep, border = NULL, title_on = TRUE, slide = FALSE) {
  k <- if (slide) 1.3 else 1   # slide: text 30 % larger; title / caption left out, legend kept
  d <- counts %>% mutate(class = factor(class, lev), genus = factor(genus, rev(names(totals))))
  txtcol <- setNames(ifelse(colorspace::contrast_ratio(pal, "white") < 3, "grey15", "white"), names(pal))   # light fills get dark numbers
  if (is.null(border)) border <- setNames(rep("white", length(pal)), names(pal))
  ylab_expr <- sapply(levels(d$genus), function(g) as.expression(bquote(italic(.(g)) ~ .(sprintf("(%d)", totals[[g]])))))   # "Genus (n)": genus italic, total upright
  ggplot(d, aes(x = n, y = genus, fill = class, colour = class)) +
    geom_col(width = 0.62, linewidth = 0.6, position = position_stack(reverse = TRUE), key_glyph = "polygon") +   # reverse: first level at the bar start
    geom_text(aes(label = n), colour = txtcol[as.character(d$class)], position = position_stack(vjust = 0.5, reverse = TRUE), size = 4.6 * k, fontface = "bold") +
    scale_fill_manual(values = pal, breaks = lev, name = NULL, labels = if (slide) sub(" \\(.*\\)$", "", lev) else lev) +   # slide: drop the parenthetical detail
    scale_colour_manual(values = border, breaks = lev, name = NULL, labels = if (slide) sub(" \\(.*\\)$", "", lev) else lev) +
    scale_x_continuous(breaks = seq(0, max(totals), xstep), limits = c(0, max(totals) * 1.04), expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(labels = ylab_expr) +
    labs(x = xlab, y = NULL, title = if (title_on && !slide) title else NULL, caption = if (slide) NULL else caption) +
    theme_classic(base_size = 14 * k) +
    theme(axis.text.y = element_text(size = 13 * k, colour = "black"), axis.text.x = element_text(colour = "black"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "top", legend.direction = "horizontal", legend.justification = "left", legend.key.size = unit(12 * k, "pt"), legend.text = element_text(size = 12 * k),
          plot.title = element_text(size = 15, face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 12, colour = "grey25", margin = margin(t = 8)), plot.caption.position = "plot")
}
tot_sp  <- setNames(tab$Total, tab$genus); tot_mag <- setNames(tab2$Total, tab2$genus)

# 1. sharing
lev1 <- c("Shared", "Only Colombia", "Only US")
cap1 <- sprintf("Total: %d of %d species shared (%d %%) · %d only Colombia · %d only US", tot["Shared"], tot["Total"], round(100 * tot["Shared"] / tot["Total"]), tot["Only Colombia"], tot["Only US"])
fig1 <- function(pal_name, title_on = TRUE, slide = FALSE) bars(sp %>% count(genus, class = status), lev1, SHARING_PAL_CANDIDATES[[pal_name]],
                                                 "Few symbiont species are shared between US and Colombian bumblebees", cap1, "Species (dRep clusters, 95 % ANI)", tot_sp, 2, title_on = title_on, slide = slide)
# 2. MAG novelty, all genera (tree convention: black = novel / new lineage, white = known species)
lev2 <- names(NOVELTY_PAL); nv <- tot2[lev2[1]]
cap2 <- sprintf("Total: %d of %d MAGs in the five main genera without a GTDB species (%d %%) · %d MAGs classified in all", nv, tot2["Total"], round(100 * nv / tot2["Total"]), nrow(gt))
fig2 <- function(slide = FALSE) bars(mg %>% count(genus, class), lev2, NOVELTY_PAL, "A third of the MAGs belong to species absent from GTDB", cap2, "MAGs", tot_mag, 10, slide = slide)

if (COMPARE) {
  library(patchwork)
  ps <- lapply(names(SHARING_PAL_CANDIDATES), function(nm) fig1(nm, title_on = FALSE) + labs(subtitle = nm) + theme(plot.subtitle = element_text(face = "bold", colour = "grey40")))
  f <- file.path(SC, "sharing_compare.png"); ggsave(f, patchwork::wrap_plots(ps, ncol = 1), width = 8.5, height = 4.2 * length(ps), dpi = 160, bg = "white"); message("Saved ", f)
} else {
  for (fmt in c("png", "pdf")) {
    ggsave(paste0(OUT, "species_sharing_bars.", fmt), fig1(PAL), width = 8.5, height = 4.6, dpi = 220, bg = "white")
    ggsave(paste0(OUT, "mag_novelty_bars.", fmt), fig2(), width = 8.5, height = 4.6, dpi = 220, bg = "white")
    ggsave(paste0(OUT, "species_sharing_bars_slide.", fmt), fig1(PAL, slide = TRUE), width = 10, height = 5, dpi = 220, bg = "white")
    ggsave(paste0(OUT, "mag_novelty_bars_slide.", fmt), fig2(slide = TRUE), width = 10, height = 5, dpi = 220, bg = "white")
  }
  message("Saved ", OUT, "species_sharing_bars (palette ", PAL, ") and mag_novelty_bars .{png,pdf,tsv} + *_slide.{png,pdf}")
}
