#!/usr/bin/env Rscript
# plot_species_sharing_bars.R — committee slide: species (dRep 95 % ANI clusters) shared between US and Colombian
# bumblebees, per bacterial genus. Horizontal stacked bars: shared / only Colombia / only US.
# Numbers are computed here from dRep + GTDB + sample metadata (never typed in); a TSV with the table is written next to the figure.
# Species = dRep secondary cluster. MAGs that dRep did not cluster (completeness < 75 %) are not species and are reported separately.
# Optional "gtdb" flag adds the GTDB-name message (hatched bars + caption line). Rejected for the slide 2026-12-06: it is a
# different message, told on the tree slide (black = new lineage). The counts are still printed (ng). Hatch = s__ empty (s__ empty for every MAG of the cluster; no cluster is mixed).
# Usage: Rscript plot_species_sharing_bars.R [teal|violet|grey] [gtdb] [compare]
#   palette name  -> which candidate palette (default teal);  gtdb -> hatch "not in GTDB" species;  compare -> 3-panel image in the scratchpad
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
args <- commandArgs(trailingOnly = TRUE)
PAL  <- intersect(args, names(SHARING_PAL_CANDIDATES)); PAL <- if (length(PAL)) PAL[1] else "teal"
GTDB <- "gtdb" %in% args; COMPARE <- "compare" %in% args
OUT <- "~/Desktop/Ch2/New/committee_figures/species_sharing_bars"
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
  mutate(status = case_when(CO & US ~ "Shared", CO ~ "Only Colombia", TRUE ~ "Only US"), in_gtdb = named == n_mags)
stopifnot(all(sp$named == 0 | sp$in_gtdb))   # no cluster mixes named and unnamed MAGs
tab <- sp %>% count(genus, status) %>% pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  mutate(Total = Shared + `Only Colombia` + `Only US`) %>% arrange(desc(Total), match(genus, G5))
tot <- colSums(tab[, c("Shared", "Only Colombia", "Only US", "Total")])
ng  <- sp %>% group_by(status) %>% summarise(n = n(), not_gtdb = sum(!in_gtdb), .groups = "drop")
print(as.data.frame(tab)); print(tot); print(as.data.frame(ng))
write.table(tab, paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sp %>% arrange(genus, status, cl), paste0(OUT, "_species.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ── figure ──
lev <- c("Shared", "Only Colombia", "Only US")
# 45° hatch lines clipped to a rectangle (data units); k = x units per y unit so lines look 45° on the page
hatch <- function(x0, x1, y0, y1, k = 0.68, step = 0.13) {
  cs <- seq(x0 - k * y1 - step, x1 - k * y0 + step, by = step)                   # line: x = c + k*y
  out <- lapply(cs, function(c) { ya <- max(y0, (x0 - c) / k); yb <- min(y1, (x1 - c) / k); if (yb <= ya) return(NULL); data.frame(x = c + k * ya, xend = c + k * yb, y = ya, yend = yb) })
  bind_rows(out)
}
make_plot <- function(pal_name, gtdb = FALSE, title = TRUE) {
  pal <- SHARING_PAL_CANDIDATES[[pal_name]]
  d <- sp %>% count(genus, status, in_gtdb) %>% mutate(status = factor(status, lev), genus = factor(genus, rev(tab$genus))) %>%
    arrange(genus, status, desc(in_gtdb)) %>% group_by(genus) %>% mutate(x1 = cumsum(n), x0 = x1 - n) %>% ungroup() %>%   # named part first within a segment
    mutate(yc = as.integer(genus), y0 = yc - 0.31, y1 = yc + 0.31)
  seg <- d %>% group_by(genus, status, yc, y0, y1) %>% summarise(n = sum(n), x0 = min(x0), x1 = max(x1), .groups = "drop")
  hat <- if (gtdb) d %>% filter(!in_gtdb) %>% rowwise() %>% reframe(hatch(x0, x1, y0, y1)) else NULL
  dark_txt <- colorspace::contrast_ratio(pal, "white") < 3                       # light fills get dark numbers
  nn <- ng %>% filter(status != "Shared")
  sub <- sprintf("Total: %d of %d species shared (%d %%) · %d only Colombia · %d only US", tot["Shared"], tot["Total"], round(100 * tot["Shared"] / tot["Total"]), tot["Only Colombia"], tot["Only US"])
  if (gtdb) sub <- paste0(sub, sprintf("\nAll %d shared species have a GTDB species name; %d of the %d country-specific species do not.", ng$n[ng$status == "Shared"], sum(nn$not_gtdb), sum(nn$n)))
  p <- ggplot() +
    geom_rect(data = seg, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = status), colour = "white", linewidth = 0.6)
  if (gtdb) p <- p + geom_segment(data = hat, aes(x = x, xend = xend, y = y, yend = yend), colour = "white", linewidth = 0.45, alpha = 0.75, lineend = "butt")
  p <- p + geom_text(data = seg, aes(x = (x0 + x1) / 2, y = yc, label = n, colour = status), size = 4.6, fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = pal, breaks = lev, name = NULL) +
    scale_colour_manual(values = ifelse(dark_txt, "grey15", "white") %>% setNames(names(pal)), guide = "none") +
    scale_x_continuous(breaks = seq(0, 8, 2), limits = c(0, max(tab$Total) + 0.3), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(breaks = seq_along(levels(d$genus)), labels = levels(d$genus), expand = expansion(add = 0.45)) +
    labs(x = "Species (dRep clusters, 95 % ANI)", y = NULL, title = if (title) "Few symbiont species are shared between US and Colombian bumblebees" else NULL, caption = sub) +
    theme_classic(base_size = 14) +
    theme(axis.text.y = element_text(face = "italic", size = 13, colour = "black"), axis.text.x = element_text(colour = "black"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "top", legend.direction = "horizontal", legend.justification = "left", legend.key.size = unit(12, "pt"), legend.text = element_text(size = 12),
          plot.title = element_text(size = 15, face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 12, colour = "grey25", margin = margin(t = 8), lineheight = 1.1), plot.caption.position = "plot")
  if (gtdb) {   # key for the hatch, drawn in the empty bottom-right corner (shortest bar is at the bottom)
    kx <- 3.9; ky <- 1; key <- hatch(kx, kx + 0.55, ky - 0.2, ky + 0.2)
    txt <- "No species name in GTDB"
    p <- p + annotate("rect", xmin = kx, xmax = kx + 0.55, ymin = ky - 0.2, ymax = ky + 0.2, fill = "grey45", colour = NA) +
      geom_segment(data = key, aes(x = x, xend = xend, y = y, yend = yend), colour = "white", linewidth = 0.45, alpha = 0.75) +
      annotate("text", x = kx + 0.7, y = ky, label = txt, hjust = 0, vjust = 0.5, size = 3.5, colour = "grey25", lineheight = 0.95)
  }
  p
}

if (COMPARE) {
  library(patchwork)
  ps <- lapply(names(SHARING_PAL_CANDIDATES), function(nm) make_plot(nm, gtdb = GTDB, title = FALSE) + labs(subtitle = nm) + theme(plot.subtitle = element_text(face = "bold", colour = "grey40")))
  pc <- wrap_plots(ps, ncol = 1)
  f <- file.path(SC, paste0("sharing_compare", if (GTDB) "_gtdb", ".png")); ggsave(f, pc, width = 8.5, height = 4.2 * length(ps), dpi = 160, bg = "white"); message("Saved ", f)
} else {
  p <- make_plot(PAL, gtdb = GTDB)
  ggsave(paste0(OUT, ".png"), p, width = 8.5, height = 4.6, dpi = 220, bg = "white")
  ggsave(paste0(OUT, ".pdf"), p, width = 8.5, height = 4.6, bg = "white")
  message("Saved ", OUT, ".{png,pdf,tsv}  (palette ", PAL, if (GTDB) ", GTDB hatch", ")")
}
