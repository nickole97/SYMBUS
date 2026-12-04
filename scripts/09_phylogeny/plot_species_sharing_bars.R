#!/usr/bin/env Rscript
# plot_species_sharing_bars.R — one-glance summary of species sharing across the isthmus for the 5 symbiont genera
# (replaces the summary table and the 5-genus Euler row in the talk). One bar per genus: species found only in the US,
# in both countries, only in Colombia (dRep 95 % ANI species units); greys as in the Euler / network figures
# (US grey65, Colombia grey88), shared species dark and named. Input: New/committee_figures/species_sharing_summary.tsv
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
GEN_COL <- c(Snodgrassella = "#ff725c", Gilliamella = "#4269d0", Schmidhempelia = "#3ca951", Apibacter = "#a463f2", Bifidobacterium = "#efb118")
s <- read.delim("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_sharing_summary.tsv", stringsAsFactors = FALSE)
ORD <- s$genus
d <- s %>% select(genus, only_US, shared, only_CO) %>% pivot_longer(-genus, names_to = "cat", values_to = "n") %>%
  mutate(cat = factor(cat, c("only_US", "shared", "only_CO")), genus = factor(genus, rev(ORD)))
lab_y <- setNames(sprintf("<span style='color:%s;font-size:15pt'><b><i>%s</i></b></span><br><span style='color:grey35;font-size:11.5pt'>%d MAGs · %d species</span>",
                          GEN_COL[s$genus], s$genus, s$MAGs, s$species), s$genus)
sh <- s %>% mutate(txt = ifelse(nzchar(shared_names) & !is.na(shared_names), gsub("([A-Z]\\. [a-z_A-Z]+)", "*\\1*", shared_names), "none"), genus = factor(genus, rev(ORD)))
p <- ggplot(d, aes(y = genus, x = n, fill = cat)) +
  geom_col(width = 0.62, colour = "white", linewidth = 1.2, position = position_stack(reverse = TRUE))   # US | both | Colombia, north to south +
  geom_text(data = d %>% filter(n > 0), aes(label = n, colour = cat), position = position_stack(vjust = 0.5, reverse = TRUE), size = 5.2, fontface = "bold", show.legend = FALSE) +
  geom_richtext(data = sh, aes(y = genus, x = 8.6, label = txt), inherit.aes = FALSE, hjust = 0, size = 4.3, fill = NA, label.colour = NA, colour = "grey15") +
  geom_richtext(data = data.frame(genus = factor(ORD, rev(ORD)), lab = unname(lab_y[ORD])), aes(y = genus, x = -0.3, label = lab), inherit.aes = FALSE,
                hjust = 1, size = 4.6, lineheight = 1.25, fill = NA, label.colour = NA) +   # genus labels drawn in-panel (element_markdown on axes is broken here)
  annotate("text", x = 8.6, y = length(ORD) + 0.62, label = "shared species", hjust = 0, size = 4.2, colour = "grey30", fontface = "italic") +
  scale_fill_manual(values = c(only_US = "grey65", shared = "grey25", only_CO = "grey88"),
                    labels = c(only_US = "only in the US", shared = "in both countries", only_CO = "only in Colombia"), name = NULL) +
  scale_colour_manual(values = c(only_US = "white", shared = "white", only_CO = "grey20")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0)), limits = c(-4.2, 12.5), breaks = NULL) + coord_cartesian(clip = "off") +
  labs(title = "Few symbiont species cross the isthmus; Colombia adds lineages of its own", x = NULL, y = NULL,
       caption = "Species = dRep clusters at 95 % ANI. Counts are species per genus by country of the bees they were recovered from.") +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(),
        legend.position = "top", legend.justification = "left", legend.text = element_text(size = 12.5),
        plot.title = element_text(size = 17, face = "bold"), plot.title.position = "plot",
        plot.caption = element_text(size = 9.5, colour = "grey45", hjust = 0), plot.caption.position = "plot")
OUT <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/species_sharing_bars"
ggsave(paste0(OUT, ".png"), p, width = 12, height = 5.6, dpi = 200, bg = "white"); ggsave(paste0(OUT, ".pdf"), p, width = 12, height = 5.6, bg = "white")
message("Saved ", OUT, ".png")
