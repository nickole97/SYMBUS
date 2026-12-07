#!/usr/bin/env Rscript
# plot_floria_slide.R — backup slide: strains per bee (Floria), five main symbiont genera. Stacked bars: bees with 1 vs 2+ strains.
# Input: ../13_strain_richness/floria_all_annotated.tsv (written by 03_summarise_floria.R; strains = NA -> not resolved).
suppressMessages({ library(dplyr); library(ggplot2); library(ggtext) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("00_metadata/subgenus_palette.R")
OUT <- "~/Desktop/Ch2/New/committee_figures/floria_backup_slide"
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
G5 <- c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium")
all <- read.delim("../13_strain_richness/floria_all_annotated.tsv", stringsAsFactors = FALSE) %>% filter(genus %in% G5)
d <- all %>% filter(!is.na(strains)) %>%
  mutate(lab = ifelse(grepl("novel", species), sprintf("*%s*, unnamed species", genus),
                      sprintf("*%s %s*", paste0(substr(genus, 1, 1), "."), sub("^\\S+ ", "", species))),
         lab = ifelse(species == "Schmidhempelia bombi", "*Schmidhempelia bombi*", lab),
         mix = factor(ifelse(strains >= 2, names(STRAIN_PAL)[2], names(STRAIN_PAL)[1]), names(STRAIN_PAL)),
         country = factor(country, c("US", "Colombia")))
ord <- d %>% distinct(genus, lab) %>% arrange(match(genus, G5), grepl("unnamed", lab), lab) %>% pull(lab)
d <- d %>% mutate(lab = factor(lab, rev(ord)))
n <- d %>% count(lab, country, mix)
none <- setdiff(G5, d$genus)
foot <- sprintf("Strains resolved in %d of %d cases with enough coverage (≥ 5×)%s.",
                nrow(d), nrow(all), if (length(none)) sprintf("; none for *%s*", paste(none, collapse = ", ")) else "")
message(foot); print(count(d, species, country, mix))
slide <- function(title) ggplot(n, aes(n, lab, fill = mix)) +
  geom_col(width = 0.65, position = position_stack(reverse = TRUE), key_glyph = "polygon") +
  geom_text(aes(label = n, colour = mix), position = position_stack(vjust = 0.5, reverse = TRUE), size = 5, fontface = "bold", family = FONT, show.legend = FALSE) +
  facet_grid(. ~ country) +
  scale_fill_manual(values = STRAIN_PAL, name = NULL, drop = FALSE) +
  scale_colour_manual(values = setNames(c("grey15", "white"), names(STRAIN_PAL))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Bees", y = NULL, title = title, caption = foot) +
  theme_classic(base_size = 18, base_family = FONT) +
  theme(axis.text.y.left = element_markdown(size = 17, colour = "grey10"), axis.text.x = element_text(colour = "grey10"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        strip.background = element_blank(), strip.text = element_text(size = 18, face = "bold"), legend.position = "top", legend.justification = "left", legend.text = element_text(size = 16),
        panel.spacing = unit(30, "pt"), plot.title = element_text(size = 25, face = "bold"), plot.title.position = "plot",
        plot.caption = element_markdown(size = 13, colour = "grey40", hjust = 0), plot.caption.position = "plot", plot.margin = margin(26, 30, 18, 30))
ggsave(paste0(OUT, ".png"), slide("Where strains could be resolved, most bees carried a single one"), width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
ggsave(paste0(OUT, "_notitle.png"), slide(NULL), width = 13.33, height = 6.3, dpi = 200, bg = "white", device = ragg::agg_png)
