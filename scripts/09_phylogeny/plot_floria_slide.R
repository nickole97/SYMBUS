#!/usr/bin/env Rscript
# plot_floria_slide.R — backup slide: strains per bee (Floria), five main symbiont genera. One square = one bee x one species.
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
d <- d %>% mutate(lab = factor(lab, rev(ord))) %>% arrange(lab, country, desc(strains)) %>% group_by(lab, country) %>% mutate(i = row_number()) %>% ungroup()
none <- setdiff(G5, d$genus)
foot <- sprintf("One square = one bee × one bacterial species. Strains resolved in %d of %d cases with enough coverage (≥ 5×)%s.",
                nrow(d), nrow(all), if (length(none)) sprintf("; none for *%s*", paste(none, collapse = ", ")) else "")
message(foot); print(count(d, species, country, mix))
slide <- function(title) ggplot(d, aes(i, lab, fill = mix)) +
  geom_tile(width = 0.84, height = 0.68) +
  facet_grid(. ~ country, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = STRAIN_PAL, name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(add = 0.2)) +
  labs(x = NULL, y = NULL, title = title, caption = foot) +
  theme_minimal(base_size = 18, base_family = FONT) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.text.y.left = element_markdown(size = 17, colour = "grey10"),
        strip.text = element_text(size = 18, face = "bold", hjust = 0), legend.position = "top", legend.justification = "left", legend.text = element_text(size = 16),
        panel.spacing = unit(28, "pt"), plot.title = element_text(size = 25, face = "bold"), plot.title.position = "plot",
        plot.caption = element_markdown(size = 13, colour = "grey40", hjust = 0), plot.caption.position = "plot", plot.margin = margin(26, 30, 18, 30))
ggsave(paste0(OUT, ".png"), slide("Where strains could be resolved, most bees carried a single one"), width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
ggsave(paste0(OUT, "_notitle.png"), slide(NULL), width = 13.33, height = 6.3, dpi = 200, bg = "white", device = ragg::agg_png)
