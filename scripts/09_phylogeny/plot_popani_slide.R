#!/usr/bin/env Rscript
# plot_popani_slide.R — slide version of the strain-level story: two popANI heatmaps side by side,
# same cell size and colour scale, no sample codes (colour strips for host species and country instead).
#   left : S. communis  — one country (US), two host subgenera   -> does the host split strain populations?
#   right: S. alvi_D    — one host subgenus (Thoracobombus), two countries -> does the isthmus?
# Usage: Rscript plot_popani_slide.R   -> 00_metadata/collapsed/popANI_slide.{png,pdf}
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("popani_lib.R")
suppressMessages({ library(patchwork); library(cowplot) })
source("00_metadata/subgenus_palette.R"); source("00_metadata/label_helpers.R")
CTRY <- c(US = "grey35", Colombia = "grey82")
POP_COLS <- c("#FDE725", "#5DC863", "#21908C", "#3B528B", "#440154")
pop_scale <- function() scale_fill_gradientn(colours = POP_COLS, limits = c(0.975, 1), oob = scales::squish, na.value = "grey90", name = "popANI",
                                             breaks = c(0.975, 0.98, 0.985, 0.99, 0.995, 1), labels = c("<= 0.975", "0.980", "0.985", "0.990", "0.995", "1"))

panel <- function(k, title, question, med_lines) {
  d <- prep_popani(k); td <- d$td; ord <- d$ord; n <- length(ord)
  td <- td %>% mutate(i = match(label, ord), sp_col = SP_PAL[species], ct_col = CTRY[country])
  g <- d$grid %>% mutate(x = match(a_lab, ord), y = n + 1 - match(b_lab, ord))
  ggplot() +
    geom_tile(data = g, aes(x = x, y = y, fill = popANI), colour = "white", linewidth = 0.4) + pop_scale() +
    # strips: host species (inner) and country (outer), along the left and the bottom
    geom_tile(data = td, aes(x = -0.2, y = n + 1 - i), fill = td$sp_col, width = 0.7, height = 1) +
    geom_tile(data = td, aes(x = -1.0, y = n + 1 - i), fill = td$ct_col, width = 0.7, height = 1) +
    geom_tile(data = td, aes(x = i, y = -0.2), fill = td$sp_col, width = 1, height = 0.7) +
    geom_tile(data = td, aes(x = i, y = -1.0), fill = td$ct_col, width = 1, height = 0.7) +
    annotate("text", x = -0.2, y = n + 1.1, label = "host", size = 3, colour = "grey30", angle = 90, hjust = 0, vjust = 0.5) +
    annotate("text", x = -1.0, y = n + 1.1, label = "country", size = 3, colour = "grey30", angle = 90, hjust = 0, vjust = 0.5) +
    coord_fixed(clip = "off") +
    labs(title = title, subtitle = question, caption = med_lines) +
    theme_void(base_size = 13) +
    theme(plot.title = element_markdown(size = 17, face = "bold"), plot.subtitle = element_text(size = 12.5, colour = "grey25", margin = margin(b = 10)),
          plot.caption = element_text(size = 12.5, hjust = 0, colour = "grey15", lineheight = 1.25, margin = margin(t = 12)), plot.caption.position = "plot",
          plot.title.position = "plot", legend.position = "right", plot.margin = margin(8, 14, 8, 8))
}
medl <- function(k, within, between, unit) {   # medians over all QC'd pairs (each unordered pair once)
  g <- prep_popani(k)$grid %>% filter(a_s != b_s, !is.na(popANI), a_lab < b_lab)
  w <- g %>% filter(pair %in% within); b <- g %>% filter(pair %in% between)
  sprintf("within %s:   popANI %.3f  (%d pairs)\nbetween %s:  popANI %.3f  (%d pairs)", unit[1], median(w$popANI), nrow(w), unit[2], median(b$popANI), nrow(b)) }

# species colours: tones of the subgenus hue (US darker-to-base, Colombia = the light country tone), from the central palette file
SP_DF <- bind_rows(prep_popani("snod_communis")$td, prep_popani("snod")$td) %>% distinct(species, subgenus, country)
SP_PAL <- species_tone_pal(SP_DF)

pA <- panel("snod_communis", ital_sp("S. communis") %>% paste0(": one country, two host subgenera"),
            "Do strain populations split by host? (US; Pyrobombus vs Thoracobombus)",
            medl("snod_communis", c("Pyro-Pyro", "Thor-Thor"), "Pyro-Thor", c("a subgenus", "subgenera")))
pB <- panel("snod", ital_sp("S. alvi_D") %>% paste0(": one host subgenus, two countries"),
            "Do strain populations split by geography? (Thoracobombus; Colombia vs US)",
            medl("snod", c("CO-CO", "US-US"), "CO-US", c("a country", "countries")))

# legends: host species (tones of the subgenus colour, grouped by subgenus), country (greys); popANI bar is collected from the panels
sp_all <- SP_DF %>% arrange(factor(subgenus, names(SUBGENUS_PAL)), country != "Colombia", species) %>% pull(species)
l_sp <- get_legend(ggplot(data.frame(s = factor(sp_all, sp_all)), aes(x = 1, y = s, fill = s)) + geom_tile() +
                   scale_fill_manual(values = SP_PAL[sp_all], name = "Host (hue = subgenus)", labels = function(x) parse(text = sprintf('italic("B. %s")', x))) +
                   theme(legend.title = element_text(size = 12), legend.text = element_text(size = 11), legend.key.size = unit(12, "pt")))
l_ct <- get_legend(ggplot(data.frame(s = factor(names(CTRY), names(CTRY))), aes(x = 1, y = s, fill = s)) + geom_tile() +
                   scale_fill_manual(values = CTRY, name = "Country") +
                   theme(legend.title = element_text(size = 12), legend.text = element_text(size = 11), legend.key.size = unit(12, "pt")))
legs <- plot_grid(l_sp, l_ct, ncol = 1, align = "v", rel_heights = c(1.6, 1))
pp <- (pA | pB) + plot_layout(guides = "collect") & theme(legend.position = "right")
fig <- ggdraw() + draw_plot(pp, 0, 0, 0.86, 1) + draw_plot(legs, 0.86, 0.55, 0.14, 0.4)
ggsave("00_metadata/collapsed/popANI_slide.png", fig, width = 16, height = 7.6, dpi = 200, bg = "white")
ggsave("00_metadata/collapsed/popANI_slide.pdf", fig, width = 16, height = 7.6, bg = "white")
message("Saved 00_metadata/collapsed/popANI_slide.png")
