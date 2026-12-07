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

panel <- function(k, title, med_lines) {
  d <- prep_popani(k); td <- d$td; ord <- d$ord; n <- length(ord)
  td <- td %>% mutate(i = match(label, ord), sp_col = SP_PAL[species], ct_col = CTRY[country])
  g <- d$grid %>% mutate(x = match(a_lab, ord), y = n + 1 - match(b_lab, ord))
  ggplot() +
    geom_tile(data = g, aes(x = x, y = y, fill = popANI), colour = "white", linewidth = 0.4) + pop_scale() +
    # host-species strip (tone of the subgenus hue) along the left and the bottom
    geom_tile(data = td, aes(x = -0.2, y = n + 1 - i), fill = td$sp_col, width = 0.7, height = 1) +
    geom_tile(data = td, aes(x = i, y = -0.2), fill = td$sp_col, width = 1, height = 0.7) +
    coord_fixed(clip = "off") +
    labs(title = title, caption = med_lines) +
    theme_void(base_size = 13) +
    theme(plot.title = element_markdown(size = 18, face = "bold", margin = margin(b = 10)),
          plot.caption = element_text(size = 12.5, hjust = 0, colour = "grey15", lineheight = 1.25, margin = margin(t = 12)), plot.caption.position = "plot",
          plot.title.position = "plot", legend.position = "right", plot.margin = margin(8, 14, 8, 8))
}
medl <- function(k, within, between, unit) {   # medians over all QC'd pairs (each unordered pair once)
  g <- prep_popani(k)$grid %>% filter(a_s != b_s, !is.na(popANI), a_lab < b_lab)
  w <- g %>% filter(pair %in% within); b <- g %>% filter(pair %in% between)
  sprintf("within %s:   popANI %.3f  (%d pairs)\nbetween %s:  popANI %.3f  (%d pairs)", unit[1], median(w$popANI), nrow(w), unit[2], median(b$popANI), nrow(b)) }

# species colours: Thoracobombus from THORACO_SP_PAL, the rest tones of the subgenus hue (US darker-to-base, Colombia = the light country tone), from the central palette file
SP_DF <- bind_rows(prep_popani("snod_communis")$td, prep_popani("snod")$td) %>% distinct(species, subgenus, country)
SP_PAL <- species_tone_pal(SP_DF); SP_PAL[names(THORACO_SP_PAL)] <- THORACO_SP_PAL

pA <- panel("snod_communis", ital_sp("S. communis"), medl("snod_communis", c("Pyro-Pyro", "Thor-Thor"), "Pyro-Thor", c("a subgenus", "subgenera")))
pB <- panel("snod", ital_sp("S. alvi_D"), medl("snod", c("CO-CO", "US-US"), "CO-US", c("a country", "countries")))

# host legend, hand-built: subgenus headers in the subgenus colour, species as tiles in their tone, Colombian species starred
# species order and cladogram follow the host mitogenome tree (host_tree_bombus_species.nwk, all nodes UFboot 100):
# (huntii, vosnesenskii) , (((pensylvanicus, sonorus), atratus), fervidus)
HOST_ORDER <- c("huntii", "vosnesenskii", "atratus", "pensylvanicus", "sonorus", "fervidus")
stopifnot(setequal(HOST_ORDER, SP_DF$species))
ht <- ape::keep.tip(ape::read.tree("host_mito_tree/01_rooted/host_tree_bombus_species.nwk"), HOST_ORDER)
mono <- function(x) ape::is.monophyletic(ht, x)
stopifnot(mono(c("huntii", "vosnesenskii")), mono(c("pensylvanicus", "sonorus")), mono(c("pensylvanicus", "sonorus", "atratus")))
rows <- list(); y <- 0
for (sg in names(SUBGENUS_PAL)[names(SUBGENUS_PAL) %in% SP_DF$subgenus]) {
  y <- y - 1; rows[[length(rows) + 1]] <- data.frame(y = y, kind = "hdr", txt = sg, col = SUBGENUS_PAL[[sg]], stringsAsFactors = FALSE)
  sp <- SP_DF %>% filter(subgenus == sg) %>% arrange(match(species, HOST_ORDER))
  for (j in seq_len(nrow(sp))) { y <- y - 1
    rows[[length(rows) + 1]] <- data.frame(y = y, kind = "sp", txt = sprintf('italic("B. %s")%s', sp$species[j], ifelse(sp$country[j] == "Colombia", '*"*"', "")), col = SP_PAL[[sp$species[j]]], stringsAsFactors = FALSE) }
  y <- y - 0.25
}
rows <- bind_rows(rows); hdr <- rows %>% filter(kind == "hdr"); spr <- rows %>% filter(kind == "sp")
# cladogram (topology only) left of the colour keys: join(a, b, x) draws the bracket of two children and returns the new node
yy <- setNames(spr$y, HOST_ORDER[HOST_ORDER %in% SP_DF$species]); segs <- list()
tipn <- function(s) c(x = -0.08, y = unname(yy[s]))
join <- function(a, b, x) { segs[[length(segs) + 1]] <<- data.frame(x = c(a["x"], b["x"], x), xend = c(x, x, x), y = c(a["y"], b["y"], a["y"]), yend = c(a["y"], b["y"], b["y"]))
  c(x = x, y = unname((a["y"] + b["y"]) / 2)) }
pyr <- join(tipn("huntii"), tipn("vosnesenskii"), -0.55)
ps  <- join(tipn("pensylvanicus"), tipn("sonorus"), -0.5)
psa <- join(tipn("atratus"), ps, -0.9)
tho <- join(psa, tipn("fervidus"), -1.3)
invisible(join(pyr, tho, -1.75))
segs <- bind_rows(segs)
legs <- ggplot() +
  annotate("text", x = 0, y = 0.2, label = "Host species", hjust = 0, size = 4.4, fontface = "bold") +
  geom_segment(data = segs, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.5, colour = "grey20", lineend = "square") +
  geom_text(data = hdr, aes(x = 0, y = y, label = txt), colour = hdr$col, hjust = 0, size = 4.1, fontface = "bold") +
  geom_tile(data = spr, aes(x = 0.36, y = y), fill = spr$col, width = 0.72, height = 0.72) +   # square keys (coord_fixed)
  geom_text(data = spr, aes(x = 0.95, y = y, label = txt), parse = TRUE, hjust = 0, size = 3.9) +
  annotate("text", x = 0, y = min(rows$y) - 1.1, label = "* Colombian; all others US", hjust = 0, size = 3.4, colour = "grey30") +
  xlim(-1.8, 6.2) + coord_fixed(clip = "off") + theme_void()
# right column: popANI bar (horizontal, labels above, as the prevalence bar of the overview figure) on top, host species below
l_pop <- get_legend(pA + scale_fill_gradientn(colours = POP_COLS, limits = c(0.975, 1), oob = scales::squish, na.value = "grey90", name = "popANI",
                                               breaks = c(0.975, 0.985, 0.995, 1), labels = c("<= 0.975", "0.985", "0.995", "1")) +
                      guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", barwidth = unit(2.4, "in"), barheight = unit(0.18, "in"),
                                                    label.position = "top", ticks.colour = "grey30")) +
                      theme(legend.position = "right", legend.title = element_text(size = 13, face = "bold"), legend.text = element_text(size = 10.5)))
pp <- (pA | pB) & theme(legend.position = "none")
fig <- ggdraw() + draw_plot(pp, 0, 0, 0.85, 1) + draw_grob(l_pop, x = 0.84, y = 0.80, width = 0.15, height = 0.16) + draw_plot(legs, 0.835, 0.28, 0.163, 0.46)
ggsave("00_metadata/collapsed/popANI_slide.png", fig, width = 16, height = 7.6, dpi = 200, bg = "white")
ggsave("00_metadata/collapsed/popANI_slide.pdf", fig, width = 16, height = 7.6, bg = "white")
message("Saved 00_metadata/collapsed/popANI_slide.png")
