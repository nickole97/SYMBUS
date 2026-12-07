#!/usr/bin/env Rscript
# plot_bridge_ch3_slide.R — transition slide into Chapter 3: big question + map with the bees that answer it.
# Bees = those in the popANI comparisons shown next (S. communis, S. alvi_D); sites from the sample metadata.
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny"); source("popani_lib.R"); source("00_metadata/subgenus_palette.R")
suppressMessages({ library(dplyr); library(ggplot2); library(ggtext) })
FD <- path.expand("~/Desktop/Ch2/New/fonts"); FONT <- "DroidSlide"
systemfonts::register_font(FONT, plain = file.path(FD, "DroidSans-Regular.ttf"), bold = file.path(FD, "DroidSans-Bold.ttf"),
                           italic = file.path(FD, "NotoSans-Italic.ttf"), bolditalic = file.path(FD, "DroidSans-Bold.ttf"))
meta <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>% mutate(s = as.character(sample_id))
bees <- bind_rows(lapply(c(communis = "snod_communis", alvi = "snod"), function(k) {
  g <- prep_popani(k)$grid; tibble(s = unique(as.character(c(g$a_s, g$b_s)))) }), .id = "sp") %>% left_join(meta, by = "s")
stopifnot(!any(is.na(bees$country)))
print(count(bees, sp, country)); message("unique bees: ", n_distinct(bees$s), "; sites without coordinates: ", sum(is.na(bees$lat)))
# map panel: lon/lat window drawn into a rectangle of the 13.33 x 7.5 canvas
LON <- c(-126, -64); LAT <- c(-8, 50); BX <- c(7.55, 12.95); BY <- c(0.4, 7.1)
px <- function(l) BX[1] + (l - LON[1]) / diff(LON) * diff(BX); py <- function(l) BY[1] + (l - LAT[1]) / diff(LAT) * diff(BY)
w <- map_data("world") %>% filter(long > -179, long < -20, lat > -60, lat < 84)
clip <- function(v, r) pmin(pmax(v, r[1]), r[2])
w <- w %>% mutate(x = clip(px(long), BX), y = clip(py(lat), BY))
pins <- bees %>% filter(!is.na(lat)) %>% distinct(country, lat, lon) %>% mutate(x = px(lon), y = py(lat))
rows <- bees %>% count(sp, country, name = "n") %>% mutate(o = match(paste(sp, country), c("communis US", "alvi US", "alvi Colombia"))) %>% arrange(o) %>%
  left_join(bees %>% group_by(sp, country) %>% summarise(tx = px(mean(lon, na.rm = TRUE)), ty = py(mean(lat, na.rm = TRUE)), .groups = "drop"), by = c("sp", "country")) %>%
  mutate(y = c(4.0, 3.05, 2.1), lab = sprintf("*S. %s*  ·  <span style='color:%s'>**%d bees**</span>", c(communis = "communis", alvi = "alvi_D")[sp], BRIDGE_PAL["accent"], n))
p <- ggplot() +
  annotate("rect", xmin = BX[1], xmax = BX[2], ymin = BY[1], ymax = BY[2], fill = BRIDGE_PAL["sea"]) +
  geom_polygon(data = w, aes(x, y, group = group), fill = BRIDGE_PAL["land"], colour = NA) +
  geom_segment(data = rows, aes(x = 4.1, y = y, xend = tx - 0.12, yend = ty), colour = "grey40", linewidth = 0.5, arrow = arrow(length = unit(7, "pt"), type = "closed")) +
  geom_point(data = pins, aes(x, y), shape = 21, size = 4.2, fill = BRIDGE_PAL["pin"], colour = "white", stroke = 0.8) +
  geom_richtext(data = rows, aes(x = 0.55, y = y, label = lab), hjust = 0, size = 6.8, family = FONT, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  annotate("text", x = 0.55, y = 6.15, hjust = 0, label = "Do bumblebees from different\nhosts and countries share the\nsame strain populations?", family = FONT, fontface = "bold", size = 10.4, lineheight = 1, colour = "grey8") +
  annotate("text", x = 0.55, y = 0.85, hjust = 0, label = sprintf("Bees compared: %d", n_distinct(bees$s)), family = FONT, fontface = "bold", size = 8.5, colour = BRIDGE_PAL["accent"]) +
  coord_cartesian(xlim = c(0, 13.33), ylim = c(0, 7.5), expand = FALSE) + theme_void()
ggsave("~/Desktop/Ch2/New/committee_figures/bridge_ch3_slide.png", p, width = 13.33, height = 7.5, dpi = 200, bg = "white", device = ragg::agg_png)
