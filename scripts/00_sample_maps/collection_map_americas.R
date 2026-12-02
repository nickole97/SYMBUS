#!/usr/bin/env Rscript
# collection_map_americas.R — one map of the Americas with the bee collections.
# Samples are pooled by collecting AREA (metadata column `area`, 12 areas + Laguna_CA); each
# area is a pie whose radius scales with sqrt(n samples) and whose slices are the host subgenera
# (SUBGENUS_PAL). Laguna_CA (16 B. vosnesenskii, 2022) has no coordinates in the metadata and is
# placed at an approximate point (Laguna Canyon, CA) — flagged in the caption.
# Output: New/committee_figures/collection_map_americas.{png,pdf} + collection_sites.tsv
suppressMessages({ library(dplyr); library(sf); library(ggplot2); library(ggforce); library(ggrepel); library(rnaturalearth); library(ggspatial) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/00_sample_maps")
source("../09_phylogeny/00_metadata/subgenus_palette.R")
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  mutate(subgenus = trimws(subgenus), area = trimws(area))
APPROX <- c(Laguna_CA = "33.60,-117.75")                           # lat,lon — approximate, not in metadata
for (a in names(APPROX)) { ll <- as.numeric(strsplit(APPROX[[a]], ",")[[1]]); i <- md$area == a & is.na(md$lat); md$lat[i] <- ll[1]; md$lon[i] <- ll[2] }
stopifnot(!any(is.na(md$lat)))

# ── sites = areas; centroid of the samples' coordinates ──
sites <- md %>% group_by(country, area) %>% summarise(lat = mean(lat), lon = mean(lon), n = n(), n_species = n_distinct(species_id),
                                                       approx = first(area) %in% names(APPROX), .groups = "drop")
slices <- md %>% count(area, subgenus, name = "n") %>% left_join(sites %>% select(area, lat, lon, n_total = n), by = "area")
write.table(sites, "collection_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ── projection: Lambert azimuthal equal-area centred on the sampled region ──
crs <- "+proj=laea +lat_0=20 +lon_0=-95 +datum=WGS84 +units=m"
world <- ne_countries(scale = "medium", returnclass = "sf") %>% st_transform(crs)
to_xy <- function(d) { p <- st_as_sf(d, coords = c("lon", "lat"), crs = 4326) %>% st_transform(crs); cbind(d, st_coordinates(p)) }
sites  <- to_xy(sites); slices <- to_xy(slices)
# pie radius in metres: sqrt scale, 1 sample ≈ 28 km, 20 samples ≈ 125 km
rad <- function(n) 28e3 * sqrt(n)
slices <- slices %>% group_by(area) %>% arrange(subgenus, .by_group = TRUE) %>%
  mutate(frac = n / n_total, end = 2 * pi * cumsum(frac), start = end - 2 * pi * frac, r = rad(n_total)) %>% ungroup()
sites <- sites %>% mutate(r = rad(n))
# labels: one per US state / Colombian department (sum of its areas), placed at the mean of its pies
state_name <- c(AZ = "Arizona", CA = "California", NV = "Nevada", TX = "Texas", UT = "Utah")
labs_df <- sites %>% mutate(region = ifelse(country == "US", state_name[sub(".*_", "", area)], area)) %>%
  group_by(country, region) %>% summarise(X = mean(X), Y = mean(Y), n = sum(n), .groups = "drop") %>%
  mutate(lab = sprintf("%s (%d)", region, n))

# ── map ──
bb <- st_bbox(st_transform(st_as_sf(data.frame(lon = c(-128, -60), lat = c(-8, 47)), coords = c("lon", "lat"), crs = 4326), crs))
p <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.25) +
  geom_arc_bar(data = slices, aes(x0 = X, y0 = Y, r0 = 0, r = r, start = start, end = end, fill = subgenus), colour = "grey20", linewidth = 0.25) +
  geom_text_repel(data = labs_df, aes(x = X, y = Y, label = lab), size = 3.2, fontface = "bold", min.segment.length = 0, segment.colour = "grey50",
                  box.padding = 0.5, point.padding = 0.8, max.overlaps = 30, seed = 3, force = 2) +
  scale_fill_manual(values = SUBGENUS_PAL, name = "Host subgenus", breaks = c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")) +   # legend in the same order as the host tree
  coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]), expand = FALSE) +
  labs(title = "Where the bees come from",
       subtitle = sprintf("%d bumblebees, %d collecting areas, 2 countries. Pie area = number of samples (sqrt scale), slices = host subgenus.\nLabels = samples per US state / Colombian department.", nrow(md), nrow(sites)),
       caption = "Laguna CA (16 B. vosnesenskii, 2022) has no coordinates in the metadata and is placed approximately.\nLambert azimuthal equal-area projection.",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.background = element_rect(fill = "#EAF2F8", colour = NA), panel.grid = element_line(colour = "white", linewidth = 0.3),
        legend.position = c(0.16, 0.42), legend.background = element_rect(fill = "white", colour = "grey80"), plot.title.position = "plot")
# size key: three reference pies drawn in the legend area
key <- data.frame(n = c(2, 10, 20)) %>% mutate(r = rad(n), X = bb["xmin"] + 0.10 * (bb["xmax"] - bb["xmin"]),
                                              Y = bb["ymin"] + c(0.235, 0.17, 0.08) * (bb["ymax"] - bb["ymin"]))
key <- key %>% mutate(X = unname(X), Y = unname(Y))
box <- c(xmin = unname(key$X[1]) - 320e3, xmax = unname(key$X[1]) + 1150e3, ymin = unname(key$Y[3] - key$r[3]) - 150e3, ymax = unname(key$Y[1] + key$r[1]) + 420e3)
p <- p + annotate("rect", xmin = box["xmin"], xmax = box["xmax"], ymin = box["ymin"], ymax = box["ymax"], fill = "white", colour = "grey80") +
  geom_circle(data = key, aes(x0 = X, y0 = Y, r = r), fill = "white", colour = "grey30", linewidth = 0.3) +
  geom_text(data = key, aes(x = X + r + 60e3, y = Y, label = paste(n, "samples")), hjust = 0, size = 2.8) +
  annotate("text", x = box["xmin"] + 60e3, y = box["ymax"] - 170e3, label = "Samples per area", hjust = 0, size = 4.2) +
  annotation_north_arrow(location = "tl", which_north = "true", height = unit(1.4, "cm"), width = unit(1.4, "cm"),
                         pad_x = unit(0.4, "cm"), pad_y = unit(0.4, "cm"), style = north_arrow_fancy_orienteering(text_size = 9))
out <- "/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/collection_map_americas"
ggsave(paste0(out, ".png"), p, width = 9, height = 9.5, dpi = 220, bg = "white")
ggsave(paste0(out, ".pdf"), p, width = 9, height = 9.5, bg = "white")
message("Saved ", out, ".png  (", nrow(sites), " areas)")
