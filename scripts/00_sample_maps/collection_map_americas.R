#!/usr/bin/env Rscript
# collection_map_americas.R — one map of the Americas with the bee collections.
# Samples are pooled by collecting AREA (metadata column `area`, 12 areas + Laguna_CA); each
# area is a pie whose radius scales with sqrt(n samples) and whose slices are the host subgenera
# (SUBGENUS_PAL). Laguna_CA (16 B. vosnesenskii, 2022) has no coordinates in the metadata and is
# placed at the Niguel Botanical Preserve coordinates given by Nickole (to be added to the metadata).
# Output: New/committee_figures/collection_map_americas.{png,pdf} + collection_sites.tsv
# `Rscript collection_map_americas.R slide` -> collection_map_americas_slide.{png,pdf}: tighter extent, no title, larger text
suppressMessages({ library(dplyr); library(sf); library(ggplot2); library(ggforce); library(ggrepel); library(rnaturalearth); library(ggspatial) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/00_sample_maps")
SLIDE <- "slide" %in% commandArgs(trailingOnly = TRUE)
TXT <- if (SLIDE) 1.35 else 1                                                 # text scale factor
source("../09_phylogeny/00_metadata/subgenus_palette.R")
md <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>%
  mutate(subgenus = trimws(subgenus), area = trimws(area))
APPROX <- c(Laguna_CA = "33.529818,-117.708409")                   # lat,lon — Niguel Botanical Preserve (Nickole, 2026-12-02); not yet in the metadata
for (a in names(APPROX)) { ll <- as.numeric(strsplit(APPROX[[a]], ",")[[1]]); i <- md$area == a & is.na(md$lat); md$lat[i] <- ll[1]; md$lon[i] <- ll[2] }
stopifnot(!any(is.na(md$lat)))

# ── sites = areas (centroid of the samples' coordinates); areas closer than MERGE_KM are pooled
#    into one pie so that pies do not overlap (currently only Truckee_CA + Reno_NV, 41 km apart) ──
MERGE_KM <- 60
areas <- md %>% group_by(country, area) %>% summarise(lat = mean(lat), lon = mean(lon), n = n(), n_species = n_distinct(species_id),
                                                       approx = first(area) %in% names(APPROX), .groups = "drop")
dkm <- units::drop_units(st_distance(st_as_sf(areas, coords = c("lon", "lat"), crs = 4326))) / 1e3
areas$pie <- cutree(hclust(as.dist(dkm), method = "single"), h = MERGE_KM)
areas <- areas %>% group_by(pie) %>% mutate(pie = paste(sort(area), collapse = " + ")) %>% ungroup()
sites <- areas %>% group_by(pie) %>% summarise(country = first(country), lat = weighted.mean(lat, n), lon = weighted.mean(lon, n), n = sum(n),
                                                 areas = n(), .groups = "drop")
slices <- md %>% left_join(areas %>% select(area, pie), by = "area") %>% count(pie, subgenus, name = "n") %>%
  left_join(sites %>% select(pie, lat, lon, n_total = n), by = "pie")
write.table(areas %>% select(-pie, pie), "collection_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ── projection: Lambert azimuthal equal-area centred on the sampled region ──
crs <- "+proj=laea +lat_0=20 +lon_0=-95 +datum=WGS84 +units=m"
world <- ne_countries(scale = "medium", returnclass = "sf") %>% st_transform(crs)
to_xy <- function(d) { p <- st_as_sf(d, coords = c("lon", "lat"), crs = 4326) %>% st_transform(crs); cbind(d, st_coordinates(p)) }
sites  <- to_xy(sites); slices <- to_xy(slices)
# pie radius in metres: sqrt scale, 1 sample ≈ 28 km, 20 samples ≈ 125 km
rad <- function(n) 28e3 * sqrt(n)
slices <- slices %>% group_by(pie) %>% arrange(subgenus, .by_group = TRUE) %>%
  mutate(frac = n / n_total, end = 2 * pi * cumsum(frac), start = end - 2 * pi * frac, r = rad(n_total)) %>% ungroup()
sites <- sites %>% mutate(r = rad(n))
# labels: one per US state / Colombian department (sum of its areas), placed at the mean of its pies
state_name <- c(AZ = "Arizona", CA = "California", NV = "Nevada", TX = "Texas", UT = "Utah")
areas <- areas %>% mutate(region = ifelse(country == "US", state_name[sub(".*_", "", area)], area)) %>%
  group_by(pie) %>% mutate(region = paste(unique(region), collapse = " + ")) %>% ungroup() %>%   # a pooled pie spanning two states is labelled with both
  left_join(sites %>% select(pie, X, Y, r), by = "pie")
labs_df <- areas %>% group_by(country, region) %>% summarise(X = mean(X), n = sum(n), .groups = "drop") %>%
  mutate(lab = sprintf("%s (%d)", region, n))
# label placement: above the northernmost pie of the region, or below the southernmost (no repel, so it is reproducible)
below <- c("Cundinamarca", "Arizona", "California")
ext <- areas %>% group_by(region) %>% summarise(top = max(Y + r), bottom = min(Y - r), .groups = "drop")
labs_df <- labs_df %>% left_join(ext, by = "region") %>%
  mutate(Yl = ifelse(region %in% below, bottom - 110e3, top + 110e3), vj = ifelse(region %in% below, 1, 0),
         hj = ifelse(region == "Cundinamarca", if (SLIDE) 0.7 else 0.85, 0.5))                      # keep Cundinamarca inside the right edge

# ── map ──
ext_ll <- if (SLIDE) data.frame(lon = c(-126, -61), lat = c(-3, 43)) else data.frame(lon = c(-128, -60), lat = c(-8, 47))
bb <- st_bbox(st_transform(st_as_sf(ext_ll, coords = c("lon", "lat"), crs = 4326), crs))
p <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.25) +
  geom_arc_bar(data = slices, aes(x0 = X, y0 = Y, r0 = 0, r = r, start = start, end = end, fill = subgenus), colour = "grey20", linewidth = 0.25) +
  geom_text(data = labs_df, aes(x = X, y = Yl, label = lab, vjust = vj, hjust = hj), size = 3.2 * TXT, fontface = "bold") +
  scale_fill_manual(values = SUBGENUS_PAL, name = "Host subgenus", breaks = c("Psithyrus", "Thoracobombus", "Pyrobombus", "Cullumanobombus", "Bombias")) +   # legend in the same order as the host tree
  coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]), expand = FALSE) +
  labs(title = if (SLIDE) NULL else "Where the bees come from",
       subtitle = if (SLIDE) NULL else sprintf("%d bumblebees, %d collecting areas (%d pies: areas < %d km apart pooled), 2 countries.\nPie area = number of samples (sqrt scale), slices = host subgenus. Labels = samples per US state / Colombian department.", nrow(md), nrow(areas), nrow(sites), MERGE_KM),
       caption = if (SLIDE) NULL else "Lambert azimuthal equal-area projection.",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11 * TXT) +
  theme(panel.background = element_rect(fill = "#EAF2F8", colour = NA), panel.grid = element_line(colour = "white", linewidth = 0.3),
        legend.position = if (SLIDE) c(0.19, 0.50) else c(0.16, 0.42), legend.background = element_rect(fill = "white", colour = "grey80"), plot.title.position = "plot")
# size key: three reference pies drawn in the legend area
key <- data.frame(n = c(2, 10, 20)) %>% mutate(r = rad(n), X = bb["xmin"] + 0.10 * (bb["xmax"] - bb["xmin"]),
                                              Y = bb["ymin"] + (if (SLIDE) c(0.215, 0.16, 0.085) else c(0.205, 0.155, 0.085)) * (bb["ymax"] - bb["ymin"]))
key <- key %>% mutate(X = unname(X), Y = unname(Y))
box <- c(xmin = unname(key$X[1]) - 300e3, xmax = unname(key$X[1]) + 1100e3 * TXT, ymin = unname(key$Y[3] - key$r[3]) - 90e3, ymax = unname(key$Y[1] + key$r[1]) + 330e3 * TXT)
p <- p + annotate("rect", xmin = box["xmin"], xmax = box["xmax"], ymin = box["ymin"], ymax = box["ymax"], fill = "white", colour = "grey80") +
  geom_circle(data = key, aes(x0 = X, y0 = Y, r = r), fill = "grey92", colour = "grey30", linewidth = 0.3) +
  geom_text(data = key, aes(x = X + r + 60e3, y = Y, label = paste(n, "samples")), hjust = 0, size = 2.8 * TXT) +
  annotate("text", x = box["xmin"] + 60e3, y = box["ymax"] - 150e3 * TXT, label = "Samples per area", hjust = 0, size = 4.2 * TXT) +
  annotation_north_arrow(location = "tl", which_north = "true", height = unit(1.4, "cm"), width = unit(1.4, "cm"),
                         pad_x = unit(0.4, "cm"), pad_y = unit(0.4, "cm"), style = north_arrow_fancy_orienteering(fill = c("grey85", "grey45"), line_col = "grey35", text_col = "grey35", text_size = 9 * TXT))
out <- paste0("/Users/nickolevillabona/Desktop/Ch2/New/committee_figures/collection_map_americas", if (SLIDE) "_slide" else "")
W <- if (SLIDE) 9 else 9; H <- if (SLIDE) 8 else 9.5
ggsave(paste0(out, ".png"), p, width = W, height = H, dpi = 220, bg = "white")
ggsave(paste0(out, ".pdf"), p, width = W, height = H, bg = "white")
message("Saved ", out, ".png  (", nrow(areas), " areas, ", nrow(sites), " pies)")
