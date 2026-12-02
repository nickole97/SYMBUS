# host_legend_layers.R — shared by plot_snod_phylo_v5.R / plot_gilli_phylo_v3.R.
# Draws the tip points in one fill layer PER HOST GROUP (Bombus subgenus, Williams 2008;
# "Other hosts" = Apis, stingless bees, Bombus reference isolates, outgroups) so that the
# colour legend is split into blocks headed by subgenus. Needs ggnewscale.
# Usage (after all_tips exists, before ggtree):
#   source("../00_metadata/host_legend_layers.R"); all_tips <- add_host_group(all_tips)
#   ... ggtree(tree) %<+% all_tips + host_fill_layers(all_tips, full_pal) + ...
suppressMessages(library(ggnewscale))

.md_sub <- read.csv("../../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE)
subgenus_of <- c(setNames(trimws(.md_sub$subgenus), trimws(.md_sub$species_id)),
                 pascuorum = "Thoracobombus", impatiens = "Pyrobombus", terrestris = "Bombus s. str.")
subgenus_of <- subgenus_of[!duplicated(names(subgenus_of))]
host_group_order <- c("Pyrobombus", "Cullumanobombus", "Thoracobombus", "Bombias", "Psithyrus", "Other hosts")
other_labels <- c(Apis = "Apis spp.", StinglessBee = "Stingless bee (Meliponini)",
                  BombusRef = "Bombus reference isolate (species in tip label)", Outgroup = "Outgroup", Unknown = "Unknown host")

add_host_group <- function(tips) {
  tips$HostGroup <- ifelse(tips$SpeciesID %in% names(subgenus_of), subgenus_of[tips$SpeciesID], "Other hosts")
  tips
}

host_fill_layers <- function(tips, pal, size = 3) {
  groups <- host_group_order[host_group_order %in% tips$HostGroup]
  layers <- list()
  for (k in seq_along(groups)) {
    g  <- groups[k]
    sp <- sort(unique(tips$SpeciesID[tips$HostGroup == g]))
    labs <- if (g == "Other hosts") ifelse(sp %in% names(other_labels), other_labels[sp], sp) else paste0("B. ", sp)
    if (k > 1) layers <- c(layers, list(new_scale_fill()))
    layers <- c(layers, list(
      geom_point2(aes(subset = isTip & HostGroup == !!g, fill = SpeciesID, shape = Country),
                  size = size, stroke = 0.4, colour = "grey20"),
      scale_fill_manual(values = pal[sp], breaks = sp, labels = labs, name = g, na.value = "grey70",
                        guide = guide_legend(order = k, override.aes = list(shape = 22, size = 3.2),
                                             title.theme = element_text(face = "bold", size = 9),
                                             label.theme = element_text(face = ifelse(g == "Other hosts", "plain", "italic"), size = 8)))))
  }
  layers
}
