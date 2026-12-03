# subgenus_palette.R — ONE place for the host-subgenus colours used in every tree / matrix.
# Derived from the per-species palette ~/Desktop/Ch2/paleta_abejorros.csv, where colour
# distance tracks phylogenetic distance: Pyrobombus = purples/pinks, Cullumanobombus
# (incl. Separatobombus) = reds/oranges/yellows, Thoracobombus (incl. Fervidobombus) =
# teal/blue-greens, Psithyrus (insularis) = green, Bombias (nevadensis) = grey.
# Outgroups and reference-genome hosts get neutral/dark colours that do not collide.
# Usage: source("<path>/00_metadata/subgenus_palette.R")  ->  SUBGENUS_PAL, bee_species_pal()
SUBGENUS_PAL <- c(               # Okabe-Ito re-assigned to the colour families of the species palette (Nickole, 2026-12-02)
  Pyrobombus        = "#CC79A7",   # reddish purple  (species: purples/pinks)
  Cullumanobombus   = "#E69F00",   # amber           (species: reds/oranges/yellows)
  Thoracobombus     = "#0072B2",   # blue            (species: teal/blue-greens)
  Psithyrus         = "#5DB95A",   # insularis green (from option A)
  Bombias           = "#9C6644",   # brown (nevadensis; Nickole 2026-12-02)
  "Bombus s. str."  = "#56B4E9",   # reference genomes only (terrestris, occidentalis)
  Apis              = "black",     # outgroups / reference hosts: all black, not a story element
  Meliponini        = "black",
  Euglossa          = "black",
  outgroup          = "black", collapsed = "black", other = "grey55")
# "Colombia" variant of each subgenus colour (same hue, lighter AND saturated — not washed out). Nickole chose the
# Thoracobombus and Cullumanobombus values 2026-12-03; the others are derived the same way (HCL: +20 L, chroma kept).
SUBGENUS_CO_TONE <- c(Thoracobombus = "#33B4FF", Cullumanobombus = "#FFD98F",
                      Pyrobombus = "#F0A3D8", Psithyrus = "#8FE08C", Bombias = "#D09A78")
bee_species_pal <- function(path = "~/Desktop/Ch2/paleta_abejorros.csv") {
  x <- read.csv(path, stringsAsFactors = FALSE); setNames(x$color_hex, x$especie)
}

# ── bacterial genus signature colours (Nickole): Snodgrassella = salmon red, Gilliamella = blue ──
GENUS_PAL <- c(Snodgrassella = "#E15759", Gilliamella = "#4E79A7")   # Tableau-like soft (Nickole 2026-12-03); same hues in plot_host_overview_panels.R
# Floria result cells per genus: 2 strains = dark shade, 1 strain = the genus colour
floria_cell_pal <- function(genus) {
  dark <- c(Snodgrassella = "#A52A2E", Gilliamella = "#2F4F77")[genus]
  c("2 strains" = unname(dark), "1 strain" = unname(GENUS_PAL[genus]),
    "detected, not phased" = "#CFCFCF", "not tested (cov < 5x)" = "white")
}
