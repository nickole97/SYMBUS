# subgenus_palette.R — ONE place for the host-subgenus colours used in every tree / matrix.
# Derived from the per-species palette ~/Desktop/Ch2/paleta_abejorros.csv, where colour
# distance tracks phylogenetic distance: Pyrobombus = purples/pinks, Cullumanobombus
# (incl. Separatobombus) = reds/oranges/yellows, Thoracobombus (incl. Fervidobombus) =
# teal/blue-greens, Psithyrus (insularis) = green, Bombias (nevadensis) = grey.
# Subgenus hexes chosen by Nickole (Dec 2026, aesthetic pastel set).
# Outgroups and reference-genome hosts get neutral/dark colours that do not collide.
# Usage: source("<path>/00_metadata/subgenus_palette.R")  ->  SUBGENUS_PAL, bee_species_pal()
SUBGENUS_PAL <- c(
  Pyrobombus        = "#ae9fdc",   # between flavifrons #4D218C and bifarius_nearcticus #DA65AA
  Cullumanobombus   = "#D1758E",   # funebris; sits between rubicundus red and robustus yellow
  Thoracobombus     = "#84c1ed",   # between pensylvanicus #00A59E, atratus #007FB1, sonorus #006674
  Psithyrus         = "#9bd36f",   # insularis green
  Bombias           = "#B3B3B3",   # nevadensis grey
  "Bombus s. str."  = "#2F4F8F",   # reference genomes only (terrestris, occidentalis)
  Apis              = "#7A5230",   # outgroup / reference hosts
  Meliponini        = "#3C3C3C",   # outgroup / reference hosts
  Euglossa          = "black",     # root
  outgroup          = "black", collapsed = "grey40", other = "grey55")
bee_species_pal <- function(path = "~/Desktop/Ch2/paleta_abejorros.csv") {
  x <- read.csv(path, stringsAsFactors = FALSE); setNames(x$color_hex, x$especie)
}

# ── bacterial genus signature colours (Nickole): Snodgrassella = salmon red, Gilliamella = blue ──
GENUS_PAL <- c(Snodgrassella = "#F0917A", Gilliamella = "#5B8DB8")
# Floria result cells per genus: 2 strains = dark shade, 1 strain = the genus colour
floria_cell_pal <- function(genus) {
  dark <- c(Snodgrassella = "#B2182B", Gilliamella = "#1F4E79")[genus]
  c("2 strains" = unname(dark), "1 strain" = unname(GENUS_PAL[genus]),
    "detected, not phased" = "#CFCFCF", "not tested (cov < 5x)" = "white")
}
