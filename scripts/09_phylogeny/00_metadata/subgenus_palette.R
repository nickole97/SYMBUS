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

# ── species tones within a subgenus hue (2026-12-04, popANI slide) ────────────────────────
# Host species shown as tones of their subgenus colour: US species = darker-to-base ladder of SUBGENUS_PAL
# (lightness steps in HCL; darkening in "combined" space, lightening in HLS to keep chroma); Colombian species =
# SUBGENUS_CO_TONE (always the lightest tone of the hue, per the country rule). Returns a named vector species -> hex.
# df: data.frame with columns species, subgenus, country (one row per species).
species_tone_pal <- function(df) {
  df <- unique(df[, c("species", "subgenus", "country")]); out <- character(0)
  for (sg in unique(df$subgenus)) {
    base <- SUBGENUS_PAL[[sg]]
    us <- sort(df$species[df$subgenus == sg & df$country != "Colombia"]); co <- sort(df$species[df$subgenus == sg & df$country == "Colombia"])
    k <- length(us)
    amt <- if (k <= 1) 0 else if (k == 2) c(-0.32, 0) else seq(-0.38, 0.12, length.out = k)
    for (i in seq_along(us)) out[us[i]] <- if (amt[i] < 0) colorspace::darken(base, -amt[i], space = "combined") else if (amt[i] == 0) base else colorspace::lighten(base, amt[i], space = "HLS")
    cot <- if (sg %in% names(SUBGENUS_CO_TONE)) SUBGENUS_CO_TONE[[sg]] else colorspace::lighten(base, 0.35, space = "HLS")
    for (i in seq_along(co)) out[co[i]] <- if (i == 1) cot else colorspace::lighten(cot, 0.12 * (i - 1), space = "HLS")
  }
  out
}

# ── species sharing between countries (committee slide, 2026-12-06): Shared / Only Colombia / Only US ──
# Hue = "shared" only (light blue; replaced petrol teal #0F766E at Nickole's request, 2026-12-06; min dE 28 vs the greys); the two
# country-specific classes follow the country-grey convention (US grey65 = full, Colombia grey88 = light, as in the Euler
# figure). Earlier candidates: teal, violet, all-grey.
SHARING_PAL <- c(Shared = "#7CC4F0", "Only Colombia" = "#E0E0E0", "Only US" = "#A6A6A6")
# MAG novelty bars (committee slide, 2026-12-06): dark = novel (no GTDB species at >= 95 % ANI, new lineage, black as in the
# trees), light grey = known species (solid fill; white-with-outline looked hand-drawn, Nickole 2026-12-06).
NOVELTY_PAL <- c("No GTDB species (< 95 % ANI to any reference)" = "#252525", "Known GTDB species" = "#D4D4D4")
# Bees-to-species flow (bridge slide): blue scale around the sharing light blue, pale (raw) -> deeper (species)
PIPELINE_BLUES <- c("#E3F2FC", "#C3E3F9", "#A0D4F5", "#7CC4F0", "#4FAAE3")
# Big-number summary slide: deeper blue of the same family for text (the light blue is too faint for type on white)
STAT_BLUE <- "#1F6FA8"
# Big numbers on the summary slide: strong purple -> light blue, one step per number (Nickole 2026-12-06)
STAT_SCALE <- c("#5B1E8C", "#4B45B5", "#2A7BD0", "#55B3EA")
# Methods workflow diagram (phylogenetics slide): box underside colours, kept from her original diagram
WORKFLOW_PAL <- c(data = "#00B3A4", build = "#C96BE3", host = "#EF6C60", test = "#7ED957")
# popANI slide (2026-12-07): four blues whose colour distance follows the host mitogenome tree (closest pair = pensylvanicus +
# sonorus, dE 25; atratus next, ~55 from that pair; fervidus farthest, ~63). All pairs dE >= 22 under deutan/protan/tritan.
THORACO_SP_PAL <- c(sonorus = "#B8E6F7", pensylvanicus = "#5CC0F0", atratus = "#1F6FD1", fervidus = "#0A1F5C")

# ── host SPECIES palette (2026-12-07): subgenus hue family, closer species on the host mitogenome tree = closer tone ──
# Keeps the values already on the heatmaps (4 Thoracobombus blues, huntii, vosnesenskii) and the subgenus colours for the
# single-species subgenera. Cullumanobombus runs yellow -> orange -> red outwards; Pyrobombus has a pink and a purple clade.
BEE_SP_PAL <- c(
  robustus = "#FCE883", hortulanus = "#F7C530", funebris = "#E69F00", morrisoni = "#F7814A", griseocollis = "#C75102",
  rubicundus = "#D7301F", rufocinctus = "#7F0F0F",
  huntii = "#944876", vosnesenskii = "#CC79A7", bifarius = "#E7298A", bifarius_nearcticus = "#F7B6D5", sylvicola = "#DDA6E8",
  flavifrons_dimidiatus = "#4A1486", flavifrons_flavifrons = "#6F45B0", centralis = "#9575CD", vandykei = "#C3B1E6",
  THORACO_SP_PAL, insularis = unname(SUBGENUS_PAL["Psithyrus"]), nevadensis = unname(SUBGENUS_PAL["Bombias"]))

# Strains per bee (Floria backup slide, 2026-12-07): grey = one strain, blue accent = mixed
STRAIN_PAL <- c("1 strain" = "#D4D4D4", "2 or more strains" = "#1F6FD1")

# Chapter-bridge slide (question + map, in the style of her Guadalajara talk), 2026-12-07
BRIDGE_PAL <- c(sea = "#A9C8EC", land = "#FFFFFF", pin = "#3F5566", accent = "#1F6FD1")

# Chapter markers on the Ch2 -> Ch3 takeaway slide (her colours), 2026-12-07
CHAPTER_PAL <- c(ch2 = "#0097A7", ch3 = "#E8A200")

# Bacteria icons on the strains-per-bee slide: first strain blue (as in her drawing), second strain mustard, 2026-12-07
STRAIN_ICON_PAL <- c(first = "#1F4A8A", second = "#E8A200", ring = "#C9C9C9")

# Timeline slide: colours of her original schedule figure, 2026-12-07
TIMELINE_PAL <- c(progress = "#76B82A", future = "#FBC124", done = "#5BBAD5", defense = "#C467A5",
                  year = "#66B2D1", q_light = "#8AC6DD", q_mid = "#66B2D1", q_dark = "#3B8DC4")
