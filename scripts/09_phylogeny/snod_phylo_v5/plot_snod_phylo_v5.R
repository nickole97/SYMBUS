library(tidyverse)
library(ggtree)
library(ape)
library(ggplot2)

# ── Paths ─────────────────────────────────────────────────────────────────────
tree_file <- "07_iqtree/snod_phylo_v5.treefile"
md_host   <- read.table("~/Desktop/Ch2/American_bumblebe_md_2025.tsv",
                        sep = "\t", header = TRUE) %>%
  mutate(across(c(SampleID, SpeciesID, Country), trimws))
bee_pal_raw <- read.csv("~/Desktop/Ch2/paleta_abejorros.csv")
bee_pal     <- setNames(bee_pal_raw$color_hex, bee_pal_raw$especie)
ref_meta    <- read.delim("00_metadata/genome_metadata.tsv", stringsAsFactors = FALSE)
# One row per tip of every tree (built 2026-11-25 from GTDB-Tk, CheckM, sample
# metadata and the FastANI 95 % clusters); used here for the cluster labels.
# The annotation table predates v5: take each MAG's ANI cluster from its v3
# row or, for the 6 MAGs added in v5, from its "none" row (same mag_id).
annot       <- read.delim("../00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
  filter(tree %in% c("snod_v3", "none")) %>%
  distinct(mag_id, ani_cluster) %>%
  rename(tip_label_in_tree = mag_id)
N_CORE_OGS  <- 533   # partitions in 07_iqtree/snod_phylo_v5.iqtree (--min_taxa 56 of 62)

# ── Species abbreviations ─────────────────────────────────────────────────────
sp_abbr <- c(
  atratus = "atra", bifarius = "bifa", bifarius_nearcticus = "bifa.near",
  fervidus = "ferv", flavifrons_dimidiatus = "flav.dimi",
  flavifrons_flavifrons = "flav.flav", funebris = "fune",
  griseocollis = "gris", hortulanus = "hort", huntii = "hunt",
  insularis = "insu", mixtus = "mixt", morrisoni = "morr",
  nevadensis = "neva", pensylvanicus = "pens", robustus = "robu",
  rubicundus = "rubi", rufocinctus = "rufo", sonorus = "sono",
  sylvicola = "sylv", vandykei = "vand", vosnesenskii = "vosn",
  Unknown = "unk"
)
country_abbr   <- c(Colombia = "COL", US = "US", Unknown = "unk")
country_shapes <- c(Colombia = 21, US = 24, Unknown = 23, Reference = 22, Outgroup = 25)

# ── Extended colour palette ───────────────────────────────────────────────────
extra_pal <- c(
  "Apis"         = "#E8A823",
  "StinglessBee" = "#E84646",
  "pascuorum"    = "#7FBFFF",
  "Outgroup"     = "#FFFFFF"   # white: nevadensis already uses grey
)
full_pal <- c(bee_pal, extra_pal)

# ── Ref + outgroup tip metadata ───────────────────────────────────────────────
ref_tips <- ref_meta %>%
  filter(type %in% c("REF", "OUTGROUP")) %>%
  transmute(
    # OrthoFinder uses filename as tip label:
    #   REFs use accession (GCA/GCF*.faa), OUTGROUPs use genome_id (*_muelleri.faa)
    label     = ifelse(type == "OUTGROUP", genome_id, accession),
    SpeciesID = case_when(
      type == "OUTGROUP"              ~ "Outgroup",
      host_group == "Apis"           ~ "Apis",
      host_group == "Stingless_bee"  ~ "StinglessBee",
      genome_id  == "S_gandavensis_type" ~ "pascuorum",
      genome_id  == "S_communis_type"    ~ "griseocollis",
      TRUE ~ "Unknown"
    ),
    Country   = ifelse(type == "OUTGROUP", "Outgroup", "Reference"),
    tip_label = paste0(snod_species, "\n[", host_bee, "]"),
    is_ref    = TRUE
  )

# ── Load + root tree ──────────────────────────────────────────────────────────
tree    <- read.tree(tree_file)

# Two Gilliamella genomes (ESL0721/ESL0727) leaked into the v3 input through
# .faa files copied from v2 and were plotted as "unk_unk_01/02". They are
# flagged type == EXCLUDE in the metadata and dropped here; v5 removes them
# from the input itself.
exclude_tips <- intersect(ref_meta$accession[ref_meta$type == "EXCLUDE"], tree$tip.label)
if (length(exclude_tips)) tree <- drop.tip(tree, exclude_tips)   # none expected in v5

# Root at LCA of outgroup taxa (Simonsiella + Rivihabitans). With the two
# Gilliamella gone the outgroups are each other's closest tips, so the MRCA is
# the true outgroup node.
outgroup_tips <- ref_meta %>%
  filter(type == "OUTGROUP") %>%
  pull(genome_id)
outgroup_node <- getMRCA(tree, outgroup_tips)
tree_rooted   <- root(tree, node = outgroup_node, resolve.root = TRUE)

tree_sc <- tree_rooted
tree_sc$edge.length <- tree_sc$edge.length ^ 0.35

# UFboot ≥ 70 on internal nodes
tree_sc$node.label <- sapply(tree_sc$node.label, function(x) {
  if (is.na(x) || x == "") return("")
  uf <- suppressWarnings(as.numeric(sub(".*/", "", x)))
  if (!is.na(uf) && uf >= 70) as.character(round(uf)) else ""
})

# ── Tip metadata for MAGs ─────────────────────────────────────────────────────
mag_tips <- tibble(label = tree_rooted$tip.label) %>%
  filter(!label %in% ref_tips$label) %>%
  mutate(sample_id = sub("__.*", "", label)) %>%
  left_join(md_host %>% select(SampleID, SpeciesID, Country),
            by = c("sample_id" = "SampleID")) %>%
  mutate(
    SpeciesID = ifelse(is.na(SpeciesID) | SpeciesID == "", "Unknown", SpeciesID),
    Country   = ifelse(is.na(Country)   | Country   == "", "Unknown", Country),
    sp_short  = sp_abbr[SpeciesID],
    ct_short  = country_abbr[Country],
    is_ref    = FALSE
  ) %>%
  # Stable numbering: order by MAG id, not by tree order, so rubi_COL_01 is the
  # same genome in every figure.
  arrange(label) %>%
  group_by(sp_short, ct_short) %>%
  mutate(n = row_number(),
         tip_code = paste0(sp_short, "_", ct_short, "_", sprintf("%02d", n))) %>%
  ungroup() %>%
  # Codes already fixed in the annotation table win (keeps NV048 = atra_COL_07 after
  # its re-identification on 2026-11-30 instead of renumbering the other atratus MAGs).
  left_join(read.delim("../00_metadata/mag_tree_annotation.tsv", stringsAsFactors = FALSE) %>%
              filter(tree == "snod_v5", label_in_plot != "") %>% distinct(mag_id, fixed_code = label_in_plot),
            by = c("label" = "mag_id")) %>%
  mutate(tip_code = coalesce(fixed_code, tip_code)) %>% select(-fixed_code) %>%
  left_join(annot %>% select(tip_label_in_tree, ani_cluster),
            by = c("label" = "tip_label_in_tree")) %>%
  mutate(ani_cluster = coalesce(ani_cluster, "NA"),
         tip_label   = paste0(tip_code, "  [", ani_cluster, "]")) %>%
  select(label, SpeciesID, Country, tip_label, tip_code, ani_cluster, is_ref)

all_tips <- bind_rows(mag_tips,
                      ref_tips %>% select(label, SpeciesID, Country, tip_label, is_ref) %>%
                        mutate(tip_code = label, ani_cluster = "reference"))

# Tip → metadata table for the record (what every tip in the figure is)
write.table(all_tips %>% select(label, tip_code, ani_cluster, SpeciesID, Country),
            "07_iqtree/snod_phylo_v5_tip_table.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

n_mags <- sum(!all_tips$is_ref); n_refs <- sum(ref_tips$Country == "Reference"); n_out <- sum(ref_tips$Country == "Outgroup")
subtitle_txt <- sprintf("%d core genes · %d taxa (%d MAGs + %d refs + %d outgroups) · IQ-TREE2 UFboot · branches ^0.35",
                        N_CORE_OGS, length(tree_sc$tip.label), n_mags, n_refs, n_out)

# ── Plot: rectangular ─────────────────────────────────────────────────────────
p_rect <- ggtree(tree_sc, linewidth = 0.35) %<+% all_tips +

  geom_tippoint(aes(fill = SpeciesID, shape = Country),
                size = 3, stroke = 0.4, color = "grey20") +

  geom_tiplab(aes(label = tip_label), size = 2.6, offset = 0.008,
              hjust = 0, repel = TRUE, max.overlaps = Inf) +

  geom_nodelab(size = 2, hjust = 1.2, color = "grey40") +

  geom_treescale(x = 0, y = -1, fontsize = 3, linesize = 0.5,
                 label = "aa subs/site ^0.35") +

  scale_fill_manual(values = full_pal, name = "Host species / group",
                    na.value = "grey70") +
  scale_shape_manual(values = country_shapes,
                     name   = "Country / type",
                     labels = c(Colombia  = "Colombia (MAG)",
                                US        = "USA (MAG)",
                                Unknown   = "Unknown (MAG)",
                                Reference = "Reference genome",
                                Outgroup  = "Outgroup")) +

  guides(fill  = guide_legend(override.aes = list(shape = 21), ncol = 1),
         shape = guide_legend(override.aes = list(fill  = "grey50"))) +

  labs(title    = expression(italic("Snodgrassella") ~ "phylogeny v5 (rooted)"),
       subtitle = subtitle_txt) +

  theme_tree2(legend.position = "right") + xlab("branch length ^0.35 (display transform; original units = aa substitutions per site)") +
  xlim(0, max(node.depth.edgelength(tree_sc)) * 1.65)

# ── Plot: circular ────────────────────────────────────────────────────────────
p_circ <- ggtree(tree_sc, layout = "circular", linewidth = 0.35) %<+% all_tips +

  geom_tippoint(aes(fill = SpeciesID, shape = Country),
                size = 3, stroke = 0.4, color = "grey20") +

  geom_tiplab(aes(label = tip_label), size = 2.2, offset = 0.018, align = FALSE) +

  scale_fill_manual(values = full_pal, name = "Host species / group",
                    na.value = "grey70") +
  scale_shape_manual(values = country_shapes,
                     name   = "Country / type",
                     labels = c(Colombia  = "Colombia (MAG)",
                                US        = "USA (MAG)",
                                Unknown   = "Unknown (MAG)",
                                Reference = "Reference genome",
                                Outgroup  = "Outgroup")) +

  guides(fill  = guide_legend(override.aes = list(shape = 21), ncol = 1),
         shape = guide_legend(override.aes = list(fill  = "grey50"))) +

  labs(title    = expression(italic("Snodgrassella") ~ "phylogeny v5 (circular, rooted)"),
       subtitle = subtitle_txt) +

  theme_tree2(legend.position = "right")

# ── Save ──────────────────────────────────────────────────────────────────────
ggsave("07_iqtree/snod_phylo_v5_rect.pdf",  p_rect, width = 13, height = 15, device = "pdf")
ggsave("07_iqtree/snod_phylo_v5_circ.pdf",  p_circ, width = 13, height = 13, device = "pdf")
ggsave("07_iqtree/snod_phylo_v5_rect.png",  p_rect, width = 13, height = 15, dpi = 200)
ggsave("07_iqtree/snod_phylo_v5_circ.png",  p_circ, width = 13, height = 13, dpi = 200)

message("Saved: snod_phylo_v5_rect.pdf/png  &  snod_phylo_v5_circ.pdf/png")
