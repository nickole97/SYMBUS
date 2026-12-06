#!/usr/bin/env Rscript
# plot_species_sharing_bars.R — committee slide: species (dRep 95 % ANI clusters) shared between US and Colombian
# bumblebees, per bacterial genus. Horizontal stacked bars: shared / only Colombia / only US.
# Numbers are computed here from dRep + GTDB + sample metadata (never typed in); a TSV with the table is written next to the figure.
# Species = dRep secondary cluster. MAGs that dRep did not cluster (completeness < 75 %) are not species and are reported separately.
suppressMessages({ library(dplyr); library(tidyr); library(ggplot2) })
setwd("/Users/nickolevillabona/Desktop/Ch2/SYMBUS/scripts/09_phylogeny")
OUT <- "~/Desktop/Ch2/New/committee_figures/species_sharing_bars"

md  <- read.csv("../11_cazyme_analysis/bombus_sample_metadata_2026.csv", stringsAsFactors = FALSE) %>% transmute(sample_id = as.character(sample_id), country)
cdb <- read.csv("00_metadata/drep95_Cdb.csv", stringsAsFactors = FALSE) %>% transmute(mag_id = sub("[.]fa$", "", genome), cl = secondary_cluster)
gt  <- read.delim("00_metadata/gtdbtk_bac120_summary_all_mags.tsv", stringsAsFactors = FALSE) %>%
  transmute(mag_id = user_genome, sample_id = sub("__.*", "", user_genome), genus = sub(";.*", "", sub(".*;g__", "", classification)))
G5 <- c("Snodgrassella", "Gilliamella", "Schmidhempelia", "Apibacter", "Bifidobacterium")
x <- gt %>% filter(genus %in% G5) %>% left_join(cdb, by = "mag_id") %>% left_join(md, by = "sample_id")
stopifnot(!any(is.na(x$country)), all(x$country %in% c("Colombia", "US")))
uncl <- x %>% filter(is.na(cl)); message("MAGs in the five genera: ", nrow(x), "; not clustered by dRep (excluded): ", nrow(uncl), " -> ", paste(uncl$mag_id, collapse = ", "))

sp <- x %>% filter(!is.na(cl)) %>% group_by(genus, cl) %>% summarise(CO = any(country == "Colombia"), US = any(country == "US"), .groups = "drop") %>%
  mutate(status = case_when(CO & US ~ "Shared", CO ~ "Only Colombia", TRUE ~ "Only US"))
tab <- sp %>% count(genus, status) %>% pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  mutate(Total = Shared + `Only Colombia` + `Only US`) %>% arrange(desc(Total), match(genus, G5))
tot <- colSums(tab[, c("Shared", "Only Colombia", "Only US", "Total")])
print(as.data.frame(tab)); print(tot)
write.table(tab, paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ── figure ──
lev <- c("Shared", "Only Colombia", "Only US")
pal <- c(Shared = "#252525", `Only Colombia` = "#8C8C8C", `Only US` = "#D4D4D4")   # greys: no clash with genus (red/blue) or subgenus colours used elsewhere in the deck
d <- sp %>% count(genus, status) %>% mutate(status = factor(status, rev(lev)), genus = factor(genus, rev(tab$genus)))
sub <- sprintf("Total: %d of %d species shared (%d %%) · %d only Colombia · %d only US", tot["Shared"], tot["Total"], round(100 * tot["Shared"] / tot["Total"]), tot["Only Colombia"], tot["Only US"])
p <- ggplot(d, aes(x = n, y = genus, fill = status)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.6) +
  geom_text(aes(label = n, colour = status), position = position_stack(vjust = 0.5), size = 4.6, fontface = "bold", show.legend = FALSE) +
  scale_fill_manual(values = pal, breaks = lev, name = NULL) +
  scale_colour_manual(values = c(Shared = "white", `Only Colombia` = "white", `Only US` = "grey20"), guide = "none") +
  scale_x_continuous(breaks = seq(0, 8, 2), limits = c(0, max(tab$Total) + 0.3), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Species (dRep clusters, 95 % ANI)", y = NULL, title = "Few symbiont species are shared between US and Colombian bumblebees", caption = sub) +
  theme_classic(base_size = 14) +
  theme(axis.text.y = element_text(face = "italic", size = 13, colour = "black"), axis.text.x = element_text(colour = "black"), axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "top", legend.direction = "horizontal", legend.justification = "left", legend.key.size = unit(12, "pt"), legend.text = element_text(size = 12),
        plot.title = element_text(size = 15, face = "bold"), plot.title.position = "plot", plot.caption = element_text(hjust = 0, size = 12, colour = "grey25", margin = margin(t = 8)), plot.caption.position = "plot")
ggsave(paste0(OUT, ".png"), p, width = 8.5, height = 4.6, dpi = 220, bg = "white")
ggsave(paste0(OUT, ".pdf"), p, width = 8.5, height = 4.6, bg = "white")
message("Saved ", OUT, ".{png,pdf,tsv}")
