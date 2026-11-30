suppressMessages({library(dplyr); library(readr); library(ggplot2); library(tidyr)})
s  <- read_tsv("floria_all_summary.tsv", show_col_types = FALSE)
tx <- read_tsv("~/Desktop/Ch2/genome_to_taxonomy.tsv", col_names = c("genome","short","gtdb"), show_col_types = FALSE) %>%
  mutate(species = sub(".*;s__", "", gtdb), genus = sub(".*;g__([^;]*);.*", "\\1", gtdb),
         species = ifelse(species == "" , paste0(genus, " sp. (novel)"), species))
md <- read_csv("~/Desktop/Ch2/SYMBUS/scripts/11_cazyme_analysis/bombus_sample_metadata_2026.csv", show_col_types = FALSE) %>%
  transmute(sample = as.character(sample_id), subgenus = trimws(subgenus), host = trimws(species_id), country)
d <- s %>% mutate(sample = as.character(sample)) %>% left_join(tx %>% select(genome, species, genus), by = "genome") %>% left_join(md, by = "sample") %>%
  mutate(reason = case_when(status == "ok" ~ "ok",
                            status == "no_phasing" | n_snps < 20 ~ "too few SNVs (1 strain)",
                            frac_genome_phased < 0.8 & avg_err_lw <= 0.005 ~ "low phased fraction",
                            avg_err_lw > 0.005 ~ "high error",
                            TRUE ~ status),
         strains = ifelse(status == "ok", pmax(1, round(straincount_min15hapq_lw)), NA),   # a reliably phased genome has at least 1 strain
         strains = ifelse(reason == "too few SNVs (1 strain)", 1L, strains))
cat("== reasons\n"); print(table(d$reason))
cat("\n== unreliable rows: frac phased and n_snps quantiles\n"); print(summary(d %>% filter(status=="unreliable") %>% select(n_snps, frac_genome_phased, avg_err_lw, instrain_coverage)))
cat("\n== strain counts (ok + too-few-SNV = 1) by bacterial species x country\n")
print(d %>% filter(!is.na(strains)) %>% group_by(genus, species, country) %>% summarise(n = n(), mean_strains = round(mean(strains),2), multi = sum(strains >= 2), .groups="drop") %>% arrange(genus, species, country), n = 60)
cat("\n== by subgenus (all species pooled)\n")
print(d %>% filter(!is.na(strains)) %>% group_by(country, subgenus) %>% summarise(n = n(), mean_strains = round(mean(strains),2), frac_multi = round(mean(strains>=2),2), .groups="drop"))
cat("\n== raw straincount vs instrain nucl_div correlation (ok rows):", round(cor(d$straincount_min15hapq_lw[d$status=="ok"], d$instrain_nucl_div[d$status=="ok"], method="spearman"),2), "\n")
write_tsv(d, "floria_all_annotated.tsv")
dir.create("~/Desktop/Ch2/New/committee_figures/floria", showWarnings = FALSE)
pd <- d %>% filter(!is.na(strains)) %>% mutate(species = factor(species, levels = rev(unique(species[order(genus, species)]))))
p <- ggplot(pd, aes(x = species, y = strains, colour = country)) +
  geom_jitter(width = 0.25, height = 0.08, size = 2, alpha = 0.8) +
  stat_summary(aes(group = country), fun = mean, geom = "point", shape = 95, size = 10, position = position_dodge(0.5)) +
  coord_flip() + scale_y_continuous(breaks = 1:5) +
  scale_colour_manual(values = c(Colombia = "#D55E00", US = "#0072B2")) +
  labs(title = "Strain richness per sample and bacterial species (Floria)",
       subtitle = sprintf("%d sample × genome pairs with inStrain coverage ≥ 5× and breadth ≥ 0.5; %d phased reliably, %d with too few SNVs (= 1 strain), %d excluded",
                          nrow(d), sum(d$status=="ok"), sum(d$reason=="too few SNVs (1 strain)"), sum(is.na(d$strains))),
       x = NULL, y = "Estimated number of strains (HAPQ ≥ 15, length-weighted, rounded)", colour = "Country") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave("~/Desktop/Ch2/New/committee_figures/floria/strain_richness_by_species.png", p, width = 9, height = 7, dpi = 200)
p2 <- ggplot(pd %>% filter(genus %in% c("Snodgrassella","Gilliamella","Schmidhempelia")), aes(x = subgenus, y = strains, colour = country)) +
  geom_jitter(width = 0.2, height = 0.08, size = 2, alpha = 0.8) + facet_wrap(~ species, scales = "free_x") +
  scale_colour_manual(values = c(Colombia = "#D55E00", US = "#0072B2")) + scale_y_continuous(breaks = 1:5) +
  labs(title = "Strain richness by host subgenus (Williams 2008) and country", x = NULL, y = "Estimated strains per sample", colour = NULL) +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")
ggsave("~/Desktop/Ch2/New/committee_figures/floria/strain_richness_by_subgenus.png", p2, width = 11, height = 7, dpi = 200)
cat("figures written\n")
