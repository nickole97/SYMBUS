# Changelog — `bombus_sample_metadata_2026.csv` (authoritative sample metadata)

The same edits are mirrored in the two older copies that some scripts still read:
`~/Desktop/Ch2/inStrain/American_bumblebe_md_2025.csv` and
`~/Desktop/Ch2/American_bumblebe_md_2025.tsv`.

## 2026-11-30 — NV048 re-identified: *B. robustus* → *B. atratus*

- **Before:** `subgenus = Cullumanobombus`, `species_id = robustus`,
  `id_certainty = moderate`, `morphotype = robustus-worker`.
- **After:** `subgenus = Thoracobombus`, `species_id = atratus`,
  `id_certainty = revised_molecular`, `subgenus_old = Thoracobombus`.
  `morphotype` is left as `robustus-worker` on purpose: it records the original
  morphological call.
- **Why:** the host mitogenome phylogeny built by the collaborator (13 mitochondrial
  CDS, IQ-TREE 3; `scripts/09_phylogeny/host_mito_tree/`) places NV048 inside the
  *B. atratus* clade (sister to NV057, UFboot 100), far from the five other
  *B. robustus* samples (NV007/017/032/033/034). The morphological identification
  had been flagged `moderate`. The molecular data were taken as decisive and the
  sample was reassigned to *B. atratus* (subgenus Thoracobombus).
- **Consequence for earlier results:** the "only cross-species strain cluster"
  reported in `instrain_strain_diversity.Rmd` (Snodgrassella novel sp. D / Cluster 4
  shared by *atratus* and *robustus*, samples NV048 + NV057/NV059) is now a
  within-species cluster (*B. atratus* only). All figures and tables that group by
  host species or subgenus must be regenerated from the corrected metadata.
- Also updated: `scripts/09_phylogeny/00_metadata/mag_tree_annotation.tsv` (4 rows for
  MAG `NV048__NV048_metabat.2`; snod_v5 tip code `robu_COL_05` → `atra_COL_07`).

## 2026-12-02 — five Pyrobombus samples re-identified as *B. centralis* (morphology confirmed)

- Samples: `202006140954`, `202006191514` (were *huntii*), `202006191500` (was *mixtus*),
  `202008071531`, `202008071558` (were *flavifrons_flavifrons*).
- **Before:** `species_id` as above, `id_certainty = moderate`. **After:** `species_id = centralis`,
  `id_certainty = revised_molecular`; `subgenus` unchanged (Pyrobombus); `morphotype` kept as the
  original call.
- **Why:** in the host mitogenome tree the five form one clade (patristic distance <= 0.004 among
  them, 0.045 to the Moab/Truckee *flavifrons*, 0.18 to the other *huntii*); COI barcodes of
  202006191514 and 202008071531 match *B. centralis* at 100 % / 99.7 % (HQ929817; see
  `scripts/09_phylogeny/host_mito_tree/02_coi_blast/`). Crystal (lab manager) re-examined the
  five specimens morphologically and agreed they are *B. centralis* (message relayed by Nickole,
  2026-12-02).
- **Consequence:** none of the five samples contributes a MAG to any bacterial tree, so
  `mag_tree_annotation.tsv`, the Snodgrassella/Gilliamella trees and the Hommola tests are
  unaffected. The host trees and every figure that lists host species were regenerated
  (species count 22 -> 23; *huntii* keeps 202006191502 / 202008071537, *mixtus* keeps its other
  samples). *B. centralis* has no entry yet in `~/Desktop/Ch2/paleta_abejorros.csv`.

## 2026-12-02 — coordinates added for the 16 Laguna_CA samples

- `location = Niguel_Botanical_Preserve`, `lat = 33.529818`, `lon = -117.708409` (given by Nickole;
  previously empty). Used by `scripts/00_sample_maps/collection_map_americas.R`.
