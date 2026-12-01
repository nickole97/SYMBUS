# Host (Bombus) mitogenome phylogeny — from collaborator YY

Received 2026-11-30 as `rebumblebeemetagenomeanalysis.zip` (the zip itself is not
tracked: `*.zip` is git-ignored; its full content is extracted in
`00_from_collaborator/`).

## Contents (`00_from_collaborator/`)

| File | What |
|---|---|
| `iqtree3_output.treefile` | IQ-TREE 3 ML tree, 133 tips, UFboot on nodes, Newick, **unrooted** |
| `iqtree3_output.contree` | consensus tree (same topology/support as treefile) |
| `contree.pdf` | collaborator's rendering of the consensus tree |
| `concatenated.fasta` | supermatrix, 133 taxa × 12,735 nt, 13 mitochondrial CDS |
| `cds_alignments/` | per-gene files: `<gene>.nt.fasta` (raw CDS) and `<gene>.nt.fasta.nt.cleanup.aln` (cleaned alignment) for ATP6, ATP8, COX1–3, CYTB, ND1–6, ND4L |

Taxa: **111 of our 113 metagenome samples** (one tip per sample, labelled
`<subgenus>_<species>_<sample_id>`; vosnesenskii ids carry a trailing `G`),
8 *Apis* mitogenomes, *Euglossa viridissima* (outgroup), 24 stingless bees
(Meliponini).

Subgenus labels in the tips are the **old** ones (Fervidobombus, Separatobombus);
use `bombus_sample_metadata_2026.csv` (`subgenus` = Williams 2008) for analyses.

## QC done 2026-11-30 (tips vs `scripts/11_cazyme_analysis/bombus_sample_metadata_2026.csv`)

- 111/113 samples present. Missing: **NV019** (funebris, CO) and **202008090840**
  (rufocinctus, US). No extra tips.
- Species label of every tip agrees with `species_id` in the metadata.
- Topology notes (read from the Newick, to confirm on the plot):
  - **NV048** (labelled robustus) sits inside the *atratus* clade (NV057 sister,
    UFboot 100), far from the other robustus (NV007/017/032/033/034). This is the
    sample whose Snodgrassella formed the only cross-species strain cluster
    (atratus + robustus) in the inStrain Rmd → most likely a misidentified
    *B. atratus*, which dissolves that anomaly.
  - **huntii 202006140954 and 202006191514** and **mixtus 202006191500** form a
    clade with flavifrons_flavifrons 202008071531/202008071558, not with the other
    huntii → identification to re-check (Pyrobombus are hard morphologically).
  - **huntii 202006191502 and 202008071537** have long terminal branches (~0.05)
    inside otherwise near-identical huntii → check for NUMTs / contamination in
    those two assemblies.
  - Subgenera recovered as expected otherwise: Cullumanobombus (incl. rufocinctus
    and old "Separatobombus") monophyletic; Thoracobombus (atratus + old
    "Fervidobombus") monophyletic; Pyrobombus; Psithyrus; Bombias basal.

## What is still needed for the Hommola cophylogeny test (Prasad et al. 2025 framework)

1. Root the tree (Euglossa, or Euglossa + Apis vs the rest) and drop the
   Meliponini/Apis if the test is Bombus-only.
2. Decide the host unit: sample-level tips (link each MAG to its own sample tip,
   no pruning needed) vs one tip per species (prune to the sample with the
   highest-quality mitogenome). Prasad used species.
3. Resolve the three identification questions above before linking MAGs.
4. Link file MAG → sample → host tip: derive from
   `09_phylogeny/00_metadata/mag_tree_annotation.tsv` (has sample_id, host species).
5. Symbiont trees: `snod_phylo_v5` and `gilli_phylo_v3` (rooted, refs removable).
6. Implementation: Hommola et al. 2009 correlation test node-by-node (nodes with
   ≥7 MAGs from ≥3 hosts), strict R > 0.75 & p < 0.01, second-order permutations
   (100 tip-label shuffles) — port from
   github.com/Aiswarya-prasad/honeybee-cross-species-metagenomics.
