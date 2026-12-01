# Cophylogeny: Hommola cospeciation test, node by node (Prasad et al. 2025 framework)

First run 2026-12-01. Preliminary: the host tree still carries three unresolved
identifications (see `../host_mito_tree/README.md`), and NV048 was re-identified as
*B. atratus* on 2026-11-30.

## Method (`01_hommola.R`)

R port of `additional_analyses/scripts/12-phylogenies.py` from
github.com/Aiswarya-prasad/honeybee-cross-species-metagenomics (scikit-bio
`hommola_cospeciation`, 999 permutations).

| Item | Prasad et al. 2025 | Here |
|---|---|---|
| Symbiont tree | per-genus IQ-TREE core-genome tree, MAGs + refs | `snod_phylo_v5` (52 MAGs), `gilli_phylo_v3` (35 MAGs); rooted as in the plot scripts, then **refs/outgroups dropped** (Prasad keeps them as all-zero rows, which only pads the node-size filter) |
| Host tree | *Apis* species tree | `../host_mito_tree/01_rooted/host_tree_bombus_species.nwk` (13 mt CDS, one tip per species) |
| Host unit | species | species (MAG → sample → `species_id`) |
| Links | one row per MAG, 1 in its host column | same (`../host_mito_tree/01_rooted/mag_host_links.tsv`) |
| Test per node | Hommola: Pearson R between host and symbiont patristic distances over all pairs of links; permutation p (999) | same; permutation shuffles the MAG labels within the node |
| Nodes tested | ≥ 7 tips, ≥ 3 hosts | ≥ 7 MAGs, ≥ 3 host species |
| Significant | R > 0.75 and p < 0.01 | same (also reported: p < 0.05) |
| Second-order null | shuffle host-tree tip labels 100×, rerun all nodes, count significant nodes | same; `NSHUF` = 2nd CLI arg (100 default; 999 for the final run) |

Outputs per tree in `snod_v5/` and `gilli_v3/`: `hommola_nodes.tsv` (one row per tested
node: n MAGs, n hosts, R, p, hosts, ANI clusters, subgenera), `hommola_summary.txt`,
`hommola_second_order_null.tsv`, `hommola_tree_nodes.{png,pdf}` (MAG tree, tested nodes
coloured by R, big = significant), `hommola_null_hist.png` (Prasad Fig. 3B style),
`tanglegram_host_vs_symbiont.{png,pdf}`.

## Results, 999 host-label shuffles (2026-12-01; the 100-shuffle run gave P = 0.059 / 0.020)

| | nodes tested | significant (R > 0.75, p < 0.01) | p < 0.05 | null mean (max) | obs / exp | P(null ≥ obs) |
|---|---|---|---|---|---|---|
| *Snodgrassella* v5 | 14 | 2 | 13 | 0.38 (4) | 5.3 | 0.039 |
| *Gilliamella* v3 | 11 | 2 | 9 | 0.03 (2) | 71 | 0.004 |

For comparison, Prasad et al. 2025 (honeybees): 13 / 192 nodes, observed / expected ≈ 1.2
(hominid gut symbionts ≈ 12).

**Snodgrassella.** The two strict nodes are the *S. communis* clade (11 MAGs, R = 0.88:
vosnesenskii + huntii MAGs vs fervidus + sonorus MAGs mirror Pyrobombus vs
Thoracobombus) and *S. communis* + C1 (15 MAGs, 6 hosts, R = 0.78). *S. alvi_D*
nodes: R 0.2–0.5, p < 0.01 but below the R cut-off: the Colombian *atratus* MAGs are
sister to all US Thoracobombus MAGs (consistent with the ~3 Ma split), but inside the US
clade strains do not track fervidus / pensylvanicus / sonorus. The Colombian
Cullumanobombus C2 clade has R ≈ 0 (p = 0.54): strains are shared across funebris,
hortulanus, robustus, rubicundus → host switching within the Colombian radiation.

**Gilliamella.** The two strict nodes are the large clade excluding G-C1/G-C2 (30 MAGs,
10 hosts, R = 0.85) and the same minus *apicola_A* (27 MAGs, R = 0.92): the split
*apicola_C* (Thoracobombus) vs *apicola_M* + *bombi* + G-C3 (Cullumanobombus +
Pyrobombus) matches the host subgenus split. Inside *apicola_C* (Thoracobombus) R ≤ 0.3,
not significant.

## Caveats to state with the result

- Nodes are nested, not independent; the second-order null is the right comparison, not
  the per-node p alone. Final run used 999 shuffles (`Rscript 01_hommola.R snod_v5 999`).
- The host tree is mitochondrial only; three sample identifications are still open
  (huntii 202006140954 / 202006191514, mixtus 202006191500) and griseocollis /
  insularis have long branches.
- Hosts are species, so pairs of MAGs from the same host species have host distance 0:
  the test rewards host-specific lineages as well as true co-diversification (same in
  Prasad). A sample-level host tree is available (`host_tree_bombus_samples.nwk`) for a
  variant.
- Only 11 host species carry MAGs of each genus; Colombian Cullumanobombus are
  sampled on 4 species, Colombian Thoracobombus on 1 (*atratus*).
