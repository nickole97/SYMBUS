#!/usr/bin/env bash
#SBATCH --job-name=fastani_snod_v5
#SBATCH --output=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/logs/06_fastani_snod_v5_%j.out
#SBATCH --error=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/logs/06_fastani_snod_v5_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
# All-vs-all FastANI of the 52 Snodgrassella MAGs of snod_phylo_v5 + the 8 Snodgrassella
# reference genomes used in the tree (nucleotide .fna from snod_phylo_v2/01_reference_genomes;
# the two Gilliamella GCA_0294333* and the two outgroups are excluded).
# Replaces snod_allvsall.tsv (May 2026; 20 MAGs only). Mirrors gilli_phylo_v3/scripts/06_fastani_gilliamella.sh.
source ~/.bashrc
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /dfs10/hammert-lab/nvillabo/envs/drep
set -euo pipefail
ROOT="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny"
MAG_DIR="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/06_MAGs_selected"
REF_DIR="${ROOT}/snod_phylo_v2/01_reference_genomes"
OUT="${ROOT}/fastani_snodgrassella_v5"
MAGLIST="/dfs10/hammert-lab/nvillabo/Ch2/SYMBUS/scripts/09_phylogeny/snod_phylo_v5/00_metadata/all_snod_mags.txt"
mkdir -p "${OUT}"
LIST="${OUT}/all_snod_v5.txt"; : > "${LIST}"
while IFS= read -r MAG; do
  [[ -z "${MAG}" ]] && continue
  [[ -s "${MAG_DIR}/${MAG}.fa" ]] || { echo "ERROR: missing ${MAG}" >&2; exit 1; }
  echo "${MAG_DIR}/${MAG}.fa" >> "${LIST}"
done < "${MAGLIST}"
for ACC in GCA_029433475.1 GCA_914768025.1 GCF_000600005.1 GCF_002777335.1 GCF_002777655.1 GCF_002777775.1 GCF_002777855.1 GCF_030758695.1; do
  [[ -s "${REF_DIR}/${ACC}.fna" ]] || { echo "ERROR: missing ref ${ACC}" >&2; exit 1; }
  echo "${REF_DIR}/${ACC}.fna" >> "${LIST}"
done
echo "genomes: $(wc -l < "${LIST}")  (expected 60)"
fastANI --ql "${LIST}" --rl "${LIST}" -t "${SLURM_CPUS_PER_TASK}" -o "${OUT}/snod_v5_allvsall.tsv" --matrix
sed -E 's#/[^\t]*/([^/\t]+)\.(fa|fna)#\1#g' "${OUT}/snod_v5_allvsall.tsv" > "${OUT}/snod_v5_allvsall.named.tsv"
echo "pairs: $(wc -l < "${OUT}/snod_v5_allvsall.named.tsv")"; head -3 "${OUT}/snod_v5_allvsall.named.tsv"
