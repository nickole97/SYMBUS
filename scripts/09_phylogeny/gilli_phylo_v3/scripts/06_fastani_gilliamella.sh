#!/usr/bin/env bash
#SBATCH --job-name=fastani_gilli
#SBATCH --output=logs/06_fastani_%j.out
#SBATCH --error=logs/06_fastani_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
# All-vs-all FastANI of the 35 Gilliamella MAGs + the 22 reference/outgroup
# genomes of gilli_phylo_v3 (same genome set as the tree). Mirrors
# fastani_snodgrassella (snod_allvsall.tsv used in instrain_strain_diversity.Rmd §3c).
source ~/.bashrc
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /dfs10/hammert-lab/nvillabo/envs/drep
set -euo pipefail
ROOT="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/gilli_phylo_v3"
MAG_DIR="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/06_MAGs_selected"
OUT="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/fastani_gilliamella"
mkdir -p "${OUT}"
LIST="${OUT}/all_gilli.txt"; : > "${LIST}"
while IFS= read -r MAG; do [[ -s "${MAG_DIR}/${MAG}.fa" ]] || { echo "ERROR: missing ${MAG}" >&2; exit 1; }; echo "${MAG_DIR}/${MAG}.fa" >> "${LIST}"; done < "${ROOT}/00_metadata/all_gilli_mags.txt"
ls "${ROOT}/01_genomes/refs"/*.fna >> "${LIST}"
echo "genomes: $(wc -l < "${LIST}")"
fastANI --ql "${LIST}" --rl "${LIST}" -t "${SLURM_CPUS_PER_TASK}" -o "${OUT}/gilli_allvsall.tsv" --matrix
# strip paths/extensions so names match the tree tips
sed -E 's#/[^\t]*/([^/\t]+)\.(fa|fna)#\1#g' "${OUT}/gilli_allvsall.tsv" > "${OUT}/gilli_allvsall.named.tsv"
echo "pairs: $(wc -l < "${OUT}/gilli_allvsall.named.tsv")"; head -3 "${OUT}/gilli_allvsall.named.tsv"
