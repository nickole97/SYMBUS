#!/usr/bin/env bash
#SBATCH --job-name=iqtree_gilliv3_resume
#SBATCH --output=logs/05b_iqtree_resume_%j.out
#SBATCH --error=logs/05b_iqtree_resume_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab

source ~/.bashrc
conda activate phylo
set -euo pipefail

ROOT="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/gilli_phylo_v3"
ALN="${ROOT}/05_alignments/supermatrix.faa"
PART="${ROOT}/05_alignments/partitions.txt"
OUT="${ROOT}/06_iqtree"
mkdir -p "${OUT}"

echo "Input:      ${ALN}"
echo "Partitions: ${PART}"
echo "Threads:    ${SLURM_CPUS_PER_TASK}"

iqtree2 \
    -s "${ALN}" \
    -q "${PART}" \
    -m TEST \
    -bb 1000 \
    -alrt 1000 \
    -nt ${SLURM_CPUS_PER_TASK} \
    -pre "${OUT}/gilli_phylo_v3"
# No --redo: resumes from ${OUT}/gilli_phylo_v3.ckp.gz if the 8 h job
# (05_iqtree.sh) hit its time limit. Submitted with --dependency=afternotok on
# the first job so it only runs when that one fails or times out.

echo ""
echo "IQ-TREE2 complete."
echo "Tree: ${OUT}/gilli_phylo_v3.treefile"
