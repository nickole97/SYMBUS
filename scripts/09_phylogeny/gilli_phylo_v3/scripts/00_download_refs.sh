#!/usr/bin/env bash
# gilli_phylo_v3 — assemble the reference/outgroup genomes.
# Login-node safe: file copies + HTTPS downloads only (no conda, no compute).
#   (1) the 15 genomes already downloaded for gilli_phylo_v2 are copied;
#   (2) 6 Apis Gilliamella references + Orbus hercynius (near outgroup) are
#       fetched from NCBI RefSeq (accessions verified via E-utilities 2026-11-28).
set -euo pipefail
ROOT="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/gilli_phylo_v3"
V2_REFS="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/09_phylogeny/gilli_phylo_v2/01_genomes/refs"
OUT="${ROOT}/01_genomes/refs"
mkdir -p "${OUT}" "${ROOT}/logs"

echo "Copying the 15 v2 reference/outgroup genomes..."
N_V2=$(ls "${V2_REFS}"/*.fna | wc -l)
[[ "${N_V2}" -eq 15 ]] || { echo "ERROR: expected 15 .fna in ${V2_REFS}, found ${N_V2}" >&2; exit 1; }
cp "${V2_REFS}"/*.fna "${OUT}/"

BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all"
declare -A NEW=(
    [wkB1]="GCF/000/599/985/GCF_000599985.1_ASM59998v1"        # G. apicola type, A. mellifera
    [M1-2G]="GCF/001/690/775/GCF_001690775.1_ASM169077v1"      # G. apis, A. mellifera
    [wkB72]="GCF/001/693/745/GCF_001693745.1_ASM169374v1"      # A. cerana lineage
    [ESL0443]="GCF/019/469/165/GCF_019469165.1_ASM1946916v1"   # apicola_E, A. cerana
    [wkB108]="GCF/001/690/195/GCF_001690195.1_ASM169019v1"     # apicola_K, A. dorsata
    [wkB171]="GCF/001/693/755/GCF_001693755.1_ASM169375v1"     # apicola_F, A. andreniformis
    [Orbus_hercynius]="GCF/003/634/275/GCF_003634275.1_ASM363427v1"  # near outgroup
)
for NAME in "${!NEW[@]}"; do
    P="${NEW[$NAME]}"; ASM=$(basename "${P}")
    URL="${BASE}/${P}/${ASM}_genomic.fna.gz"
    echo "  ${NAME} <- ${URL}"
    curl -sSf -o "${OUT}/${NAME}.fna.gz" "${URL}"
    gunzip -f "${OUT}/${NAME}.fna.gz"
    [[ -s "${OUT}/${NAME}.fna" ]] || { echo "ERROR: empty ${NAME}.fna" >&2; exit 1; }
done

N=$(ls "${OUT}"/*.fna | wc -l)
echo "Reference/outgroup genomes in ${OUT}: ${N} (expected 22)"
[[ "${N}" -eq 22 ]] || exit 1
