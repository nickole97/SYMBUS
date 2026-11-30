#!/usr/bin/env bash
#SBATCH --job-name=floria_pairs
#SBATCH --output=logs/02a_floria_pairs_%j.out
#SBATCH --error=logs/02a_floria_pairs_%j.err
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
# Step A of the Floria scale-up: list every sample x genome pair with inStrain
# coverage >= 5x and breadth >= 0.5 (from 10c_profiles/*.IS/output/*_genome_info.tsv),
# write the per-genome contig lists/BEDs, then submit the array (02b) and the
# summary (02c) with dependencies. Run from /dfs10/.../work_meta/13_floria.
source ~/.bashrc
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /dfs10/hammert-lab/nvillabo/envs/floria_env
set -euo pipefail
INSTRAIN="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain"
WORK="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria"
SCRIPTS="/dfs10/hammert-lab/nvillabo/Ch2/SYMBUS/scripts/13_strain_richness"
REFDIR="${WORK}/ref"; REF="${REFDIR}/dereplicated_genomes.fasta"
MIN_COV=5; MIN_BREADTH=0.5
mkdir -p "${WORK}/all" "${WORK}/logs"
[ -e "${REF}" ] || ln -s "${INSTRAIN}/dereplicated_genomes.fasta" "${REF}"
[ -f "${REF}.fai" ] || samtools faidx "${REF}"

PAIRS="${WORK}/all/pairs.tsv"
printf "sample\tgenome\tcoverage\tbreadth\tnucl_diversity\n" > "${PAIRS}"
for F in "${INSTRAIN}"/10c_profiles/*.IS/output/*.IS_genome_info.tsv; do
    S=$(basename "${F}" .IS_genome_info.tsv)
    awk -F'\t' -v s="${S}" -v mc="${MIN_COV}" -v mb="${MIN_BREADTH}" '
        NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
        ($h["coverage"]+0)>=mc && ($h["breadth"]+0)>=mb {print s"\t"$h["genome"]"\t"$h["coverage"]"\t"$h["breadth"]"\t"$h["nucl_diversity"]}' "${F}"
done | sed 's/\.fa\t/\t/' >> "${PAIRS}"
N=$(( $(wc -l < "${PAIRS}") - 1 ))
echo "pairs with cov>=${MIN_COV} & breadth>=${MIN_BREADTH}: ${N}"
cut -f2 "${PAIRS}" | tail -n +2 | sort | uniq -c | sort -rn | head -40

# per-genome contig list + BED (once)
for G in $(cut -f2 "${PAIRS}" | tail -n +2 | sort -u); do
    C="${REFDIR}/${G}.contigs.txt"; B="${REFDIR}/${G}.bed"
    [ -s "${C}" ] || awk -v g="${G}" -F'\t' '$2==g{print $1}' "${INSTRAIN}/dereplicated_genomes.stb" > "${C}"
    [ -s "${B}" ] || awk 'NR==FNR{keep[$1]=1; next} ($1 in keep){print $1"\t0\t"$2}' "${C}" "${REF}.fai" > "${B}"
    [ -s "${B}" ] || { echo "ERROR: no contigs for ${G}"; exit 1; }
done

cd "${WORK}"
JA=$(sbatch --parsable --array=1-${N}%25 "${SCRIPTS}/02b_floria_array.sbatch")
JS=$(sbatch --parsable --dependency=afterany:${JA} "${SCRIPTS}/02c_floria_summary.sbatch")
echo "submitted array ${JA} (1-${N}) and summary ${JS}"
