#!/usr/bin/env bash
#SBATCH --job-name=floria_all
#SBATCH --output=logs/02b_floria_%A_%a.out
#SBATCH --error=logs/02b_floria_%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
# Step B: one array task per sample x genome pair (line SLURM_ARRAY_TASK_ID+1 of
# all/pairs.tsv). Same recipe as the pilot (01_floria_pilot.sbatch):
# subset BAM -> lofreq -> bcftools reheader+SNPs -> floria. Idempotent.
source ~/.bashrc
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /dfs10/hammert-lab/nvillabo/envs/floria_env
set -euo pipefail
T="${SLURM_CPUS_PER_TASK:-4}"
INSTRAIN="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain"
WORK="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria"
REF="${WORK}/ref/dereplicated_genomes.fasta"
LINE=$(( SLURM_ARRAY_TASK_ID + 1 ))
read -r S G COV BR ND < <(sed -n "${LINE}p" "${WORK}/all/pairs.tsv")
[ -n "${S}" ] && [ -n "${G}" ] || { echo "ERROR: empty pair at line ${LINE}"; exit 1; }
CONTIGS="${WORK}/ref/${G}.contigs.txt"; BED="${WORK}/ref/${G}.bed"
SD="${WORK}/all/${G}/${S}"; mkdir -p "${SD}"
echo "task ${SLURM_ARRAY_TASK_ID}: ${S} x ${G} (cov ${COV}, breadth ${BR})  $(date)"
if [ -s "${SD}/floria/contig_ploidy_info.tsv" ]; then echo "already done"; exit 0; fi
BAM_IN="${INSTRAIN}/10b_mapping/${S}.sorted.bam"
[ -f "${BAM_IN}.bai" ] || { echo "ERROR: missing ${BAM_IN}(.bai)"; exit 1; }
SUB="${SD}/${S}.${G}.bam"
if [ ! -f "${SUB}.bai" ]; then samtools view -@ "${T}" -b -L "${BED}" -o "${SUB}" "${BAM_IN}"; samtools index -@ "${T}" "${SUB}"; fi
RAW="${SD}/${S}.lofreq.vcf"
[ -s "${RAW}" ] || lofreq call-parallel --pp-threads "${T}" -f "${REF}" -l "${BED}" -o "${RAW}" "${SUB}"
VCF="${SD}/${S}.snps.vcf.gz"
bcftools reheader --fai "${REF}.fai" "${RAW}" | bcftools view -v snps -Oz -o "${VCF}"
tabix -f -p vcf "${VCF}"
NSNP=$(bcftools view -H "${VCF}" | wc -l); echo "  lofreq SNPs: ${NSNP}"
echo -e "${S}\t${G}\t${NSNP}" > "${SD}/n_snps.tsv"
if [ "${NSNP}" -lt 20 ]; then
    echo "  < 20 SNPs in the whole genome: nothing to phase (1 strain by construction)"
    mkdir -p "${SD}/floria"; head -1 /dev/null > "${SD}/floria/contig_ploidy_info.tsv"
    printf "contig\taverage_straincount\twhole_contig_multiplicity\tapproximate_coverage_ignoring_indels\ttotal_vartig_bases_covered\taverage_straincount_min15hapq\taverage_straincount_min30hapq\taverage_straincount_min45hapq\tavg_err\n" > "${SD}/floria/contig_ploidy_info.tsv"
    exit 0
fi
floria -b "${SUB}" -v "${VCF}" -r "${REF}" -t "${T}" -o "${SD}/floria" \
       -e 0.01 --snp-count-filter 20 --overwrite -G $(cat "${CONTIGS}") > "${SD}/floria.log" 2>&1 \
  || { echo "floria FAILED for ${S} x ${G}"; tail -20 "${SD}/floria.log"; exit 1; }
echo "  contigs phased: $(( $(wc -l < "${SD}/floria/contig_ploidy_info.tsv") - 1 ))"
rm -f "${SUB}" "${SUB}.bai"     # subset BAMs are large and reproducible
echo "done $(date)"
