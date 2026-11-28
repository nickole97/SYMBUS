#!/bin/bash
#SBATCH --job-name=floria_pilot
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/logs/01_floria_pilot_%j.out
#SBATCH --error=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/logs/01_floria_pilot_%j.err

###############################################################################
# 01_floria_pilot.sbatch  -- NOT RUN YET (pilot: 1 genome x 5 samples)
#
# Strain richness of Snodgrassella alvi_D (MAG 202006191520__22_sub, 2.41 Mb,
# 47 scaffolds) in the 5 US samples with the highest inStrain coverage for it.
# Reuses the inStrain step-10 BAMs (minimap2 -ax sr vs. the 31-MAG concatenated
# reference) -- no re-mapping.
#
# Per sample:  subset BAM to the 47 S. alvi_D scaffolds (header kept intact)
#           -> lofreq call-parallel (SNVs only, restricted to those scaffolds)
#           -> bcftools: SNPs only + ##contig header lines from .fai + bgzip/tabix
#           -> floria (-e 0.01 short reads, --snp-count-filter 20, -G contigs)
#           -> per-genome summary from contig_ploidy_info.tsv (length-weighted)
#
# Inputs (read-only):
#   /dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain/10b_mapping/<S>.sorted.bam
#   /dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain/dereplicated_genomes.fasta
#   /dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain/dereplicated_genomes.stb
# Outputs:
#   /dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/pilot_salviD/<S>/...
#   /dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/pilot_salviD/pilot_summary.tsv
#
# Run:  cd /dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria && sbatch --parsable 01_floria_pilot.sbatch
# Sequential over 5 samples on purpose (avoids array races on the shared .fai);
# expected ~1-2 h total. Convert to --array once the recipe is validated.
###############################################################################

# --- conda BEFORE set -e ------------------------------------------------------
source ~/.bashrc
command -v conda >/dev/null 2>&1 || module load miniconda3/23.5.2
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /dfs10/hammert-lab/nvillabo/envs/floria_env
set -euo pipefail

T="${SLURM_CPUS_PER_TASK:-8}"
GENOME="202006191520__22_sub"                 # S. alvi_D (GTDB r226: s__Snodgrassella alvi_D)
SAMPLES=(202008210916 202008210912 202009160716 202006191451 202006191520)
# ^ 5 US samples with highest inStrain coverage of S. alvi_D (52.9x, 51.2x, 46.2x,
#   38.9x, 38.7x; breadth 0.93-1.00). 202006191520 is the sample the MAG was
#   assembled from (nucl_diversity 0.0005, ~1.5k SNVs) = built-in low-diversity
#   control; 202008210912 has 17k SNVs / nucl_div 0.0023 = likely multi-strain.

INSTRAIN="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain"
WORK="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria"
REFDIR="${WORK}/ref"
OUT="${WORK}/pilot_salviD"
mkdir -p "${REFDIR}" "${OUT}"

echo "=========================================="
echo "Floria pilot  ${GENOME}  $(date)  job ${SLURM_JOB_ID}  node $(hostname)"
echo "floria: $(floria --version 2>&1 | head -1) | lofreq: $(lofreq version 2>&1 | head -1)"
echo "=========================================="

# --- 0. reference: symlink into 13_floria so the .fai lands here, not in 10_inStrain
REF="${REFDIR}/dereplicated_genomes.fasta"
[ -e "${REF}" ] || ln -s "${INSTRAIN}/dereplicated_genomes.fasta" "${REF}"
[ -f "${REF}.fai" ] || samtools faidx "${REF}"          # samtools writes <given path>.fai

# contig list + BED for the target genome (from the inStrain STB file)
CONTIGS="${REFDIR}/${GENOME}.contigs.txt"
BED="${REFDIR}/${GENOME}.bed"
awk -v g="${GENOME}" -F'\t' '$2==g{print $1}' "${INSTRAIN}/dereplicated_genomes.stb" > "${CONTIGS}"
awk 'NR==FNR{keep[$1]=1; next} ($1 in keep){print $1"\t0\t"$2}' "${CONTIGS}" "${REF}.fai" > "${BED}"
NCONTIG=$(wc -l < "${CONTIGS}")
GLEN=$(awk -F'\t' '{s+=$3}END{print s}' "${BED}")
echo "target genome: ${GENOME}  contigs=${NCONTIG}  length=${GLEN} bp"
[ "${NCONTIG}" -gt 0 ] || { echo "ERROR: no contigs for ${GENOME} in STB"; exit 1; }

# --- per-sample loop -----------------------------------------------------------
for S in "${SAMPLES[@]}"; do
    echo ""
    echo "################ ${S}  $(date) ################"
    SD="${OUT}/${S}"; mkdir -p "${SD}"
    BAM_IN="${INSTRAIN}/10b_mapping/${S}.sorted.bam"
    [ -f "${BAM_IN}.bai" ] || { echo "ERROR: missing ${BAM_IN}(.bai)"; exit 1; }

    # 1. subset BAM to the genome's scaffolds (header keeps all 4535 @SQ; floria
    #    skips header contigs with no/too few VCF SNPs, and -G restricts anyway)
    SUB="${SD}/${S}.${GENOME}.bam"
    if [ ! -f "${SUB}.bai" ]; then
        echo "[$(date)] samtools view subset"
        samtools view -@ "${T}" -b -L "${BED}" -o "${SUB}" "${BAM_IN}"
        samtools index -@ "${T}" "${SUB}"
    fi
    echo "  reads in subset: $(samtools view -c "${SUB}")"

    # 2. SNV calling with LoFreq (what Floria-PL uses for Illumina). Defaults keep
    #    min-cov 10, min BQ 6, min MQ 13, SB/Bonferroni filters; no indels.
    RAW="${SD}/${S}.lofreq.vcf"
    if [ ! -s "${RAW}" ]; then
        echo "[$(date)] lofreq call-parallel"
        lofreq call-parallel --pp-threads "${T}" -f "${REF}" -l "${BED}" \
               -o "${RAW}" "${SUB}"
    fi
    echo "  lofreq records: $(grep -vc '^#' "${RAW}" || true)"

    # 3. ##contig header lines first (lofreq omits them; floria requires them and
    #    bcftools view rejects records on undefined contigs), then SNPs only + bgzip/tabix
    VCF="${SD}/${S}.snps.vcf.gz"
    bcftools reheader --fai "${REF}.fai" "${RAW}" \
      | bcftools view -v snps -Oz -o "${VCF}"
    tabix -f -p vcf "${VCF}"
    NSNP=$(bcftools view -H "${VCF}" | wc -l)
    echo "  SNPs for floria: ${NSNP}"

    # 4. floria.  -e 0.01 = recommended allele error for short reads;
    #    --snp-count-filter 20 (default 100 would drop most of the 47 small
    #    scaffolds: ~50 kb median, 0.6-7 SNV/kb); -l default = 500 bp for short
    #    reads; -p 5 max strains (default); -m 15 MAPQ (default).
    FOUT="${SD}/floria"
    echo "[$(date)] floria"
    floria -b "${SUB}" -v "${VCF}" -r "${REF}" -t "${T}" -o "${FOUT}" \
           -e 0.01 --snp-count-filter 20 --overwrite \
           -G $(cat "${CONTIGS}") \
           > "${SD}/floria.log" 2>&1 || { echo "floria FAILED for ${S}; see ${SD}/floria.log"; tail -20 "${SD}/floria.log"; continue; }
    echo "  contigs phased: $(($(wc -l < "${FOUT}/contig_ploidy_info.tsv") - 1))"
    head -5 "${FOUT}/contig_ploidy_info.tsv"
done

# --- 5. per-genome summary (one row per sample, length-weighted over contigs) ----
# Follows the paper: strain count = length-normalised mean over contigs of the
# average strain count (also HAPQ>=15 version); report multiplicity + coverage
# alongside so spurious phasing (multiplicity << straincount) is visible.
SUMMARY="${OUT}/pilot_summary.tsv"
printf "sample\tgenome\tn_contigs_phased\tbp_phased\tfrac_genome_phased\tstraincount_lw\tstraincount_min15hapq_lw\tmultiplicity_lw\tsnp_cov_lw\tavg_err_lw\n" > "${SUMMARY}"
for S in "${SAMPLES[@]}"; do
    F="${OUT}/${S}/floria/contig_ploidy_info.tsv"
    [ -s "${F}" ] || { printf "%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n" "${S}" "${GENOME}" >> "${SUMMARY}"; continue; }
    awk -F'\t' -v s="${S}" -v g="${GENOME}" -v glen="${GLEN}" '
        FILENAME==ARGV[1] { len[$1]=$2; next }                       # .fai: contig length
        FNR==1 { for(i=1;i<=NF;i++){ h[$i]=i }
                 # column names differ between docs and binary; accept both
                 sc = ("average_global_straincount" in h) ? h["average_global_straincount"] : h["average_straincount"]
                 s15 = h["average_straincount_min15hapq"]; mul = h["whole_contig_multiplicity"]
                 cov = h["approximate_coverage_ignoring_indels"]; err = h["avg_err"]; next }
        { L=len[$1]; n++; bp+=L; wsc+=$sc*L; w15+=$s15*L; wm+=$mul*L; wc+=$cov*L; we+=$err*L }
        END { if (bp>0) printf "%s\t%s\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.1f\t%.4f\n",
                 s, g, n, bp, bp/glen, wsc/bp, w15/bp, wm/bp, wc/bp, we/bp;
              else printf "%s\t%s\t0\t0\t0\tNA\tNA\tNA\tNA\tNA\n", s, g }
    ' "${REF}.fai" "${F}" >> "${SUMMARY}"
done
echo ""
echo "=========== pilot_summary.tsv ==========="
column -t "${SUMMARY}" || cat "${SUMMARY}"
echo ""
echo "DONE $(date)"
