#!/bin/bash
#SBATCH --job-name=floria_install
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/logs/00_install_floria_%j.out
#SBATCH --error=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/logs/00_install_floria_%j.err

###############################################################################
# 00_install_floria.sbatch
# Installs Floria (strain haplotype phasing; Shaw, Yu et al. 2024 Bioinformatics)
# plus LoFreq (the SNP caller used by Floria-PL for Illumina), samtools and
# bcftools into a dedicated conda env on dfs10, then smoke-tests the full
# recipe (lofreq -> bcftools -> floria) on Floria's bundled short-read test set.
#
# Route: bioconda `floria=0.0.2` (linux-64 build 2025-04-14). Chosen over
# cargo (cluster rustc module is 1.78 < required 1.80) and over the raw
# GitHub static binary (bioconda keeps the env self-contained).
#
# Env:   /dfs10/hammert-lab/nvillabo/envs/floria_env
# Work:  /dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/
# Run:   sbatch --parsable 00_install_floria.sbatch   (from the 13_floria dir)
###############################################################################

# --- conda (must come BEFORE set -euo pipefail, see reference_hpc3_env) ------
source ~/.bashrc
command -v conda >/dev/null 2>&1 || module load miniconda3/23.5.2
source "$(conda info --base)/etc/profile.d/conda.sh"

ENV_PREFIX="/dfs10/hammert-lab/nvillabo/envs/floria_env"
WORK="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria"
mkdir -p "${WORK}/logs" "${WORK}/smoke_test"

echo "=========================================="
echo "Floria install   $(date)   job ${SLURM_JOB_ID}   node $(hostname)"
echo "conda: $(conda --version) at $(conda info --base)"
echo "=========================================="

# --- 1. outbound internet check ---------------------------------------------
echo "[$(date)] internet check"
if curl -sSI --max-time 20 https://conda.anaconda.org/bioconda/linux-64/repodata.json | head -1; then
    echo "  outbound HTTPS OK"
else
    echo "  ERROR: no outbound internet from compute node; install must use scp'd tarballs"
    exit 2
fi

# --- 2. create env -----------------------------------------------------------
if [ -x "${ENV_PREFIX}/bin/floria" ]; then
    echo "[$(date)] env already exists at ${ENV_PREFIX}, skipping create"
else
    echo "[$(date)] conda create -> ${ENV_PREFIX}"
    conda create -y -p "${ENV_PREFIX}" \
        --override-channels -c conda-forge -c bioconda \
        floria=0.0.2 lofreq=2.1.5 samtools bcftools htslib
fi

conda activate "${ENV_PREFIX}"
set -euo pipefail

# --- 3. versions -------------------------------------------------------------
echo "[$(date)] versions"
echo "floria:   $(floria --version 2>&1 | head -1)"
echo "lofreq:   $(lofreq version 2>&1 | head -1)"
echo "samtools: $(samtools --version | head -1)"
echo "bcftools: $(bcftools --version | head -1)"
echo "which floria: $(which floria)"
echo ""
echo "----- floria -h (full option list, kept for the README) -----"
floria -h
echo "-------------------------------------------------------------"

# --- 4. smoke test on Floria's bundled short-read test data ------------------
# tests/test_short.bam (paired Illumina), tests/test.vcf, tests/MN-03.fa (K. pneumoniae ~5.3 Mb)
cd "${WORK}/smoke_test"
if [ ! -d floria_repo ]; then
    echo "[$(date)] cloning floria repo (tests/ data only)"
    git clone --depth 1 https://github.com/bluenote-1577/floria.git floria_repo
fi
T="${WORK}/smoke_test/floria_repo/tests"
[ -f "${T}/MN-03.fa.fai" ] || samtools faidx "${T}/MN-03.fa"

# 4a. floria with the VCF shipped in the repo
echo "[$(date)] 4a floria on bundled VCF"
rm -rf out_bundled_vcf
floria -b "${T}/test_short.bam" -v "${T}/test.vcf" -r "${T}/MN-03.fa" \
       -t "${SLURM_CPUS_PER_TASK}" -o out_bundled_vcf
echo "--- out_bundled_vcf/contig_ploidy_info.tsv"
cat out_bundled_vcf/contig_ploidy_info.tsv

# 4b. the actual recipe: lofreq -> SNPs only + contig header -> floria
echo "[$(date)] 4b lofreq call (parallel, ${SLURM_CPUS_PER_TASK} threads)"
rm -f test_short.lofreq.vcf test_short.lofreq.snps.vcf.gz*
lofreq call-parallel --pp-threads "${SLURM_CPUS_PER_TASK}" \
       -f "${T}/MN-03.fa" -o test_short.lofreq.vcf "${T}/test_short.bam"
echo "  raw lofreq records: $(grep -vc '^#' test_short.lofreq.vcf)"

# add ##contig lines from the .fai FIRST (lofreq omits them; floria wants them and
# bcftools view refuses records on undefined contigs), then keep SNPs only; bgzip+tabix
bcftools reheader --fai "${T}/MN-03.fa.fai" test_short.lofreq.vcf \
  | bcftools view -v snps -Oz -o test_short.lofreq.snps.vcf.gz
tabix -p vcf test_short.lofreq.snps.vcf.gz
echo "  SNP records: $(bcftools view -H test_short.lofreq.snps.vcf.gz | wc -l)"
echo "  ##contig lines: $(bcftools view -h test_short.lofreq.snps.vcf.gz | grep -c '^##contig')"

echo "[$(date)] 4b floria on lofreq VCF"
rm -rf out_lofreq_vcf
floria -b "${T}/test_short.bam" -v test_short.lofreq.snps.vcf.gz -r "${T}/MN-03.fa" \
       -t "${SLURM_CPUS_PER_TASK}" -o out_lofreq_vcf
echo "--- out_lofreq_vcf/contig_ploidy_info.tsv"
cat out_lofreq_vcf/contig_ploidy_info.tsv
echo "--- output tree"
find out_lofreq_vcf -maxdepth 2 | head -20

echo ""
echo "=========================================="
echo "DONE $(date)"
echo "env:  ${ENV_PREFIX}"
echo "=========================================="
