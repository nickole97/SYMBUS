#!/usr/bin/env bash
#SBATCH --job-name=floria_summary
#SBATCH --output=logs/02c_floria_summary_%j.out
#SBATCH --error=logs/02c_floria_summary_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --partition=standard
#SBATCH --account=hammert_lab
# Step C: one row per sample x genome pair, length-weighted over phased contigs
# (as in the pilot), plus n_snps and the inStrain coverage/breadth/nucl_diversity.
set -euo pipefail
WORK="/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria"
REF="${WORK}/ref/dereplicated_genomes.fasta"
OUT="${WORK}/all/floria_all_summary.tsv"
printf "sample\tgenome\tinstrain_coverage\tinstrain_breadth\tinstrain_nucl_div\tn_snps\tn_contigs_phased\tbp_phased\tfrac_genome_phased\tstraincount_lw\tstraincount_min15hapq_lw\tmultiplicity_lw\tsnp_cov_lw\tavg_err_lw\tstatus\n" > "${OUT}"
tail -n +2 "${WORK}/all/pairs.tsv" | while IFS=$'\t' read -r S G COV BR ND; do
    SD="${WORK}/all/${G}/${S}"; F="${SD}/floria/contig_ploidy_info.tsv"
    GLEN=$(awk -F'\t' '{s+=$3}END{print s}' "${WORK}/ref/${G}.bed")
    NSNP=$( [ -s "${SD}/n_snps.tsv" ] && cut -f3 "${SD}/n_snps.tsv" || echo NA )
    if [ ! -s "${F}" ]; then printf "%s\t%s\t%s\t%s\t%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tmissing\n" "$S" "$G" "$COV" "$BR" "$ND" "$NSNP" >> "${OUT}"; continue; fi
    awk -F'\t' -v s="$S" -v g="$G" -v cov0="$COV" -v br="$BR" -v nd="$ND" -v nsnp="$NSNP" -v glen="$GLEN" '
        FILENAME==ARGV[1] { len[$1]=$2; next }
        FNR==1 { for(i=1;i<=NF;i++){ h[$i]=i }
                 sc = ("average_global_straincount" in h) ? h["average_global_straincount"] : h["average_straincount"]
                 s15 = h["average_straincount_min15hapq"]; mul = h["whole_contig_multiplicity"]
                 cov = h["approximate_coverage_ignoring_indels"]; err = h["avg_err"]; next }
        { L=len[$1]; n++; bp+=L; wsc+=$sc*L; w15+=$s15*L; wm+=$mul*L; wc+=$cov*L; we+=$err*L }
        END { if (bp>0) { fr=bp/glen; st=(fr>=0.8 && we/bp<=0.005) ? "ok" : "unreliable";
                 printf "%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.1f\t%.4f\t%s\n", s,g,cov0,br,nd,nsnp,n,bp,fr,wsc/bp,w15/bp,wm/bp,wc/bp,we/bp,st }
              else printf "%s\t%s\t%s\t%s\t%s\t%s\t0\t0\t0\tNA\tNA\tNA\tNA\tNA\tno_phasing\n", s,g,cov0,br,nd,nsnp }
    ' "${REF}.fai" "${F}" >> "${OUT}"
done
echo "rows: $(( $(wc -l < "${OUT}") - 1 ))"; cut -f15 "${OUT}" | tail -n +2 | sort | uniq -c
