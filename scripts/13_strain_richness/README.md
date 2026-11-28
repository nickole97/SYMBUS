# Step 13 — Strain richness per genome per sample (Floria)

Estimates the number of co-occurring strains of each MAG in each sample by
read-based haplotype phasing with **Floria** (Shaw, Yu, Blanco-Míguez,
Segata, Li 2024, *Bioinformatics* 40:i30–i38, doi:10.1093/bioinformatics/btae252;
code github.com/bluenote-1577/floria, docs phase-doc.readthedocs.io).
Reuses the step-10 inStrain BAMs — no re-mapping.

## Files

| file | purpose |
|---|---|
| `00_install_floria.sbatch` | the install job that was run (conda env `floria_env` + smoke test) |
| `01_floria_pilot.sbatch` | pilot: *S. alvi_D* × 5 US samples — **not run yet** |
| `README.md` | this recipe |

Cluster scratch/logs: `/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria/`
(`logs/`, `smoke_test/`, `ref/`, `pilot_salviD/`).

## Install (done)

Route: **bioconda** `floria=0.0.2` (linux-64, 2025-04-14; = GitHub tag v0.0.2,
the latest). Alternatives rejected: `cargo install` needs Rust ≥ 1.80 (cluster
module is `rustc/1.78.0`); the static binary at
`github.com/bluenote-1577/floria/releases/download/latest/floria` works but
is not version-pinned. LoFreq is bundled in the same env because Floria-PL
(the authors' pipeline, github.com/jsgounot/Floria_analysis_workflow) calls
SNPs with `lofreq call` for Illumina (freebayes `-F 0.01 -C 1 --pooled-continuous`
is their alternative; longshot is long-read only).

```bash
# compute node only (inside sbatch)
conda create -y -p /dfs10/hammert-lab/nvillabo/envs/floria_env \
    --override-channels -c conda-forge -c bioconda \
    floria=0.0.2 lofreq=2.1.5 samtools bcftools htslib
conda activate /dfs10/hammert-lab/nvillabo/envs/floria_env
floria --version      # see "Verification" below
```

Verification: `00_install_floria.sbatch` ran as job **60112635**; its log is
`13_floria/logs/00_install_floria_60112635.out`. It (a) checks outbound HTTPS,
(b) creates the env, (c) prints versions and `floria -h`, (d) runs floria on the
bundled short-read test set (`tests/test_short.bam`, *K. pneumoniae* 5.3 Mb), and
(e) runs the exact lofreq → bcftools → floria recipe below on the same test set.

Install result (job 60112635, 2026-11-28, 5 min 44 s): env created; versions
printed `floria 0.0.2`, `lofreq version: 2.1.5`, `samtools 1.21`. Smoke test 4a
(bundled short-read VCF) ran: `contig_ploidy_info.tsv` header is
`contig  average_straincount  whole_contig_multiplicity
approximate_coverage_ignoring_indels  total_vartig_bases_covered
average_straincount_min15hapq  average_straincount_min30hapq
average_straincount_min45hapq  avg_err` (so the column is `average_straincount`);
test contig NZ_CP081897.1 gave 2.630 / multiplicity 0.034 / 102.9x. Smoke test 4b
FAILED in that first run at the bcftools step, not in floria: lofreq writes no
`##contig` lines and `bcftools view -Ou` refuses to emit BCF for an undefined
contig. Fix (applied in the install script, the pilot and the recipe below): run
`bcftools reheader --fai` FIRST, then `bcftools view -v snps`.

Rerun as job **60112793** (2026-11-28, 24 s, env already present): **COMPLETED**.
4b end-to-end: `lofreq call-parallel` → 1461 SNVs (no indels, no GT column) →
reheader added 1 `##contig` line → `bcftools view -v snps` kept 1461 → floria read
all 1461 SNPs, phased in 2.6 s, wrote `contig_ploidy_info.tsv`
(straincount 2.892, multiplicity 0.048, cov 105.0, min15hapq 2.621, avg_err 0.0015)
plus `NZ_CP081897.1/{.haplosets,.vartigs,vartig_info.txt,reads_without_snps.tsv}`.
So a lofreq VCF is accepted by floria as-is after the header fix. Outputs kept in
`13_floria/smoke_test/{out_bundled_vcf,out_lofreq_vcf}`. Harmless bcftools warnings
(`AF should be Number=A`, `SB should be Number=4`) come from lofreq's header.

## What Floria needs and produces

**Inputs** (all mandatory):
- `-b` sorted + indexed BAM, paired-end short or long reads; one primary alignment
  per read, meaningful MAPQ (tested mainly with minimap2 — ours is `minimap2 -ax sr`).
- `-v` VCF of **SNPs only**, with a header that includes `##contig=<ID=...>` lines
  (plain, gzip or bgzip). Floria uses only the positions/alleles; no GT column needed.
- `-r` the reference FASTA the BAM was mapped to, `samtools faidx`-indexed; every
  contig in the BAM header must be present (so use the full concatenated reference,
  not a per-MAG FASTA, when subsetting a multi-genome BAM).

**Outputs** (`-o DIR`):
```
DIR/contig_ploidy_info.tsv        <- strain count lives here (one row per phased contig)
DIR/cmd.log
DIR/<contig>/<contig>.haplosets   read clusters (header: SNPRANGE BASERANGE COV ERR HAPQ REL_ERR)
DIR/<contig>/<contig>.vartigs     SNP-only consensus per haploset (0=ref,1=alt1,...,?=uncovered)
DIR/<contig>/vartig_info.txt, reads_without_snps.tsv
DIR/<contig>/short_reads/*_part_paired{1,2}.fastq  (only with --output-reads)
```

`contig_ploidy_info.tsv` columns:

| column | meaning |
|---|---|
| `contig` | contig name |
| `average_straincount` (docs call it `average_global_straincount`) | mean number of haplosets covering a SNP = **estimated strain count** (fractional) |
| `whole_contig_multiplicity` | total vartig bases / contig length — how many times vartigs tile the contig |
| `approximate_coverage_ignoring_indels` | mean SNP-level read coverage |
| `total_vartig_bases_covered` | sum of vartig spans |
| `average_straincount_min15hapq` / `_min30hapq` / `_min45hapq` | strain count after discarding haplosets with HAPQ < 15/30/45 |
| `avg_err` | mean SNP error rate inside haplosets |

**Per genome per sample**: Floria works per contig. The paper (109-sample gut
analysis) reports "strain count with HAPQ ≥ 15, length-normalised across contigs,
rounded to an integer". `01_floria_pilot.sbatch` step 5 does exactly that:
length-weighted mean of `average_straincount` and `average_straincount_min15hapq`
over the phased contigs of the MAG, plus weighted `whole_contig_multiplicity`,
coverage and `avg_err`, one row per sample in `pilot_salviD/pilot_summary.tsv`.
Strain richness = `round(straincount_min15hapq_lw)`; `straincount_lw` is the
upper, un-filtered estimate.

**Interpretation rules (docs, "pitfalls" guide)**
- Use strain count *together with* multiplicity. Short reads: multiplicity is
  normally well below strain count (vartigs are short); require
  `whole_contig_multiplicity ≥ 0.1`. Null test (1 strain, miscalled variants) gives
  straincount 1.75 but multiplicity 0.015 → spurious.
- Coverage: ≥ 5× minimum; "can go down to ~10×, ideally > 50×". Confidence rises
  with coverage and with the HAPQ-filtered counts staying close to the raw count.
- Short reads slightly *under*-estimate strain number (simulated 3-strain mix:
  2.81 vs 2.99 with long reads) and cannot separate very similar strains.
- Cross-mapping from related species inflates counts (78 % ANI → straincount 1.77);
  our reference is dRep-95 dereplicated, which is what the docs ask for, but the
  Colombian *Snodgrassella* MAGs at 79–84 % ANI to *S. alvi_D* are a
  cross-mapping risk in Colombian samples — pilot is US-only for that reason.
- Only SNPs are used; indels/SVs ignored.

## Recipe (per sample × genome)

Everything below runs inside `floria_env` on a compute node; `T` = threads.

```bash
INSTRAIN=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/10_inStrain
WORK=/dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria
GENOME=202006191520__22_sub     # bin name as in dereplicated_genomes.stb
S=202008210916                  # sample id

# 0. reference (once): symlink so the .fai is written under 13_floria, not 10_inStrain
REF=$WORK/ref/dereplicated_genomes.fasta
ln -s $INSTRAIN/dereplicated_genomes.fasta $REF; samtools faidx $REF
awk -v g=$GENOME -F'\t' '$2==g{print $1}' $INSTRAIN/dereplicated_genomes.stb > $WORK/ref/$GENOME.contigs.txt
awk 'NR==FNR{k[$1]=1;next} ($1 in k){print $1"\t0\t"$2}' $WORK/ref/$GENOME.contigs.txt $REF.fai > $WORK/ref/$GENOME.bed

# 1. subset the inStrain BAM to the genome's scaffolds (header unchanged)
samtools view -@ $T -b -L $WORK/ref/$GENOME.bed -o $S.$GENOME.bam $INSTRAIN/10b_mapping/$S.sorted.bam
samtools index $S.$GENOME.bam

# 2. SNVs with LoFreq (Floria-PL's Illumina caller); no indels by default
lofreq call-parallel --pp-threads $T -f $REF -l $WORK/ref/$GENOME.bed -o $S.lofreq.vcf $S.$GENOME.bam

# 3. add ##contig header lines FIRST (lofreq omits them; bcftools view rejects records on
#    undefined contigs), then SNPs only + bgzip/tabix
bcftools reheader --fai $REF.fai $S.lofreq.vcf | bcftools view -v snps -Oz -o $S.snps.vcf.gz \
  && tabix -p vcf $S.snps.vcf.gz

# 4. phase
floria -b $S.$GENOME.bam -v $S.snps.vcf.gz -r $REF -t $T -o floria_$S \
       -e 0.01 --snp-count-filter 20 --overwrite -G $(cat $WORK/ref/$GENOME.contigs.txt)

# 5. strain count
cat floria_$S/contig_ploidy_info.tsv      # per contig; see pilot script step 5 for the per-genome roll-up
```

### Parameters for Illumina 150 bp PE (our data)

| flag | value | why |
|---|---|---|
| `-e` | `0.01` | CLI help: "short-reads, 0.01" (default = estimated from BAM, 66th-pct mismatch rate, min 0.01) |
| `-l` | default | 66th-pct read length, **minimum 500 bp** for short reads; docs: may scale to insert size if known |
| `--snp-count-filter` | `20` | default 100 skips contigs with <100 SNPs; our MAG scaffolds are ~50 kb median at 0.6–7 SNV/kb |
| `-d` | default 0.0005 | min SNP density per block |
| `-p` | default 5 | max strains tried per block |
| `-s` | default 2 | ploidy-sensitivity heuristic (1–3; raise only if counts look wrong) |
| `-m` | default 15 | primary MAPQ cutoff (minimap2 `sr` MAPQ ≤ 60) |
| `-t` | 8 | threads (default 10) |
| `--no-stop-heuristic` | off | docs: may suit accurate short reads; try as a sensitivity check only |
| `--ignore-monomorphic` | off | masks SNPs with MAF < `-e`; consider if lofreq calls many near-fixed sites |

Other flags (`floria -h`): `-n/--beam-solns` (10), `-X/--no-supp`, `-H/--hybrid`
(beta), `--output-reads`/`--gzip-reads` (per-haploset FASTQs), `--bin-by-cov`
(testing), `--extra-trimming`, `-G/--contigs`, `--supp-aln-dist-cutoff` (40000).

Runtime guidance from the paper: 24 Illumina gut samples phased in < 2 h total with
20 threads and 11 GB RAM; nanopore phasing < 25 min/sample on 8 CPUs. LoFreq on a
2.4 Mb genome at ~50× should be ~10 min with 8 threads. The pilot requests
8 CPU / 16 GB / 4 h for 5 samples sequentially.

## Pilot: *S. alvi_D* × 5 US samples (`01_floria_pilot.sbatch`, not run)

Genome `202006191520__22_sub` (GTDB r226 `s__Snodgrassella alvi_D`, 2,411,420 bp,
47 scaffolds). Samples = the 5 US samples with the highest inStrain `coverage`
for it (from `10c_profiles/*.IS/output/*_genome_info.tsv`; all US samples
>35× are *Thoracobombus*):

| sample | host | site | coverage | breadth | SNV_count | nucl_div | note |
|---|---|---|---|---|---|---|---|
| 202008210916 | *B. sonorus* | Pinaleños AZ | 52.9 | 0.93 | 3,310 | 0.0008 | |
| 202008210912 | *B. sonorus* | Pinaleños AZ | 51.2 | 0.95 | 17,350 | 0.0023 | high SNV → likely multi-strain |
| 202009160716 | *B. pensylvanicus* | Austin TX | 46.2 | 0.94 | 4,552 | 0.0010 | |
| 202006191451 | *B. fervidus* | Showalter Mtn UT | 38.9 | 1.00 | 1,466 | 0.0004 | |
| 202006191520 | *B. fervidus* | Showalter Mtn UT | 38.7 | 1.00 | 1,475 | 0.0005 | MAG's source sample → expect ~1 strain (control) |

(NV008, Colombia, has 132× but was excluded: Colombian samples carry the novel
*Snodgrassella* clades at 79–91 % ANI that cross-map.) Next-best US:
202006130802 (38.0×), 202008210927 (36.5×), 202008280737 (35.1×, 17k SNVs).

Run: `cd /dfs10/hammert-lab/nvillabo/Ch2/work_meta/13_floria && sbatch --parsable 01_floria_pilot.sbatch`
(scp the script there first). Check `pilot_salviD/pilot_summary.tsv`; sanity
expectations: 202006191520 ≈ 1, 202008210912 > 1, multiplicity ≥ 0.1 everywhere.

## Scaling up later
- Make it an array over samples (one task per BAM; do step 0 once beforehand).
- Loop over all 31 genomes per sample: one lofreq run on the *whole* BAM
  (`-l` = all scaffolds), one floria run on the whole BAM, then split
  `contig_ploidy_info.tsv` by genome via the STB file. Apply a coverage floor
  (≥ 10× inStrain coverage, breadth ≥ 0.5) before trusting a count.
- Compare with inStrain `nucl_diversity`/`SNV_count` and with Floria-PL's own
  summary approach (`workflow/scripts/floria_ploidy_table.py` joins contig length,
  depth and VCF allele frequencies to `contig_ploidy_info.tsv`).
