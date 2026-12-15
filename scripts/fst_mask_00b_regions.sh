#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --partition=standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --job-name=fst_mask_regions
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# fst_mask_00b_regions.sh  (v1, 15 Dec 2026)
# Repeat-masked F_ST (record log section 5; decision 3 = both; NV 15 Dec: mask in both the 2D-SFS and the F_ST step,
# all 4 pairs). Builds the kept-region files for realSFS -sites, one per scaffold, exactly as tested in
# fst_mask_00_sites_test.sh (all three tests passed on HiC_scaffold_20, 15 Dec):
#   kept regions = scaffold minus rmask_autosomes.bed (bedtools complement), written as "chr start end" (1-based,
#   inclusive: BED start + 1, BED end) and indexed with "angsd sites index".
# Output: saf_autosomes/fst_rmask_regions/keep_HiC_scaffold_N_regions.txt (+ .idx/.bin), and a summary table.

module load bio/angsd/0.940
source /opt/bioinformatics/mambaforge/etc/profile.d/conda.sh
conda activate ddocent-2.9.8           # bedtools, as make_rmask_beagles.sh

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
MASK=/scratch2/nvollmer/analysis/repeatfilter/rmask_autosomes.bed
GENOME=/scratch2/nvollmer/psmc/mappability/genome.txt
O=$SAF/fst_rmask_regions; mkdir -p $O; cd $O || exit 1
for f in $MASK $GENOME; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done

printf "scaffold\tlength\tmasked_bp\tkept_bp\tkept_regions\n" > keep_summary.tsv
for N in $(seq 1 20); do
  SC=HiC_scaffold_${N}
  awk -v s=$SC 'BEGIN{OFS="\t"} $1==s {print $1, $2}' $GENOME > g.tmp
  [ "$(grep -c . g.tmp)" -eq 1 ] || { echo "ERROR: $SC not (once) in $GENOME"; exit 1; }
  awk -v s=$SC '$1==s' $MASK | cut -f1-3 | sort -k1,1 -k2,2n > m.tmp
  bedtools complement -i m.tmp -g g.tmp > k.tmp
  awk 'BEGIN{OFS="\t"} {print $1, $2 + 1, $3}' k.tmp > keep_${SC}_regions.txt
  angsd sites index keep_${SC}_regions.txt > keep_${SC}_index.log 2>&1 || { echo "ERROR: angsd sites index failed for $SC"; cat keep_${SC}_index.log; exit 1; }
  L=$(cut -f2 g.tmp); MB=$(awk '{s+=$3-$2} END{print s+0}' m.tmp); KB=$(awk '{s+=$3-$2} END{print s+0}' k.tmp)
  [ $((MB + KB)) -eq $L ] || { echo "ERROR: $SC masked + kept ($MB + $KB) != length $L"; exit 1; }
  printf "%s\t%s\t%s\t%s\t%s\n" $SC $L $MB $KB $(wc -l < k.tmp) >> keep_summary.tsv
done
rm -f g.tmp m.tmp k.tmp
awk 'NR>1 {l+=$2; m+=$3; k+=$4} END {printf "scaffolds 1-20: %d bp; masked %d (%.1f%%); kept %d (%.1f%%)\n", l, m, 100*m/l, k, 100*k/l}' keep_summary.tsv
echo "Finished: $(date)"
