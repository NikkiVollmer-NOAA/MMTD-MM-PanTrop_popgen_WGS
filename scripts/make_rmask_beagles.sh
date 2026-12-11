#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --job-name=rmask_beagles
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# Repeat-filtered SNP set (decision 3 = option D, staged; NV, 11 Dec 2026).
# 1. Combined mask on scaffolds 1-20 = RepeatMasker repeats (psmc/repeats/repeats_combined.bed; -species cetacea, -nolow)
#    + low-mappability regions (psmc/mappability/low_mappability_mask.bed)
#    + all BLAST hits of the 88-bp library-enriched element (repeatfilter/hotspot88_hits.tsv, e <= 1e-5, 328 hits),
#      each extended by 150 bp on both sides (one read length).
# 2. SNPs of the LD-pruned autosomal set inside the mask are removed (marker = scaffold_position).
# 3. The beagle and mafs files of every set are filtered to the kept SNPs; new files carry "_rmask" in the name
#    (PCA_LDpruned_autosomes_rmask_<set>.beagle.gz / .mafs.gz). The original files are not changed.
# 4. Checks per set: animals, kept-SNP count, fields per line, empty first fields, beagle/mafs marker agreement.

set -uo pipefail
source /opt/bioinformatics/mambaforge/etc/profile.d/conda.sh
conda activate ddocent-2.9.8           # bedtools

A=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
RF=/scratch2/nvollmer/analysis/repeatfilter
REP=/scratch2/nvollmer/psmc/repeats/repeats_combined.bed
MAP=/scratch2/nvollmer/psmc/mappability/low_mappability_mask.bed
GENOME=/scratch2/nvollmer/psmc/mappability/genome.txt
HITS=$RF/hotspot88_hits.tsv
FLANK=150
SETS="Satt_GOMxATL_154 Satt_GOMxATL_ETP_158 Satt_GOMxATL_unrel_150 Satt_GOMxATL_ETP_unrel_154 All190"
AUTO='^HiC_scaffold_([1-9]|1[0-9]|20)$'
cd $RF

for f in $REP $MAP $GENOME $HITS; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
echo "start $(date)"

# ---- 1. mask ----
awk -v OFS='\t' '{s = ($2 < $3 ? $2 : $3); e = ($2 < $3 ? $3 : $2); print $1, s - 1, e}' $HITS | sort -k1,1 -k2,2n \
  | bedtools slop -i stdin -g $GENOME -b $FLANK | awk -v a="$AUTO" '$1 ~ a' > hotspot88_flank${FLANK}_auto.bed
cut -f1-3 $REP | awk -v a="$AUTO" '$1 ~ a' > rep_auto.bed
cut -f1-3 $MAP | awk -v a="$AUTO" '$1 ~ a' > lowmap_auto.bed
cat rep_auto.bed lowmap_auto.bed hotspot88_flank${FLANK}_auto.bed | sort -k1,1 -k2,2n | bedtools merge > rmask_autosomes.bed
bp() { awk '{s += $3 - $2} END {printf "%.1f Mb", s/1e6}' "$1"; }
echo "== mask on scaffolds 1-20: repeats $(bp rep_auto.bed); low mappability $(bp lowmap_auto.bed); element copies $(wc -l < hotspot88_flank${FLANK}_auto.bed) intervals, $(bp hotspot88_flank${FLANK}_auto.bed); combined (merged) $(bp rmask_autosomes.bed)"

# ---- 2. SNPs kept ----
zcat $A/PCA_LDpruned_autosomes_Satt_GOMxATL_154.mafs.gz | awk -v OFS='\t' 'NR>1 {print $1, $2-1, $2, $1"_"$2}' > snps_auto.bed
N=$(wc -l < snps_auto.bed)
for b in rep_auto lowmap_auto hotspot88_flank${FLANK}_auto; do
  echo "   SNPs in $b: $(bedtools intersect -u -a snps_auto.bed -b $b.bed | wc -l)"
done
bedtools intersect -v -a snps_auto.bed -b rmask_autosomes.bed | cut -f4 > keep_markers_rmask.txt
K=$(wc -l < keep_markers_rmask.txt)
echo "== SNPs: $N in, $((N - K)) in the mask, $K kept"
echo "   kept per scaffold:"; sed 's/_[0-9]*$//' keep_markers_rmask.txt | uniq -c | awk '{printf "     %s %s\n", $2, $1}'

# ---- 3-4. filter and check each set ----
for S in $SETS; do
  echo "===== $S"
  IN=$A/PCA_LDpruned_autosomes_${S}; OUT=$A/PCA_LDpruned_autosomes_rmask_${S}
  [ -s $IN.beagle.gz ] || { echo "  MISSING $IN.beagle.gz, skipped"; continue; }
  zcat $IN.beagle.gz | awk -F'\t' 'NR==FNR {k[$1] = 1; next} FNR==1 || ($1 in k)' keep_markers_rmask.txt - | gzip > $OUT.beagle.gz
  n=$(( ($(zcat $OUT.beagle.gz | head -1 | awk -F'\t' '{print NF}') - 3) / 3 ))
  echo "  animals: $n"
  echo "  field counts (count fields): $(zcat $OUT.beagle.gz | awk -F'\t' '{print NF}' | sort | uniq -c | tr '\n' ' ')"
  echo "  data lines with empty first field (should be 0): $(zcat $OUT.beagle.gz | tail -n +2 | awk -F'\t' '$1==""' | wc -l)"
  nb=$(zcat $OUT.beagle.gz | tail -n +2 | wc -l); echo "  beagle sites: $nb (expected $K)"
  if [ -s $IN.mafs.gz ]; then
    zcat $IN.mafs.gz | awk -F'\t' 'NR==FNR {k[$1] = 1; next} FNR==1 || (($1"_"$2) in k)' keep_markers_rmask.txt - | gzip > $OUT.mafs.gz
    nm=$(zcat $OUT.mafs.gz | tail -n +2 | wc -l)
    mm=$(paste <(zcat $OUT.beagle.gz | tail -n +2 | cut -f1) <(zcat $OUT.mafs.gz | tail -n +2 | awk -F'\t' '{print $1"_"$2}') | awk '$1 != $2' | wc -l)
    echo "  mafs sites: $nm (expected $K); beagle/mafs marker mismatches (should be 0): $mm"
  else
    echo "  no mafs file for this set (beagle only)"
  fi
done
echo "done $(date)"
