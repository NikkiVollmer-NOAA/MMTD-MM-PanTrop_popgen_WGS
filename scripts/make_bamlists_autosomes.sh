#!/bin/bash
# Build and check the BAM lists for the autosome-only ANGSD reruns.
#   bams_Satt_GOMxATL_154.txt : final GoM + ATL set (from Satt_GOMxATL_154.txt)
#   bams_Satt_GOMxATL_ETP_158.txt : the 154 + the 4 Eastern Tropical Pacific animals
# Run on the login node (quick). Nothing is overwritten except the two new lists.

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
OUTDIR=$BASEDIR/ANGSDresults/GLF_2/autosomes
mkdir -p $OUTDIR

# 154: copy the existing list, guaranteeing a final newline and no blank lines
sed -e '$a\' $BASEDIR/ANGSDresults/bcf/Satt_GOMxATL_154.txt | grep -v '^\s*$' > $OUTDIR/bams_Satt_GOMxATL_154.txt

# 158: the 154 plus the 4 Pacific animals
cp $OUTDIR/bams_Satt_GOMxATL_154.txt $OUTDIR/bams_Satt_GOMxATL_ETP_158.txt
for id in 1Satt003 1Satt004 1Satt005 1Satt006; do
  echo "$BASEDIR/${id}_clipped_realigned.bam" >> $OUTDIR/bams_Satt_GOMxATL_ETP_158.txt
done

# ---- checks ----
for f in bams_Satt_GOMxATL_154.txt bams_Satt_GOMxATL_ETP_158.txt; do
  L=$OUTDIR/$f
  echo "== $f"
  echo "  lines: $(wc -l < $L)   unique: $(sort -u $L | wc -l)"
  echo "  8Satt132 (should be 0): $(grep -c '/8Satt132_' $L)   8Satt133 (should be 1): $(grep -c '/8Satt133_' $L)"
  echo "  Pacific 1Satt003-006: $(grep -c '/1Satt00[3-6]_' $L)"
  echo "  missing BAMs: $(while read b; do [ -s "$b" ] || echo "$b"; done < $L | wc -l)"
  echo "  missing BAM indexes: $(while read b; do [ -s "$b.bai" ] || [ -s "${b%.bam}.bai" ] || echo "$b"; done < $L | wc -l)"
  echo "  non-S. attenuata names (Sfro/Slon, should be 0): $(grep -c -E '/(Sfro|1Slon|AJ|EH|OC|99[0-9]{3}ATL)' $L)"
  echo "  putative hybrids (should be 0): $(grep -c -E '/(9938GOM|Sfro066|Sfro080|Sfro166|94106GOM|99270ATL|D2BC075|D2BC122|Satt001|Satt002|Satt003|Satt005|Satt007)_' $L)"
done
echo "Expected: 154 lines / 154 unique / 0 / 1 / 0 Pacific; 158 lines / 158 unique / 0 / 1 / 4 Pacific; no missing files; 0 hybrids."
