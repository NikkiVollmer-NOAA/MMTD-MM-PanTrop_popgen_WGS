#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --job-name=subset_unrel
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# Unrelated subsets of the autosome-only beagle files (decision 2 Dec 2026, NV).
# In the PCAngsd PCA of the 154 set, PC1 was driven by the near-cousin group 8Satt152/154/168/171 and PC3 by the
# same-day ATL pair 7Satt013/014. One animal per related group is kept (the one with the highest mean depth:
# 8Satt154 15.9x, 7Satt014 41.1x), so 8Satt152, 8Satt168, 8Satt171 and 7Satt013 are dropped.
#   Satt_GOMxATL_154     -> Satt_GOMxATL_unrel_150
#   Satt_GOMxATL_ETP_158 -> Satt_GOMxATL_ETP_unrel_154
# No new ANGSD run: the genotype likelihoods of the remaining animals are copied unchanged; only columns are removed.
# Beagle layout: marker allele1 allele2, then 3 columns per individual, in BAM-list order.

DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
DROP="8Satt152 8Satt168 8Satt171 7Satt013"
cd $DIR || exit 1

for PAIR in "Satt_GOMxATL_154:Satt_GOMxATL_unrel_150" "Satt_GOMxATL_ETP_158:Satt_GOMxATL_ETP_unrel_154"; do
  SRC=${PAIR%%:*}; NEW=${PAIR##*:}
  echo "=== $SRC -> $NEW  ($(date))"
  grep . bams_${SRC}.txt > tmp_bams_${SRC}.txt                      # non-empty lines only
  N_OLD=$(wc -l < tmp_bams_${SRC}.txt)

  # 0-based positions of the animals to keep, and check each dropped animal is found exactly once
  for id in $DROP; do
    n=$(grep -c "/${id}_clipped_realigned\.bam$" tmp_bams_${SRC}.txt)
    [ "$n" -eq 1 ] || { echo "ERROR: $id found $n times in bams_${SRC}.txt"; exit 1; }
  done
  KEEP=$(awk -v drop="$DROP" 'BEGIN{split(drop,d," "); for(i in d) D[d[i]]=1}
         {id=$0; sub(/.*\//,"",id); sub(/_clipped_realigned\.bam$/,"",id); if(!(id in D)) printf "%s%d", (c++?",":""), NR-1}' tmp_bams_${SRC}.txt)
  awk -v drop="$DROP" 'BEGIN{split(drop,d," "); for(i in d) D[d[i]]=1}
       {id=$0; sub(/.*\//,"",id); sub(/_clipped_realigned\.bam$/,"",id); if(!(id in D)) print}' tmp_bams_${SRC}.txt > bams_${NEW}.txt
  N_NEW=$(wc -l < bams_${NEW}.txt)
  echo "BAMs: $N_OLD -> $N_NEW"
  [ "$N_NEW" -eq $((N_OLD - 4)) ] || { echo "ERROR: expected $((N_OLD - 4)) animals"; exit 1; }

  # cut the beagle: keep the 3 marker columns + the 3 columns of each kept animal; renumber the header (Ind0, Ind1, ...)
  zcat PCA_LDpruned_autosomes_${SRC}.beagle.gz | awk -v keep="$KEEP" -v nold=$N_OLD 'BEGIN{OFS="\t"; n=split(keep,k,",")}
    NF != 3 + 3*nold {print "ERROR: line " NR " has " NF " fields" > "/dev/stderr"; exit 1}
    { out=$1 OFS $2 OFS $3
      for (j=1; j<=n; j++) { c = 4 + 3*k[j]
        if (NR == 1) { h = "Ind" (j-1); out = out OFS h OFS h OFS h }
        else          out = out OFS $c OFS $(c+1) OFS $(c+2) }
      print out }' | gzip > PCA_LDpruned_autosomes_${NEW}.beagle.gz
  [ "${PIPESTATUS[1]}" -eq 0 ] || { echo "ERROR: awk failed for $SRC"; exit 1; }

  # checks: same number of lines as the source; every line has 3 + 3*N_NEW fields
  L_OLD=$(zcat PCA_LDpruned_autosomes_${SRC}.beagle.gz | wc -l)
  L_NEW=$(zcat PCA_LDpruned_autosomes_${NEW}.beagle.gz | wc -l)
  BAD=$(zcat PCA_LDpruned_autosomes_${NEW}.beagle.gz | awk -v nf=$((3 + 3*N_NEW)) 'NF != nf' | wc -l)
  echo "Lines (header + sites): $L_OLD -> $L_NEW; lines with wrong field count: $BAD"
  [ "$L_OLD" -eq "$L_NEW" ] && [ "$BAD" -eq 0 ] || { echo "ERROR: check failed for $NEW"; exit 1; }
  rm tmp_bams_${SRC}.txt
  ls -lh PCA_LDpruned_autosomes_${NEW}.beagle.gz bams_${NEW}.txt
done
echo "All done $(date)"
