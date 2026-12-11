#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --job-name=pcangsd_rmask
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-3          # 1 = Satt_GOMxATL_154, 2 = Satt_GOMxATL_ETP_158 (+ 4 Pacific), 3 = all 190 samples (all species),
#                             # 4 = Satt_GOMxATL_unrel_150 (main), 5 = Satt_GOMxATL_ETP_unrel_154; submit with --array=<task numbers>

# rmask copy (11 Dec 2026): inputs/outputs = repeat-filtered beagle files (make_rmask_beagles.sh); otherwise identical to pcangsd_autosomes_Satt.sh.
# PCAngsd on the autosome-only (HiC_scaffold_1-20), correctly formatted beagle files: the two S. attenuata sets, and
# (task 3) all 190 samples, so every PCA in the paper uses the same method (decision 2 Dec 2026).
# Task 3 input = PCA_LDpruned_autosomes_All190.beagle.gz, rebuilt with the same ANGSD settings as the S. attenuata sets
# (angsd_autosomes_All190_byScaffold.sh + join_autosomes_Satt.sh All190), so all three PCAs have identical inputs.
# Tasks 4-5 (added 2 Dec 2026): one animal per related group (subset_beagle_unrelated.sh; drops 8Satt152, 8Satt168,
# 8Satt171, 7Satt013), because in the full 154 set PC1 was the near-cousin group and PC3 the 7Satt013/014 pair.
# PCAngsd defaults kept (MAF filter 0.05; number of PCs used for the individual allele frequencies chosen by
# PCAngsd's MAP test). Output: <prefix>.cov (covariance matrix) for the PCA in R, plus the log.
# SEDNA module bio/pcangsd/1.36.4 (the default; 0.99 also exists but has the old python command line).

module load bio/pcangsd/1.36.4

DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
case $SLURM_ARRAY_TASK_ID in
  1) SET=Satt_GOMxATL_154;     BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz ;;
  2) SET=Satt_GOMxATL_ETP_158; BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz ;;
  3) SET=All190;               BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz ;;
  4) SET=Satt_GOMxATL_unrel_150;     BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz ;;
  5) SET=Satt_GOMxATL_ETP_unrel_154; BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz ;;
  *) echo "ERROR: no set for task $SLURM_ARRAY_TASK_ID"; exit 1 ;;
esac
[ -s "$BEAGLE" ] || { echo "ERROR: missing $BEAGLE"; exit 1; }
echo "input: $BEAGLE ($(zcat $BEAGLE | head -1 | awk -F'\t' '{print (NF-3)/3}') individuals)"
OUT=$DIR/pcangsd
mkdir -p $OUT

command -v pcangsd >/dev/null || { echo "ERROR: pcangsd not found after module load"; exit 1; }
pcangsd --version 2>&1 | head -2

echo "Set $SET: start $(date)"
pcangsd -b "$BEAGLE" -o "$OUT/pcangsd_autosomes_rmask_${SET}" -t $SLURM_CPUS_PER_TASK
STATUS=$?
echo "Finished $SET: exit $STATUS, $(date)"
exit $STATUS
