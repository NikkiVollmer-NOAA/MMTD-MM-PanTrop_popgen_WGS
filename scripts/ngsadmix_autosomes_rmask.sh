#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log/ngsadmix
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --job-name=ngsadmix_rmask
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-200%20     # tasks 1-100 = Satt_GOMxATL_154, 101-200 = Satt_GOMxATL_ETP_158, 201-300 = All190; K = 1-10 x 10 replicates each
#                             # 301-400 = Satt_GOMxATL_unrel_150 (main), 401-500 = Satt_GOMxATL_ETP_unrel_154
#                             # Later sets are submitted separately, e.g. sbatch --array=301-400%20 ngsadmix_autosomes_Satt.sh

# rmask copy (11 Dec 2026): input = repeat-filtered beagle files (make_rmask_beagles.sh), output = ngsadmix_rmask/<set>/; otherwise identical to ngsadmix_autosomes_Satt.sh.
# NGSadmix rerun on the autosome-only (HiC_scaffold_1-20), S. attenuata-only, correctly formatted beagle files.
# Settings exactly as the original ngsadmix.sh / ngsadmix_NoX.sh: K = 1-10, 10 replicates, -P 4, -maxiter 10000,
# seed = task number within the set (1-100), so replicate seeds match the originals.
# Only the input (and output names) differ. The 158 set (with the 4 Pacific animals) is for the 7Satt016 check (K = 2).
# Tasks 201-300 (added 2 Dec 2026, NV decision: fully identical methods): all 190 samples, from the rebuilt
# PCA_LDpruned_autosomes_All190.beagle.gz (same ANGSD settings as the S. attenuata sets). This replaces the earlier
# all-species NGSadmix run, which used the original 190-sample file (ANGSD default read filters).
# Tasks 301-500 (added 2 Dec 2026): unrelated subsets from subset_beagle_unrelated.sh (one animal per related group).

module load bio/ngsadmix/32

DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
if   [ "$SLURM_ARRAY_TASK_ID" -le 100 ]; then SET=Satt_GOMxATL_154;     T=$SLURM_ARRAY_TASK_ID
elif [ "$SLURM_ARRAY_TASK_ID" -le 200 ]; then SET=Satt_GOMxATL_ETP_158; T=$((SLURM_ARRAY_TASK_ID - 100))
elif [ "$SLURM_ARRAY_TASK_ID" -le 300 ]; then SET=All190;               T=$((SLURM_ARRAY_TASK_ID - 200))
elif [ "$SLURM_ARRAY_TASK_ID" -le 400 ]; then SET=Satt_GOMxATL_unrel_150; T=$((SLURM_ARRAY_TASK_ID - 300))
else                                          SET=Satt_GOMxATL_ETP_unrel_154; T=$((SLURM_ARRAY_TASK_ID - 400)); fi
BEAGLE=$DIR/PCA_LDpruned_autosomes_rmask_${SET}.beagle.gz
[ -s "$BEAGLE" ] || { echo "ERROR: $BEAGLE missing or empty (All190: run the join first; unrel sets: run subset_beagle_unrelated.sh first)"; exit 1; }
OUT=$DIR/ngsadmix_rmask/$SET
mkdir -p $OUT

REPS_PER_K=10
K_VALUE=$(( (T - 1) / REPS_PER_K + 1 ))      # 1..10
REP_NUM=$(( (T - 1) % REPS_PER_K + 1 ))      # 1..10
SEED=$T                                      # 1..100, as in the original scripts

echo "Set $SET: K = $K_VALUE, replicate = $REP_NUM, seed = $SEED, start $(date)"
NGSadmix -likes "$BEAGLE" \
         -K $K_VALUE \
         -P 4 \
         -maxiter 10000 \
         -seed $SEED \
         -o "$OUT/${SET}_K${K_VALUE}_rep${REP_NUM}"
STATUS=$?
echo "Finished $SET K = $K_VALUE rep = $REP_NUM: exit $STATUS, $(date)"
exit $STATUS
