#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --job-name=mt_power
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-6           # 1-3 = complete mitogenome with ATL n = 9, 20, 50; 4-6 = CR500 with ATL n = 9, 20, 50

# mtDNA Step 6 power analysis (decided by NV, 2 Dec 2026): fastsimcoal2 simulations under the Morin et al. (2023)
# two-population model, at our sample sizes, tested with the same PHIst and chi2 permutation tests as Step 3.
# Run "python3 mtDNA_17_power.py validate" first (login node, about a minute); simulate only if it says ALL CHECKS PASSED.
# Each task loops over 16 scenarios x 200 simulated datasets (plus 50 large-sample datasets per scenario for the true PHIst).

module load bio/fastsimcoal/2.7.0.9
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate matplotlib-3.10.8      # python-3.13.1 has no numpy (2 Dec 2026)

OUT=/scratch2/nvollmer/analysis/mtDNA/power
mkdir -p $OUT
python3 /scratch2/nvollmer/scripts/mtDNA_17_power.py simulate $SLURM_ARRAY_TASK_ID $OUT
STATUS=$?
conda deactivate
exit $STATUS
