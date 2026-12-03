#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --job-name=mt_neutral
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# mtDNA Step 9 (decided by NV, 3 Dec 2026): Tajima's D, Fu's Fs, R2, mismatch distribution and raggedness,
# each against 1,000 constant-size coalescent simulations (fastsimcoal2), for GoM (145), all 154 and lineage A1,
# complete mitogenome and CR500. Needs mtDNA_17_power.py in the same scripts folder, and mtDNA_lineages_158.csv
# in /scratch2/nvollmer/analysis/mtDNA/datasets/.

module load bio/fastsimcoal/2.7.0.9
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate matplotlib-3.10.8

python3 /scratch2/nvollmer/scripts/mtDNA_20_neutrality.py /scratch2/nvollmer/analysis/mtDNA/neutrality
STATUS=$?
conda deactivate
exit $STATUS
