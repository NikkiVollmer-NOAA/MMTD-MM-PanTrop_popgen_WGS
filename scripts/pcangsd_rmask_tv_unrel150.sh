#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --job-name=pcangsd_rmask_tv
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# Diagnostic (11 Dec 2026): repeat-masked unrel_150 beagle, transversions only (drops A<->G and C<->T, i.e. DNA-damage-type changes).
# Beagle allele codes 0-3 = A,C,G,T; a transversion is a pair whose codes add up to an odd number. Then PCAngsd, same settings as pcangsd_autosomes_rmask.sh.
module load bio/pcangsd/1.36.4
DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
IN=$DIR/PCA_LDpruned_autosomes_rmask_Satt_GOMxATL_unrel_150.beagle.gz
TV=$DIR/PCA_LDpruned_autosomes_rmask_tv_Satt_GOMxATL_unrel_150.beagle.gz
zcat $IN | awk -F'\t' 'NR==1 || ($2+$3)%2==1' | gzip > $TV
echo "sites in: $(zcat $IN | tail -n +2 | wc -l)   transversions kept: $(zcat $TV | tail -n +2 | wc -l)"
echo "field counts:"; zcat $TV | awk -F'\t' '{print NF}' | sort | uniq -c
pcangsd -b "$TV" -o "$DIR/pcangsd/pcangsd_autosomes_rmask_tv_Satt_GOMxATL_unrel_150" -t $SLURM_CPUS_PER_TASK
echo "exit $?  $(date)"
