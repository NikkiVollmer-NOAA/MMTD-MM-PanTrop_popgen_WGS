#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log/evaladmix
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --job-name=evaladmix_154   # CHANGED
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err

# Copy of evaladmix_autosomes_unrel150.sh (11 Dec 2026) for Satt_GOMxATL_154.
# Same settings; only the job name, paths and file pattern changed. The evaladmix folder holds the best run of each K:
# K1 rep2, K2 rep8, K3 rep3, K4 rep5, K5 rep5, K6 rep8, K7 rep5, K8 rep7, K9 rep9, K10 rep9 (K10: no major cluster, highest log-likelihood overall)   # CHANGED
# (CLUMPAK major cluster + highest log-likelihood.)

module load bio/evaladmix/0.962

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
NGSADMIX_DIR=$BASEDIR/ANGSDresults/GLF_2/autosomes/ngsadmix/Satt_GOMxATL_154/evaladmix                  # CHANGED
BEAGLE_FILE=$BASEDIR/ANGSDresults/GLF_2/autosomes/PCA_LDpruned_autosomes_Satt_GOMxATL_154.beagle.gz   # CHANGED

for fopt_file in $NGSADMIX_DIR/Satt_GOMxATL_154_*.fopt.gz    # CHANGED
do
    [ -e "$fopt_file" ] || continue
    echo "--- Processing file: $fopt_file ---"
    prefix="${fopt_file%.fopt.gz}"
    qopt_file="${prefix}.qopt"
    output_file="${prefix}_Evaladmix_output.corres.txt"
    evalAdmix -beagle $BEAGLE_FILE \
              -fname $fopt_file \
              -qname $qopt_file \
              -P 4 \
              -o $output_file
    echo "Finished. Output saved to: $output_file"
    echo "--------------------------------------"
done

echo "All evalAdmix runs complete."
