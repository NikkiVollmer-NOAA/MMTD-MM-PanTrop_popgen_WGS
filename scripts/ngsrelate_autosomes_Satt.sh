#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log/ngsrelate
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --job-name=ngsrelate_auto
#SBATCH --array=1-2          # 1 = Satt_GOMxATL_154 (main), 2 = Satt_GOMxATL_ETP_158 (with the 4 Pacific animals)
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err

# ngsRelate rerun on the autosome-only (HiC_scaffold_1-20), S. attenuata-only, correctly formatted beagle files.
# Same settings as the original scripts/ngsrelate.sh; only the inputs differ:
#   - beagle:      PCA_LDpruned_autosomes_<SET>.beagle.gz (joined and checked 2 Dec 2026)
#   - frequencies: knownEM column of the matching .mafs.gz, i.e. estimated from THIS set's animals
#                  (the original used frequencies from all 190 samples)
#   - IDs:         from the BAM list, in beagle column order (-z), so output rows carry animal names

module load bio/ngsrelate

DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then SET=Satt_GOMxATL_154; else SET=Satt_GOMxATL_ETP_158; fi
BEAGLE=$DIR/PCA_LDpruned_autosomes_${SET}.beagle.gz
MAFS=$DIR/PCA_LDpruned_autosomes_${SET}.mafs.gz
OUT=$DIR/ngsrelate
mkdir -p $OUT
FREQ=$OUT/${SET}.freq
IDS=$OUT/${SET}.ids

# IDs in BAM-list order (= beagle column order)
sed 's#.*/##; s/_clipped_realigned\.bam.*//' $DIR/bams_${SET}.txt | tr -d '\r' | grep -v '^$' > $IDS
N=$(wc -l < $IDS)

# frequencies: find the knownEM column by name, one value per site, same order as the beagle
COL=$(zcat $MAFS | head -1 | tr '\t' '\n' | grep -n -x 'knownEM' | cut -d: -f1)
[ -n "$COL" ] || { echo "ERROR: no knownEM column in $MAFS"; exit 1; }
zcat $MAFS | tail -n +2 | cut -f $COL > $FREQ

# checks before running
NB=$(zcat $BEAGLE | tail -n +2 | wc -l)
NF=$(wc -l < $FREQ)
HF=$(zcat $BEAGLE | head -1 | awk -F'\t' '{print NF}')
echo "set $SET: individuals $N (beagle header fields $HF, expected $((3 + 3*N))); sites beagle $NB, freq $NF"
[ "$HF" -eq $((3 + 3*N)) ] && [ "$NB" -eq "$NF" ] || { echo "ERROR: input mismatch, not running"; exit 1; }
echo "frequency range: $(sort -g $FREQ | head -1) to $(sort -g $FREQ | tail -1)"

ngsrelate -G $BEAGLE -n $N -f $FREQ -z $IDS -p 4 -O $OUT/ngsrelate_autosomes_${SET}
echo "exit status: $?"
