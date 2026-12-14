#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=medmem
#SBATCH --mem=120G
#SBATCH --time=7-00
#SBATCH --job-name=realign_array
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-7  # Adjust based on total number of batches needed = 190 bams/30batches = 6.33 rounded up =7

## How the 190 realigned BAMs were actually made (recorded 14 Dec 2026, code review R2.5):
##  realignment was run in several rounds with this design but different batch sizes and folders:
##  batches 1-3 of ~30 BAMs (3 Jun 2025), batches 4-40 of 1-4 BAMs (5 and 17 Jun 2025; reruns),
##  then batches 41-48 of 8 BAMs from hand-made lists in analysis/Clipped/Clipped/Re_realign (Jul 2025;
##  --mem=40G, -Xmx38g). All 190 BAM headers carry the identical IndelRealigner command line
##  (targetIntervals=.../Clipped/intervals/concat.intervals, consensusDeterminationModel=USE_READS,
##  nWayOut=_realigned.bam, all other settings default), so the rounds are equivalent.
##  This script is the general, runnable version of that design.

##first tried doing this realignment across all bams at once (see realign_realign_allbams.sh) but it timed out and would end up taking many weeks. So created this code
## which does the bams in batches

cd /scratch2/nvollmer/analysis/Clipped

GATK=~/bin/GenomeAnalysisTK.jar
BASEDIR=/scratch2/nvollmer/analysis/Clipped
BAMLIST=/scratch2/nvollmer/analysis/Clipped/bam_list.list
REFERENCE=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
BATCH_SIZE=30 # change to whatever makes sense. Will need to agree with the number of arrays.

# grab lines from your bamlist
START_LINE=$(( (SLURM_ARRAY_TASK_ID - 1) * BATCH_SIZE + 1 ))
END_LINE=$(( SLURM_ARRAY_TASK_ID * BATCH_SIZE ))

# make the bam list
BATCH_BAMLIST="$BASEDIR/batch_${SLURM_ARRAY_TASK_ID}_bams.list"   # full path: the script changes folder before GATK reads it
sed -n "${START_LINE},${END_LINE}p" $BAMLIST > $BATCH_BAMLIST

echo "running batch ${SLURM_ARRAY_TASK_ID}"

cd /scratch2/nvollmer/analysis/realign

# the concat.intervals file must already exist; if BASEDIR is changed above, check that this path still reaches it
java -Xmx96g -jar $GATK \
   -T IndelRealigner \
   -R $REFERENCE \
   -I $BATCH_BAMLIST \
   -targetIntervals $BASEDIR'/intervals/concat.intervals' \
   --consensusDeterminationModel USE_READS  \
   --nWayOut _realigned.bam
