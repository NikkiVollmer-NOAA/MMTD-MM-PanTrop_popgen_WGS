#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=6
#SBATCH --mem=70G
#SBATCH --time=48:00:00
#SBATCH --job-name=angsd_auto_scaf
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-40%20      # tasks 1-20 = Satt_GOMxATL_ETP_158 scaffolds 1-20; tasks 21-40 = Satt_GOMxATL_154 scaffolds 1-20; 20 at a time

# Autosome-only, S. attenuata-only genotype likelihoods at the LD-pruned SNP set, one scaffold per task.
# Same ANGSD settings as angsd_autosomes_Satt.sh (= angsdPCA.sh + -minMapQ 20 -minQ 20) except:
#   - one scaffold per task (-r) instead of -rf, so the scaffolds run in parallel
#   - -doIBS / -doCov / -makeMatrix dropped (whole-genome matrices can't be joined from scaffolds; PCA will use PCAngsd)
# Per-scaffold outputs are joined afterwards with join_autosomes_Satt.sh.
# Rerun of failed tasks (1 Dec 2026): 14 tasks ran out of memory at 70G; resubmit only those, e.g.
#   sbatch --array=1,2,4,5,6,7,10,15,17,21,26,27,30,35 --partition=himem --mem=<N>G angsd_autosomes_Satt_byScaffold.sh

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
SNPLIST=$BASEDIR/ANGSDresults/GLF_2/ngsLD_25kb/AllScaffolds_snps.list   # already indexed
OUTDIR=$BASEDIR/ANGSDresults/GLF_2/autosomes
mkdir -p $OUTDIR/by_scaffold

if [ "$SLURM_ARRAY_TASK_ID" -le 20 ]; then SET=Satt_GOMxATL_ETP_158; N=$SLURM_ARRAY_TASK_ID
else SET=Satt_GOMxATL_154; N=$((SLURM_ARRAY_TASK_ID - 20)); fi
SCAF=HiC_scaffold_${N}
BAMS=$OUTDIR/bams_${SET}.txt
echo "Task $SLURM_ARRAY_TASK_ID: set $SET ($(wc -l < $BAMS) BAMs), $SCAF, start $(date)"

angsd -b $BAMS -anc $REF -out $OUTDIR/by_scaffold/${SET}_${SCAF} \
    -minMapQ 20 -minQ 20 \
    -GL 1 -doGlf 2 -doMajorMinor 3 -doMAF 1 -doPost 1 -doCounts 1 \
    -r ${SCAF}: -sites $SNPLIST -P 6
STATUS=$?

# Only report success if ANGSD exited cleanly AND wrote its completion line to the .arg file
if [ $STATUS -eq 0 ] && grep -q "ALL done" $OUTDIR/by_scaffold/${SET}_${SCAF}.arg; then
  echo "Finished $SET $SCAF: $(date)"
else
  echo "FAILED $SET $SCAF (angsd exit $STATUS): $(date)"
  exit 1
fi
