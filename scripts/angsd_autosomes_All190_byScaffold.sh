#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=himem
#SBATCH --cpus-per-task=6
#SBATCH --mem=250G
#SBATCH --time=48:00:00
#SBATCH --job-name=angsd_auto_all190
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-20%16      # one task per autosomal scaffold (HiC_scaffold_1-20); himem: 4 nodes x 4 tasks

# All 190 samples (all species, incl. hybrids), autosome-only genotype likelihoods at the LD-pruned SNP set,
# one scaffold per task. Decision 2 Dec 2026 (NV): fully identical methods for every nuclear dataset, so the
# all-species input is rebuilt with EXACTLY the same ANGSD command as the S. attenuata sets
# (angsd_autosomes_Satt_byScaffold.sh: angsdPCA.sh settings + -minMapQ 20 -minQ 20), only the BAM list differs.
# It replaces the original 190-sample file (angsdPCA.sh, ANGSD default read filters) for the all-species PCA and NGSadmix.
# Memory: on himem with 250G from the start (the 154/158 sets needed up to ~200G on the largest scaffolds).
# Joined afterwards with: bash join_autosomes_Satt.sh All190

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
SNPLIST=$BASEDIR/ANGSDresults/GLF_2/ngsLD_25kb/AllScaffolds_snps.list   # already indexed
OUTDIR=$BASEDIR/ANGSDresults/GLF_2/autosomes
mkdir -p $OUTDIR/by_scaffold

SET=All190
BAMS=$OUTDIR/bams_${SET}.txt                  # copy of $BASEDIR/ANGSD_bams.txt (original sample order)
N=$SLURM_ARRAY_TASK_ID
SCAF=HiC_scaffold_${N}
NBAM=$(grep -c . $BAMS)                       # counts non-empty lines; wc -l misses a last line with no newline
[ "$NBAM" -eq 190 ] || { echo "ERROR: $BAMS lists $NBAM BAMs, expected 190"; exit 1; }
echo "Task $SLURM_ARRAY_TASK_ID: set $SET ($NBAM BAMs), $SCAF, start $(date)"

angsd -b $BAMS -anc $REF -out $OUTDIR/by_scaffold/${SET}_${SCAF} \
    -minMapQ 20 -minQ 20 \
    -GL 1 -doGlf 2 -doMajorMinor 3 -doMAF 1 -doPost 1 -doCounts 1 \
    -r ${SCAF}: -sites $SNPLIST -P 6
STATUS=$?

if [ $STATUS -eq 0 ] && grep -q "ALL done" $OUTDIR/by_scaffold/${SET}_${SCAF}.arg; then
  echo "Finished $SET $SCAF: $(date)"
else
  echo "FAILED $SET $SCAF (angsd exit $STATUS): $(date)"
  exit 1
fi
