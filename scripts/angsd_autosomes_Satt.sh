#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=himem
#SBATCH --cpus-per-task=6
#SBATCH --mem=200G
#SBATCH --time=7-00
#SBATCH --job-name=angsd_auto_Satt
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-2          # 1 = 158 animals (incl. Pacific), 2 = 154 animals (GoM + ATL)

# Autosome-only, S. attenuata-only genotype likelihoods at the LD-pruned SNP set.
# Same command as angsdPCA.sh except:
#   - BAM list: 158 or 154 S. attenuata (not all 190 samples)
#   - -rf autosomes_1-20.txt (was chrs.txt = scaffolds 1-21, i.e. incl. the X)
#   - -minMapQ 20 -minQ 20 (same read filters as SNP discovery in angsdPCAall.sh)
#   - -P 6 threads; new output folder and names (nothing is overwritten)

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
SNPLIST=$BASEDIR/ANGSDresults/GLF_2/ngsLD_25kb/AllScaffolds_snps.list   # already indexed by angsdPCA.sh
RF=$BASEDIR/ANGSDresults/regions/autosomes_1-20.txt
OUTDIR=$BASEDIR/ANGSDresults/GLF_2/autosomes

if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then SET=Satt_GOMxATL_ETP_158; else SET=Satt_GOMxATL_154; fi
BAMS=$OUTDIR/bams_${SET}.txt
echo "Set: $SET   BAMs: $(wc -l < $BAMS)   start: $(date)"

angsd -b $BAMS -anc $REF -out $OUTDIR/PCA_LDpruned_autosomes_${SET} \
    -minMapQ 20 -minQ 20 \
    -GL 1 -doGlf 2 -doMajorMinor 3 -doMAF 1 -doPost 1 -doIBS 1 -doCounts 1 -doCov 1 -makeMatrix 1 \
    -rf $RF -sites $SNPLIST -P 6

echo "Finished $SET: $(date)"
