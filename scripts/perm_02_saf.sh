#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=6
#SBATCH --mem=70G
#SBATCH --time=48:00:00
#SBATCH --job-name=perm_saf
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-20
# perm_02_saf.sh  (v1, 15 Dec 2026)
# Permutation test of GoM vs ATL F_ST (record log section 5), step 2: SAFs for the random draws of perm_01_draws.R.
# ANGSD command identical to angsd_saf_autosomes.sh (-dosaf 1 -gl 1, reference as -anc, -minMapQ 20 -minQ 20,
# -doCounts 1, -minInd = 50% of the group); only the BAM lists (draw_NN_A8.txt / draw_NN_B142.txt) and outputs differ.
# Group A (8 animals) uses -minInd 4 as ATL8, group B (142) -minInd 71 as GoM142. Scaffolds 1 and 10 only.
# Argument: the group, A or B. Tasks per group: task = 2*(draw-1) + j, j = 1 for HiC_scaffold_1, 2 for HiC_scaffold_10;
# so draws 1-10 = tasks 1-20, draws 11-20 = tasks 21-40, ... draws 91-99 = tasks 181-198.
# A task whose output is already complete ("ALL done" in its .arg and the .saf.idx present) is skipped.
# Submit one batch of 10 draws (example: batch 1). Group B as the GoM142 SAF runs (MaxRSS 72-74 GB, 4.4-7.1 h):
#   sbatch --array=1-20 --partition=himem --mem=100G perm_02_saf.sh B
#   sbatch --array=1-20 perm_02_saf.sh A                                  # standard, 70G, as ATL8
# Output: ANGSDresults/saf_autosomes/perm_auto/saf/draw_NN/{A8,B142}_HiC_scaffold_N.saf.*

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
PERM=$BASEDIR/ANGSDresults/saf_autosomes/perm_auto

GRP=$1
case $GRP in
  A) LAB=A8;   MI=4;  NEXP=8 ;;
  B) LAB=B142; MI=71; NEXP=142 ;;
  *) echo "ERROR: give the group as argument: A or B"; exit 1 ;;
esac
T=$SLURM_ARRAY_TASK_ID
D=$(( (T - 1) / 2 + 1 )); J=$(( (T - 1) % 2 + 1 ))
SCAFS=(HiC_scaffold_1 HiC_scaffold_10); SCAF=${SCAFS[$((J - 1))]}
DD=$(printf "%02d" $D)
[ "$D" -ge 1 ] && [ "$D" -le 99 ] || { echo "ERROR: task $T gives draw $D (must be 1-99)"; exit 1; }
BAMS=$PERM/draws/draw_${DD}_${LAB}.txt
[ -s "$BAMS" ] || { echo "ERROR: $BAMS missing (run perm_01_draws.R first)"; exit 1; }
[ "$(grep -c . $BAMS)" -eq $NEXP ] || { echo "ERROR: $BAMS does not have $NEXP BAMs"; exit 1; }
O=$PERM/saf/draw_${DD}; mkdir -p $O
PFX=$O/${LAB}_${SCAF}

if [ -s $PFX.saf.idx ] && grep -q "ALL done" $PFX.arg 2>/dev/null; then
  echo "SKIPPED draw $DD $LAB $SCAF: already complete: $(date)"; exit 0
fi
echo "Task $T: draw $DD group $LAB ($NEXP BAMs), $SCAF, -minInd $MI, start $(date)"

angsd -b $BAMS -anc $REF -out $PFX \
    -minMapQ 20 -minQ 20 -doCounts 1 -minInd $MI \
    -dosaf 1 -gl 1 \
    -r ${SCAF}: -P 6
STATUS=$?

if [ $STATUS -eq 0 ] && grep -q "ALL done" $PFX.arg; then
  echo "Finished draw $DD $LAB $SCAF: $(date)"
else
  echo "FAILED draw $DD $LAB $SCAF (angsd exit $STATUS): $(date)"
  exit 1
fi
