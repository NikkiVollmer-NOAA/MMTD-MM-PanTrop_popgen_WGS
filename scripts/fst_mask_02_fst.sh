#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --job-name=fst_mask_fst
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=61-80
# fst_mask_02_fst.sh  (v1, 15 Dec 2026)
# REPEAT-MASKED copy of fst_auto_02_fst.sh (v2). Identical except (lines marked # MASK): realSFS fst index with
# -sites fst_rmask_regions/keep_<scaffold>_regions.txt (the same kept regions as the masked 2D-SFS), folder
# fst_auto_rmask/, job name fst_mask_fst, and check (a) reads the fst_mask_2dsfs.*.out logs of fst_mask_01.
# Global value and CI: fst_auto_03_global_jackknife.R with the folder fst_auto_rmask as argument (unchanged script).
# Submit as fst_auto_02:  sbatch --array=61-80 fst_mask_02_fst.sh ;  sbatch --array=1-60%20 fst_mask_02_fst.sh
# ---- header of fst_auto_02_fst.sh v2 follows ----
# fst_auto_02_fst.sh  (v2, 15 Dec 2026; v1 14 Dec)
# v2 (no change to the analysis):
#   (a) a scaffold's .mlines is used only if a fst_auto_2dsfs.*.out log has "Finished <pair> <scaffold>: K chunk line(s)"
#       and the file still has K lines (the most recent such log line counts). realSFS writes each chunk line as soon as
#       the chunk is done, so a still-running 01 task leaves a partial file with valid field counts; v1 would have summed it.
#   (b) skip-if-done: a task exits without rerunning if a fst_auto_fst.*.out log has "Finished <pair> <scaffold>:", its
#       output files exist, and its block file is newer than all 20 .mlines (so a rerun of 01 forces a rerun of 02).
#       To rerun on purpose: sbatch --export=ALL,FORCE=1 ...
# Autosomal F_ST rerun (record log section 5), stage 3: genome-wide 2D-SFS and Hudson F_ST, one scaffold per task.
#   1. sum ALL chunk lines of all 20 scaffolds of the pair (from fst_auto_01_2dsfs.sh) into one genome-wide 2D-SFS
#      (as the original realSFS_array_w.sh summed its 20-Mb-site chunks); every task computes the same sum; the
#      task for scaffold 1 also keeps it as <pair>.2dsfs. Stops unless all 20 scaffolds are present and complete.
#   2. realSFS fst index -whichFst 1 (Hudson / Bhatia et al. 2013) for this scaffold with the genome-wide 2D-SFS
#   3. realSFS fst stats (per-scaffold unweighted and weighted F_ST)
#   4. realSFS fst print -> per-site numerator A and denominator B, summed into 5-Mb blocks (block = floor((pos-1)/5e6))
#      for the ratio-of-averages global F_ST and block jackknife (stage 3b, R); check: sum(A)/sum(B) over the scaffold
#      must equal the weighted value from fst stats.
# Run after fst_auto_01_2dsfs.sh has finished for ALL tasks of the pair. Submit as for 01:
#   sbatch --array=1-60%20 --partition=himem --mem=120G fst_auto_02_fst.sh
#   sbatch --array=61-80 fst_auto_02_fst.sh

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
OUT=$SAF/fst_auto_rmask   # MASK
REGD=$SAF/fst_rmask_regions   # MASK
BLOCK=5000000

T=$SLURM_ARRAY_TASK_ID
P=$(( (T - 1) / 20 )); N=$(( (T - 1) % 20 + 1 ))
G1S=(GoM142 GoM142 GoM142 ATL8); G2S=(ATL8 ATL6 ETP4 ETP4)
G1=${G1S[$P]}; G2=${G2S[$P]}; PAIR=${G1}_${G2}; SCAF=HiC_scaffold_${N}
S1=$SAF/$G1/${G1}_${SCAF}.saf.idx; S2=$SAF/$G2/${G2}_${SCAF}.saf.idx
D=$OUT/$PAIR; SD=$D/sfs_by_scaffold; FD=$D/fst_by_scaffold; mkdir -p $FD
LOG=/scratch2/nvollmer/log   # where the fst_mask_2dsfs.*.out and fst_mask_fst.*.out logs are (#SBATCH -D)   # MASK
n1=$(grep -c . $SAF/bams_fst_${G1}.txt); n2=$(grep -c . $SAF/bams_fst_${G2}.txt)
NF_EXP=$(( (2*n1 + 1) * (2*n2 + 1) ))
echo "Task $T: $PAIR $SCAF, start $(date)"

# ---- v2 (b): skip if this scaffold is already complete and newer than every .mlines (set FORCE=1 to rerun) ----
BLK=$FD/${PAIR}_${SCAF}_blocks5Mb.tsv
if [ "${FORCE:-0}" != 1 ] && [ -s "$BLK" ] && [ -s $FD/${PAIR}_${SCAF}_global.txt ] && [ -s $FD/${PAIR}_${SCAF}.fst.idx ] && \
   grep -q "^Finished ${PAIR} ${SCAF}: " $LOG/fst_mask_fst.*.out 2>/dev/null; then
  NEWER=1
  for s in $(seq 1 20); do [ "$BLK" -nt $SD/${PAIR}_HiC_scaffold_${s}.mlines ] || NEWER=0; done
  if [ $NEWER -eq 1 ]; then
    echo "SKIPPED $PAIR $SCAF: already complete (set FORCE=1 to rerun): $(date)"
    exit 0
  fi
fi

# ---- 1. genome-wide 2D-SFS (sum of all chunk lines of all 20 scaffolds) ----
for s in $(seq 1 20); do
  f=$SD/${PAIR}_HiC_scaffold_${s}.mlines
  [ -s "$f" ] || { echo "ERROR: $f missing - run fst_mask_01_2dsfs.sh for all 20 scaffolds first"; exit 1; }
  [ "$(awk -v n=$NF_EXP 'NF != n' $f | wc -l)" -eq 0 ] || { echo "ERROR: wrong field count in $f"; exit 1; }
  # v2 (a): 01 must have reported this scaffold finished, with the same number of chunk lines as the file has now
  LAST=$(grep -h "^Finished ${PAIR} HiC_scaffold_${s}: " $(ls -t $LOG/fst_mask_2dsfs.*.out 2>/dev/null) /dev/null | head -n 1)
  NL_LOG=$(echo "$LAST" | sed -n 's/^Finished .*: \([0-9]*\) chunk line.*/\1/p')
  [ -n "$NL_LOG" ] || { echo "ERROR: no 'Finished ${PAIR} HiC_scaffold_${s}:' line in $LOG/fst_mask_2dsfs.*.out - 01 not finished"; exit 1; }
  [ "$NL_LOG" -eq "$(grep -c . $f)" ] || { echo "ERROR: $f has $(grep -c . $f) lines, 01 reported $NL_LOG - 01 running again?"; exit 1; }
done
SFS=$FD/${PAIR}.2dsfs.task$T
cat $(for s in $(seq 1 20); do echo $SD/${PAIR}_HiC_scaffold_${s}.mlines; done) | \
  awk '{for(i=1;i<=NF;i++) a[i]+=$i} END {for(i=1;i<=NF;i++) printf "%f%s", a[i], (i==NF?ORS:FS)}' > $SFS
NCHUNK=$(cat $SD/${PAIR}_HiC_scaffold_*.mlines | grep -c .)
[ "$(awk '{print NF}' $SFS)" -eq $NF_EXP ] || { echo "ERROR: summed 2D-SFS has the wrong number of values"; exit 1; }
echo "  genome-wide 2D-SFS: $NCHUNK chunks summed; total sites $(awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f", s}' $SFS)"
[ "$N" -eq 1 ] && cp $SFS $D/${PAIR}.2dsfs

# ---- 2-3. Hudson F_ST index and per-scaffold stats ----
REG=$REGD/keep_${SCAF}_regions.txt   # MASK
[ -s $REG ] && [ -e $REG.idx ] || { echo "ERROR: missing $REG (run fst_mask_00b_regions.sh)"; exit 1; }   # MASK
realSFS fst index $S1 $S2 -sites $REG -sfs $SFS -fstout $FD/${PAIR}_${SCAF} -whichFst 1 -P $SLURM_CPUS_PER_TASK \
  || { echo "FAILED: fst index"; exit 1; }
realSFS fst stats $FD/${PAIR}_${SCAF}.fst.idx > $FD/${PAIR}_${SCAF}_global.txt 2> $FD/${PAIR}_${SCAF}_stats.log \
  || { echo "FAILED: fst stats"; exit 1; }

# ---- 4. per-site A and B -> 5-Mb block sums; check against fst stats ----
realSFS fst print $FD/${PAIR}_${SCAF}.fst.idx 2> /dev/null | \
  awk -v b=$BLOCK -v sc=$SCAF 'BEGIN{OFS="\t"} {k=int(($2-1)/b); A[k]+=$3; B[k]+=$4; n[k]++; if(k>mx) mx=k}
       END {for(k=0;k<=mx;k++) if(n[k]>0) print sc, k, k*b+1, (k+1)*b, n[k], A[k], B[k]}' \
  > $FD/${PAIR}_${SCAF}_blocks5Mb.tsv
[ -s $FD/${PAIR}_${SCAF}_blocks5Mb.tsv ] || { echo "FAILED: fst print gave no sites"; exit 1; }
W_STATS=$(awk '{print $NF}' $FD/${PAIR}_${SCAF}_global.txt | tail -1)
W_PRINT=$(awk '{a+=$6; b+=$7} END {printf "%.6f", a/b}' $FD/${PAIR}_${SCAF}_blocks5Mb.tsv)
NS=$(awk '{s+=$5} END {print s}' $FD/${PAIR}_${SCAF}_blocks5Mb.tsv)
echo "  $SCAF: $NS sites in $(grep -c . $FD/${PAIR}_${SCAF}_blocks5Mb.tsv) blocks; weighted F_ST: fst stats $W_STATS, sum(A)/sum(B) $W_PRINT"
awk -v x=$W_STATS -v y=$W_PRINT 'BEGIN{d=x-y; if(d<0)d=-d; exit !(d < 1e-5)}' \
  || { echo "FAILED: fst print sums do not reproduce fst stats weighted value"; exit 1; }
rm -f $SFS
echo "Finished $PAIR $SCAF: $(date)"
