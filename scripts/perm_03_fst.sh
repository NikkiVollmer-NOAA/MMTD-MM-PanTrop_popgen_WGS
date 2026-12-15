#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --job-name=perm_fst
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=0
# perm_03_fst.sh  (v1, 15 Dec 2026)
# Permutation test of GoM vs ATL F_ST (record log section 5), step 3: Hudson F_ST of one draw on scaffolds 1 + 10.
# Task = draw number: 1-99 = the random draws (SAFs from perm_02_saf.sh); 0 = the observed GoM142 vs ATL8, from the
# existing SAFs (angsd_saf_autosomes.sh) and the existing 2D-SFS chunk lines of fst_auto_01_2dsfs.sh (same command).
# Same procedure for every task, as fst_auto_01/02 but on scaffolds 1 and 10 only:
#   1. 2D-SFS per scaffold: realSFS B A -nSites 20000000 -maxIter 100 -tole 1e-6 (B = 142 animals first, as GoM142
#      first in the observed pair); every chunk line must have 285 x 17 = 4,845 values and every chunk must stop
#      before iteration 100 (a "Breaking EM" line per chunk).
#   2. all chunk lines of both scaffolds summed into one 2D-SFS.
#   3. per scaffold: realSFS fst index -whichFst 1, fst stats, fst print -> sum(A), sum(B); sum(A)/sum(B) must equal
#      the fst stats weighted value (1e-5).
#   4. test statistic: F_ST over scaffolds 1 + 10 = (A1 + A10) / (B1 + B10). One result line per draw.
# Run a draw only after all 4 of its SAFs are complete (checked). Result: perm_auto/fst/draw_NN_result.tsv
#   (draw, n_ATL_in_A, sites, F_scaf1, F_scaf10, F_scaf1+10, max EM iteration). A draw with a result is skipped
#   (FORCE=1 to rerun). Memory as fst_auto_01/02 (MaxRSS < 4 GB there), so standard 40G.
# Submit: observed first, then each batch after its SAFs are done, e.g.
#   sbatch --array=0 perm_03_fst.sh
#   sbatch --array=1-10 perm_03_fst.sh

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
PERM=$SAF/perm_auto
NF_EXP=4845                      # (2*142+1) * (2*8+1)
SCAFS="HiC_scaffold_1 HiC_scaffold_10"

D=$SLURM_ARRAY_TASK_ID; DD=$(printf "%02d" $D)
[ "$D" -ge 0 ] && [ "$D" -le 99 ] || { echo "ERROR: task $D (must be 0-99)"; exit 1; }
W=$PERM/fst/draw_${DD}; mkdir -p $W
RES=$PERM/fst/draw_${DD}_result.tsv
if [ "${FORCE:-0}" != 1 ] && [ -s $RES ]; then echo "SKIPPED draw $DD: result exists (FORCE=1 to rerun): $(date)"; exit 0; fi
echo "Task $D: draw $DD, start $(date)"

# ---- inputs: SAFs (B first) ----
sb(){ if [ $D -eq 0 ]; then echo $SAF/GoM142/GoM142_$1; else echo $PERM/saf/draw_${DD}/B142_$1; fi; }
sa(){ if [ $D -eq 0 ]; then echo $SAF/ATL8/ATL8_$1;     else echo $PERM/saf/draw_${DD}/A8_$1; fi; }
for s in $SCAFS; do
  for p in $(sb $s) $(sa $s); do
    [ -s $p.saf.idx ] && grep -q "ALL done" $p.arg 2>/dev/null || { echo "ERROR: SAF $p not complete"; exit 1; }
  done
done
if [ $D -eq 0 ]; then NATL=8; else NATL=$(awk -F'\t' -v d=$D '$1==d {print $2}' $PERM/draws/draws.tsv); fi
[ -n "$NATL" ] || { echo "ERROR: draw $D not in draws.tsv"; exit 1; }

# ---- 1. 2D-SFS per scaffold ----
MAXIT=0
for s in $SCAFS; do
  M=$W/${s}.mlines
  if [ $D -eq 0 ]; then
    # observed: chunk lines already made by fst_auto_01_2dsfs.sh with the same command (EM checked 15 Dec)
    cp $SAF/fst_auto/GoM142_ATL8/sfs_by_scaffold/GoM142_ATL8_${s}.mlines $M || { echo "ERROR: no observed .mlines for $s"; exit 1; }
    L=$SAF/fst_auto/GoM142_ATL8/sfs_by_scaffold/GoM142_ATL8_${s}.realSFS.log
  else
    L=$W/${s}.realSFS.log
    realSFS $(sb $s).saf.idx $(sa $s).saf.idx -P $SLURM_CPUS_PER_TASK -nSites 20000000 -maxIter 100 -tole 1e-6 \
      > $M 2> $L || { echo "FAILED: realSFS 2D-SFS $s"; exit 1; }
  fi
  NL=$(grep -c . $M); NB=$(grep -c 'Breaking EM' $L)
  [ "$NL" -ge 1 ] && [ "$(awk -v n=$NF_EXP 'NF != n' $M | wc -l)" -eq 0 ] || { echo "FAILED: $M wrong field count or empty"; exit 1; }
  [ "$NB" -eq "$NL" ] || { echo "FAILED: $s: $NL chunks but $NB EM stops (iteration cap hit?)"; exit 1; }
  m=$(grep -o 'Breaking EM.*iter:[0-9]*' $L | sed 's/.*iter://' | sort -n | tail -n 1); [ "$m" -gt "$MAXIT" ] && MAXIT=$m
  echo "  $s: $NL chunk lines, EM stopped by iteration $m"
done

# ---- 2. sum all chunk lines of both scaffolds ----
SFS=$W/scaf1_10.2dsfs
cat $(for s in $SCAFS; do echo $W/${s}.mlines; done) | \
  awk '{for(i=1;i<=NF;i++) a[i]+=$i} END {for(i=1;i<=NF;i++) printf "%f%s", a[i], (i==NF?ORS:FS)}' > $SFS
[ "$(awk '{print NF}' $SFS)" -eq $NF_EXP ] || { echo "FAILED: summed 2D-SFS has the wrong number of values"; exit 1; }

# ---- 3. Hudson F_ST per scaffold, with the stats/print check ----
OUTL=""; SA=0; SB=0; NS=0
for s in $SCAFS; do
  F=$W/${s}
  realSFS fst index $(sb $s).saf.idx $(sa $s).saf.idx -sfs $SFS -fstout $F -whichFst 1 -P $SLURM_CPUS_PER_TASK \
    || { echo "FAILED: fst index $s"; exit 1; }
  realSFS fst stats $F.fst.idx > ${F}_global.txt 2> ${F}_stats.log || { echo "FAILED: fst stats $s"; exit 1; }
  read a b n <<< "$(realSFS fst print $F.fst.idx 2> /dev/null | awk '{a+=$3; b+=$4; n++} END {printf "%.10f %.10f %d", a, b, n}')"
  [ "$n" -gt 0 ] || { echo "FAILED: fst print gave no sites for $s"; exit 1; }
  W_STATS=$(awk '{print $NF}' ${F}_global.txt | tail -n 1)
  W_PRINT=$(awk -v a=$a -v b=$b 'BEGIN {printf "%.6f", a/b}')
  awk -v x=$W_STATS -v y=$W_PRINT 'BEGIN{d=x-y; if(d<0)d=-d; exit !(d < 1e-5)}' \
    || { echo "FAILED: $s fst print sums ($W_PRINT) do not reproduce fst stats ($W_STATS)"; exit 1; }
  echo "  $s: $n sites, F_ST $W_PRINT (fst stats $W_STATS)"
  OUTL="$OUTL\t$W_PRINT"
  SA=$(awk -v x=$SA -v y=$a 'BEGIN{printf "%.10f", x+y}'); SB=$(awk -v x=$SB -v y=$b 'BEGIN{printf "%.10f", x+y}'); NS=$((NS + n))
done

# ---- 4. result line ----
FC=$(awk -v a=$SA -v b=$SB 'BEGIN {printf "%.6f", a/b}')
printf "draw\tn_ATL_in_A\tsites\tF_scaf1\tF_scaf10\tF_scaf1_10\tmax_EM_iter\n" > $RES.tmp
printf "%d\t%s\t%d$OUTL\t%s\t%d\n" $D $NATL $NS $FC $MAXIT >> $RES.tmp
mv $RES.tmp $RES
echo "  F_ST scaffolds 1 + 10: $FC ($NS sites)"
echo "Finished draw $DD: $(date)"
