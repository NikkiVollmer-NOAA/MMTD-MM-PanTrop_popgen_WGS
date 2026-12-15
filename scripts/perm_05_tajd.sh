#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --job-name=perm_tajd
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=0
# perm_05_tajd.sh  (v1, 15 Dec 2026)
# Tajima's D at equal sample size (record log section 5; decided NV 15 Dec 2026): D of ATL8 compared with D of the
# random groups of 8 of the F_ST permutation test (group A of each draw, drawn from all 150 animals; same logic as the
# F_ST test: under "one population" any 8 animals are exchangeable). Test and p-value: perm_06_tajd_summary.R.
# Task = draw number: 0 = ATL8 (the observed group; SAFs from angsd_saf_autosomes.sh), 1-99 = group A of draw NN
# (SAFs from perm_02_saf.sh). Every task uses exactly the same procedure, on HiC_scaffold_1 and _10 only:
#   1. folded 1D SFS per scaffold, as div_01_sfs1d.sh (-fold 1 -nSites 20000000 -maxIter $MAXITER -tole 1e-6;
#      MAXITER default 100); every chunk must stop before the cap ("Breaking EM" per chunk), 17 values per line
#      (2 x 8 + 1, folded: values 10-17 must be 0);
#   2. all chunk lines of both scaffolds summed into one SFS;
#   3. per scaffold realSFS saf2theta -fold 1 and thetaStat do_stat (whole scaffold), as div_02_thetas.sh;
#   4. D from the summed tW and tP of both scaffolds (Tajima 1989, n = 16 chromosomes); check: the same formula must
#      reproduce thetaStat's D for each scaffold (|difference| < 1e-3).
# Result: perm_auto/tajd/draw_NN_tajd.tsv (draw, n_ATL_in_A, sites, tW, tP, pi, thetaW, tajimaD). A draw with a result
# is skipped (FORCE=1 to rerun). Submit after the draw's group-A SAFs are complete (checked), e.g.
#   sbatch --array=0-10 perm_05_tajd.sh

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
PERM=$SAF/perm_auto
SCAFS="HiC_scaffold_1 HiC_scaffold_10"
NIND=8; NCHR=16; NV=17
MAXITER=${MAXITER:-100}

D=$SLURM_ARRAY_TASK_ID; DD=$(printf "%02d" $D)
[ "$D" -ge 0 ] && [ "$D" -le 99 ] || { echo "ERROR: task $D (must be 0-99)"; exit 1; }
W=$PERM/tajd/draw_${DD}; mkdir -p $W
RES=$PERM/tajd/draw_${DD}_tajd.tsv
if [ "${FORCE:-0}" != 1 ] && [ -s $RES ]; then echo "SKIPPED draw $DD: result exists (FORCE=1 to rerun): $(date)"; exit 0; fi
echo "Task $D: draw $DD group A (8 animals), scaffolds 1 + 10, -maxIter $MAXITER, start $(date)"

sa(){ if [ $D -eq 0 ]; then echo $SAF/ATL8/ATL8_$1; else echo $PERM/saf/draw_${DD}/A8_$1; fi; }
for s in $SCAFS; do
  p=$(sa $s); [ -s $p.saf.idx ] && grep -q "ALL done" $p.arg 2>/dev/null || { echo "ERROR: SAF $p not complete"; exit 1; }
done
if [ $D -eq 0 ]; then NATL=8; else NATL=$(awk -F'\t' -v d=$D '$1==d {print $2}' $PERM/draws/draws.tsv); fi
[ -n "$NATL" ] || { echo "ERROR: draw $D not in draws.tsv"; exit 1; }

# ---- 1. folded 1D SFS per scaffold ----
MAXIT=0
for s in $SCAFS; do
  M=$W/${s}.sfs.mlines; L=$W/${s}.realSFS.log
  realSFS $(sa $s).saf.idx -fold 1 -P $SLURM_CPUS_PER_TASK -nSites 20000000 -maxIter $MAXITER -tole 1e-6 > $M 2> $L \
    || { echo "FAILED: realSFS 1D SFS $s"; exit 1; }
  NL=$(grep -c . $M); NB=$(grep -c 'Breaking EM' $L)
  [ "$NL" -ge 1 ] && [ "$(awk -v n=$NV 'NF != n' $M | wc -l)" -eq 0 ] || { echo "FAILED: $M empty or not $NV values per line"; exit 1; }
  [ "$NB" -eq "$NL" ] || { echo "FAILED: $s: $NL chunks but $NB EM stops (cap $MAXITER hit?)"; exit 1; }
  m=$(grep -o 'Breaking EM.*iter:[0-9]*' $L | sed 's/.*iter://' | sort -n | tail -n 1); [ "$m" -gt "$MAXIT" ] && MAXIT=$m
done

# ---- 2. one SFS from both scaffolds ----
SFS=$W/scaf1_10.sfs
cat $W/HiC_scaffold_1.sfs.mlines $W/HiC_scaffold_10.sfs.mlines | \
  awk '{for(i=1;i<=NF;i++) a[i]+=$i} END {for(i=1;i<=NF;i++) printf "%f%s", a[i], (i==NF?ORS:FS)}' > $SFS
awk -v k=$((NIND + 1)) '{s=0; for(i=k+1;i<=NF;i++) s+=$i; exit !(s == 0)}' $SFS || { echo "FAILED: folded SFS has non-zero values above position $((NIND + 1))"; exit 1; }

# ---- 3. thetas per scaffold ----
TW=0; TP=0; NS=0
tajd(){ awk -v tW=$1 -v tP=$2 -v n=$NCHR 'BEGIN{a1=0;a2=0; for(i=1;i<n;i++){a1+=1/i; a2+=1/(i*i)}
  b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/(a1*a1); e1=c1/a1; e2=c2/(a1*a1+a2)
  S=tW*a1; printf "%.6f", (tP-tW)/sqrt(e1*S+e2*S*(S-1))}'; }
for s in $SCAFS; do
  P=$W/${s}
  realSFS saf2theta $(sa $s).saf.idx -sfs $SFS -fold 1 -outname $P -P $SLURM_CPUS_PER_TASK > $P.saf2theta.log 2>&1 \
    || { echo "FAILED: saf2theta $s"; exit 1; }
  thetaStat do_stat $P.thetas.idx -outnames $P.whole > $P.whole.log 2>&1 || { echo "FAILED: thetaStat $s"; exit 1; }
  [ "$(grep -v '^#' $P.whole.pestPG | grep -c .)" -eq 1 ] || { echo "FAILED: $s .pestPG must have 1 data line"; exit 1; }
  read tw tp taj ns <<< "$(grep -v '^#' $P.whole.pestPG | awk -F'\t' '{print $4, $5, $9, $14}')"
  mine=$(tajd $tw $tp)
  awk -v a=$mine -v b=$taj 'BEGIN{d=a-b; if(d<0)d=-d; exit !(d < 1e-3)}' \
    || { echo "FAILED: $s: Tajima's D formula $mine does not reproduce thetaStat $taj"; exit 1; }
  echo "  $s: nSites $ns; tW $tw; tP $tp; Tajima's D $taj (formula $mine)"
  TW=$(awk -v x=$TW -v y=$tw 'BEGIN{printf "%.6f", x+y}'); TP=$(awk -v x=$TP -v y=$tp 'BEGIN{printf "%.6f", x+y}'); NS=$((NS + ns))
done

# ---- 4. D from both scaffolds ----
DC=$(tajd $TW $TP)
printf "draw\tn_ATL_in_A\tsites\ttW\ttP\tpi\tthetaW\ttajimaD\tmax_EM_iter\n" > $RES.tmp
awk -v d=$D -v na=$NATL -v ns=$NS -v tw=$TW -v tp=$TP -v dc=$DC -v mi=$MAXIT 'BEGIN{printf "%d\t%s\t%d\t%.6f\t%.6f\t%.8f\t%.8f\t%s\t%d\n", d, na, ns, tw, tp, tp/ns, tw/ns, dc, mi}' >> $RES.tmp
mv $RES.tmp $RES
echo "  scaffolds 1 + 10: $NS sites, pi $(awk -v a=$TP -v n=$NS 'BEGIN{printf "%.6f", a/n}'), Tajima's D $DC"
echo "Finished draw $DD: $(date)"
