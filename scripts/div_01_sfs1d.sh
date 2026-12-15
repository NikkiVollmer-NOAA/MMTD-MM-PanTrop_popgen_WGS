#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --job-name=div_sfs1d
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=21-80
# div_01_sfs1d.sh  (v2, 15 Dec 2026; v1 the same day)
# v2: -maxIter can be set at submission (MAXITER, default 100 = v1 and the original). Used for GoM142 scaffolds 1 and 5
#   (decided NV 15 Dec 2026): in v1 (job 221767) the last, partial chunk of each (~1.4 M and ~0.2 M sites; 285 values)
#   reached iteration 100 without meeting -tole 1e-6 (largest change per iteration 0.7 and 0.1 sites); all full chunks
#   stopped by iteration 16-24. Rerun with 500; chunks that stop before 100 give identical results under either cap:
#   sbatch --array=1,5 --export=ALL,MAXITER=500,FORCE=1 div_01_sfs1d.sh
# pi and Tajima's D rerun (record log section 5; design decided NV 15 Dec 2026), step 1: folded 1D SFS per group and
# scaffold, from the F_ST SAFs (angsd_saf_autosomes.sh: scaffolds 1-20, -minMapQ 20 -minQ 20, data in >= 50% of the group).
# Same route as the March runs (realSFS_array_w.sh: 1D SFS -> saf2theta -> thetaStat) and the same 1D-SFS settings
# (-maxIter 100 -tole 1e-6), except: folded (-fold 1; ancestral state unknown, ANGSD recommendation; March was unfolded),
# autosomes and final animal sets, and per scaffold in 20-M-site chunks (-nSites 20000000, as the F_ST 2D-SFS); step 2
# sums all chunks of all 20 scaffolds into one genome-wide SFS per group (Korneliussen et al. 2013).
# Tasks: 1-20 GoM142, 21-40 ATL8, 41-60 ATL6, 61-80 ETP4 (scaffold = task number within the group), as the SAF script.
# Every chunk line is checked for a constant number of values (N+1 or 2N+1, N = animals; see below) and
# every chunk must stop before iteration 100 (a "Breaking EM" line per chunk). Skips a scaffold already complete.
# Submit (command line overrides the header):
#   sbatch --array=21-80 div_01_sfs1d.sh            # ATL8, ATL6, ETP4 (small, fast)
#   sbatch --array=1-20%10 div_01_sfs1d.sh          # GoM142
# Output: ANGSDresults/saf_autosomes/div_auto/<group>/<group>_HiC_scaffold_N.sfs.mlines (+ .realSFS.log)

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
OUT=$SAF/div_auto

T=$SLURM_ARRAY_TASK_ID
MAXITER=${MAXITER:-100}
G=$(( (T - 1) / 20 )); N=$(( (T - 1) % 20 + 1 ))
GROUPS_=(GoM142 ATL8 ATL6 ETP4)
[ "$T" -ge 1 ] && [ "$T" -le 80 ] || { echo "ERROR: task $T (must be 1-80)"; exit 1; }
GRP=${GROUPS_[$G]}; SCAF=HiC_scaffold_${N}
S=$SAF/$GRP/${GRP}_${SCAF}
D=$OUT/$GRP; mkdir -p $D
M=$D/${GRP}_${SCAF}.sfs.mlines; L=$D/${GRP}_${SCAF}.realSFS.log
[ -s $S.saf.idx ] && grep -q "ALL done" $S.arg 2>/dev/null || { echo "ERROR: SAF $S not complete"; exit 1; }
NIND=$(grep -c . $SAF/bams_fst_${GRP}.txt)
# folded SFS: realSFS -fold 1 prints either N+1 values or the full 2N+1 with the upper half zero (to be seen on the
# first real run); either is accepted, but every line must have the same number
NF_F=$((NIND + 1)); NF_U=$((2 * NIND + 1))

ok(){ [ -s $M ] && [ "$(awk '{print NF}' $M | sort -u | wc -l)" -eq 1 ] && \
      { nf=$(head -n 1 $M | awk '{print NF}'); [ $nf -eq $NF_F ] || [ $nf -eq $NF_U ]; } && \
      [ "$(grep -c 'Breaking EM' $L 2>/dev/null)" -eq "$(grep -c . $M)" ]; }
if [ "${FORCE:-0}" != 1 ] && ok && grep -q "^Finished" $D/${GRP}_${SCAF}.done 2>/dev/null; then
  echo "SKIPPED $GRP $SCAF: already complete: $(date)"; exit 0
fi
echo "Task $T: $GRP ($NIND animals) $SCAF, -maxIter $MAXITER, start $(date)"

realSFS $S.saf.idx -fold 1 -P $SLURM_CPUS_PER_TASK -nSites 20000000 -maxIter $MAXITER -tole 1e-6 > $M 2> $L
STATUS=$?
NL=$(grep -c . $M); NB=$(grep -c 'Breaking EM' $L)
MAXIT=$(grep -o 'Breaking EM.*iter:[0-9]*' $L | sed 's/.*iter://' | sort -n | tail -n 1)
if [ $STATUS -eq 0 ] && ok; then
  echo "Finished $GRP $SCAF: $NL chunk line(s), $(head -n 1 $M | awk '{print NF}') values each, EM stopped by iteration $MAXIT (cap $MAXITER): $(date)" | tee $D/${GRP}_${SCAF}.done
else
  echo "FAILED $GRP $SCAF (realSFS exit $STATUS; $NL lines; $NB EM stops; values per line: $(awk '{print NF}' $M | sort -u | tr '\n' ' ')): $(date)"
  rm -f $D/${GRP}_${SCAF}.done; exit 1
fi
