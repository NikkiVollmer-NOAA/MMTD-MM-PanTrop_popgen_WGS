#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --job-name=div_thetas
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=21-80
# div_02_thetas.sh  (v1, 15 Dec 2026)
# pi and Tajima's D rerun (record log section 5; design decided NV 15 Dec 2026), step 2: per-site thetas and summaries.
# Same route as March (realSFS_array_w.sh): saf2theta with the group's SFS, then thetaStat do_stat; changes: folded
# (-fold 1), one genome-wide SFS per group (sum of all chunk lines of all 20 scaffolds from div_01_sfs1d.sh), and
# thetaStat both for the whole scaffold (used for the genome-wide values) and in non-overlapping 50-kb windows
# (-win 50000 -step 50000; March used a 10-kb step, which counts every site 5 times; decided NV 15 Dec).
# Tasks as div_01 (1-20 GoM142, 21-40 ATL8, 41-60 ATL6, 61-80 ETP4). Run after div_01 has finished all 20 scaffolds of
# the group (checked). Each task computes the same genome-wide SFS; the scaffold-1 task keeps it as <group>.sfs.
# Checks: the summed SFS has the same number of values as the chunk lines; in a folded SFS the values above N + 1 are 0;
# the whole-scaffold .pestPG has one data line with nSites > 0; the windows' nSites add up to the whole-scaffold nSites
# (reported; windows at the scaffold end may be cut). A scaffold with results is skipped (FORCE=1 to rerun).
# Submit (command line overrides the header):
#   sbatch --array=21-80 div_02_thetas.sh
#   sbatch --array=1-20%10 div_02_thetas.sh
# Output: div_auto/<group>/<group>_HiC_scaffold_N.thetas.{idx,gz}, .whole.pestPG, .win50k.pestPG

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
OUT=$SAF/div_auto

T=$SLURM_ARRAY_TASK_ID
[ "$T" -ge 1 ] && [ "$T" -le 80 ] || { echo "ERROR: task $T (must be 1-80)"; exit 1; }
G=$(( (T - 1) / 20 )); N=$(( (T - 1) % 20 + 1 ))
GROUPS_=(GoM142 ATL8 ATL6 ETP4)
GRP=${GROUPS_[$G]}; SCAF=HiC_scaffold_${N}
S=$SAF/$GRP/${GRP}_${SCAF}; D=$OUT/$GRP; P=$D/${GRP}_${SCAF}
NIND=$(grep -c . $SAF/bams_fst_${GRP}.txt)

if [ "${FORCE:-0}" != 1 ] && grep -q "^Finished" $P.thetas.done 2>/dev/null; then
  echo "SKIPPED $GRP $SCAF: already complete: $(date)"; exit 0
fi
echo "Task $T: $GRP ($NIND animals) $SCAF, start $(date)"

# ---- genome-wide folded SFS of the group ----
for s in $(seq 1 20); do
  grep -q "^Finished" $D/${GRP}_HiC_scaffold_${s}.done 2>/dev/null || { echo "ERROR: div_01 not finished for $GRP HiC_scaffold_$s"; exit 1; }
done
SFS=$D/${GRP}.sfs.task$T
cat $(for s in $(seq 1 20); do echo $D/${GRP}_HiC_scaffold_${s}.sfs.mlines; done) | \
  awk '{for(i=1;i<=NF;i++) a[i]+=$i} END {for(i=1;i<=NF;i++) printf "%f%s", a[i], (i==NF?ORS:FS)}' > $SFS
NV=$(awk '{print NF}' $SFS); NV1=$(head -n 1 $D/${GRP}_HiC_scaffold_1.sfs.mlines | awk '{print NF}')
[ "$NV" -eq "$NV1" ] || { echo "FAILED: summed SFS has $NV values, chunk lines $NV1"; exit 1; }
if [ "$NV" -gt $((NIND + 1)) ]; then
  awk -v k=$((NIND + 1)) '{s=0; for(i=k+1;i<=NF;i++) s+=$i; exit !(s == 0)}' $SFS \
    || { echo "FAILED: folded SFS has non-zero values above position $((NIND + 1))"; exit 1; }
fi
echo "  genome-wide folded SFS: $(cat $D/${GRP}_HiC_scaffold_*.sfs.mlines | grep -c .) chunks, $NV values, total sites $(awk '{s=0; for(i=1;i<=NF;i++) s+=$i; printf "%.0f", s}' $SFS)"
[ "$N" -eq 1 ] && cp $SFS $D/${GRP}.sfs

# ---- thetas ----
realSFS saf2theta $S.saf.idx -sfs $SFS -fold 1 -outname $P -P $SLURM_CPUS_PER_TASK > $P.saf2theta.log 2>&1 \
  || { echo "FAILED: saf2theta (see $P.saf2theta.log)"; exit 1; }
thetaStat do_stat $P.thetas.idx -outnames $P.whole > $P.whole.log 2>&1 || { echo "FAILED: thetaStat whole"; exit 1; }
thetaStat do_stat $P.thetas.idx -win 50000 -step 50000 -outnames $P.win50k > $P.win50k.log 2>&1 || { echo "FAILED: thetaStat windows"; exit 1; }

# ---- checks ----
W=$P.whole.pestPG; WW=$P.win50k.pestPG
[ -s $W ] && [ -s $WW ] || { echo "FAILED: .pestPG missing"; exit 1; }
NL=$(grep -v '^#' $W | grep -c .)
[ "$NL" -eq 1 ] || { echo "FAILED: whole-scaffold .pestPG has $NL data lines (expected 1)"; exit 1; }
read tW tP taj ns <<< "$(grep -v '^#' $W | awk -F'\t' '{print $4, $5, $9, $14}')"
awk -v n=$ns 'BEGIN{exit !(n > 0)}' || { echo "FAILED: nSites = $ns"; exit 1; }
NSW=$(grep -v '^#' $WW | awk -F'\t' '{s+=$14} END{printf "%.0f", s}')
echo "  $SCAF: nSites $ns; pi per site $(awk -v a=$tP -v n=$ns 'BEGIN{printf "%.6f", a/n}'); thetaW per site $(awk -v a=$tW -v n=$ns 'BEGIN{printf "%.6f", a/n}'); Tajima's D $taj"
echo "  50-kb windows: $(grep -v '^#' $WW | grep -c .) windows, nSites sum $NSW (whole scaffold $ns; $(awk -v a=$NSW -v b=$ns 'BEGIN{printf "%.4f", a/b}') of it)"
rm -f $SFS
echo "Finished $GRP $SCAF: $(date)" | tee $P.thetas.done
