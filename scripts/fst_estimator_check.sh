#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --job-name=fst_estimator_check
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# Which F_ST estimator do the March 2026 "hudson" files hold? (code review 14 Dec 2026, items 2-3)
# realSFS_array.sh used "fst index ... -type 1"; in ANGSD 0.940 -type is the window type and the
# estimator is -whichFst (0 = Reynolds, default; 1 = Hudson/Bhatia). realSFS_array_w.sh used -whichFst 1.
# Both wrote the same file names, and the March job logs no longer exist.
# Test: recompute the smallest pair (ATL vs ETP) from the SAME saf.idx and .2dsfs with each estimator,
# into a NEW folder, and compare with the March value. Nothing in Satt_fst_results_3pop is changed.

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_runs
IN=$BASEDIR/Satt_fst_results_3pop
OUT=$BASEDIR/fst_estimator_check_14Dec
PAIR=Satt_ATL_merged_saf_Satt_ETP_merged_saf
SAF1=$BASEDIR/Satt_ATL/Satt_ATL_merged_saf.saf.idx
SAF2=$BASEDIR/Satt_ETP/Satt_ETP_merged_saf.saf.idx
SFS=$IN/$PAIR.2dsfs
MARCH=$IN/${PAIR}_hudson_global.txt

for f in "$SAF1" "$SAF2" "$SFS" "$MARCH"; do
  [ -s "$f" ] || { echo "MISSING input: $f"; exit 1; }
done
mkdir -p "$OUT"
echo "Inputs (date, file):"
for f in "$SAF1" "$SAF2" "$SFS" "$MARCH"; do echo "  $(date -r "$f" +%Y-%m-%d_%H:%M)  $f"; done

for w in 0 1; do
  echo "[$(date)] fst index -whichFst $w"
  realSFS fst index "$SAF1" "$SAF2" -sfs "$SFS" -fstout "$OUT/${PAIR}_whichFst$w" -P $SLURM_CPUS_PER_TASK -whichFst $w \
    || { echo "FAILED: fst index -whichFst $w"; exit 1; }
  realSFS fst stats "$OUT/${PAIR}_whichFst$w.fst.idx" > "$OUT/${PAIR}_whichFst${w}_global.txt" \
    || { echo "FAILED: fst stats -whichFst $w"; exit 1; }
done

echo ""
echo "=== RESULT (unweighted, weighted) ==="
echo "March file (reported as Hudson): $(cat "$MARCH")"
echo "Recomputed -whichFst 0 (Reynolds): $(cat "$OUT/${PAIR}_whichFst0_global.txt")"
echo "Recomputed -whichFst 1 (Hudson):   $(cat "$OUT/${PAIR}_whichFst1_global.txt")"
echo "The March values equal the estimator whose line matches."
