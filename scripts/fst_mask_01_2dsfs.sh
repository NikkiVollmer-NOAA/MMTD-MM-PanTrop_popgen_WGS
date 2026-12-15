#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --job-name=fst_mask_2dsfs
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=61-80
# fst_mask_01_2dsfs.sh  (v1, 15 Dec 2026)
# REPEAT-MASKED copy of fst_auto_01_2dsfs.sh (v2). Decision 3 = both versions; NV 15 Dec: mask applied in both the
# 2D-SFS and the F_ST step, all 4 pairs. Identical to fst_auto_01 except (lines marked # MASK):
#   realSFS -sites fst_rmask_regions/keep_<scaffold>_regions.txt (from fst_mask_00b_regions.sh; format tested with
#   fst_mask_00_sites_test.sh), output folder fst_auto_rmask/, job name fst_mask_2dsfs (logs fst_mask_2dsfs.*.out).
# The unmasked value is the main one (decision 1 = C); this is the robustness check.
# Submit as fst_auto_01 (GoM pairs on standard 40G is enough: MaxRSS < 4 GB in the unmasked runs):
#   sbatch --array=61-80 fst_mask_01_2dsfs.sh          # ATL8-ETP4 first (minutes)
#   sbatch --array=1-60%20 fst_mask_01_2dsfs.sh
# ---- header of fst_auto_01_2dsfs.sh v2 follows ----
# fst_auto_01_2dsfs.sh  (v2, 15 Dec 2026; v1 14 Dec)
# v2: skip-if-done guard. A task whose scaffold is already complete (.mlines present with the right field counts AND
#   a matching "Finished" line with the same chunk count in a fst_auto_2dsfs.*.out log) exits without rerunning, so an
#   accidental resubmission cannot overwrite finished output. To rerun on purpose: sbatch --export=ALL,FORCE=1 ...
#   No change to the analysis.
# Autosomal F_ST rerun (record log section 5), stage 2: 2D-SFS per pair, ONE SCAFFOLD PER TASK (option B, NV 14 Dec):
# the 2D-SFS is estimated per scaffold in 20-Mb-site chunks and all chunks of all 20 scaffolds are summed in stage 3
# (fst_auto_02_fst.sh). Settings as the original realSFS_array_w.sh (decided NV 11 Dec): -maxIter 100 -tole 1e-6,
# -nSites 20000000, unfolded (reference as ancestral, from the SAF step). The realSFS log is kept per task so that
# EM convergence (stopping before iteration 100) can be checked.
# Input: per-scaffold SAFs from angsd_saf_autosomes.sh (ANGSDresults/saf_autosomes/<group>/<group>_HiC_scaffold_N.saf.idx).
# Pairs (decided NV 14 Dec): 1 GoM142-ATL8 (main), 2 GoM142-ATL6 (sensitivity), 3 GoM142-ETP4, 4 ATL8-ETP4.
# Tasks: pair p = tasks 20(p-1)+1 .. 20p; scaffold = task number within the pair.
# Submit (command line overrides the header); test one task of each kind first to see time and memory:
#   sbatch --array=1-60%20 --partition=himem --mem=120G fst_auto_01_2dsfs.sh   # pairs with GoM142
#   sbatch --array=61-80 fst_auto_01_2dsfs.sh                                  # ATL8-ETP4 (standard, 40G)
# Run 14 Dec 2026: test tasks 1 (job 221617) and 61 (221616), then 2-60%20 on himem (221618) and 62-80 (221619).
#   Memory was far below the request: MaxRSS ~3.9 GB (GoM142-ATL8) and ~3.6 GB (ATL8-ETP4) after the first chunk
#   loaded, so standard/40G would also do for the GoM pairs; himem used because it was idle. ATL8-ETP4 scaffold 1
#   (9 chunks of 20 M sites) took ~4 min.

module load bio/angsd/0.940

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
OUT=$SAF/fst_auto_rmask   # MASK
REGD=$SAF/fst_rmask_regions   # MASK

T=$SLURM_ARRAY_TASK_ID
P=$(( (T - 1) / 20 )); N=$(( (T - 1) % 20 + 1 ))
G1S=(GoM142 GoM142 GoM142 ATL8); G2S=(ATL8 ATL6 ETP4 ETP4)
G1=${G1S[$P]}; G2=${G2S[$P]}; PAIR=${G1}_${G2}; SCAF=HiC_scaffold_${N}
S1=$SAF/$G1/${G1}_${SCAF}.saf.idx; S2=$SAF/$G2/${G2}_${SCAF}.saf.idx
D=$OUT/$PAIR/sfs_by_scaffold; mkdir -p $D
LOG=/scratch2/nvollmer/log   # where the fst_mask_2dsfs.*.out logs are (#SBATCH -D)   # MASK

REG=$REGD/keep_${SCAF}_regions.txt   # MASK
for f in $S1 $S2 $REG; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done; [ -e $REG.idx ] || { echo "ERROR: missing $REG.idx"; exit 1; }   # MASK: + region file and its index
# expected values per chunk line: (2*n1+1) * (2*n2+1), n = animals in the group's BAM list
n1=$(grep -c . $SAF/bams_fst_${G1}.txt); n2=$(grep -c . $SAF/bams_fst_${G2}.txt)
NF_EXP=$(( (2*n1 + 1) * (2*n2 + 1) ))
echo "Task $T: $PAIR $SCAF (n = $n1, $n2; expected $NF_EXP values per line), start $(date)"

# ---- v2: skip if this scaffold is already complete (set FORCE=1 to rerun) ----
M=$D/${PAIR}_${SCAF}.mlines
if [ "${FORCE:-0}" != 1 ] && [ -s "$M" ]; then
  LAST=$(grep -h "^Finished ${PAIR} ${SCAF}: " $(ls -t $LOG/fst_mask_2dsfs.*.out 2>/dev/null) /dev/null | head -n 1)
  NL_LOG=$(echo "$LAST" | sed -n 's/^Finished .*: \([0-9]*\) chunk line.*/\1/p')
  if [ -n "$NL_LOG" ] && [ "$NL_LOG" -eq "$(grep -c . $M)" ] && [ "$(awk -v n=$NF_EXP 'NF != n' $M | wc -l)" -eq 0 ]; then
    echo "SKIPPED $PAIR $SCAF: already complete ($NL_LOG chunk lines; set FORCE=1 to rerun): $(date)"
    exit 0
  fi
fi

realSFS $S1 $S2 -sites $REG -P $SLURM_CPUS_PER_TASK -nSites 20000000 -maxIter 100 -tole 1e-6 \
    > $D/${PAIR}_${SCAF}.mlines 2> $D/${PAIR}_${SCAF}.realSFS.log
STATUS=$?

NL=$(grep -c . $D/${PAIR}_${SCAF}.mlines)
BAD=$(awk -v n=$NF_EXP 'NF != n' $D/${PAIR}_${SCAF}.mlines | wc -l)
if [ $STATUS -eq 0 ] && [ "$NL" -ge 1 ] && [ "$BAD" -eq 0 ]; then
  echo "Finished $PAIR $SCAF: $NL chunk line(s), all with $NF_EXP values: $(date)"
else
  echo "FAILED $PAIR $SCAF (realSFS exit $STATUS; $NL lines; $BAD with wrong field count): $(date)"
  exit 1
fi
