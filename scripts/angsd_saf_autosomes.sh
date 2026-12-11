#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=6
#SBATCH --mem=70G
#SBATCH --time=48:00:00
#SBATCH --job-name=saf_auto
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=21-80%20
# angsd_saf_autosomes.sh  (11 Dec 2026)
# Per-group site allele frequency likelihoods (SAF) for the autosomal F_ST rerun (log section 5), one scaffold per task.
# Same ANGSD core as the original angsd_perpop_array.sh (-dosaf 1 -gl 1 -anc reference); changes (decided by NV, 11 Dec 2026):
#   - HiC_scaffold_1-20 only (was 1-21, incl. the X)
#   - -minMapQ 20 -minQ 20 (same read filters as SNP discovery and all other reruns)
#   - -minInd = 50% of the group, with -doCounts 1 (data in at least half of the animals of the group)
#   - final animal sets (BAM lists from make_bamlists_fst.sh)
# Tasks: 1-20 = GoM142, 21-40 = ATL8, 41-60 = ATL6, 61-80 = ETP4 (scaffold = task number within the group).
# Submit twice (the command line overrides the header):
#   sbatch --array=1-20%10 --partition=himem --mem=100G angsd_saf_autosomes.sh   # GoM, 142 animals
#   sbatch --array=21-80%20 angsd_saf_autosomes.sh                              # ATL8, ATL6, ETP4 (standard, 70G)

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
OUT=$BASEDIR/ANGSDresults/saf_autosomes

T=$SLURM_ARRAY_TASK_ID
G=$(( (T - 1) / 20 )); N=$(( (T - 1) % 20 + 1 ))
GROUPS_=(GoM142 ATL8 ATL6 ETP4); MININD=(71 4 3 2)
GRP=${GROUPS_[$G]}; MI=${MININD[$G]}
SCAF=HiC_scaffold_${N}
BAMS=$OUT/bams_fst_${GRP}.txt
mkdir -p $OUT/$GRP
[ -s "$BAMS" ] || { echo "ERROR: $BAMS missing (run make_bamlists_fst.sh first)"; exit 1; }
echo "Task $T: group $GRP ($(grep -c . $BAMS) BAMs), $SCAF, -minInd $MI, start $(date)"

angsd -b $BAMS -anc $REF -out $OUT/$GRP/${GRP}_${SCAF} \
    -minMapQ 20 -minQ 20 -doCounts 1 -minInd $MI \
    -dosaf 1 -gl 1 \
    -r ${SCAF}: -P 6
STATUS=$?

# report success only if ANGSD exited cleanly and wrote its completion line
if [ $STATUS -eq 0 ] && grep -q "ALL done" $OUT/$GRP/${GRP}_${SCAF}.arg; then
  echo "Finished $GRP $SCAF: $(date)"
else
  echo "FAILED $GRP $SCAF (angsd exit $STATUS): $(date)"
  exit 1
fi
