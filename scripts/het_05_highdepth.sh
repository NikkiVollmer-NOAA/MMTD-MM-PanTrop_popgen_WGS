#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=16:00:00
#SBATCH --job-name=het_hd
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-60%20
# het_05_highdepth.sh  (v2, 17 Dec 2026: each task reads its own copy of the animal list; only task 1 writes
#   het_hd/animals.txt. v1 failed for task 17 of job 224673: 48 tasks replaced the shared file at once (stale file
#   handle). v1, 17 Dec 2026; decided NV 17 Dec: animals A, settings A and B, masked and unmasked)
# Heterozygosity at 20x for comparison with published cetacean values. Copy of het_01_individual.sh (v2); changed
# lines marked "# CHANGED". Two settings, run for every animal (odd task = A, even task = B):
#   A = our het_01 settings at 20x: -GL 1, -minMapQ 20 -minQ 20, sites with 7-40 reads (1/3x-2x of 20x, same rule as
#       het_01). The masked version is the closest match to Morin et al. 2025 (Front. Mar. Sci. 12:1562045; ANGSD,
#       repeat-masked, 1/3x-2x depth filter; full ANGSD options not published).
#   B = Westbury et al. 2023 (Mol. Ecol. 32:4829, sections 2.4 and 2.11): -GL 2 -baq 1, -minMapQ 30 -minQ 30,
#       -uniqueOnly 1 -only_proper_pairs 1, at least 5 reads (no maximum), downsampled to 20x, realSFS in 20-Mb
#       chunks of covered sites (-nSites). Folding not stated there; folded here as in het_01. Their unmasked value
#       is the comparable one.
# Animals: het_depths.tsv rows with table depth >= 20x, minus het_exclude_library.txt (17 library-artefact animals)
#   and minus 7Satt013 (relative of 7Satt014); 8Satt152/168/171 are not in het_depths.tsv. Every task builds the
#   same list in its own file; task 1 also saves it as het_hd/animals.txt. Tasks beyond 2 x (number of animals) exit.
# Outputs per animal and setting: het_hd/<ID>_<A|B>_het.tsv with genome-wide heterozygosity (summed SFS, as het_01)
#   and the median over 20-Mb chunks (as plotted by Westbury et al. 2023, Fig. 4a), unmasked and masked.
#   Delete het_hd/<ID>_<A|B>/<ID>.saf.* after checking.

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
RF=$BASEDIR/ANGSDresults/regions/autosomes_1-20.txt
TAB=$BASEDIR/ANGSDresults/het_depths.tsv
EXCL=/scratch2/nvollmer/scripts/het_exclude_library.txt                                     # CHANGED
SAF=$BASEDIR/ANGSDresults/saf_autosomes
REGD=$SAF/fst_rmask_regions
OUT=$SAF/het_hd                                                                             # CHANGED
TARGET=20; MINDEP=20; P=${SLURM_CPUS_PER_TASK:-4}                                           # CHANGED
mkdir -p $OUT

# ---- animal list (deterministic; identical on every task) ----                            # CHANGED
for f in $TAB $EXCL; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
awk -F'\t' -v m=$MINDEP 'NR == FNR {x[$1] = 1; next} FNR > 1 && $3 + 0 >= m && !($1 in x) && $1 != "7Satt013" {print $1 "\t" $2 "\t" $3}' \
  <(tr -d '\r' < $EXCL | awk 'NF') $TAB > $OUT/animals.task$SLURM_ARRAY_TASK_ID.txt
LIST=$OUT/animals.task$SLURM_ARRAY_TASK_ID.txt
N=$(wc -l < $LIST)
[ "$N" -ge 1 ] || { echo "ERROR: no animals >= ${MINDEP}x"; exit 1; }
[ $SLURM_ARRAY_TASK_ID -eq 1 ] && cp $LIST $OUT/animals.txt
T=$SLURM_ARRAY_TASK_ID
if [ $T -gt $((2 * N)) ]; then echo "Task $T: nothing to do ($N animals, $((2 * N)) tasks)"; rm -f $LIST; exit 0; fi
I=$(( (T + 1) / 2 )); if [ $((T % 2)) -eq 1 ]; then SET=A; else SET=B; fi
read ID GRP DEP <<< "$(awk -v i=$I 'NR == i {print $1, $2, $3}' $LIST)"
[ -n "$ID" ] && [ -n "$DEP" ] || { echo "ERROR: no animal for task $T in $LIST"; exit 1; }

BAM=$BASEDIR/${ID}_clipped_realigned.bam
W=$OUT/${ID}_$SET; mkdir -p $W
RES=$OUT/${ID}_${SET}_het.tsv
if [ "${FORCE:-0}" != 1 ] && [ -s $RES ]; then echo "SKIPPED $ID $SET: result exists (FORCE=1 to rerun): $(date)"; exit 0; fi
F=$(awk -v d=$DEP -v t=$TARGET 'BEGIN{printf "%.6f", t / d}')
awk -v f=$F 'BEGIN{exit !(f > 0 && f <= 1)}' || { echo "ERROR: $ID fraction $F (depth $DEP below ${TARGET}x?)"; exit 1; }
for f in $BAM $REF $RF; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
for s in $(seq 1 20); do [ -s $REGD/keep_HiC_scaffold_${s}_regions.txt ] || { echo "ERROR: missing mask regions for scaffold $s"; exit 1; }; done
echo "Task $T: $ID ($GRP), depth ${DEP}x, setting $SET, -downSample $F, $N animals, start $(date)"

# ---- 1. single-animal SAF ----
if [ $SET = A ]; then                                                                       # CHANGED
  OPTS="-minMapQ 20 -minQ 20 -doCounts 1 -setMinDepth 7 -setMaxDepth 40 -gl 1"
else
  OPTS="-ref $REF -minMapQ 30 -minQ 30 -uniqueOnly 1 -only_proper_pairs 1 -baq 1 -doCounts 1 -setMinDepth 5 -gl 2"
fi
echo "  ANGSD options: $OPTS"
angsd -i $BAM -anc $REF -rf $RF $OPTS -doDepth 1 -maxDepth 200 -downSample $F -dosaf 1 -P $P -out $W/$ID > $W/${ID}.angsd.log 2>&1
grep -q "ALL done" $W/$ID.arg 2>/dev/null || { echo "FAILED: ANGSD (no 'ALL done'; see $W/${ID}.angsd.log)"; exit 1; }

# ---- 2. folded 1D SFS per scaffold and version (unchanged from het_01) ----
MAXIT=0
for v in unmasked masked; do
  : > $W/${v}.sfs.lines
  for s in $(seq 1 20); do
    SC=HiC_scaffold_${s}; L=$W/${v}_${SC}.realSFS.log; M=$W/${v}_${SC}.mlines
    X=""; [ $v = masked ] && X="-sites $REGD/keep_${SC}_regions.txt"
    realSFS $W/$ID.saf.idx -r $SC $X -fold 1 -P $P -nSites 20000000 -maxIter 100 -tole 1e-6 > $M 2> $L \
      || { echo "FAILED: realSFS $v $SC"; exit 1; }
    NL=$(grep -c . $M); NB=$(grep -c 'Breaking EM' $L)
    [ "$NL" -ge 1 ] && [ "$(awk 'NF != 3' $M | wc -l)" -eq 0 ] || { echo "FAILED: $v $SC: empty or not 3 values per line"; exit 1; }
    [ "$NB" -eq "$NL" ] || { echo "FAILED: $v $SC: $NL chunks but $NB EM stops (cap 100 hit?)"; exit 1; }
    m=$(grep -o 'Breaking EM.*iter:[0-9]*' $L | sed 's/.*iter://' | sort -n | tail -n 1); [ "$m" -gt "$MAXIT" ] && MAXIT=$m
    cat $M >> $W/${v}.sfs.lines
  done
done

# ---- 3. heterozygosity per version: genome-wide (summed) and median of 20-Mb chunks ----
hz(){ awk '{a+=$1; b+=$2; c+=$3} END {if (c != 0) exit 1; printf "%.0f\t%.8f", a+b, b/(a+b)}' $1; }
med(){ awk '$1 + $2 > 0 {print $2 / ($1 + $2)}' $1 | sort -g | awk '{x[NR] = $1} END {if (NR % 2) printf "%.8f\t%d", x[(NR + 1) / 2], NR; else printf "%.8f\t%d", (x[NR / 2] + x[NR / 2 + 1]) / 2, NR}'; }  # CHANGED
U=$(hz $W/unmasked.sfs.lines) || { echo "FAILED: unmasked SFS not folded (3rd value non-zero)"; exit 1; }
K=$(hz $W/masked.sfs.lines) || { echo "FAILED: masked SFS not folded (3rd value non-zero)"; exit 1; }
UM=$(med $W/unmasked.sfs.lines); KM=$(med $W/masked.sfs.lines)
AD=$(awk '{n=0; s=0; for(i=1;i<=NF;i++){n+=$i; s+=(i-1)*$i}; if (n > 0) printf "%.3f", s/n}' $W/$ID.depthSample)
[ -n "$AD" ] || { echo "FAILED: no depth histogram ($W/$ID.depthSample)"; exit 1; }
printf "ID\tgroup\tsetting\tdepth_table\tfraction\tdepth_achieved\tsites_unmasked\thet_unmasked\tsites_masked\thet_masked\tmedian20Mb_unmasked\tn_chunks_unmasked\tmedian20Mb_masked\tn_chunks_masked\tmax_EM_iter\n" > $RES.tmp
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\n" $ID $GRP $SET $DEP $F $AD "$U" "$K" "$UM" "$KM" $MAXIT >> $RES.tmp
mv $RES.tmp $RES
echo "  $(tail -n 1 $RES)"
echo "Finished $ID $SET: $(date)"
