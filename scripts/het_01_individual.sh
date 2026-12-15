#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --job-name=het_ind
#SBATCH --output=%x.%A.%a.out
#SBATCH --error=%x.%A.%a.err
#SBATCH --array=1-143%20
# het_01_individual.sh  (v2, 15 Dec 2026; v1 the same day)
# v2: also records each animal's achieved depth after downsampling (-doDepth 1 -maxDepth 100; mean over the sites
#   kept, from the .depthSample histogram), so het_02 can check that animals end up at similar depths and that
#   heterozygosity does not follow it. Reason: het_00_test.sh (7Satt016) reached 5.6x, not 5.0x, because the table
#   depth (coverage run, SNP sites) is lower than the depth at all sites with data. Time limit 8 h (test: ~53 s per
#   ANGSD run on HiC_scaffold_20, so ~35 min for all 20 scaffolds). Downsampling note corrected: it is repeatable
#   (the test's two downsampled runs kept identical sites).
# Individual genome-wide heterozygosity (record log section 5; design decided NV 15 Dec 2026). One animal per task.
#   Animals: het_depths.tsv rows with keep_5x = TRUE, in file order (9 ATL incl. 7Satt013 + 134 GoM = 143 tasks).
#   1. ANGSD single-animal SAF on all 20 autosomal scaffolds (-rf autosomes_1-20.txt): -dosaf 1 -gl 1, reference as
#      -anc, -minMapQ 20 -minQ 20 (as the F_ST SAFs); reads downsampled to 5x (-downSample 5 / autosomal depth from
#      het_depths.tsv; repeatable: two runs keep the same reads); sites kept if the
#      animal has 2-10 reads after downsampling (-doCounts 1 -setMinDepth 2 -setMaxDepth 10 = 1/3x-2x of 5x; checked
#      on real data with het_00_test.sh).
#   2. realSFS folded 1D SFS per scaffold (-r scaffold -fold 1 -nSites 20000000 -maxIter 100 -tole 1e-6), unmasked and
#      repeat-masked (-sites fst_rmask_regions/keep_<scaffold>_regions.txt, the format tested 15 Dec); every chunk must
#      stop before iteration 100; each line 3 values with the last 0 (folded, one diploid animal).
#   3. The 20 per-scaffold SFS summed per version; heterozygosity = class 1 / total (ANGSD wiki "Heterozygosity").
# Result: saf_autosomes/het_auto/<ID>_het.tsv. An animal with a result is skipped (FORCE=1 to rerun). The SAF files
# (several GB per animal) are kept until het_02 has been checked; delete het_auto/<ID>/<ID>.saf.* afterwards.

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
RF=$BASEDIR/ANGSDresults/regions/autosomes_1-20.txt
TAB=$BASEDIR/ANGSDresults/het_depths.tsv
SAF=$BASEDIR/ANGSDresults/saf_autosomes
REGD=$SAF/fst_rmask_regions
OUT=$SAF/het_auto
TARGET=5; P=${SLURM_CPUS_PER_TASK:-4}

T=$SLURM_ARRAY_TASK_ID
read ID GRP DEP <<< "$(awk -F'\t' 'NR > 1 && $4 == "TRUE"' $TAB | awk -F'\t' -v t=$T 'NR == t {print $1, $2, $3}')"
[ -n "$ID" ] || { echo "ERROR: no animal for task $T (keep_5x rows: $(awk -F'\t' 'NR>1 && $4=="TRUE"' $TAB | wc -l))"; exit 1; }
BAM=$BASEDIR/${ID}_clipped_realigned.bam
W=$OUT/$ID; mkdir -p $W
RES=$OUT/${ID}_het.tsv
if [ "${FORCE:-0}" != 1 ] && [ -s $RES ]; then echo "SKIPPED $ID: result exists (FORCE=1 to rerun): $(date)"; exit 0; fi
F=$(awk -v d=$DEP -v t=$TARGET 'BEGIN{printf "%.6f", t / d}')
awk -v f=$F 'BEGIN{exit !(f > 0 && f <= 1)}' || { echo "ERROR: $ID fraction $F (depth $DEP below ${TARGET}x?)"; exit 1; }
for f in $BAM $REF $RF; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
for s in $(seq 1 20); do [ -s $REGD/keep_HiC_scaffold_${s}_regions.txt ] || { echo "ERROR: missing mask regions for scaffold $s"; exit 1; }; done
echo "Task $T: $ID ($GRP), depth ${DEP}x, -downSample $F, start $(date)"

# ---- 1. single-animal SAF ----
angsd -i $BAM -anc $REF -rf $RF -minMapQ 20 -minQ 20 -doCounts 1 -setMinDepth 2 -setMaxDepth 10 \
  -doDepth 1 -maxDepth 100 -downSample $F -dosaf 1 -gl 1 -P $P -out $W/$ID > $W/${ID}.angsd.log 2>&1
grep -q "ALL done" $W/$ID.arg 2>/dev/null || { echo "FAILED: ANGSD (no 'ALL done'; see $W/${ID}.angsd.log)"; exit 1; }

# ---- 2. folded 1D SFS per scaffold and version ----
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

# ---- 3. heterozygosity per version ----
hz(){ awk '{a+=$1; b+=$2; c+=$3} END {if (c != 0) exit 1; printf "%.0f\t%.8f", a+b, b/(a+b)}' $1; }
U=$(hz $W/unmasked.sfs.lines) || { echo "FAILED: unmasked SFS not folded (3rd value non-zero)"; exit 1; }
K=$(hz $W/masked.sfs.lines) || { echo "FAILED: masked SFS not folded (3rd value non-zero)"; exit 1; }
AD=$(awk '{n=0; s=0; for(i=1;i<=NF;i++){n+=$i; s+=(i-1)*$i}; if (n > 0) printf "%.3f", s/n}' $W/$ID.depthSample)
[ -n "$AD" ] || { echo "FAILED: no depth histogram ($W/$ID.depthSample)"; exit 1; }
printf "ID\tgroup\tdepth_table\tfraction\tdepth_achieved\tsites_unmasked\thet_unmasked\tsites_masked\thet_masked\tmax_EM_iter\n" > $RES.tmp
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\n" $ID $GRP $DEP $F $AD "$U" "$K" $MAXIT >> $RES.tmp
mv $RES.tmp $RES
echo "  $(tail -n 1 $RES)"
echo "Finished $ID: $(date)"
