#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --mail-type=END
#SBATCH --mail-user=nicole.vollmer@noaa.gov
#SBATCH --partition=himem
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=10-00:00:00   # 17 Dec 2026: was 4 days; GATK set-up with concat.intervals is slow (job 222295 cancelled, rerun 224734)
#SBATCH --job-name=rebuild_1Slon001
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# rebuild_1Slon001_bam.sh  (v4, 15 Dec 2026; v3 15 Dec; v1/v2 14 Dec)
# Rebuild the BAM of 1Slon001 (S. longirostris, mother of 1Slon001f) from its own reads only.
# Why: Bam_merge.sh selected lane BAMs with find -name "${sample}*.bam" (prefix match), so the existing
#   1Slon001_clipped_realigned.bam also contains all lanes of 1Slon001f (read groups SM:1Slon001 and SM:1Slon001f;
#   code review 14 Dec 2026). Every other BAM was checked and is clean.
# Same steps and settings as the original pipeline; only the input selection is exact:
#   1. bwa-mem2 2.2.1 mem, one run per lane, read group as in Align.sh (ID = LB = SM = 1Slon001), samtools 1.19 sort
#      inputs: the 5 paired trimmed lanes the original BAM used (NOA015 L001-L003, NOA015 rerun L001-L002).
#      The original trimmed files are gone; these copies were made 10/14 Sep 2026 with identical Trimmomatic settings
#      (ILLUMINACLIP:NexteraPE_NT.fa:2:30:10:8:TRUE SLIDINGWINDOW:5:15 MINLEN:40; checked in the Nextflow .command.sh files).
#   2. samtools merge of exactly these 5 lane BAMs, then sort (as Bam_merge.sh)
#   3. Picard 2.23.9 MarkDuplicates, default settings, java -Xmx96g (as picard.sh; v4, see below)
#   4. bamUtil 1.0.5 clipOverlap --stats --poolSize 10000000 (as bamutil.sh)
#   5. GATK 3.8 IndelRealigner, targets concat.intervals, USE_READS (as the original run, confirmed from the BAM header).
#      Difference: the original realigned 30 BAMs together per batch; this realigns one BAM alone. IndelRealigner then
#      builds consensuses from this animal's reads only, which can change a few alignments around indels.
# Output: OUT/1Slon001_clipped_realigned.bam (+ .bai). The existing BAM is not touched.
# Checks at the end: only SM:1Slon001 in the read groups; merge record lists only 1Slon001 lanes; read count compared
#   with the 1Slon001 read groups of the existing (mixed) BAM.
# v2 (14 Dec 2026, evening): first run (job 221608) aligned and merged, then sambamba markdup failed with
#   "Too many open files" (its temporary files exceeded the per-process open-file limit). Fix (NV, option A): raise the
#   soft open-file limit to the hard limit at the start; the markdup command itself is unchanged. Restart skips the
#   finished lane BAMs (as before) and now also the merge if 1Slon001.combined.bam exists and passes samtools quickcheck;
#   leftover sambamba temp folders from the failed run are removed before markdup.
# v3 (15 Dec 2026): v2 run 221672 was killed at markdup (out of memory at 80G); rerun 221732 (himem, --mem=200G,
#   unchanged script) completed markdup and clipOverlap, then GATK 3.8 stopped at once with "Could not find walker with
#   name: IndelRealigner": the node's default java is now Java 17 (updated Jul 2026); GATK 3.8 needs Java 8 (the
#   realignment scripts never loaded Java, so the 2025 runs used the then-default). Fixes, no change to the results:
#   (a) GATK runs with Java 8 by full path (/usr/lib/jvm/jre-1.8.0/bin/java; the script stops unless it reports 1.8);
#   (b) markdup and clipOverlap are skipped when their outputs exist and pass samtools quickcheck (clipped BAM also
#       needs its index), as the lane alignments and the merge already were.
#   Rerun: sbatch rebuild_1Slon001_bam.sh   (header resources suffice: realignment only, java -Xmx60g)
# v4 (15 Dec 2026): all 190 original BAMs carry one @PG ID:MarkDuplicates VN:2.23.9 line and none from sambamba
#   (header check by NV, 15 Dec), so the originals were duplicate-marked with Picard (picard.sh), not sambamba as
#   assumed in v1-v3 (code review R3.4 corrected). v4 uses Picard 2.23.9 MarkDuplicates with the same command as
#   picard.sh (default settings, as recorded in the 7Satt014 header; -Xmx96g; himem). Run with Java 8, like GATK: the
#   2025 runs used the then-default java, which must have been Java 8 because GATK 3.8 ran under it.
#   NV decided to start over: v3 job 222046 cancelled and all v1-v3 outputs deleted; v4 runs every step.
#   sambamba and its open-file fix removed. Extra check: duplicate-flagged reads compared with the 1Slon001 read groups
#   of the old BAM (also Picard-marked, per library, so the counts should be close).

set -uo pipefail
module load aligners/bwa-mem2/2.2.1
module load bio/samtools/1.19
module load bio/bamutil/1.0.5
module load bio/picard/2.23.9                                      # sets $PICARD (as picard.sh)

ID=1Slon001
REFGZ=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta.gz      # bwa-mem2 index (as Align.sh)
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta           # uncompressed + .fai + .dict (GATK)
INTERVALS=/scratch2/nvollmer/analysis/Clipped/intervals/concat.intervals
GATK=~/bin/GenomeAnalysisTK.jar
JAVA8=/usr/lib/jvm/jre-1.8.0/bin/java                              # v3: GATK 3.8 needs Java 8
TRIM=/scratch2/nvollmer/scripts/trimmed_trimmomatic
OLD=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/${ID}_clipped_realigned.bam
OUT=/scratch2/nvollmer/analysis/rebuild_${ID}
T=$SLURM_CPUS_PER_TASK
mkdir -p $OUT/lanes $OUT/tmp
cd $OUT
fail() { echo "FAILED: $1 ($(date))"; exit 1; }
[ -n "${PICARD:-}" ] && [ -s "$PICARD" ] || fail "PICARD jar not set by module bio/picard/2.23.9"

# run tag : trimmed-file folder : lane
LANES="NOA015:NOA015:L001 NOA015:NOA015:L002 NOA015:NOA015:L003 NOA015rerun:NOA015rerun:L001 NOA015rerun:NOA015rerun:L002"
for x in $LANES; do
  IFS=: read run dir lane <<< "$x"
  for r in R1 R2; do f=$TRIM/$dir/${ID}_S59_${lane}_paired.$r.fq.gz; [ -s "$f" ] || fail "missing $f"; done
done
for f in $REFGZ.0123 $REFGZ.bwt.2bit.64 $REFGZ.pac $REFGZ.amb $REFGZ.ann $REF $REF.fai $INTERVALS $GATK $JAVA8 $OLD; do [ -e "$f" ] || fail "missing $f"; done   # bwa-mem2 needs only the index files (Jan 2025), not the .fasta.gz itself
JV=$($JAVA8 -version 2>&1 | head -n 1)
echo "$JV" | grep -q '"1\.8' || fail "Java 8 needed for GATK 3.8, got: $JV"
echo "GATK and Picard java: $JV"
echo "Picard: $PICARD"
echo "inputs OK, start $(date)"

# ---- 1. align each lane ----
RG="@RG\tID:${ID}\tPL:Illumina\tPU:x\tLB:${ID}\tSM:${ID}"
LANE_BAMS=""
for x in $LANES; do
  IFS=: read run dir lane <<< "$x"
  o=lanes/${ID}_${run}_${lane}.bam
  if [ ! -s $o ]; then
    echo "[$(date)] bwa-mem2 $run $lane"
    bwa-mem2 mem -t $T -R "$RG" $REFGZ $TRIM/$dir/${ID}_S59_${lane}_paired.R1.fq.gz $TRIM/$dir/${ID}_S59_${lane}_paired.R2.fq.gz | \
      samtools view -S -h -u - | samtools sort -@ 4 -T tmp/${run}_${lane} -O BAM -o $o - || fail "align $run $lane"
  fi
  LANE_BAMS="$LANE_BAMS $o"
done

# ---- 2. merge exactly these lanes ----
if [ -s ${ID}.combined.bam ] && samtools quickcheck ${ID}.combined.bam; then
  echo "[$(date)] merge: ${ID}.combined.bam exists and passes quickcheck - skipped"
else
  echo "[$(date)] merge:$LANE_BAMS"
  samtools merge -@ 4 - $LANE_BAMS | samtools sort -@ 4 -T tmp/${ID}.merge -O bam -o ${ID}.combined.bam || fail "merge"
fi

# ---- 3-4. mark duplicates, clip overlapping read pairs (v3: skipped if already complete) ----
if [ -s ${ID}_clipped.bam ] && [ -s ${ID}_clipped.bam.bai ] && samtools quickcheck ${ID}_clipped.bam; then
  echo "[$(date)] markdup + clipOverlap: ${ID}_clipped.bam (+ .bai) exists and passes quickcheck - skipped"
else
  if [ -s ${ID}_mkdup.bam ] && samtools quickcheck ${ID}_mkdup.bam; then
    echo "[$(date)] markdup: ${ID}_mkdup.bam exists and passes quickcheck - skipped"
  else
    echo "[$(date)] Picard MarkDuplicates"
    $JAVA8 -Xmx96g -jar $PICARD MarkDuplicates I=${ID}.combined.bam O=${ID}_mkdup.bam TMP_DIR=$OUT/tmp M=${ID}.metrics.txt || fail "markdup"
  fi
  echo "[$(date)] clipOverlap"
  bam clipOverlap --in ${ID}_mkdup.bam --out ${ID}_clipped.bam --stats --poolSize 10000000 || fail "clipOverlap"
  samtools index ${ID}_clipped.bam || fail "index clipped"
fi

# ---- 5. indel realignment ----
echo "[$(date)] IndelRealigner"
$JAVA8 -Xmx60g -Djava.io.tmpdir=$OUT/tmp -jar $GATK -T IndelRealigner -R $REF -I ${ID}_clipped.bam \
  -targetIntervals $INTERVALS --consensusDeterminationModel USE_READS -o ${ID}_clipped_realigned.bam || fail "IndelRealigner"
[ -s ${ID}_clipped_realigned.bai ] && mv ${ID}_clipped_realigned.bai ${ID}_clipped_realigned.bam.bai
samtools index ${ID}_clipped_realigned.bam 2>/dev/null

# ---- checks ----
echo ""
echo "=== CHECKS ($(date))"
echo "read-group samples (expected only $ID): $(samtools view -H ${ID}_clipped_realigned.bam | grep '^@RG' | grep -o 'SM:[^[:space:]]*' | sort -u | tr '\n' ' ')"
echo "merge inputs (expected 5 lanes of $ID only): $(samtools view -H ${ID}_clipped_realigned.bam | grep '^@PG' | grep -m1 'merge' | grep -o '[^ /]*\.bam' | tr '\n' ' ')"
NEW=$(samtools view -c -F 0x900 ${ID}_clipped_realigned.bam)
# read groups of the old (mixed) BAM that belong to 1Slon001, not 1Slon001f
samtools view -H $OLD | grep '^@RG' | grep -P "\tSM:${ID}(\t|$)" | grep -o 'ID:[^[:space:]]*' | cut -c4- > tmp/old_rg_${ID}.txt
OLDN=$(samtools view -c -F 0x900 -R tmp/old_rg_${ID}.txt $OLD)
echo "primary reads: rebuilt $NEW; old BAM, $ID read groups ($(wc -l < tmp/old_rg_${ID}.txt) RG IDs) $OLDN; difference $((NEW - OLDN))"
echo "Picard @PG (expected 1 MarkDuplicates VN:2.23.9): $(samtools view -H ${ID}_clipped_realigned.bam | grep '^@PG' | grep -c 'ID:MarkDuplicates.*VN:2.23.9')"
echo "duplicate-flagged primary reads: rebuilt $(samtools view -c -f 0x400 -F 0x900 ${ID}_clipped_realigned.bam); old BAM, $ID read groups $(samtools view -c -f 0x400 -F 0x900 -R tmp/old_rg_${ID}.txt $OLD)"
echo "Done $(date). Intermediate files kept in $OUT (lanes/, combined, mkdup, metrics, clipped); delete after checking."
