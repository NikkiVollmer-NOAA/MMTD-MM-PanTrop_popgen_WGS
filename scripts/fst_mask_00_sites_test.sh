#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --job-name=fst_mask_test
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# fst_mask_00_sites_test.sh  (v1, 15 Dec 2026)
# Repeat-masked F_ST (record log section 5, decision 3 = both; decided NV 15 Dec: mask in both the 2D-SFS and the F_ST
# step, all 4 pairs). Before the masked runs: test that realSFS -sites reads the mask as intended, on the smallest
# scaffold (HiC_scaffold_20) and the smallest groups (ATL8, ETP4). Nothing outside fst_mask_test/ is written.
# Mask = rmask_autosomes.bed (RepeatMasker + low mappability + 88-bp element, merged; same as the SNP-set mask).
# Kept regions = scaffold minus mask (bedtools complement), written as ANGSD region lines "chr start end" (1-based,
# inclusive: BED start + 1, BED end) and indexed with "angsd sites index".
# Expected positions are computed independently with bedtools from the unmasked SAF positions. Tests:
#   1. realSFS print of one SAF with -sites: exactly the expected positions?
#   2. 2D-SFS (ATL8 x ETP4) with -sites: total of the expected counts = number of shared kept positions?
#   3. fst index with -sites: fst print gives exactly the shared kept positions?
# Each test prints PASS or FAIL. If ANGSD does not accept the region format, the error is in the log (then: next option).

module load bio/angsd/0.940
source /opt/bioinformatics/mambaforge/etc/profile.d/conda.sh
conda activate ddocent-2.9.8           # bedtools, as make_rmask_beagles.sh

SAF=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
MASK=/scratch2/nvollmer/analysis/repeatfilter/rmask_autosomes.bed
GENOME=/scratch2/nvollmer/psmc/mappability/genome.txt
SC=HiC_scaffold_20
S1=$SAF/ATL8/ATL8_${SC}.saf.idx; S2=$SAF/ETP4/ETP4_${SC}.saf.idx
NF_EXP=153                             # (2*8+1) * (2*4+1)
P=${SLURM_CPUS_PER_TASK:-4}
W=$SAF/fst_mask_test; mkdir -p $W; cd $W || exit 1
for f in $MASK $GENOME $S1 $S2; do [ -s "$f" ] || { echo "ERROR: missing $f"; exit 1; }; done
echo "start $(date)"

# ---- kept regions on the test scaffold ----
awk -v s=$SC 'BEGIN{OFS="\t"} $1==s {print $1, $2}' $GENOME > genome_${SC}.txt
awk -v s=$SC '$1==s' $MASK | cut -f1-3 | sort -k1,1 -k2,2n > mask_${SC}.bed
bedtools complement -i mask_${SC}.bed -g genome_${SC}.txt > keep_${SC}.bed
awk 'BEGIN{OFS="\t"} {print $1, $2 + 1, $3}' keep_${SC}.bed > keep_${SC}_regions.txt
echo "scaffold length $(cut -f2 genome_${SC}.txt); masked $(awk '{s+=$3-$2} END{print s}' mask_${SC}.bed) bp; kept $(awk '{s+=$3-$2} END{print s}' keep_${SC}.bed) bp in $(wc -l < keep_${SC}.bed) regions"
angsd sites index keep_${SC}_regions.txt > sites_index.log 2>&1 || { echo "ERROR: angsd sites index failed:"; cat sites_index.log; exit 1; }
inkeep(){ awk 'BEGIN{OFS="\t"} {print $1, $2 - 1, $2}' | bedtools intersect -u -a stdin -b keep_${SC}.bed | cut -f1,3; }

# ---- 1. one SAF ----
realSFS print $S2 2> /dev/null | cut -f1,2 > etp_all_pos.txt
realSFS print $S2 -sites keep_${SC}_regions.txt 2> print_sites.log | cut -f1,2 > etp_kept_pos.txt
inkeep < etp_all_pos.txt > etp_expected_pos.txt
N0=$(wc -l < etp_all_pos.txt); N1=$(wc -l < etp_kept_pos.txt); NE=$(wc -l < etp_expected_pos.txt)
echo "1. ETP4 $SC: all $N0 positions; with -sites $N1; expected $NE"
cmp -s etp_kept_pos.txt etp_expected_pos.txt && [ "$NE" -gt 0 ] && [ "$NE" -lt "$N0" ] \
  && echo "   PASS: -sites keeps exactly the expected positions" || { echo "   FAIL (see print_sites.log)"; tail -n 5 print_sites.log; }

# ---- shared kept positions of the two groups (independent) ----
realSFS print $S1 2> /dev/null | cut -f1,2 > atl_all_pos.txt
awk '{print $1":"$2}' atl_all_pos.txt | LC_ALL=C sort > a.s; awk '{print $1":"$2}' etp_all_pos.txt | LC_ALL=C sort > e.s
LC_ALL=C comm -12 a.s e.s | tr ':' '\t' | inkeep | sort -k2,2n > both_expected_pos.txt
NB=$(wc -l < both_expected_pos.txt); rm -f a.s e.s
echo "   ATL8 $(wc -l < atl_all_pos.txt) positions; shared with ETP4 and kept (expected): $NB"

# ---- 2. 2D-SFS with -sites ----
realSFS $S1 $S2 -sites keep_${SC}_regions.txt -P $P -nSites 20000000 -maxIter 100 -tole 1e-6 > masked.mlines 2> masked_2dsfs.log
BAD=$(awk -v n=$NF_EXP 'NF != n' masked.mlines | wc -l)
TOT=$(awk '{for(i=1;i<=NF;i++) s+=$i} END{printf "%.0f", s}' masked.mlines)
echo "2. 2D-SFS with -sites: $(grep -c . masked.mlines) chunk line(s), $BAD with wrong field count; total $TOT (expected $NB)"
[ "$BAD" -eq 0 ] && awk -v t=$TOT -v e=$NB 'BEGIN{d=t-e; if(d<0)d=-d; exit !(d <= 1)}' \
  && echo "   PASS" || { echo "   FAIL (see masked_2dsfs.log)"; tail -n 5 masked_2dsfs.log; }

# ---- 3. fst index with -sites ----
awk '{for(i=1;i<=NF;i++) a[i]+=$i} END {for(i=1;i<=NF;i++) printf "%f%s", a[i], (i==NF?ORS:FS)}' masked.mlines > masked.2dsfs
realSFS fst index $S1 $S2 -sfs masked.2dsfs -fstout masked_${SC} -whichFst 1 -sites keep_${SC}_regions.txt -P $P > fst_index.log 2>&1
realSFS fst print masked_${SC}.fst.idx 2> /dev/null | cut -f1,2 | sort -k2,2n > fst_kept_pos.txt
echo "3. fst index with -sites: fst print $(wc -l < fst_kept_pos.txt) positions (expected $NB)"
cmp -s fst_kept_pos.txt both_expected_pos.txt && echo "   PASS" || { echo "   FAIL (see fst_index.log)"; tail -n 5 fst_index.log; }
realSFS fst stats masked_${SC}.fst.idx 2> /dev/null | sed 's/^/   masked fst stats (unweighted, weighted): /'
echo "end $(date)"
