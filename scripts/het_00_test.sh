#!/bin/bash
#SBATCH -D /scratch2/nvollmer/log
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --job-name=het_test
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
# het_00_test.sh  (v1, 15 Dec 2026)
# Individual heterozygosity (record log section 5; design decided NV 15 Dec 2026: single-animal SAF -> folded 1D SFS ->
# heterozygosity = SFS class 1 / total, ANGSD wiki "Heterozygosity"; each BAM downsampled to 5x with -downSample
# (fraction = 5 / the animal's autosomal depth in het_depths.tsv); sites kept if the animal has 2-10 reads (1/3x-2x of
# 5x); -minMapQ 20 -minQ 20 as the F_ST SAFs; all 20 autosomal scaffolds; unmasked and repeat-masked).
# This test runs ONE animal on the smallest scaffold (HiC_scaffold_20) to check, before the full array:
#   A. downsampled, no depth filter, depth histogram (-doDepth): the achieved depth (should be about 5x);
#   B. downsampled, with -setMinDepth 2 -setMaxDepth 10, depth histogram: the filter must act on the DOWNSAMPLED depth.
#      Pass if (1) B's sites (realSFS print) equal A's sites with 2-10 reads to within 0.5% (A and B draw reads
#      independently, so they differ slightly), and (2) B's histogram has no sites outside 2-10;
#   C. not downsampled, no depth filter, depth histogram: the full depth, for comparison with het_depths.tsv;
#   and the run time per scaffold, to estimate the full array. Writes only into saf_autosomes/het_test/.
# Run: sbatch het_00_test.sh [animal ID, default 7Satt016]

module load bio/angsd/0.940

BASEDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned
REF=/scratch2/nvollmer/refseq/Stenella_attenuata_HiC.fasta
TAB=$BASEDIR/ANGSDresults/het_depths.tsv
W=$BASEDIR/ANGSDresults/saf_autosomes/het_test; mkdir -p $W; cd $W || exit 1
ID=${1:-7Satt016}; SC=HiC_scaffold_20; TARGET=5; P=${SLURM_CPUS_PER_TASK:-4}
BAM=$BASEDIR/${ID}_clipped_realigned.bam
[ -s "$TAB" ] || { echo "ERROR: missing $TAB"; exit 1; }
[ -s "$BAM" ] || { echo "ERROR: missing $BAM"; exit 1; }
DEP=$(awk -F'\t' -v s=$ID 'NR > 1 && $1 == s {print $3}' $TAB)
[ -n "$DEP" ] || { echo "ERROR: $ID not in $TAB"; exit 1; }
F=$(awk -v d=$DEP -v t=$TARGET 'BEGIN{printf "%.6f", t / d}')
awk -v f=$F 'BEGIN{exit !(f > 0 && f <= 1)}' || { echo "ERROR: fraction $F (depth $DEP below ${TARGET}x?)"; exit 1; }
echo "animal $ID, depth in table ${DEP}x, -downSample $F (target ${TARGET}x), $SC; start $(date)"

COMMON="-i $BAM -anc $REF -r ${SC}: -minMapQ 20 -minQ 20 -doCounts 1 -doDepth 1 -maxDepth 100 -dosaf 1 -gl 1 -P $P"
t0=$(date +%s); angsd $COMMON -downSample $F -out A > A.log 2>&1 || { echo "FAILED: run A (see A.log)"; exit 1; }; tA=$(( $(date +%s) - t0 ))
t0=$(date +%s); angsd $COMMON -downSample $F -setMinDepth 2 -setMaxDepth 10 -out B > B.log 2>&1 || { echo "FAILED: run B (see B.log)"; exit 1; }; tB=$(( $(date +%s) - t0 ))
t0=$(date +%s); angsd $COMMON -out C > C.log 2>&1 || { echo "FAILED: run C (see C.log)"; exit 1; }; tC=$(( $(date +%s) - t0 ))
for r in A B C; do grep -q "ALL done" $r.arg || { echo "FAILED: run $r has no 'ALL done' in $r.arg"; exit 1; }; done

# depth histograms: one line, counts of sites with depth 0, 1, ..., 100 (last bin = 100 or more)
hist(){ awk '{n=0; s=0; for(i=1;i<=NF;i++){n+=$i; s+=(i-1)*$i}; printf "%.0f %.3f", n, s/n}' $1.depthSample; }
band(){ awk -v lo=$2 -v hi=$3 '{s=0; for(i=lo+1;i<=hi+1 && i<=NF;i++) s+=$i; printf "%.0f", s}' $1.depthSample; }
read nA mA <<< "$(hist A)"; read nC mC <<< "$(hist C)"
A210=$(band A 2 10); B_in=$(band B 2 10); B_all=$(hist B | cut -d' ' -f1)
SB=$(realSFS print B.saf.idx 2> /dev/null | wc -l)
echo ""
echo "C (full depth):   sites $nC, mean depth ${mC}x (table: ${DEP}x; the table is SNP-site depth)"
echo "A (downsampled):  sites $nA, mean depth ${mA}x (target ${TARGET}x); sites with 2-10 reads: $A210"
echo "B (downsampled, 2-10 filter): sites in SAF $SB; histogram: $B_in of $B_all sites within 2-10"
awk -v a=$A210 -v b=$SB 'BEGIN{d=(b-a)/a; if(d<0)d=-d; exit !(d < 0.005)}' \
  && echo "  PASS 1: B's sites = A's sites with 2-10 reads (within 0.5%)" || echo "  FAIL 1: B's sites differ from A's 2-10 count by > 0.5%"
[ "$B_in" = "$B_all" ] && echo "  PASS 2: no site outside 2-10 in B" || echo "  FAIL 2: B has sites outside 2-10"
echo "time on $SC (52.9 Mb): A ${tA} s, B ${tB} s, C ${tC} s; all 20 scaffolds (1,960 Mb) are about 37x that per run"
echo "end $(date)"
