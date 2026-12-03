#!/bin/bash
# mtDNA_24_mitogenome_coverage.sh (v1, 3 Dec 2026)
# Read depth of each final MitoPilot assembly, from the assembly BAMs (samtools coverage).
# For each of the 190 animals, use the depth-capped reassembly (assemble/conspecific_r200) if it exists,
# otherwise the original (assemble/conspecific). Assemblies with several contigs are summed over contigs:
# reads = total, mean depth = length-weighted mean, covered = total covered bases / total length.
# Output: /scratch2/nvollmer/analysis/mtDNA/mitogenome_coverage.tsv
module load bio/samtools
OUT=/scratch2/nvollmer/analysis/mtDNA/mitogenome_coverage.tsv
grep ">" /scratch2/nvollmer/analysis/mtDNA/Stenella_all190_mafft_edited_v1.fasta | sed 's/>//; s/ .*//' | sort > /scratch2/nvollmer/analysis/mtDNA/ids190.txt
echo -e "id\tbatch\tassembly\tn_contigs\tlength\treads\tpct_covered\tmean_depth\tbam" > $OUT
while read id; do
  b=$(ls /scratch2/nvollmer/MitoPilot/Stenella_batch*/out/${id}/assemble/conspecific_r200/${id}_assembly_1.bam 2>/dev/null | head -1)
  a=conspecific_r200
  if [ -z "$b" ]; then
    b=$(ls /scratch2/nvollmer/MitoPilot/Stenella_batch*/out/${id}/assemble/conspecific/${id}_assembly_1.bam 2>/dev/null | head -1); a=conspecific
  fi
  if [ -z "$b" ]; then echo -e "${id}\tNA\tnot_found\tNA\tNA\tNA\tNA\tNA\tNA" >> $OUT; continue; fi
  n=$(ls /scratch2/nvollmer/MitoPilot/Stenella_batch*/out/${id}/assemble/*/${id}_assembly_1.bam 2>/dev/null | wc -l)
  batch=$(echo "$b" | grep -o "Stenella_batch[0-9]*")
  samtools coverage "$b" | awk -v id="$id" -v bt="$batch" -v as="$a" -v bam="$b" '
    NR > 1 { L = $3 - $2 + 1; len += L; reads += $4; cov += $5; dep += $7 * L; k++ }
    END { printf "%s\t%s\t%s\t%d\t%d\t%d\t%.2f\t%.1f\t%s\n", id, bt, as, k, len, reads, 100 * cov / len, dep / len, bam }' >> $OUT
done < /scratch2/nvollmer/analysis/mtDNA/ids190.txt
echo "animals: $(tail -n +2 $OUT | wc -l); not found: $(grep -c not_found $OUT); r200 reassemblies: $(grep -c conspecific_r200 $OUT); multi-contig: $(tail -n +2 $OUT | awk '$4 > 1' | wc -l)"
echo "--- lowest 10 by mean depth"; tail -n +2 $OUT | sort -t$'\t' -k8,8g | head -10 | cut -f1-8
echo "--- highest 5"; tail -n +2 $OUT | sort -t$'\t' -k8,8g | tail -5 | cut -f1-8
echo "--- multi-contig assemblies"; tail -n +2 $OUT | awk -F'\t' '$4 > 1' | cut -f1-8
echo "--- summary of mean depth"
tail -n +2 $OUT | grep -v not_found | cut -f8 | sort -g | awk '{a[NR]=$1} END {print "n", NR, "min", a[1], "q25", a[int(NR/4)], "median", a[int((NR+1)/2)], "q75", a[int(3*NR/4)], "max", a[NR]}'
