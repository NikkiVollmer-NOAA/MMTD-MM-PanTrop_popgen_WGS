#!/bin/bash
# mtDNA Step 2: master alignment of all 190 mitogenomes (MitoPilot 1.6.0 exports, batches 1-4).
#   1. combine the four exports and shorten headers to the sample ID
#   2. check the combined input (190 sequences, unique IDs, lengths, bases)
#   3. align with MAFFT --auto
#   4. check the alignment (190 sequences, one aligned length, ungapped sequences unchanged)
# Quick (seconds to minutes); can run on the login node.
# Requires the user conda env "mafft" (MAFFT v7.526).

set -euo pipefail
MP=/scratch2/nvollmer/MitoPilot
OUT=/scratch2/nvollmer/analysis/mtDNA
mkdir -p $OUT && cd $OUT

# one line per sequence: "ID<TAB>SEQUENCE" (upper case, gaps kept)
linearize() { awk '/^>/{if(id)print id"\t"toupper(s); id=substr($1,2); s=""; next}{s=s $0} END{print id"\t"toupper(s)}' "$1"; }

# ---- 1. combine + shorten headers ("8Satt065 [organism=...] ..." -> "8Satt065") ----
for b in 1 2 3 4; do cat $MP/Stenella_batch${b}/out/export/Stenella_batch${b}/Stenella_batch${b}.fasta; done | \
  sed 's/^>\([^ ]*\).*/>\1/' > Stenella_all190.fasta

# ---- 2. input checks ----
linearize Stenella_all190.fasta > input_linear.tsv
echo "== input checks"
echo "sequences: $(wc -l < input_linear.tsv)   (expected 190)"
echo "duplicate IDs: $(cut -f1 input_linear.tsv | sort | uniq -d | wc -l)   (expected 0)"
echo "lengths (bp: count), expected 16384-16387:"
awk -F'\t' '{print length($2)}' input_linear.tsv | sort -n | uniq -c | awk '{print "  "$2": "$1}'
echo "non-ACGT characters: $(cut -f2 input_linear.tsv | tr -d 'ACGT\n' | wc -c)   (expected 0)"

# ---- 3. MAFFT ----
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mafft
mafft --version 2>&1 | tee mafft_version.txt
mafft --auto --thread 4 Stenella_all190.fasta > Stenella_all190_mafft.fasta 2> mafft.log
conda deactivate
echo "strategy chosen by --auto: $(grep -m1 -o -E '(FFT-NS-[0-9i]+|L-INS-i|G-INS-i|E-INS-i|NW-NS-[0-9i]+)' mafft.log || echo 'see mafft.log')"

# ---- 4. alignment checks ----
linearize Stenella_all190_mafft.fasta > aln_linear.tsv
echo "== alignment checks"
echo "aligned sequences: $(wc -l < aln_linear.tsv)   (expected 190)"
echo "aligned length(s): $(awk -F'\t' '{print length($2)}' aln_linear.tsv | sort -u | tr '\n' ' ')  (expected a single value)"
echo "sequences changed by alignment, ignoring gaps: $(join -t $'\t' <(sort input_linear.tsv) \
  <(awk -F'\t' '{gsub("-","",$2); print $1"\t"$2}' aln_linear.tsv | sort) -a1 -a2 -o 0,1.2,2.2 | \
  awk -F'\t' '$2!=$3' | wc -l)   (expected 0)"
echo "columns containing a gap: $(cut -f2 aln_linear.tsv | \
  awk '{for(i=1;i<=length($0);i++) if(substr($0,i,1)=="-") g[i]=1} END{print length(g)}')"
echo "output: $OUT/Stenella_all190_mafft.fasta"
