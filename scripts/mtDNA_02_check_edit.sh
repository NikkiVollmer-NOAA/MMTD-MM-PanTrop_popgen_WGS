#!/bin/bash
# Check a hand-edited alignment against the original MAFFT alignment.
# Confirms that only gaps moved, and reports exactly which sequences and columns changed.
# Usage: bash mtDNA_02_check_edit.sh <original.fasta> <edited.fasta>
# Expected for edit 1 (1 Dec 2026): 2 sequences changed (1Slon001, 1Slon001f), columns 15474 and 15478 only;
#   gap columns 12 -> 11.

set -euo pipefail
ORIG=$1; EDIT=$2
# tr -d '\r' removes Windows line endings (e.g. from a Geneious export on a PC)
linearize() { tr -d '\r' < "$1" | awk '/^>/{if(id)print id"\t"toupper(s); id=substr($1,2); s=""; next}{s=s $0} END{print id"\t"toupper(s)}' | sort; }
echo "Windows line endings in edited file: $(grep -c $'\r' "$2" || true) lines (handled automatically)"
linearize $ORIG > /tmp/orig_lin.tsv
linearize $EDIT > /tmp/edit_lin.tsv

echo "sequences: original $(wc -l < /tmp/orig_lin.tsv), edited $(wc -l < /tmp/edit_lin.tsv)   (expected 190 and 190)"
if diff <(cut -f1 /tmp/orig_lin.tsv) <(cut -f1 /tmp/edit_lin.tsv) > /dev/null; then echo "same IDs in both: yes"
else echo "same IDs in both: NO -- names differ, so the remaining checks would compare nothing. First differences:"
  diff <(cut -f1 /tmp/orig_lin.tsv) <(cut -f1 /tmp/edit_lin.tsv) | head -6; exit 1; fi
echo "aligned length(s) in edited: $(awk -F'\t' '{print length($2)}' /tmp/edit_lin.tsv | sort -u | tr '\n' ' ')  (expected 16392)"
echo "characters other than ACGT and '-' in edited: $(cut -f2 /tmp/edit_lin.tsv | tr -d 'ACGT\n-' | wc -c)   (expected 0)"
echo "sequences whose bases changed (ignoring gaps): $(join -t $'\t' /tmp/orig_lin.tsv /tmp/edit_lin.tsv | \
  awk -F'\t' '{a=$2; b=$3; gsub("-","",a); gsub("-","",b); if(a!=b) print}' | wc -l)   (expected 0)"
echo "sequences that differ in the alignment, and the columns that differ:"
join -t $'\t' /tmp/orig_lin.tsv /tmp/edit_lin.tsv | awk -F'\t' '$2!=$3 {
  cols=""; for(i=1;i<=length($2);i++) if(substr($2,i,1)!=substr($3,i,1)) cols=cols" "i;
  printf "  %-10s columns:%s\n      original: %s\n      edited:   %s\n", $1, cols, substr($2,15466,20), substr($3,15466,20) }'
gapcols() { cut -f2 $1 | awk '{for(i=1;i<=length($0);i++) if(substr($0,i,1)=="-") g[i]=1} END{n=0; for(k in g) n++; print n}'; }
echo "columns containing a gap: original $(gapcols /tmp/orig_lin.tsv), edited $(gapcols /tmp/edit_lin.tsv)   (expected 12 -> 11)"
echo "(original/edited excerpts show columns 15466-15485)"
