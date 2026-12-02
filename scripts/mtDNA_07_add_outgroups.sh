#!/bin/bash
# Step 4: add the three Stenoninae outgroups (Cunha et al. 2011; GenBank JF681038.1 Steno bredanensis,
# JF681039.1 Sotalia guianensis, JF681040.1 Sotalia fluviatilis) to the master alignment for the tree only.
# mafft --add --keeplength keeps every existing column, so column numbers, partitions and datasets are unchanged;
# outgroup bases that would need new columns (insertions relative to the alignment) are dropped and listed in the .map file.
# The population-genetic master alignment itself is not modified.
# Requires the user conda env "mafft" (MAFFT v7.526). Run on the login node (seconds).

DIR=/scratch2/nvollmer/analysis/mtDNA
OG=$DIR/tree/outgroups_Cunha2011.fasta
ALN=$DIR/Stenella_all190_mafft_edited_v1.fasta
OUT=$DIR/tree/Stenella_all190_plus3outgroups.fasta

sed -i 's/\r$//' $OG                                     # Windows line endings from the browser download
# short headers = accession only (matches tree_ids_179.txt)
awk '/^>/{print $1; next}{print}' $OG > $DIR/tree/outgroups_short.fasta
echo "outgroups:"; awk '/^>/{if(s)print n, length(s); n=$1; s=""; next}{s=s$0}END{print n, length(s)}' $DIR/tree/outgroups_short.fasta

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mafft
mafft --version 2>&1
mafft --add $DIR/tree/outgroups_short.fasta --keeplength --mapout --thread 4 $ALN > $OUT
conda deactivate

echo "result: $(grep -c '>' $OUT) sequences"
awk '/^>/{if(s)print length(s); s=""; next}{s=s$0}END{print length(s)}' $OUT | sort | uniq -c   # all lengths must be 16392
# check the original 190 rows are unchanged
python3 - "$ALN" "$OUT" <<'PY'
import sys
def rd(f):
    d={};c=None
    for l in open(f):
        l=l.strip()
        if l.startswith('>'): c=l[1:].split()[0]; d[c]=[]
        elif c: d[c].append(l.upper())
    return {k:''.join(v) for k,v in d.items()}
a,b=rd(sys.argv[1]),rd(sys.argv[2])
same=sum(a[k]==b.get(k) for k in a)
print(f"original rows unchanged: {same} of {len(a)}")
for k in b:
    if k not in a: print(f"  {k}: {sum(ch!='-' for ch in b[k])} bases placed, {b[k].count('-')} gaps")
PY
echo "outgroup bases dropped by --keeplength (insertions relative to the alignment; none listed = 0):"
awk '/^>/{n=$1; next} /^#/{next} {split($0,a,", "); if(a[3]=="-") d[n]++} END{for(k in d) print "  " k, d[k]}' $DIR/tree/outgroups_short.fasta.map
