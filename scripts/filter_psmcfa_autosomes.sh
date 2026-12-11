#!/bin/bash
# filter_psmcfa_autosomes.sh  (11 Dec 2026)
# Keep only the autosomal scaffolds (HiC_scaffold_1-20) of the 8 existing PSMC inputs (log section 6; route (a), NV 11 Dec 2026).
# The consensus of each scaffold is built independently, so this equals a consensus run restricted to scaffolds 1-20.
# Reads /scratch2/nvollmer/psmc/consensus/<ID>.psmcfa (unchanged); writes /scratch2/nvollmer/psmc/consensus_auto/<ID>.psmcfa.
# Run on the login node (a few minutes).

IN=/scratch2/nvollmer/psmc/consensus
OUT=/scratch2/nvollmer/psmc/consensus_auto
mkdir -p $OUT
SAMPLES="7Satt014 7Satt013 Satt008 7Satt015 8Satt068 515-01 8Satt196 8Satt040"
KEEP='^>HiC_scaffold_([1-9]|1[0-9]|20)$'

# per-record table: name <tab> sequence length <tab> md5 of the sequence lines
rectab() { awk '/^>/{if(n) print n"\t"l"\t"s; n=substr($0,2); l=0; s=""; next} {l+=length($0); s=s $0} END{if(n) print n"\t"l"\t"s}' "$1" |
           while IFS=$'\t' read -r n l s; do printf "%s\t%s\t%s\n" "$n" "$l" "$(printf "%s" "$s" | md5sum | cut -c1-12)"; done; }

ok=1
for ID in $SAMPLES; do
  [ -s $IN/$ID.psmcfa ] || { echo "$ID: MISSING input"; ok=0; continue; }
  awk -v re="$KEEP" '/^>/{keep = ($0 ~ re)} keep' $IN/$ID.psmcfa > $OUT/$ID.psmcfa
  nrec=$(grep -c '^>' $OUT/$ID.psmcfa)
  nx=$(grep -c -E '^>HiC_scaffold_2[12]$' $OUT/$ID.psmcfa)
  names=$(grep '^>' $OUT/$ID.psmcfa | sed 's/>HiC_scaffold_//' | sort -n | tr '\n' ' ')
  # every kept scaffold must be identical (length and sequence) to its record in the original
  rin=$(rectab $IN/$ID.psmcfa); rout=$(rectab $OUT/$ID.psmcfa)
  diffs=$(diff <(printf "%s\n" "$rin" | awk -F'\t' '$1 ~ /^HiC_scaffold_([1-9]|1[0-9]|20)$/' | sort) <(printf "%s\n" "$rout" | sort) | grep -c '^[<>]')
  bp_in=$(printf "%s\n" "$rin" | awk -F'\t' '{s+=$2} END{print s}')
  bp_out=$(printf "%s\n" "$rout" | awk -F'\t' '{s+=$2} END{print s}')
  echo "$ID: records $(grep -c '^>' $IN/$ID.psmcfa) -> $nrec (expected 20); X/Y kept $nx (expected 0); scaffolds: $names; records differing from original $diffs (expected 0); bins $bp_in -> $bp_out ($(awk -v a=$bp_out -v b=$bp_in 'BEGIN{printf "%.1f", 100*a/b}')%)"
  [ "$nrec" -eq 20 ] && [ "$nx" -eq 0 ] && [ "$diffs" -eq 0 ] || ok=0
done
[ $ok -eq 1 ] && echo "ALL CHECKS PASSED" || echo "CHECK FAILED - do not submit psmc_array_auto.sh"
