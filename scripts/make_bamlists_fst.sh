#!/bin/bash
# make_bamlists_fst.sh  (11 Dec 2026)
# BAM lists for the autosomal F_ST rerun (log section 5). Run on the login node (seconds). Writes only the 4 new lists.
#   bams_fst_GoM142.txt : unrelated 150 minus the ATL animals
#   bams_fst_ATL8.txt   : ATL animals in the unrelated 150 (9 ATL in the sample sheet minus 7Satt013, dropped as a relative)
#   bams_fst_ATL6.txt   : ATL8 without 7Satt014 and 7Satt016 (sensitivity run, NV 9 Dec 2026)
#   bams_fst_ETP4.txt   : the 4 Eastern Tropical Pacific animals (from the 158 list)
# ATL IDs from Satt_GOMxATL_154_samples.csv (region == "ATL"; 9 animals; checked by NV 11 Dec 2026).

DIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
OUT=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes
mkdir -p $OUT
ATL="7Satt012 7Satt013 7Satt014 7Satt015 7Satt016 7Satt023 7Satt024 Satt006 Satt008"
ATL_DROP_SENS="7Satt014 7Satt016"
ETP="1Satt003 1Satt004 1Satt005 1Satt006"
U150=$DIR/bams_Satt_GOMxATL_unrel_150.txt
B158=$DIR/bams_Satt_GOMxATL_ETP_158.txt

# select lines of a BAM list by exact animal ID (file name = <ID>_clipped_realigned.bam); mode keep|drop
pick() { awk -v ids="$2" -v mode="$3" 'BEGIN{n=split(ids,a," "); for(i=1;i<=n;i++) S[a[i]]=1}
         NF{id=$0; sub(/.*\//,"",id); sub(/_clipped_realigned\.bam$/,"",id); if ((mode=="keep") == (id in S)) print}' "$1"; }

pick $U150 "$ATL" drop                    > $OUT/bams_fst_GoM142.txt
pick $U150 "$ATL" keep                    > $OUT/bams_fst_ATL8.txt
pick $OUT/bams_fst_ATL8.txt "$ATL_DROP_SENS" drop > $OUT/bams_fst_ATL6.txt
pick $B158 "$ETP" keep                    > $OUT/bams_fst_ETP4.txt

# ---- checks ----
ok=1
for g in GoM142:142 ATL8:8 ATL6:6 ETP4:4; do
  f=$OUT/bams_fst_${g%%:*}.txt; want=${g##*:}
  n=$(grep -c . $f); u=$(sort -u $f | grep -c .)
  miss=$(while read b; do [ -s "$b" ] || echo x; done < $f | wc -l)
  missi=$(while read b; do [ -s "$b.bai" ] || [ -s "${b%.bam}.bai" ] || echo x; done < $f | wc -l)
  echo "${g%%:*}: $n BAMs (expected $want), unique $u, missing BAMs $miss, missing indexes $missi"
  [ "$n" -eq "$want" ] && [ "$u" -eq "$want" ] && [ "$miss" -eq 0 ] && [ "$missi" -eq 0 ] || ok=0
done
echo "GoM/ATL overlap (should be 0): $(cat $OUT/bams_fst_GoM142.txt $OUT/bams_fst_ATL8.txt | sort | uniq -d | wc -l)"
echo "GoM + ATL8 = unrelated 150 (should be 150): $(cat $OUT/bams_fst_GoM142.txt $OUT/bams_fst_ATL8.txt | sort -u | wc -l)"
echo "7Satt013 anywhere (should be 0): $(grep -c '/7Satt013_' $OUT/bams_fst_*.txt | awk -F: '{s+=$2} END{print s}')"
echo "ATL8: $(sed 's#.*/##; s#_clipped_realigned\.bam##' $OUT/bams_fst_ATL8.txt | tr '\n' ' ')"
echo "ATL6: $(sed 's#.*/##; s#_clipped_realigned\.bam##' $OUT/bams_fst_ATL6.txt | tr '\n' ' ')"
echo "ETP4: $(sed 's#.*/##; s#_clipped_realigned\.bam##' $OUT/bams_fst_ETP4.txt | tr '\n' ' ')"
[ $ok -eq 1 ] && echo "ALL CHECKS PASSED" || echo "CHECK FAILED - do not submit the SAF jobs"
