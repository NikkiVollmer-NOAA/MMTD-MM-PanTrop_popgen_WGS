#!/bin/bash
# EM convergence check for fst_auto_01 realSFS logs (read-only).
# Per log: chunks (= "likelihood:" lines), EM stops ("Breaking EM" lines), max stop iteration.
# A chunk that runs to -maxIter 100 prints no "Breaking EM" line -> flagged.
D=${1:-/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/fst_auto}
n=0; bad=0
printf "%-40s %6s %6s %8s %s\n" log chunks breaks max_iter status
for L in "$D"/*/sfs_by_scaffold/*.realSFS.log; do
  [ -e "$L" ] || continue
  n=$((n+1))
  c=$(grep -c '^likelihood:' "$L")
  b=$(grep -c 'Breaking EM' "$L")
  m=$(grep -o 'Breaking EM.*iter:[0-9]*' "$L" | sed 's/.*iter://' | sort -n | tail -n 1)
  s=OK
  if [ "$c" -eq 0 ] || [ "$b" -ne "$c" ] || [ "${m:-0}" -ge 100 ]; then s=FLAG; bad=$((bad+1)); fi
  printf "%-40s %6s %6s %8s %s\n" "$(basename "$L" .realSFS.log)" "$c" "$b" "${m:-NA}" "$s"
done
echo "logs found: $n (expected 80); flagged: $bad"
