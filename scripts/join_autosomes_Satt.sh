#!/bin/bash
# Join the 20 per-scaffold ANGSD outputs (beagle + mafs) for each set into one file per set, then check them.
# Run as a short job after all per-scaffold tasks have finished (angsd_autosomes_Satt_byScaffold.sh: 40 tasks;
# angsd_autosomes_All190_byScaffold.sh: 20 tasks).

OUTDIR=/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/GLF_2/autosomes
cd $OUTDIR

# Sets to join: given as arguments (e.g. "bash join_autosomes_Satt.sh All190"); default = the two S. attenuata sets.
SETS=${@:-"Satt_GOMxATL_ETP_158 Satt_GOMxATL_154"}
for SET in $SETS; do
  echo "===== $SET"
  # all 20 per-scaffold outputs must exist, be complete and be intact
  missing=0
  for N in $(seq 1 20); do
    for ext in beagle.gz mafs.gz; do
      [ -s by_scaffold/${SET}_HiC_scaffold_${N}.$ext ] || { echo "  MISSING: ${SET}_HiC_scaffold_${N}.$ext"; missing=1; }
    done
    # ANGSD writes "[ALL done]" to the .arg file only when a run completes; no line = killed/incomplete
    grep -q "ALL done" by_scaffold/${SET}_HiC_scaffold_${N}.arg 2>/dev/null || { echo "  INCOMPLETE (no 'ALL done' in .arg): ${SET}_HiC_scaffold_${N}"; missing=1; }
    # gzip files cut off mid-write fail the integrity test
    for ext in beagle.gz mafs.gz; do
      [ -s by_scaffold/${SET}_HiC_scaffold_${N}.$ext ] && ! gzip -t by_scaffold/${SET}_HiC_scaffold_${N}.$ext 2>/dev/null && { echo "  CORRUPT gzip: ${SET}_HiC_scaffold_${N}.$ext"; missing=1; }
    done
  done
  [ $missing -eq 0 ] || { echo "  -> not joining $SET"; continue; }

  # header from scaffold 1, then data lines (no headers) from scaffolds 1..20 in numeric order
  for ext in beagle mafs; do
    { zcat by_scaffold/${SET}_HiC_scaffold_1.$ext.gz | head -1
      for N in $(seq 1 20); do zcat by_scaffold/${SET}_HiC_scaffold_${N}.$ext.gz | tail -n +2; done
    } | gzip > PCA_LDpruned_autosomes_${SET}.$ext.gz
  done

  # ---- checks ----
  n=$(wc -l < bams_${SET}.txt)
  echo "  individuals expected: $n  -> beagle fields expected per line: $((3 + 3*n))"
  echo "  beagle field counts (count fields):"
  zcat PCA_LDpruned_autosomes_${SET}.beagle.gz | awk -F'\t' '{print NF}' | sort | uniq -c
  echo "  beagle data lines with empty first field (should be 0): $(zcat PCA_LDpruned_autosomes_${SET}.beagle.gz | tail -n +2 | awk -F'\t' '$1==""' | wc -l)"
  nb=$(zcat PCA_LDpruned_autosomes_${SET}.beagle.gz | tail -n +2 | wc -l)
  nm=$(zcat PCA_LDpruned_autosomes_${SET}.mafs.gz | tail -n +2 | wc -l)
  echo "  sites: beagle $nb, mafs $nm (must be equal; at most 688,194)"
  echo "  beagle markers that don't match mafs chromo_position line by line (should be 0): $(paste \
      <(zcat PCA_LDpruned_autosomes_${SET}.beagle.gz | tail -n +2 | cut -f1) \
      <(zcat PCA_LDpruned_autosomes_${SET}.mafs.gz | tail -n +2 | awk -F'\t' '{print $1"_"$2}') | awk '$1!=$2' | wc -l)"
  echo "  scaffolds present, in file order:"
  zcat PCA_LDpruned_autosomes_${SET}.beagle.gz | tail -n +2 | cut -f1 | sed 's/_[0-9]*$//' | uniq -c | awk '{printf "    %s %s\n", $2, $1}'
done
