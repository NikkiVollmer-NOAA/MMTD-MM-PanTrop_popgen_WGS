#!/usr/bin/env python3
"""
Build the three analysis datasets (decision 4, Morin et al. 2023) from the master alignment,
and count haplotypes ignoring indels (decision 5).

  complete  : columns 1-16,392
  coding    : columns 1 .. (first control-region column - 1)          [expected 1-15,473]
  CR500     : first control-region column .. column of reference animal's 500th control-region base

Control-region start is read from partitions/column_partitions.tsv (made by mtDNA_03_partitions.py),
not typed in, and checked: every column from there to the end must be "control_region".

Haplotypes ignoring indels: every column with a gap in ANY sequence of the set is dropped, then identical
strings = same haplotype. Ambiguity codes (anything other than A/C/G/T/-) are reported; if any exist,
the haplotype count is flagged as needing a decision on how to treat them.

Usage:
  python3 mtDNA_04_datasets.py <alignment.fasta> <partitions_dir> <out_dir> [reference_ID] [ids_subset.txt]
  reference_ID defaults to 1Satt003. ids_subset.txt (optional): one ID per line; haplotypes are also
  counted for that subset (e.g. the final 154).
Python 3 standard library only.
"""
import sys, os, collections

aln_file, part_dir, out_dir = sys.argv[1:4]
ref = sys.argv[4] if len(sys.argv) > 4 else "1Satt003"
subset_file = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(out_dir, exist_ok=True)

# ---------- read alignment (strip Windows line endings) ----------
aln, order, cur = {}, [], None
with open(aln_file) as fh:
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); aln[cur] = []
        elif cur:
            aln[cur].append(line.strip().upper())
aln = {k: "".join(v) for k, v in aln.items()}
L = {len(s) for s in aln.values()}
assert len(L) == 1, f"sequences differ in length: {L}"
L = L.pop()
assert ref in aln, f"reference {ref} not in alignment"

# ---------- control-region start from the partition table ----------
part = {}
with open(os.path.join(part_dir, "column_partitions.tsv")) as fh:
    next(fh)
    for line in fh:
        c, p, *_ = line.rstrip("\r\n").split("\t")
        part[int(c)] = p
assert len(part) == L, f"partition table has {len(part)} columns, alignment {L}"
cr_cols = [c for c in range(1, L + 1) if part[c] == "control_region"]
cr_start = cr_cols[0]
assert cr_cols == list(range(cr_start, L + 1)), "control region is not one block running to the alignment end"

# ---------- 500th control-region base of the reference ----------
n, cr500_end = 0, None
for c in range(cr_start, L + 1):
    if aln[ref][c - 1] != "-":
        n += 1
        if n == 500:
            cr500_end = c; break
assert cr500_end, f"{ref} has fewer than 500 control-region bases"

sets = {"complete": (1, L), "coding": (1, cr_start - 1), "CR500": (cr_start, cr500_end)}

# ---------- write datasets ----------
base = os.path.splitext(os.path.basename(aln_file))[0]
for name, (a, b) in sets.items():
    with open(os.path.join(out_dir, f"{base}_{name}.fasta"), "w") as fh:
        for k in order:
            fh.write(f">{k}\n{aln[k][a-1:b]}\n")

# ---------- haplotypes ignoring indels ----------
def haplotypes(ids, a, b):
    seqs = [aln[k][a-1:b] for k in ids]
    keep = [i for i in range(b - a + 1) if all(s[i] != "-" for s in seqs)]
    amb = sum(1 for s in seqs for i in keep if s[i] not in "ACGT")
    strs = ["".join(s[i] for i in keep) for s in seqs]
    counts = collections.Counter(strs)
    nn = len(ids)
    h = (nn / (nn - 1)) * (1 - sum((v / nn) ** 2 for v in counts.values())) if nn > 1 else float("nan")
    singletons = sum(1 for v in counts.values() if v == 1)
    return len(keep), (b - a + 1) - len(keep), amb, len(counts), singletons, h

groups = {"all": order}
if subset_file:
    with open(subset_file) as fh:
        sub = [l.strip() for l in fh if l.strip()]
    missing = [x for x in sub if x not in aln]
    assert not missing, f"subset IDs not in alignment: {missing}"
    groups[os.path.basename(subset_file)] = sub

with open(os.path.join(out_dir, "datasets_report.txt"), "w") as fh:
    def w(x=""): print(x); fh.write(x + "\n")
    w(f"alignment: {aln_file}  ({len(aln)} sequences x {L} columns); reference: {ref}")
    w(f"control region starts at column {cr_start} (from column_partitions.tsv)")
    w(f"{ref}: 500th control-region base is at column {cr500_end} "
      f"({cr500_end - cr_start + 1} columns, {sum(1 for c in range(cr_start, cr500_end+1) if aln[ref][c-1] == '-')} gap(s) in {ref})")
    for name, (a, b) in sets.items():
        w(f"dataset {name:8s}: columns {a}-{b} ({b - a + 1} columns) -> {base}_{name}.fasta")
    w()
    w("haplotypes ignoring indels (columns with a gap in any sequence of the set dropped):")
    w("set\tdataset\tn\tcolumns_used\tgap_columns_dropped\tambiguous_bases\thaplotypes\tsingleton_haplotypes\th")
    for g, ids in groups.items():
        for name, (a, b) in sets.items():
            used, dropped, amb, nh, single, h = haplotypes(ids, a, b)
            flag = "  <- ambiguity codes present: decide how to treat before trusting this count" if amb else ""
            w(f"{g}\t{name}\t{len(ids)}\t{used}\t{dropped}\t{amb}\t{nh}\t{single}\t{h:.4f}{flag}")
