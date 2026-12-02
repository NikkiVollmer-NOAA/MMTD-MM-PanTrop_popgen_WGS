#!/usr/bin/env python3
"""
Step 4 inputs: tree alignments and partition files for IQ-TREE.

From the alignment, keep the tree subset (2.1: final 154 + 4 Pacific S. attenuata
+ 16 S. frontalis + 2 S. longirostris, plus the 3 Stenoninae outgroups = 179) and write two datasets (decision 4):
  coding   : columns 1 .. (control-region start - 1)   -> main tree
  complete : all columns, control region as its own partition -> comparison
Partition files are made from partitions/partitions.nex (mtDNA_03_partitions.py):
  coding   : every charset except control_region (all its columns lie inside the coding range)
  complete : every charset as is
Checks: all IDs present, no duplicates, every column of each dataset in exactly one charset.

Usage: python3 mtDNA_06_tree_inputs.py <alignment.fasta> <partitions_dir> <tree_ids.txt> <out_dir>
Python 3 standard library only.
"""
import sys, os, re

aln_file, part_dir, ids_file, out_dir = sys.argv[1:5]
os.makedirs(out_dir, exist_ok=True)

# alignment
aln, cur = {}, None
with open(aln_file) as fh:
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            cur = line[1:].split()[0]; aln[cur] = []
        elif cur:
            aln[cur].append(line.strip())
aln = {k: "".join(v) for k, v in aln.items()}
L = {len(s) for s in aln.values()}; assert len(L) == 1; L = L.pop()

# IDs
ids = [l.strip() for l in open(ids_file) if l.strip()]
assert len(ids) == len(set(ids)), "duplicate IDs in list"
missing = [i for i in ids if i not in aln]
assert not missing, f"IDs not in alignment: {missing}"

# charsets from partitions.nex
charsets = {}
for m in re.finditer(r"charset\s+(\S+)\s*=\s*([^;]+);", open(os.path.join(part_dir, "partitions.nex")).read()):
    cols = set()
    for r in m.group(2).split():
        a, _, b = r.partition("-")
        cols.update(range(int(a), int(b or a) + 1))
    charsets[m.group(1)] = cols
assert "control_region" in charsets
cr_start = min(charsets["control_region"])
assert charsets["control_region"] == set(range(cr_start, L + 1)), "control region not one block to the end"

def ranges(cols):
    cols = sorted(cols); out = []; s = p = cols[0]
    for c in cols[1:]:
        if c == p + 1: p = c; continue
        out.append(f"{s}-{p}"); s = p = c
    out.append(f"{s}-{p}")
    return " ".join(out)

sets = {"coding": cr_start - 1, "complete": L}
report = []
for name, end in sets.items():
    keep = {p: c for p, c in charsets.items() if c and max(c) <= end}
    dropped = [p for p in charsets if p not in keep]
    covered = [c for cs in keep.values() for c in cs]
    assert len(covered) == len(set(covered)), f"{name}: a column is in two charsets"
    assert set(covered) == set(range(1, end + 1)), f"{name}: columns not covered by any charset"
    with open(os.path.join(out_dir, f"tree{len(ids)}_{name}.fasta"), "w") as fh:
        for i in ids:
            fh.write(f">{i}\n{aln[i][:end]}\n")
    with open(os.path.join(out_dir, f"partitions_{name}.nex"), "w") as fh:
        fh.write("#nexus\nbegin sets;\n")
        for p, c in keep.items():
            fh.write(f"  charset {p} = {ranges(c)};\n")
        fh.write("end;\n")
    report.append(f"{name}: {len(ids)} sequences x {end} columns; charsets: "
                  + ", ".join(f"{p} ({len(c)})" for p, c in keep.items())
                  + (f"; dropped: {', '.join(dropped)}" if dropped else ""))

with open(os.path.join(out_dir, "tree_inputs_report.txt"), "w") as fh:
    for r in report:
        print(r); fh.write(r + "\n")
