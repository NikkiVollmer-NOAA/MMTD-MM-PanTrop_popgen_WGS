#!/usr/bin/env python3
"""mtDNA Step 2.5: gene and control-region coordinates in the master alignment, and partitions.

Reads MitoPilot's NCBI feature tables (.tbl) for all animals and the master alignment, converts every
animal's feature coordinates to alignment columns, checks that all animals agree, and defines partitions.
Standard library only.

Usage:
  python3 mtDNA_03_partitions.py <alignment.fasta> <out_dir> <tbl1> [<tbl2> ...]

Outputs (in out_dir):
  features_alignment_columns.tsv  consensus alignment columns per feature, with agreement counts
  feature_disagreements.tsv       every animal whose boundary differs from the consensus
  column_partitions.tsv           one row per alignment column: partition, feature, codon position
  partitions.nex                  IQ-TREE/NEXUS charsets
  partition_report.txt            summary and checks
Rules:
  - feature names: trnL/trnS distinguished by anticodon (trnL1 = UAA/taa, trnL2 = UAG/tag; trnS1 = UGA/tga, trnS2 = GCU/gct)
  - overlapping columns: CDS > rRNA > tRNA > control region; between two CDSs, the first CDS in genome order keeps them
  - codon positions follow each CDS's own strand and start (nad6 on the opposite strand)
  - columns that are gaps in the reference animal inside a CDS (insertions in a few animals) are not given a codon
    position; they go to the 'PCG_insertion' set and are reported
"""
import sys, os, re, collections

aln_file, out_dir, tbl_files = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(out_dir, exist_ok=True)
ANTICODON_NAME = {("trnL", "taa"): "trnL1", ("trnL", "tag"): "trnL2", ("trnS", "tga"): "trnS1", ("trnS", "gct"): "trnS2"}
PRIORITY = {"CDS": 4, "rRNA": 3, "tRNA": 2, "D-loop": 1}

# ---------- read alignment ----------
aln, order, cur = {}, [], None
for line in open(aln_file):
    line = line.strip().replace("\r", "")
    if not line: continue
    if line.startswith(">"):
        cur = line[1:].split()[0]; aln[cur] = []; order.append(cur)
    else:
        aln[cur].append(line.upper())
aln = {k: "".join(v) for k, v in aln.items()}
L = len(next(iter(aln.values())))
assert all(len(s) == L for s in aln.values()), "alignment rows differ in length"

def pos_to_col(seq):
    """1-based ungapped position -> 1-based alignment column"""
    m, p = {}, 0
    for c, ch in enumerate(seq, 1):
        if ch != "-":
            p += 1; m[p] = c
    return m, p

# ---------- read feature tables ----------
feats = {}   # animal -> list of dicts (genome order)
for f in tbl_files:
    animal, pending = None, None
    for raw in open(f):
        line = raw.rstrip("\n").replace("\r", "")
        if line.startswith(">Feature"):
            animal = line.split()[1]; feats[animal] = []; pending = None; continue
        parts = line.split("\t")
        if parts[0].strip().isdigit():                      # feature line: start, end, type
            a, b, ftype = int(parts[0]), int(parts[1]), parts[2].strip()
            if ftype == "gene":
                pending = {"start": a, "end": b, "name": None, "type": None, "anticodon": None}
                feats[animal].append(pending)
            elif ftype == "D-loop":
                pending = {"start": a, "end": b, "name": "control_region", "type": "D-loop", "anticodon": None}
                feats[animal].append(pending)
            else:                                           # tRNA/rRNA/CDS line following its gene line
                if pending and (pending["start"], pending["end"]) == (a, b):
                    pending["type"] = ftype
        else:                                               # qualifier line
            q = [x.strip() for x in parts if x.strip()]
            if len(q) >= 2 and pending is not None:
                if q[0] == "gene": pending["name"] = q[1]
                if q[0] == "note" and q[1].startswith("anticodon:"): pending["anticodon"] = q[1].split(":")[1]

problems = []
for animal, fl in feats.items():
    for d in fl:
        if d["name"] in ("trnL", "trnS"):
            d["name"] = ANTICODON_NAME.get((d["name"], d["anticodon"]), d["name"] + "_" + str(d["anticodon"]))
        if d["type"] is None: problems.append(f"{animal}: no type for feature {d['name']} {d['start']}-{d['end']}")
        d["strand"] = "+" if d["start"] <= d["end"] else "-"
        d["lo"], d["hi"] = min(d["start"], d["end"]), max(d["start"], d["end"])

missing_aln = sorted(set(feats) - set(aln)); missing_tbl = sorted(set(aln) - set(feats))

# ---------- map to alignment columns ----------
cols = collections.defaultdict(dict)    # feature name -> animal -> (col_lo, col_hi, strand, type)
for animal, fl in feats.items():
    if animal not in aln: continue
    m, seqlen = pos_to_col(aln[animal])
    dl = [d for d in fl if d["type"] == "D-loop"]
    if not dl or dl[0]["hi"] != seqlen:
        problems.append(f"{animal}: control region end {dl[0]['hi'] if dl else 'NA'} != sequence length {seqlen}")
    names = [d["name"] for d in fl]
    if len(names) != len(set(names)): problems.append(f"{animal}: duplicate feature names {names}")
    for d in fl:
        cols[d["name"]][animal] = (m[d["lo"]], m[d["hi"]], d["strand"], d["type"])

# consensus and disagreements
gene_order = [d["name"] for d in feats[next(a for a in order if a in feats)]]
cons, rows, dis = {}, [], []
for name in gene_order:
    v = cols[name]
    mode = collections.Counter(v.values()).most_common(1)[0][0]
    cons[name] = mode
    n_agree = sum(1 for x in v.values() if x == mode)
    rows.append((name, mode[3], mode[2], mode[0], mode[1], mode[1] - mode[0] + 1, n_agree, len(v)))
    for animal, x in v.items():
        if x != mode:
            dis.append((name, animal, mode[0], mode[1], x[0], x[1], x[2], x[3]))

# ---------- reference animal for codon positions ----------
# one whose gap/base state matches the majority at every gap column
gapcols = [c for c in range(L) if any(s[c] == "-" for s in aln.values())]
modal = {c: collections.Counter(s[c] == "-" for s in aln.values()).most_common(1)[0][0] for c in gapcols}
ref = next(a for a in order if a in feats and all((aln[a][c] == "-") == modal[c] for c in gapcols))
ref_m, _ = pos_to_col(aln[ref])
ref_col_to_pos = {c: p for p, c in ref_m.items()}

# ---------- assign each column ----------
part = ["intergenic"] * (L + 1); feat_of = [""] * (L + 1); codon = [0] * (L + 1); prio = [0] * (L + 1)
overlap_cols = collections.Counter()
for name in gene_order:
    lo, hi, strand, ftype = cons[name]
    rd = next(d for d in feats[ref] if d["name"] == name)
    for c in range(lo, hi + 1):
        p = PRIORITY[ftype]
        if prio[c] > 0: overlap_cols[(feat_of[c], name)] += 1
        if p > prio[c] or (p == prio[c] and prio[c] == 0):
            prio[c] = p; feat_of[c] = name
            if ftype == "CDS":
                rp = ref_col_to_pos.get(c)
                if rp is None:                      # gap in the reference: insertion in a few animals
                    part[c] = "PCG_insertion"; codon[c] = 0
                else:
                    off = (rp - rd["lo"]) if strand == "+" else (rd["hi"] - rp)
                    codon[c] = off % 3 + 1; part[c] = f"PCG_pos{codon[c]}"
            else:
                part[c] = {"rRNA": "rRNA", "tRNA": "tRNA", "D-loop": "control_region"}[ftype]; codon[c] = 0

# ---------- variability by partition (sanity check: pos3 >> pos1 > pos2) ----------
var = collections.Counter(); size = collections.Counter()
for c in range(1, L + 1):
    size[part[c]] += 1
    states = {s[c - 1] for s in aln.values()} - {"-"}
    if len(states) > 1: var[part[c]] += 1

# ---------- write outputs ----------
with open(os.path.join(out_dir, "features_alignment_columns.tsv"), "w") as fh:
    fh.write("feature\ttype\tstrand\tcol_start\tcol_end\tcolumns\tn_agree\tn_animals\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(out_dir, "feature_disagreements.tsv"), "w") as fh:
    fh.write("feature\tanimal\tconsensus_start\tconsensus_end\tanimal_start\tanimal_end\tstrand\ttype\n")
    for r in dis: fh.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(out_dir, "column_partitions.tsv"), "w") as fh:
    fh.write("column\tpartition\tfeature\tcodon_pos\n")
    for c in range(1, L + 1): fh.write(f"{c}\t{part[c]}\t{feat_of[c]}\t{codon[c]}\n")

def ranges(ix):
    out, s = [], None
    for i in ix:
        if s is None: s = prev = i
        elif i == prev + 1: prev = i
        else: out.append(f"{s}-{prev}" if prev > s else f"{s}"); s = prev = i
    if s is not None: out.append(f"{s}-{prev}" if prev > s else f"{s}")
    return " ".join(out)
PARTS = ["PCG_pos1", "PCG_pos2", "PCG_pos3", "rRNA", "tRNA", "control_region", "intergenic", "PCG_insertion"]
with open(os.path.join(out_dir, "partitions.nex"), "w") as fh:
    fh.write("#nexus\nbegin sets;\n")
    for p in PARTS:
        ix = [c for c in range(1, L + 1) if part[c] == p]
        if ix: fh.write(f"  charset {p} = {ranges(ix)};\n")
    fh.write("end;\n")

with open(os.path.join(out_dir, "partition_report.txt"), "w") as fh:
    def w(x=""): print(x); fh.write(x + "\n")
    w(f"alignment: {aln_file}  ({len(aln)} sequences x {L} columns)")
    w(f"feature tables: {len(feats)} animals; missing from alignment: {missing_aln or 'none'}; alignment rows without a table: {missing_tbl or 'none'}")
    w(f"features per animal: {sorted(collections.Counter(len(v) for v in feats.values()).items())}  (expected all 38 = 37 genes + control region)")
    w(f"parsing/consistency problems: {len(problems)}"); [w('  ' + p) for p in problems[:20]]
    w(f"reference animal for codon positions: {ref}")
    w(f"features where all animals agree on alignment columns: {sum(1 for r in rows if r[6] == r[7])} of {len(rows)}")
    w(f"animal-feature boundary disagreements: {len(dis)} (details in feature_disagreements.tsv)")
    if dis:
        for (name, animal, *_r) in dis[:15]: w(f"  {name}: {animal} {_r}")
    w("overlapping columns (kept by first-named / higher-priority feature):")
    for (a, b), n in sorted(overlap_cols.items(), key=lambda x: -x[1]): w(f"  {a} / {b}: {n}")
    w("partition sizes and variable columns (all 190 sequences):")
    for p in PARTS:
        if size[p]: w(f"  {p:15s} {size[p]:6d} columns, {var[p]:5d} variable ({100*var[p]/size[p]:.1f}%)")
    w(f"  total {sum(size.values())} columns (expected {L})")
    pcg = [r for r in rows if r[1] == "CDS"]
    w("CDS consensus columns: " + ", ".join(f"{r[0]} {r[3]}-{r[4]}{'' if r[2] == '+' else ' (-)'}" for r in pcg))
    cr = cons["control_region"]; w(f"control region columns: {cr[0]}-{cr[1]} ({cr[1]-cr[0]+1} columns)")
