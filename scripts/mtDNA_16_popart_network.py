import sys, time, re, json
import itaxotools.popart_networks as p
nex = open(sys.argv[1]).read()
algo = sys.argv[2]; eps = int(sys.argv[3]) if len(sys.argv) > 3 else 0
mat = re.search(r"BEGIN CHARACTERS;.*?MATRIX\n(.*?)\n\s*;", nex, re.S).group(1).split("\n")
seqs = dict(l.split() for l in mat if l.strip())
tr = re.search(r"BEGIN TRAITS;.*?Matrix\n(.*?)\n\s*;", nex, re.S).group(1).split("\n")
labs = ["GoM", "ATL", "ETP"]
inp = []
for l in tr:
    h, c = l.split(); c = list(map(int, c.split(",")))
    for lab, n in zip(labs, c):
        for i in range(n): inp.append(p.Sequence(f"{h}|{lab}{i}", seqs[h], lab))
print(len(inp), "sequences,", len(seqs), "haplotypes,", len(next(iter(seqs.values()))), "sites", flush=True)
t = time.time()
net = {"mjn": lambda: p.build_mjn(inp, eps), "tcs": lambda: p.build_tcs(inp), "msn": lambda: p.build_msn(inp)}[algo]()
el = time.time() - t
nv = len(net.vertices); nobs = sum(1 for v in net.vertices if v.seqs)
print(f"{algo} eps={eps}: {el:.1f} s; {nv} vertices ({nobs} observed, {nv-nobs} median/intermediate), {len(net.edges)} edges, total steps {sum(e.d for e in net.edges)}")
out = {"vertices": [{"haps": sorted({s.id.split('|')[0] for s in v.seqs}), "colors": {c.color: c.weight for c in v.colors}} for v in net.vertices],
       "edges": [[e.u, e.v, e.d] for e in net.edges]}
json.dump(out, open(f"net_{algo}_eps{eps}.json", "w"))
