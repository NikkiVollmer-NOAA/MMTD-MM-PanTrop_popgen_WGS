import json, math, sys
import networkx as nx, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle
f, out, title = sys.argv[1], sys.argv[2], sys.argv[3]
cap = float(sys.argv[4]) if len(sys.argv) > 4 else 6
lin_off = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}   # optional label positions {lineage: [x, y]}
net = json.load(open(f)); V, E = net["vertices"], net["edges"]
cols = {"GoM": "#257de0", "ATL": "#f47230", "ETP": "#00b894"}
G = nx.Graph()
for i in range(len(V)): G.add_node(i)
for u, v, d in E: G.add_edge(u, v, d=d, L=min(d, cap) ** 0.75)
dist = dict(nx.shortest_path_length(G, weight="L"))
pos = nx.kamada_kawai_layout(G, dist=dist)
# scale so that a 1-step edge has unit length
L1 = sum(math.dist(pos[u], pos[v]) / G[u][v]["L"] for u, v in G.edges) / G.number_of_edges()
pos = {k: (x / L1, y / L1) for k, (x, y) in pos.items()}
fig, ax = plt.subplots(figsize=(12, 12))
for u, v, d in E:
    (x1, y1), (x2, y2) = pos[u], pos[v]
    ax.plot([x1, x2], [y1, y2], color="#555555", lw=0.8, zorder=1)
    if d >= 5:
        ax.text((x1 + x2) / 2, (y1 + y2) / 2, str(d), fontsize=8, ha="center", va="center", zorder=4,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#999999", lw=0.5))
    elif d > 1:   # small ticks for 2-4 steps
        for k in range(1, d + 1):
            t = k / (d + 1); xm, ym = x1 + t * (x2 - x1), y1 + t * (y2 - y1)
            dx, dy = x2 - x1, y2 - y1; n = math.hypot(dx, dy) or 1
            ox, oy = -dy / n * 0.12, dx / n * 0.12
            ax.plot([xm - ox, xm + ox], [ym - oy, ym + oy], color="#555555", lw=0.6, zorder=1)
for i, v in enumerate(V):
    x, y = pos[i]; tot = sum(v["colors"].values())
    if tot == 0:
        ax.add_patch(Circle((x, y), 0.09, color="black", zorder=3)); continue
    r = 0.22 * math.sqrt(tot); a = 90
    for lab in ["GoM", "ATL", "ETP"]:
        w = v["colors"].get(lab, 0)
        if w:
            ax.add_patch(Wedge((x, y), r, a, a + 360 * w / tot, fc=cols[lab], ec="white", lw=0.4, zorder=3)); a += 360 * w / tot
    ax.add_patch(Circle((x, y), r, fill=False, ec="#333333", lw=0.5, zorder=3))
xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
ax.set_xlim(min(xs) - 1, max(xs) + 1); ax.set_ylim(min(ys) - 1, max(ys) + 1); ax.set_aspect("equal"); ax.axis("off")
for lab, name in [("GoM", "Gulf of Mexico"), ("ATL", "Atlantic"), ("ETP", "Eastern Tropical Pacific")]:
    ax.scatter([], [], s=80, c=cols[lab], label=name)
ax.scatter([], [], s=15, c="black", label="median vector")
ax.legend(loc="upper left", frameon=False, fontsize=10)
if len(sys.argv) > 5:                                   # optional: tree-lineage labels {lineage: [haplotypes]}
    lin = json.load(open(sys.argv[5]))
    hv = {h: i for i, v in enumerate(V) for h in v["haps"]}
    for name, hs in lin.items():
        idx = [hv[h] for h in hs]
        n_an = sum(sum(V[i]["colors"].values()) for i in idx)
        xs_, ys_ = [pos[i][0] for i in idx], [pos[i][1] for i in idx]
        x_, y_ = lin_off.get(name, (sum(xs_) / len(xs_), max(ys_) + 0.9))   # absolute label position if given
        ax.text(x_, y_, f"{name} ({n_an})", fontsize=10 if ":" in name else 13, fontweight="bold",
                ha="center", va="bottom", color="#222222", zorder=5)
ax.set_title(title, fontsize=11, pad=22)
ax.text(0.01, 0.01, f"Links of 5+ differences labelled with their number and drawn shortened (length capped at {cap:g} steps); ticks mark 2-4 differences.",
        transform=ax.transAxes, fontsize=8, color="#444444")
plt.savefig(out, bbox_inches="tight"); plt.savefig(out.replace(".pdf", ".png"), dpi=110, bbox_inches="tight")
