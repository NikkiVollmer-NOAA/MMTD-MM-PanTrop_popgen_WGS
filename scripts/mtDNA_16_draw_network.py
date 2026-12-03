#!/usr/bin/env python3
"""
mtDNA_16_draw_network.py  (v3, 3 Dec 2026)
Draws a haplotype network (output of mtDNA_16_popart_network.py) with pies by region.

v3 (NV, 3 Dec: lines crossing and circles touching in v2): new layout. The networks are nearly trees (a few loops),
so nodes are placed with an equal-angle tree layout (each branch fans out into its own angular wedge, wedge size
proportional to the space its circles need) on the minimum spanning tree, and every link is drawn at least as long as
the two circles it joins plus a gap. Several roots and child orders are tried and the layout with the fewest link
crossings and circle overlaps is kept (both counts are printed). A short relaxation then pushes apart any circles
that still touch. Lineage labels are placed automatically outside each lineage. Link lengths: d differences drawn as
min(d, cap)^0.75 (cap = 6), so long links are shortened and labelled with their number; ticks mark 2-4 differences.
v2: size key; radius scale. v1: Kamada-Kawai layout.

Usage:
  python3 mtDNA_16_draw_network.py --net net.json --out fig.pdf --title "..." [--labels labels.json] [--rs 0.22]
"""
import json, math, argparse, itertools
import numpy as np
import networkx as nx
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--out", required=True); ap.add_argument("--title", default="")
ap.add_argument("--labels", default=None, help="json {label: [haplotypes]} for lineage labels")
ap.add_argument("--rs", type=float, default=0.22, help="circle radius = rs * sqrt(animals)")
ap.add_argument("--cap", type=float, default=6.0)
ap.add_argument("--gap", type=float, default=0.25, help="minimum gap between two linked circles")
ap.add_argument("--ntry", type=int, default=12, help="number of starting layouts to relax; stops at the first with no crossings or touching circles")
args = ap.parse_args()

net = json.load(open(args.net)); V, E = net["vertices"], net["edges"]
cols = {"GoM": "#257de0", "ATL": "#f47230", "ETP": "#00b894"}
nV = len(V)
tot = [sum(v["colors"].values()) for v in V]
rad = [args.rs * math.sqrt(t) if t else 0.09 for t in tot]

G = nx.Graph(); G.add_nodes_from(range(nV))
for u, v, d in E:
    G.add_edge(u, v, d=d, l=max(min(d, args.cap) ** 0.75, rad[u] + rad[v] + args.gap))
T = nx.minimum_spanning_tree(G, weight="l")

def layout(root, order_seed, stretch=False):
    rng = np.random.default_rng(order_seed)
    par = {root: None}; kids = {}
    for p, c in nx.bfs_edges(T, root): kids.setdefault(p, []).append(c); par[c] = p
    w = {}
    def weight(v):                                   # angular space a subtree needs
        w[v] = rad[v] + 0.35 + sum(weight(c) for c in kids.get(v, []))
        return w[v]
    weight(root)
    pos = {root: np.zeros(2)}
    def place(v, a0, a1):
        ch = kids.get(v, [])
        if not ch: return
        ch = sorted(ch, key=lambda c: -w[c])
        if order_seed:                               # alternate big/small subtrees, then shuffle a little
            ch = [x for pair in itertools.zip_longest(ch[::2], ch[1::2][::-1]) for x in pair if x is not None]
            if len(ch) > 2 and rng.random() < 0.5: rng.shuffle(ch)
        tw = sum(w[c] for c in ch); a = a0; spans = []
        for c in ch:
            span = (a1 - a0) * w[c] / tw; spans.append((c, a, a + span)); a += span
        mids = [(lo + hi) / 2 for _, lo, hi in spans]
        for k, (c, lo, hi) in enumerate(spans):
            # link drawn longer if needed so that neighbouring circles in adjacent wedges do not touch
            dl = T[v][c]["l"]
            for kk in ((k - 1, k + 1) if stretch else ()):
                if 0 <= kk < len(spans):
                    dth = abs(mids[k] - mids[kk])
                    if 0 < dth < math.pi:
                        dl = max(dl, (rad[c] + rad[spans[kk][0]] + args.gap) / (2 * math.sin(dth / 2)))
            pos[c] = pos[v] + dl * np.array([math.cos(mids[k]), math.sin(mids[k])])
            place(c, lo, hi)                          # equal-angle: the subtree stays inside its own wedge
    place(root, 0, 2 * math.pi)
    return pos

def seg_cross(p1, p2, p3, p4):
    def ccw(a, b, c): return (c[1] - a[1]) * (b[0] - a[0]) > (b[1] - a[1]) * (c[0] - a[0])
    return ccw(p1, p3, p4) != ccw(p2, p3, p4) and ccw(p1, p2, p3) != ccw(p1, p2, p4)

def score(pos):
    edges = list(G.edges())
    cross = sum(1 for (a, b), (c, d) in itertools.combinations(edges, 2)
                if len({a, b, c, d}) == 4 and seg_cross(pos[a], pos[b], pos[c], pos[d]))
    over = sum(1 for i, j in itertools.combinations(range(nV), 2)
               if np.linalg.norm(pos[i] - pos[j]) < rad[i] + rad[j] + 0.05)
    for i in range(nV):                              # circles lying on a link they are not part of
        for a, b in edges:
            if i in (a, b): continue
            p, q = pos[a], pos[b]; ab = q - p; t = np.clip(np.dot(pos[i] - p, ab) / (np.dot(ab, ab) + 1e-12), 0, 1)
            if np.linalg.norm(pos[i] - (p + t * ab)) < rad[i] + 0.02: over += 1
    return cross, over

def crosses_any(P, a, b, edges_arr):
    """does segment P[a]-P[b] cross any edge in edges_arr (vectorised; edges sharing a or b ignored)"""
    e = edges_arr[(edges_arr[:, 0] != a) & (edges_arr[:, 1] != a) & (edges_arr[:, 0] != b) & (edges_arr[:, 1] != b)]
    if len(e) == 0: return False
    p1, p2 = P[a], P[b]; p3, p4 = P[e[:, 0]], P[e[:, 1]]
    def ccw(A, B, C): return (C[..., 1] - A[..., 1]) * (B[..., 0] - A[..., 0]) > (B[..., 1] - A[..., 1]) * (C[..., 0] - A[..., 0])
    return bool(np.any((ccw(p1, p3, p4) != ccw(p2, p3, p4)) & (ccw(p1, p2, p3) != ccw(p1, p2, p4))))

def planar_relax(pos, iters=400, step=0.25):
    """spring-and-repulsion relaxation in which a node only moves if none of its links would cross another link:
       a crossing-free start stays crossing-free. Pushes touching circles apart and pulls links to their length."""
    P = np.array([pos[i] for i in range(nV)], dtype=float); R = np.array(rad)
    EA = np.array(list(G.edges())); nbr = {i: list(G.neighbors(i)) for i in range(nV)}
    for it in range(iters):
        D = P[:, None, :] - P[None, :, :]; dist = np.linalg.norm(D, axis=2) + np.eye(nV)
        need = R[:, None] + R[None, :] + 0.5
        rep_f = np.where((dist < need) & ~np.eye(nV, dtype=bool), (need - dist) / dist, 0)[:, :, None] * D
        F = rep_f.sum(axis=1)
        for u, v in G.edges():
            vec = P[v] - P[u]; L = np.linalg.norm(vec) or 1e-9
            f = 0.3 * (L - G[u][v]["l"]) * vec / L
            F[u] += f; F[v] -= f
        # circles keep clear of links they are not part of (point-to-segment distance)
        A = P[EA[:, 0]]; B = P[EA[:, 1]]; AB = B - A; L2 = (AB ** 2).sum(1) + 1e-12
        t = np.clip(((P[:, None, :] - A[None]) * AB[None]).sum(2) / L2[None], 0, 1)
        Q = A[None] + t[..., None] * AB[None]; dv = P[:, None, :] - Q; dd = np.linalg.norm(dv, axis=2) + 1e-9
        own = (EA[None, :, 0] == np.arange(nV)[:, None]) | (EA[None, :, 1] == np.arange(nV)[:, None])
        clear = R[:, None] + 0.3
        push = np.where(~own & (dd < clear), (clear - dd) / dd, 0)[..., None] * dv
        F += push.sum(axis=1)
        moved = 0
        for i in np.argsort(-np.linalg.norm(F, axis=1)):
            mv = step * F[i]
            if np.linalg.norm(mv) < 1e-4: continue
            old = P[i].copy(); P[i] = old + mv
            if any(crosses_any(P, i, j, EA) for j in nbr[i]): P[i] = old
            else: moved += 1
        if moved == 0: break
    return {i: P[i] for i in range(nV)}

def relax(pos, iters=300):
    P = np.array([pos[i] for i in range(nV)], dtype=float)
    R = np.array(rad)
    for _ in range(iters):
        moved = False
        D = P[:, None, :] - P[None, :, :]; dist = np.linalg.norm(D, axis=2) + np.eye(nV)
        need = R[:, None] + R[None, :] + 0.08
        ov = (dist < need) & ~np.eye(nV, dtype=bool)
        if ov.any():
            moved = True
            push = ((need - dist) * ov / dist)[:, :, None] * D
            P += 0.5 * push.sum(axis=1)
        for u, v in G.edges():                       # keep links near their intended length
            vec = P[v] - P[u]; L = np.linalg.norm(vec) or 1e-9
            corr = 0.1 * (L - G[u][v]["l"]) * vec / L
            P[u] += corr; P[v] -= corr
        if not moved: break
    return {i: P[i] for i in range(nV)}

best = None
roots = sorted(nx.center(T)) + sorted(nx.barycenter(T, weight="l")) + sorted(G.degree, key=lambda x: -x[1])[:3]
roots = list(dict.fromkeys(r if isinstance(r, int) else r[0] for r in roots))
cands = []
for root in roots:
    for seed in range(0, 12):
        p0 = layout(root, seed)
        cands.append((score(p0), p0, root, seed))
cands.sort(key=lambda x: (x[0][0], x[0][1]))         # fewest crossings first (true link lengths, no stretching)
for (c0, o0), p0, root, seed in cands[:args.ntry]:
    pos = planar_relax(p0)
    c, o = score(pos)
    if best is None or c + o < sum(best[0]): best = ((c, o), pos, root, seed)
    if c + o == 0: break
(cross, over), pos, root, seed = best
Ls = [np.linalg.norm(pos[u] - pos[v]) / G[u][v]["l"] for u, v in G.edges()]
for (a, b), (c, d) in itertools.combinations(list(G.edges()), 2):
    if len({a, b, c, d}) == 4 and seg_cross(pos[a], pos[b], pos[c], pos[d]):
        print(f"  crossing: {a}-{b} x {c}-{d} at", np.round(pos[a], 1), np.round(pos[c], 1))
for i, j in itertools.combinations(range(nV), 2):
    if np.linalg.norm(pos[i] - pos[j]) < rad[i] + rad[j] + 0.05: print(f"  touching: {i} {j} at", np.round(pos[i], 1))
for i in range(nV):
    for a, b in G.edges():
        if i in (a, b): continue
        p, q = pos[a], pos[b]; ab = q - p; t = np.clip(np.dot(pos[i] - p, ab) / (np.dot(ab, ab) + 1e-12), 0, 1)
        if np.linalg.norm(pos[i] - (p + t * ab)) < rad[i] + 0.02: print(f"  circle {i} on link {a}-{b} at", np.round(pos[i], 1))
print(f"drawn / intended link length: median {np.median(Ls):.2f}, max {max(Ls):.2f}")
print(f"layout: root {root}, order {seed}: {cross} link crossings, {over} touching circles "
      f"({G.number_of_edges()} links, {G.number_of_edges() - nV + 1} loops)")

fig, ax = plt.subplots(figsize=(12, 12))
placed = []
for u, v, d in E:
    (x1, y1), (x2, y2) = pos[u], pos[v]
    ax.plot([x1, x2], [y1, y2], color="#555555", lw=0.8, zorder=1)
    if d >= 5:
        for t in (0.5, 0.35, 0.65, 0.25, 0.75):      # first spot along the link that is clear of other labels
            lx, ly = x1 + t * (x2 - x1), y1 + t * (y2 - y1)
            if all(math.hypot(lx - px, ly - py) > 0.55 for px, py in placed): break
        placed.append((lx, ly))
        ax.text(lx, ly, str(d), fontsize=8, ha="center", va="center", zorder=4,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#999999", lw=0.5))
    elif d > 1:
        dx, dy = x2 - x1, y2 - y1; n = math.hypot(dx, dy) or 1
        L0 = n - rad[u] - rad[v]                     # ticks spread over the visible part of the link
        for k in range(1, d + 1):
            t = (rad[u] + L0 * k / (d + 1)) / n; xm, ym = x1 + t * dx, y1 + t * dy
            ox, oy = -dy / n * 0.12, dx / n * 0.12
            ax.plot([xm - ox, xm + ox], [ym - oy, ym + oy], color="#555555", lw=0.6, zorder=1)
for i, v in enumerate(V):
    x, y = pos[i]
    if tot[i] == 0:
        ax.add_patch(Circle((x, y), 0.09, color="black", zorder=3)); continue
    r = rad[i]; a = 90
    for lab in ["GoM", "ATL", "ETP"]:
        wgt = v["colors"].get(lab, 0)
        if wgt:
            ax.add_patch(Wedge((x, y), r, a, a + 360 * wgt / tot[i], fc=cols[lab], ec="white", lw=0.4, zorder=3)); a += 360 * wgt / tot[i]
    ax.add_patch(Circle((x, y), r, fill=False, ec="#333333", lw=0.5, zorder=3))
xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
pad = 1.6
ax.set_xlim(min(xs) - pad, max(xs) + pad); ax.set_ylim(min(ys) - pad, max(ys) + pad)
ax.set_aspect("equal"); ax.axis("off")
for lab, name in [("GoM", "Gulf of Mexico"), ("ATL", "Atlantic"), ("ETP", "Eastern Tropical Pacific")]:
    ax.scatter([], [], s=80, c=cols[lab], label=name)
ax.scatter([], [], s=15, c="black", label="median vector")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.03), frameon=False, fontsize=10)
# lineage labels: outside each lineage, in the direction of its centroid from the layout centre
lab_pos = []
if args.labels:
    lin = json.load(open(args.labels)); hv = {h: i for i, v in enumerate(V) for h in v["haps"]}
    centre = np.mean([pos[i] for i in range(nV)], axis=0)
    for name, hs in lin.items():
        idx = [hv[h] for h in hs]; n_an = sum(tot[i] for i in idx)
        c = np.mean([pos[i] for i in idx], axis=0); dvec = c - centre
        dvec = dvec / (np.linalg.norm(dvec) or 1)
        reach = max(np.dot(pos[i] - centre, dvec) + rad[i] for i in idx)
        p = centre + dvec * (reach + 0.9)
        txt = f"{name} ({n_an})"; half_w = 0.11 * len(txt) * (0.8 if ":" in name else 1.0)
        for _ in range(60):                          # move outward until clear of every circle (text box ~ half_w wide)
            if all(abs(pos[i][0] - p[0]) > half_w + rad[i] or abs(pos[i][1] - p[1]) > 0.35 + rad[i] for i in range(nV)): break
            p = p + dvec * 0.25
        lab_pos.append(p)
        ax.text(p[0], p[1], txt, fontsize=10 if ":" in name else 13, fontweight="bold",
                ha="center", va="center", color="#222222", zorder=5)
if lab_pos:                                          # make room for the labels
    lx = [p[0] for p in lab_pos]; ly = [p[1] for p in lab_pos]
    ax.set_xlim(min(ax.get_xlim()[0], min(lx) - 2.0), max(ax.get_xlim()[1], max(lx) + 2.0))
    ax.set_ylim(min(ax.get_ylim()[0], min(ly) - 0.8), max(ax.get_ylim()[1], max(ly) + 0.8))
# size key, bottom right
nmax = max(tot); keys = sorted({1, 5, nmax})
x1, y0 = ax.get_xlim()[1] - 0.3, ax.get_ylim()[0] + 0.5; x = x1
for nk in keys[::-1]:
    r = args.rs * math.sqrt(nk)
    ax.add_patch(Circle((x - r, y0 + r), r, fill=False, ec="#555555", lw=0.6, zorder=5))
    ax.text(x - r, y0 - 0.15, f"{nk}", fontsize=7, ha="center", va="top", color="#444444")
    x -= 2 * r + 0.25
ax.text(x1, y0 + 2 * args.rs * math.sqrt(nmax) + 0.2, "animals per haplotype", fontsize=7, ha="right", color="#444444")
ax.set_title(args.title, fontsize=11, pad=22)
ax.text(0.01, 0.01, f"Links of 5+ differences labelled with their number and drawn shortened (length capped at {args.cap:g} steps); "
        "ticks mark 2-4 differences.", transform=ax.transAxes, fontsize=8, color="#444444")
plt.savefig(args.out, bbox_inches="tight"); plt.savefig(args.out.replace(".pdf", ".png"), dpi=110, bbox_inches="tight")
print("saved", args.out)
