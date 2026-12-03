#!/usr/bin/env python3
"""
mtDNA_20_neutrality.py  (v2, 3 Dec 2026)
v2: v1 (job 212303) stopped at CR500 / A1 because some constant-size simulations had no variable site at all
    (S = 0; low theta in lineage A1's control region), which makes D, Fs and R2 undefined. Such datasets are
    valid outcomes of the null and show no sign of expansion, so they are now counted as not extreme:
    D = 0, Fs = 0, R2 = +inf (never <= observed). Their number is reported (column sims_S0). Seeds unchanged, so the
    other five results are reproduced exactly.
    Also v2 (NV, 3 Dec): fourth sample set A2_154 (lineage A2 among the 154: 17 animals, 15 GoM + 2 ATL), to see
    whether the expansion signal is shared by the second-largest lineage. D (4) and P (2) are too small to test.
mtDNA Step 9 (decided by NV, 3 Dec 2026): neutrality statistics and mismatch distribution.

Statistics per sample set and dataset (gap / ambiguous columns dropped within each sample set, as elsewhere):
  Tajima's D (Tajima 1989), Fu's Fs (Fu 1997), R2 (Ramos-Onsins & Rozas 2002),
  mismatch distribution and Harpending's (1994) raggedness index r.
Null distributions: 1,000 coalescent simulations of a constant-size population (fastsimcoal2 2.7.0.9), with the
observed sample size and sequence length and theta set from the observed mean pairwise differences, as Arlequin does.
p-values are one-tailed in the direction of population expansion (low D, Fs, R2 and r):
  p = (number of simulations <= observed + 1) / (1000 + 1). For Fs, Fu (1997) uses p < 0.02 as the 5% level.
For D, the two-tailed p is also given (selection or structure can make D positive).

Sample sets: GoM (145, main), all 154 (GoM + ATL), A1 only (lineage A1 among the 154; the divergent lineages
D and P can distort these statistics). Datasets: complete mitogenome, CR500.

Reuses the sequence handling, fastsimcoal wrapper and settings of mtDNA_17_power.py (must be in the same folder).
Usage: python3 mtDNA_20_neutrality.py <outdir>
Inputs in DATA_DIR (as for mtDNA_17): the two FASTA files, Satt_GOMxATL_154_IDs.txt, Satt_GOMxATL_154_strata.csv,
and mtDNA_lineages_158.csv (tree lineage per animal: A1, A2, P, D).
Outputs: neutrality_results.csv, mismatch_<dataset>_<set>.csv, mismatch_distributions.pdf
"""
import sys, os, shutil, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mtDNA_17_power as P

NSIM = 1000
BATCH = 100                          # fastsimcoal datasets per call (arp files deleted after each batch)
SEED = 20261203
N_POP = 10000                        # haploid population size; only theta = 2*N*mu*L matters

# ------------------------------------------------------------------ statistics
def seg_sites(a):
    return int(np.sum(np.any(a != a[0], axis=0)))

def pairwise_diffs(a):
    oh = [(a == k).astype(np.float64) for k in range(4)]
    same = sum(o @ o.T for o in oh)
    d = a.shape[1] - same
    return d[np.triu_indices(a.shape[0], 1)].astype(int)

def tajimas_d(n, S, pi):
    if S == 0: return float("nan")
    a1 = sum(1 / i for i in range(1, n)); a2 = sum(1 / i ** 2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1)); b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1; c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1 = c1 / a1; e2 = c2 / (a1 ** 2 + a2)
    return (pi - S / a1) / math.sqrt(e1 * S + e2 * S * (S - 1))

_LOGSTIRLING = {}
def log_stirling1(n):
    """log of unsigned Stirling numbers of the first kind |s(n, k)|, k = 0..n"""
    if n in _LOGSTIRLING: return _LOGSTIRLING[n]
    L = np.full(n + 1, -np.inf); L[0] = 0.0                      # row m = 0
    for m in range(1, n + 1):
        new = np.full(n + 1, -np.inf)
        for k in range(1, m + 1):                                 # |s(m,k)| = |s(m-1,k-1)| + (m-1)|s(m-1,k)|
            x, y = L[k - 1], (math.log(m - 1) + L[k] if m > 1 and L[k] > -np.inf else -np.inf)
            new[k] = np.logaddexp(x, y)
        L = new
    _LOGSTIRLING[n] = L
    return L

def fus_fs(n, k, theta):
    """Fu's Fs = ln(S'/(1-S')), S' = P(K >= k | theta) under the Ewens sampling formula, theta = mean pairwise diffs"""
    if theta <= 0: return float("nan")
    L = log_stirling1(n)
    j = np.arange(n + 1)
    logp = L + j * math.log(theta) - sum(math.log(theta + i) for i in range(n))
    logp[0] = -np.inf
    log_hi = np.logaddexp.reduce(logp[k:])                        # P(K >= k)
    log_lo = np.logaddexp.reduce(logp[1:k]) if k > 1 else -np.inf # P(K < k)
    return log_hi - log_lo

def r2(a, pi, S):
    """Ramos-Onsins & Rozas R2: sqrt(mean_i (U_i - k/2)^2) / S, U_i = singletons carried by sequence i"""
    if S == 0: return float("nan")
    n = a.shape[0]
    U = np.zeros(n)
    for k in range(4):
        col_count = (a == k).sum(axis=0)
        single = col_count == 1
        U += ((a == k) & single[None, :]).sum(axis=1)
    return math.sqrt(np.mean((U - pi / 2) ** 2)) / S

def mismatch(d, maxd):
    f = np.bincount(d, minlength=maxd + 2)[: maxd + 2].astype(float)
    return f / f.sum()

def raggedness(d):
    f = np.bincount(d).astype(float); f /= f.sum()
    f = np.append(f, 0.0)                                         # Harpending: sum over i = 1 .. d_max + 1
    return float(np.sum(np.diff(f) ** 2))

def stats(a):
    n = a.shape[0]
    d = pairwise_diffs(a)
    pi = d.mean(); S = seg_sites(a)
    k = len(np.unique(a, axis=0))
    if S == 0:                                                    # no variable site: no expansion signal (v2)
        return dict(n=n, S=0, k=1, pi=0.0, D=0.0, Fs=0.0, R2=np.inf, r=raggedness(d)), d
    return dict(n=n, S=S, k=k, pi=pi, D=tajimas_d(n, S, pi), Fs=fus_fs(n, k, pi), R2=r2(a, pi, S),
                r=raggedness(d)), d

# ------------------------------------------------------------------ data
def load():
    ids = [l.strip() for l in open(os.path.join(P.DATA_DIR, P.IDS_FILE)) if l.strip()]
    reg = {}
    for l in open(os.path.join(P.DATA_DIR, P.STRATA)).read().splitlines()[1:]:
        k, v = l.replace('"', "").split(",")[:2]; reg[k] = v
    lin = {}
    for l in open(os.path.join(P.DATA_DIR, "mtDNA_lineages_158.csv")).read().splitlines()[1:]:
        k, v = l.split(",")[:2]; lin[k] = v
    assert len(ids) == 154 and set(ids) == set(reg) and set(ids) <= set(lin)
    sets = {"GoM145": [i for i in ids if reg[i] == "GoM"], "all154": ids,
            "A1_154": [i for i in ids if lin[i] == "A1"], "A2_154": [i for i in ids if lin[i] == "A2"]}
    return sets

def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    fsc = P.find_fsc()
    rng = np.random.default_rng(SEED)
    sets = load()
    print({k: len(v) for k, v in sets.items()}, flush=True)
    out = open(os.path.join(outdir, "neutrality_results.csv"), "w")
    out.write("dataset,set,n,L,S,haplotypes,pi_per_seq,pi_per_site,D,p_D_low,p_D_two,Fs,p_Fs_low,R2,p_R2_low,"
              "raggedness,p_r_low,sim_mean_D,sim_mean_Fs,sim_mean_pi,sims_S0\n")
    mm_all = {}
    for di, (ds, fa) in enumerate(P.FASTA.items()):
        seqs = P.read_fasta(os.path.join(P.DATA_DIR, fa))
        for si, (sname, ids) in enumerate(sets.items()):
            t0 = time.time()
            a, L = P.to_array([seqs[i] for i in ids])
            obs, d_obs = stats(a)
            n = obs["n"]; theta = obs["pi"]
            mu = theta / (2 * N_POP * L)
            wd = os.path.join(outdir, f"work_{ds}_{sname}"); os.makedirs(wd, exist_ok=True)
            sim = {x: [] for x in ("D", "Fs", "R2", "r", "pi")}
            maxd = int(d_obs.max()) * 3 + 10
            mm_sims = []
            for b in range(NSIM // BATCH):
                name = f"null_b{b}"
                P.write_par(os.path.join(wd, f"{name}.par"), n, 0, 0, 0, L, mu)
                # write_par's null uses N_TOTAL (10,000) = N_POP, so 2*N*mu*L = observed mean pairwise differences
                for f in P.run_fsc(fsc, wd, name, BATCH, SEED + 10000 * di + 1000 * si + b):
                    s = P.read_arp(f); x, _ = P.to_array(s[0])
                    st, d = stats(x)
                    for key in ("D", "Fs", "R2", "r", "pi"): sim[key].append(st[key])
                    mm_sims.append(mismatch(np.minimum(d, maxd), maxd))
                shutil.rmtree(os.path.join(wd, name), ignore_errors=True)
            sim = {k: np.array(v) for k, v in sim.items()}
            if any(np.isnan(sim[k]).any() for k in sim):
                sys.exit(f"ERROR: NaN in simulated statistics ({ds}, {sname})")
            n_s0 = int(np.sum(np.isinf(sim["R2"])))
            pl = lambda key: (np.sum(sim[key] <= obs[key]) + 1) / (NSIM + 1)
            p2 = min(1.0, 2 * min(pl("D"), (np.sum(sim["D"] >= obs["D"]) + 1) / (NSIM + 1)))
            out.write(f"{ds},{sname},{n},{L},{obs['S']},{obs['k']},{obs['pi']:.4f},{obs['pi'] / L:.6f},"
                      f"{obs['D']:.4f},{pl('D'):.4f},{p2:.4f},{obs['Fs']:.3f},{pl('Fs'):.4f},{obs['R2']:.4f},"
                      f"{pl('R2'):.4f},{obs['r']:.5f},{pl('r'):.4f},{sim['D'].mean():.3f},{sim['Fs'].mean():.3f},"
                      f"{sim['pi'].mean():.3f},{n_s0}\n"); out.flush()
            # mismatch: observed vs constant-size expectation (simulation mean and 95% envelope)
            M = np.array(mm_sims); obs_mm = mismatch(np.minimum(d_obs, maxd), maxd)
            with open(os.path.join(outdir, f"mismatch_{ds}_{sname}.csv"), "w") as g:
                g.write("differences,observed,sim_mean,sim_q025,sim_q975\n")
                for i in range(maxd + 2):
                    g.write(f"{i},{obs_mm[i]:.6f},{M[:, i].mean():.6f},{np.quantile(M[:, i], 0.025):.6f},"
                            f"{np.quantile(M[:, i], 0.975):.6f}\n")
            mm_all[(ds, sname)] = (obs_mm, M, int(d_obs.max()))
            shutil.rmtree(wd, ignore_errors=True)
            print(f"{ds} {sname}: n={n} L={L} S={obs['S']} k={obs['k']} pi={obs['pi']:.2f} D={obs['D']:.3f} "
                  f"(p={pl('D'):.3f}) Fs={obs['Fs']:.2f} (p={pl('Fs'):.3f}) R2={obs['R2']:.4f} (p={pl('R2'):.3f}) "
                  f"r={obs['r']:.4f} (p={pl('r'):.3f}) | sims: mean D {sim['D'].mean():.3f}, mean Fs {sim['Fs'].mean():.2f}, "
                  f"mean pi {sim['pi'].mean():.2f}, S = 0 in {n_s0} | {time.time() - t0:.0f} s", flush=True)
    out.close()
    # figure
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, len(sets), figsize=(4 * len(sets), 6.5))
    for i, ds in enumerate(P.FASTA):
        for j, sname in enumerate(sets):
            ax = axes[i, j]; obs_mm, M, dmax = mm_all[(ds, sname)]
            x = np.arange(len(obs_mm)); xmax = min(len(x) - 1, int(max(dmax, np.argmax(M.mean(0) < 1e-4))) + 2)
            ax.fill_between(x[:xmax], np.quantile(M, 0.025, 0)[:xmax], np.quantile(M, 0.975, 0)[:xmax],
                            color="#c9c9c9", label="constant size, 95% of simulations")
            ax.plot(x[:xmax], M.mean(0)[:xmax], color="#6b6b6b", lw=1.2, label="constant size, mean")
            ax.plot(x[:xmax], obs_mm[:xmax], color="#257de0", lw=1.8, marker="o", ms=2.5, label="observed")
            ax.set_title(f"{'Complete mitogenome' if ds == 'complete' else 'Control region (500 bp)'}, {sname} (n = {len(sets[sname])})", fontsize=9)
            ax.set_xlabel("Pairwise differences", fontsize=8); ax.set_ylabel("Frequency", fontsize=8)
            ax.tick_params(labelsize=7)
    axes[0, 0].legend(fontsize=7, frameon=False)
    plt.tight_layout(); plt.savefig(os.path.join(outdir, "mismatch_distributions.pdf"))
    print("done", flush=True)

if __name__ == "__main__":
    if len(sys.argv) != 2: sys.exit(__doc__)
    main(sys.argv[1])
