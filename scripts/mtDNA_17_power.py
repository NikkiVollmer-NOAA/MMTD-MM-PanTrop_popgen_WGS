#!/usr/bin/env python3
"""
mtDNA_17_power.py  (v4, 3 Dec 2026)
v4 (results of v3, job 211433, discarded):
  (1) fastsimcoal writes every unmutated site as A (smoke test: 96% A), so TN93 base frequencies were absurd and
      PHIst was NaN in up to 62% of datasets (CR500). Now each simulated site gets a random ancestral base: one of the
      8 base relabellings that keep transitions as transitions (A<->G, C<->T), drawn per site. Which sequences differ
      at which sites is unchanged; only the base labels change. Any remaining NaN now stops the run.
  (2) Calibration: v3 set 2*N*mu = observed pi with N per population, so two populations held twice the observed
      diversity. Now the total population is the same in every scenario (null: one population of 2N; others: two
      of N) and mu = pi / (2 * 2N), so a well-mixed pair of populations matches the observed pi.
v3: PHIST_SQUARE = True (strataG squares the TN93 distances: reproduces -0.0328 / -0.0507 exactly, either base-
    frequency source); fastsimcoal run with -S so the Arlequin files hold whole sequences, not only variable sites.
v2: (1) fastsimcoal run without -x (in fsc 2.7, -x switches Arlequin output off); (2) validate shows four PHIst
    conventions (TN93 distances plain or squared; base frequencies from unique haplotypes or all sequences),
    because v1 PHIst did not match strataG; the matching one is then set in PHIST_SQUARE / FREQ_UNIQUE.
Power analysis for the Gulf of Mexico (GoM) vs Atlantic (ATL) mtDNA tests (Step 6), decided by NV 2 Dec 2026.

Framework: Morin et al. (2023, J. Heredity) simulated mitogenomes with fastsimcoal2 under a two-population model
(ancestral population 2N splits into two populations of N, with migration m). Here the same model is used for
power: simulate data with known differentiation at our sample sizes, run the same tests, and count how often
they reach p < 0.05.

Tests (as reported in Step 3, strataG 2.5.5):
  PHIst  - AMOVA PHIst on TN93 distances, permutation test (strataG overallTest, statPhist)
  chi2   - chi-square on the haplotype x region table, permutation test (strataG statChi2)
  (frequency-based F_ST is not used here: strataG's haploid F_ST is not a standard estimator, so it cannot be
   reproduced exactly; chi2 is the frequency-based test whose real-data p-values were closest to 0.05.)

Modes
  validate  : recompute PHIst and chi2 on the REAL data and compare with the strataG values (must match),
              and run one tiny fastsimcoal2 simulation to check the program and the parser. Run this first.
  simulate  : one SLURM array task = one dataset x one ATL sample size; loops over all scenarios.
              Usage: mtDNA_17_power.py simulate <task 1-6> <outdir>

Scenarios (N = 5000 haploid females per population, 2N in total; mutation rate set so that 2*(2N)*mu = observed pi):
  null      : one population of 2N (no differentiation)  -> false-positive rate, should be ~5%
  migration : two populations exchanging migrants, N*m = 25, 12, 6, 3, 2, 1, 0.5, 0.25 (long-standing split)
  split     : two populations split T generations ago, no gene flow, T/N = 0.005 ... 0.5
For each scenario the 'true' PHIst is estimated from large samples (300 + 300 sequences, 50 replicates).
"""
import sys, os, re, glob, shutil, subprocess, itertools, math, time
import numpy as np

# ------------------------------------------------------------------ settings
DATA_DIR  = "/scratch2/nvollmer/analysis/mtDNA/datasets"
FASTA     = {"complete": "Stenella_all190_mafft_edited_v1_complete.fasta",
             "CR500":    "Stenella_all190_mafft_edited_v1_CR500.fasta"}
IDS_FILE  = "Satt_GOMxATL_154_IDs.txt"
STRATA    = "Satt_GOMxATL_154_strata.csv"
STRATAG   = {"complete": {"PHIst": -0.0328, "chi2": 128.3},     # Step 3.2 results (strataG 2.5.5, TN93)
             "CR500":    {"PHIst": -0.0507, "chi2": 55.1}}
OBS_PI    = {"complete": 0.002200, "CR500": 0.008186}           # all 154 animals, Step 3.2
SEQ_LEN   = {"complete": 16384, "CR500": 499}                   # gap-free columns among the 154 (2.7)
N_GOM     = 145
N_ATL     = [9, 20, 50]                                         # 9 = real; 20, 50 = for comparison
N_HAP     = 5000                                                # haploid population size per population
TS_FRAC   = 0.9                                                 # fraction of mutations that are transitions
N_TOTAL   = 2 * N_HAP                                           # same total population size in every scenario (v4)
NM        = [25, 12, 6, 3, 2, 1, 0.5, 0.25]
T_OVER_N  = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
NREP      = 200                                                 # simulated datasets per scenario
NREP_TRUE = 50                                                  # large-sample replicates for the true PHIst
NPERM     = 1000                                                # permutations per simulated test (Step 3 used 10,000 on the
                                                                #   real data; 1,000 is ample to decide p < 0.05)
ALPHA     = 0.05
SEED      = 20261202
FSC_NAMES = ["fsc27093", "fsc2709", "fsc27", "fsc28", "fsc"]
PHIST_SQUARE = True       # AMOVA on squared TN93 distances: the convention that reproduces strataG (validated 2 Dec 2026)
FREQ_UNIQUE  = True       # TN93 base frequencies from unique haplotypes (True) or all sequences (False)

# ------------------------------------------------------------------ sequence handling and statistics
def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}

CODE = {"A": 0, "C": 1, "G": 2, "T": 3}

LUT = np.full(256, -1, dtype=np.int8)
for _b, _k in CODE.items(): LUT[ord(_b)] = _k

def to_array(seqs):
    """list of equal-length strings -> int8 array (A,C,G,T = 0-3); drop columns with anything other than ACGT"""
    m = LUT[np.frombuffer("".join(seqs).upper().encode("ascii"), dtype=np.uint8)].reshape(len(seqs), -1)
    ok = np.all(m >= 0, axis=0)
    return m[:, ok], int(ok.sum())

# the 8 relabellings of A,C,G,T (0-3) that keep transitions (A<->G = 0<->2, C<->T = 1<->3) as transitions
_R = [[0, 1, 2, 3], [2, 1, 0, 3], [0, 3, 2, 1], [2, 3, 0, 1]]
RELABEL = np.array(_R + [[r[1], r[0], r[3], r[2]] for r in _R], dtype=np.int8)

def relabel(a, rng):
    """random ancestral base per site for fastsimcoal output (which writes unmutated sites as A): apply one of the 8
       transition-preserving relabellings to each column. Differences between sequences are unchanged."""
    P = RELABEL[rng.integers(0, 8, a.shape[1])]                 # L x 4
    return P[np.arange(a.shape[1])[None, :], a]

def base_freqs(a):
    return np.bincount(a.ravel(), minlength=4) / a.size

def tn93(a, freq_unique=None):
    """TN93 distances between all rows, as ape::dist.dna(model = "TN93"). Base frequencies from the unique
       haplotypes (freq_unique = True; strataG passes ape the haplotype sequences) or from all rows."""
    if freq_unique is None: freq_unique = FREQ_UNIQUE
    u = np.unique(a, axis=0) if freq_unique else a
    g = np.bincount(u.ravel(), minlength=4) / u.size
    gA, gC, gG, gT = g; gR, gY = gA + gG, gC + gT
    L = a.shape[1]
    n = a.shape[0]
    # pairwise counts of A<->G (P1), C<->T (P2), transversions (Q)
    oh = [(a == k).astype(np.float64) for k in range(4)]
    AG = oh[0] @ oh[2].T; AG = AG + AG.T
    CT = oh[1] @ oh[3].T; CT = CT + CT.T
    same = sum(o @ o.T for o in oh)
    P1, P2 = AG / L, CT / L
    Q = (L - same) / L - P1 - P2
    w1 = 1 - gR * P1 / (2 * gA * gG) - Q / (2 * gR)
    w2 = 1 - gY * P2 / (2 * gC * gT) - Q / (2 * gY)
    w3 = 1 - Q / (2 * gR * gY)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = (-2 * gA * gG / gR * np.log(w1) - 2 * gC * gT / gY * np.log(w2)
             - 2 * (gR * gY - gA * gG * gY / gR - gC * gT * gR / gY) * np.log(w3))
    np.fill_diagonal(d, 0.0)
    return d

def phist_perm(D, labels, nperm, rng, square=None):
    """AMOVA PHIst (Excoffier et al. 1992) for two groups, and its permutation p-value (labels shuffled).
       square = True: the distances are squared first (delta^2 = d^2)."""
    if square is None: square = PHIST_SQUARE
    if square: D = D ** 2
    N = len(labels)
    def stat(L):                                  # L: N x k matrix of 0/1 group-1 indicators (k label sets)
        n1 = L.sum(0); n2 = N - n1
        L2 = 1 - L
        ss1 = np.einsum("ik,ij,jk->k", L, D, L) / (2 * n1)
        ss2 = np.einsum("ik,ij,jk->k", L2, D, L2) / (2 * n2)
        sst = D.sum() / (2 * N)
        ssw = ss1 + ss2; ssa = sst - ssw
        nc = (N - (n1 ** 2 + n2 ** 2) / N) / 1.0
        s2w = ssw / (N - 2); s2a = (ssa / 1.0 - s2w) / nc
        return s2a / (s2a + s2w)
    lab = (np.asarray(labels) == 1).astype(np.float64)[:, None]
    obs = stat(lab)[0]
    perms = np.stack([rng.permutation(lab[:, 0]) for _ in range(nperm)], axis=1)
    null = stat(perms)
    p = (np.sum(null >= obs) + 1) / (nperm + 1)
    return obs, p

def chi2_perm(hap, labels, nperm, rng):
    """chi-square statistic on the haplotype x group table, and its permutation p-value."""
    hap = np.asarray(hap); labels = np.asarray(labels)
    _, h = np.unique(hap, return_inverse=True)
    H = h.max() + 1
    def stat(lab):
        t = np.zeros((H, 2)); np.add.at(t, (h, lab), 1)
        e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
        return np.sum((t - e) ** 2 / e)
    obs = stat(labels)
    null = np.array([stat(rng.permutation(labels)) for _ in range(nperm)])
    return obs, (np.sum(null >= obs) + 1) / (nperm + 1)

def mean_pi(a):
    n, L = a.shape
    oh = [(a == k).astype(np.float64) for k in range(4)]
    same = sum(o @ o.T for o in oh)
    diff = (L - same) / L
    return diff[np.triu_indices(n, 1)].mean()

# ------------------------------------------------------------------ fastsimcoal2
def find_fsc():
    for nm in FSC_NAMES:
        p = shutil.which(nm)
        if p: return p
    sys.exit("ERROR: no fastsimcoal2 binary found (tried %s). Did you run: module load bio/fastsimcoal/2.7.0.9 ?" % FSC_NAMES)

def write_par(path, n0, n1, m, T, L, mu):
    """two populations of N_HAP haploid genes; migration m (both directions) since the split T generations ago;
       ancestral population 2*N_HAP. n1 = 0 -> one population of N_TOTAL = 2*N_HAP (null)."""
    if n1 == 0:
        txt = f"""//Number of population samples (demes)
1
//Population effective sizes (number of genes)
{N_TOTAL}
//Sample sizes
{n0}
//Growth rates
0
//Number of migration matrices
0
//historical event
0 historical event
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of linkage blocks
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
DNA {L} 0 {mu:.6e} {TS_FRAC}
"""
    else:
        txt = f"""//Number of population samples (demes)
2
//Population effective sizes (number of genes)
{N_HAP}
{N_HAP}
//Sample sizes
{n0}
{n1}
//Growth rates
0
0
//Number of migration matrices
1
//Migration matrix 0 (all zero when there is no gene flow)
0 {m:.6e}
{m:.6e} 0
//historical event: time, source, sink, migrants, new size, new growth rate, migr. matrix
1 historical event
{int(T)} 1 0 1 2 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of linkage blocks
1
//per Block: data type, num loci, rec. rate and mut rate + optional parameters
DNA {L} 0 {mu:.6e} {TS_FRAC}
"""
    txt = "\n".join(l for l in txt.split("\n") if l != "") + "\n"
    open(path, "w").write(txt)

def run_fsc(fsc, workdir, name, nsim, seed):
    """run fastsimcoal2 in workdir; return list of arp files (one per simulated dataset)"""
    cmd = [fsc, "-i", f"{name}.par", "-n", str(nsim), "-q", "-S", "-r", str(seed)]  # no -x (turns Arlequin output off);
                                                                                    # -S: whole sequences, not only variable sites
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
    arps = sorted(glob.glob(os.path.join(workdir, name, "*.arp")),
                  key=lambda f: int(re.search(r"_(\d+)\.arp$", f).group(1)))
    if r.returncode != 0 or len(arps) != nsim:
        sys.exit(f"ERROR: fastsimcoal2 failed ({' '.join(cmd)} in {workdir}); {len(arps)} arp files.\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    return arps

def read_arp(path):
    """Arlequin output -> list of samples, each a list of DNA strings"""
    samples, cur = [], None
    for line in open(path):
        s = line.strip()
        if s.startswith("SampleData="):
            cur = []; continue
        if cur is not None:
            if s.startswith("}"):
                samples.append(cur); cur = None; continue
            parts = s.split()
            if len(parts) >= 3: cur.append(parts[-1].upper())
    return samples

def sim_scenarios():
    sc = [("null", 0, None)]
    sc += [("migration", nm, nm) for nm in NM]
    sc += [("split", t, t) for t in T_OVER_N]
    return sc

def scenario_par(kind, val):
    """-> (migration rate per generation, split time in generations)"""
    if kind == "null":      return 0.0, 0
    if kind == "migration": return val / N_HAP, 20 * N_HAP          # long-standing: split far older than coalescence
    if kind == "split":     return 0.0, max(1, round(val * N_HAP))

# ------------------------------------------------------------------ modes
def validate():
    print("=== 1. Real data: PHIst and chi2 must match strataG (Step 3.2) ===")
    ids = [l.strip() for l in open(os.path.join(DATA_DIR, IDS_FILE)) if l.strip()]
    reg = {}
    for l in open(os.path.join(DATA_DIR, STRATA)).read().splitlines()[1:]:
        k, v = l.replace('"', "").split(",")[:2]; reg[k] = v
    assert len(ids) == 154 and set(ids) == set(reg), "IDs and strata do not match"
    labels = np.array([1 if reg[i] == "ATL" else 0 for i in ids])
    rng = np.random.default_rng(SEED)
    ok_all = True
    for ds, fa in FASTA.items():
        seqs = read_fasta(os.path.join(DATA_DIR, fa))
        a, L = to_array([seqs[i] for i in ids])
        print(f"{ds}: PHIst under four conventions (strataG {STRATAG[ds]['PHIst']}):")
        for fu in (True, False):
            for sq in (False, True):
                v = phist_perm(tn93(a, fu), labels, 1, rng, sq)[0]
                hit = abs(v - STRATAG[ds]["PHIst"]) < 0.0006
                print(f"   base freq from {'unique haplotypes' if fu else 'all sequences   '} | distances {'squared' if sq else 'plain  '}: "
                      f"{v:.4f} {'<- MATCH' if hit else ''}")
        D = tn93(a)
        ph, pph = phist_perm(D, labels, 1000, rng)
        hap = ["".join(map(str, r)) for r in a]
        c2, pc2 = chi2_perm(hap, labels, 1000, rng)
        pi = mean_pi(a)
        ok = abs(ph - STRATAG[ds]["PHIst"]) < 0.0006 and abs(c2 - STRATAG[ds]["chi2"]) < 0.06
        ok_all &= ok
        print(f"   current setting (PHIST_SQUARE = {PHIST_SQUARE}, FREQ_UNIQUE = {FREQ_UNIQUE}):")
        print(f"{ds}: {L} columns; PHIst = {ph:.4f} (strataG {STRATAG[ds]['PHIst']}), p = {pph:.3f}; "
              f"chi2 = {c2:.1f} (strataG {STRATAG[ds]['chi2']}), p = {pc2:.3f}; pi = {pi:.6f} (Step 3: {OBS_PI[ds]}) -> {'MATCH' if ok else 'MISMATCH'}")
    print("\n=== 2. fastsimcoal2 smoke test (v4: 20 replicates per model, both datasets) ===")
    fsc = find_fsc(); print("binary:", fsc)
    wd = os.path.abspath("power_smoketest"); os.makedirs(wd, exist_ok=True)
    ok_fsc = True
    for ds in FASTA:
        L, mu = SEQ_LEN[ds], OBS_PI[ds] / (2 * N_TOTAL)
        print(f"{ds}: L = {L}, mu = {mu:.3e}, target pi = {OBS_PI[ds]}")
        for nm, (n0, n1, m, T) in {"null": (N_GOM + 9, 0, 0, 0), "mig_Nm25": (N_GOM, 9, 25 / N_HAP, 20 * N_HAP),
                                   "mig_Nm1": (N_GOM, 9, 1 / N_HAP, 20 * N_HAP), "split_0.05": (N_GOM, 9, 0, 250)}.items():
            name = f"smoke_{ds}_{nm}".replace(".", "p")
            write_par(os.path.join(wd, f"{name}.par"), n0, n1, m, T, L, mu)
            arps = run_fsc(fsc, wd, name, 20, SEED)
            raw_A, pis, phs, maxb, good = [], [], [], [], True
            for f in arps:
                smp = read_arp(f)
                want = [n0] if n1 == 0 else [n0, n1]
                good &= [len(x) for x in smp] == want and len(smp[0][0]) == L
                a, _ = to_array(sum(smp, []))
                raw_A.append(base_freqs(a)[0])
                a = relabel(a, rng)
                maxb.append(base_freqs(a).max()); pis.append(mean_pi(a))
                lab = np.array([0] * N_GOM + [1] * 9)
                phs.append(phist_perm(tn93(a), lab, 1, rng)[0])
            finite = all(np.isfinite(phs))
            pi_ok = True if nm in ("mig_Nm1", "split_0.05") else abs(np.mean(pis) / OBS_PI[ds] - 1) < 0.25
            ok = good and finite and pi_ok and max(maxb) < 0.4
            ok_fsc &= ok
            print(f"   {nm:10s}: samples/length {'OK' if good else 'WRONG'}; A before relabelling {np.mean(raw_A):.2f}, "
                  f"largest base share after {max(maxb):.2f}; mean pi {np.mean(pis):.5f}"
                  f"{' (target ' + str(OBS_PI[ds]) + ')' if nm in ('null', 'mig_Nm25') else ' (above target, expected)'}; "
                  f"PHIst finite {sum(np.isfinite(phs))}/20, mean {np.nanmean(phs):.3f} -> {'OK' if ok else 'PROBLEM'}")
    print("\nRESULT:", "ALL CHECKS PASSED" if ok_all and ok_fsc else "CHECK FAILED - do not run the simulations")

def simulate(task, outdir):
    combos = list(itertools.product(FASTA.keys(), N_ATL))          # 6 tasks: dataset x ATL sample size
    ds, n_atl = combos[task - 1]
    fsc = find_fsc()
    os.makedirs(outdir, exist_ok=True)
    wd = os.path.join(outdir, f"work_{ds}_ATL{n_atl}"); os.makedirs(wd, exist_ok=True)
    L, mu = SEQ_LEN[ds], OBS_PI[ds] / (2 * N_TOTAL)
    rng = np.random.default_rng(SEED + task)
    out = open(os.path.join(outdir, f"power_{ds}_ATL{n_atl}.csv"), "w")
    out.write("dataset,n_GoM,n_ATL,scenario,value,m,T,rep,PHIst,p_PHIst,chi2,p_chi2,pi\n")
    summ = open(os.path.join(outdir, f"truePHIst_{ds}_ATL{n_atl}.csv"), "w")
    summ.write("dataset,scenario,value,true_PHIst,pi_large\n")
    labels = np.array([0] * N_GOM + [1] * n_atl)
    print(f"Task {task}: {ds}, GoM {N_GOM} + ATL {n_atl}, L = {L}, mu = {mu:.3e}, fsc = {fsc}", flush=True)
    for k, (kind, val, _) in enumerate(sim_scenarios()):
        t0 = time.time()
        m, T = scenario_par(kind, val)
        name = f"{kind}_{val}".replace(".", "p")
        # --- simulated datasets at our sample sizes
        n1 = 0 if kind == "null" else n_atl
        write_par(os.path.join(wd, f"{name}.par"), N_GOM + (n_atl if kind == "null" else 0), n1, m, T, L, mu)
        arps = run_fsc(fsc, wd, name, NREP, SEED + 1000 * task + k)
        for r, f in enumerate(arps, 1):
            smp = read_arp(f)
            seqs = smp[0] + (smp[1] if len(smp) > 1 else [])
            a, _ = to_array(seqs)
            a = relabel(a, rng)
            D = tn93(a)
            ph, pph = phist_perm(D, labels, NPERM, rng)
            if not np.isfinite(ph):
                sys.exit(f"ERROR: PHIst not finite ({ds}, {kind} {val}, rep {r}); base freqs {base_freqs(a).round(3)}")
            c2, pc2 = chi2_perm(["".join(map(str, x)) for x in a], labels, NPERM, rng)
            out.write(f"{ds},{N_GOM},{n_atl},{kind},{val},{m:.3e},{T},{r},{ph:.5f},{pph:.4f},{c2:.2f},{pc2:.4f},{mean_pi(a):.6f}\n")
        shutil.rmtree(os.path.join(wd, name), ignore_errors=True)
        # --- true PHIst from large samples (300 + 300; null: 0 by definition)
        if kind == "null":
            summ.write(f"{ds},{kind},{val},0,\n")
        else:
            nm2 = name + "_large"
            write_par(os.path.join(wd, f"{nm2}.par"), 300, 300, m, T, L, mu)
            arps = run_fsc(fsc, wd, nm2, NREP_TRUE, SEED + 1000 * task + 500 + k)
            lab2 = np.array([0] * 300 + [1] * 300); vals, pis = [], []
            for f in arps:
                smp = read_arp(f); a, _ = to_array(smp[0] + smp[1]); a = relabel(a, rng)
                v = phist_perm(tn93(a), lab2, 1, rng)[0]
                if not np.isfinite(v):
                    sys.exit(f"ERROR: large-sample PHIst not finite ({ds}, {kind} {val}); base freqs {base_freqs(a).round(3)}")
                vals.append(v); pis.append(mean_pi(a))
            summ.write(f"{ds},{kind},{val},{np.mean(vals):.5f},{np.mean(pis):.6f}\n")
            shutil.rmtree(os.path.join(wd, nm2), ignore_errors=True)
        out.flush(); summ.flush()
        print(f"  {kind} {val}: done in {time.time() - t0:.0f} s", flush=True)
    out.close(); summ.close()
    print("Task", task, "finished", flush=True)

if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "validate":
        validate()
    elif len(sys.argv) == 4 and sys.argv[1] == "simulate":
        simulate(int(sys.argv[2]), sys.argv[3])
    else:
        sys.exit(__doc__)
