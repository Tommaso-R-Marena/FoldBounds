"""Zero-temperature (min-cut) vs exact finite-b per-residue unfolding free energies (scratch)."""
import sys, math
import numpy as np
from isgo import parse_ca, contacts_ca, elim_order, logZ
from dense import ground_set

def phi(n, E, mu, t, exclude=None):
    """max_N e(N) - t mu(N), optionally over N not containing `exclude`; returns (value, N)."""
    if exclude is None:
        S = ground_set(n, E, mu, t)
    else:
        keep = [v for v in range(n) if v != exclude]
        idx = {v: k for k, v in enumerate(keep)}
        E2 = [(idx[i], idx[j], w) for i, j, w in E if i != exclude and j != exclude]
        S = [keep[k] for k in ground_set(len(keep), E2, mu[keep], t)]
    Sset = set(S)
    val = sum(w for i, j, w in E if i in Sset and j in Sset) - t * sum(mu[i] for i in S)
    return val, Sset

def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    return np.corrcoef(ra, rb)[0, 1]

PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
name = sys.argv[1]
X = parse_ca(PDB + name + ".pdb"); n = len(X); E = contacts_ca(X); mu = np.ones(n)
order, tw = elim_order(n, E)
deg = np.zeros(n)
for i, j, w in E: deg[i] += w; deg[j] += w
for t in [float(s) for s in sys.argv[2].split(",")]:
    f0, S0 = phi(n, E, mu, t)
    dG0 = np.zeros(n); units = {}
    for i in range(n):
        if i not in S0:
            dG0[i] = 0.0; continue
        fi, Si = phi(n, E, mu, t, exclude=i)
        dG0[i] = f0 - fi
        units.setdefault(round(dG0[i], 6), set()).add(i)
    folded = sorted(S0)
    line = f"{name} t={t}: ground state folds {len(S0)}/{n}; distinct zero-T protection levels among folded: {len(units)}"
    print(line, flush=True)
    for b in [float(s) for s in sys.argv[3].split(",")]:
        x = math.exp(-b * t)
        lz = logZ(n, E, b, np.full(n, x), order).real
        G = np.zeros(n)
        for i in range(n):
            lzi = logZ(n, E, b, np.full(n, x), order, clamp={i: 0}).real
            G[i] = (lz - lzi) / b      # -(1/b) log P(sigma_i = 0)
        f = np.array(folded)
        r_mc = spearman(G[f], dG0[f]); r_deg = spearman(G[f], deg[f])
        mae = np.mean(np.abs(G[f] - dG0[f]))
        print(f"   b={b}: Spearman(exact, zeroT mincut)={r_mc:.3f}  Spearman(exact, contact number)={r_deg:.3f}  "
              f"mean|exact-zeroT|={mae:.2f}  exact range=[{G[f].min():.2f},{G[f].max():.2f}] zeroT range=[{dG0[f].min():.2f},{dG0[f].max():.2f}]", flush=True)
