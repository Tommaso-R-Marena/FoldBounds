"""Principal sequence of a supermodular native-centric energy given by hyperedges (max-closure via min-cut).
Pairwise Go: hyperedge {i,j}. WSME (single-sequence native stretch): hyperedge = interval [i..j]."""
import sys, math
import numpy as np
from isgo import parse_ca, contacts_ca
from dense import Dinic

def best_set(n, H, mu, t):
    """maximal maximiser of f(N) - t mu(N), f(N) = sum_h w_h [h subset N]."""
    m = len(H); D = Dinic(n + m + 2); s, k = n + m, n + m + 1
    INF = 1e18
    for a, (verts, w) in enumerate(H):
        D.add(s, n + a, w)
        for v in verts:
            D.add(n + a, v, INF)
    for v in range(n):
        D.add(v, k, t * mu[v])
    D.maxflow(s, k)
    reach = D.sink_reach(k)          # maximal source side = complement of sink-reachable
    return frozenset(v for v in range(n) if v not in reach)

def sequence(n, H, mu, tmax, steps=1500):
    out, last = [], None
    for t in np.linspace(tmax, 1e-6, steps):
        S = best_set(n, H, mu, t)
        if S != last:
            out.append((t, S)); last = S
    return out

PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
for name in sys.argv[1].split(","):
    X = parse_ca(PDB + name + ".pdb"); n = len(X); C = contacts_ca(X); mu = np.ones(n)
    models = {"pairwise": [((i, j), w) for i, j, w in C],
              "WSME": [(tuple(range(i, j + 1)), w) for i, j, w in C]}
    for label, H in models.items():
        f = lambda S: sum(w for verts, w in H if all(v in S for v in verts))
        fV = f(set(range(n)))
        seq = sequence(n, H, mu, tmax=max(len(v) for v, _ in H) + 2.0)
        print(f"{name} {label}: f(V)/n = {fV/n:.3f}")
        prev_f, prev_S = 0.0, frozenset()
        for t, S in seq:
            if not S: continue
            fS = f(S)
            print(f"    t<={t:.3f}: |S|={len(S):3d} (+{len(S)-len(prev_S):3d}) marginal density={(fS-prev_f)/(len(S)-len(prev_S)):.3f} "
                  f"layer dH frac={(fS-prev_f)/fV:.3f}  new={sorted(S-prev_S)[:10]}{'...' if len(S-prev_S)>10 else ''}")
            prev_f, prev_S = fS, S
