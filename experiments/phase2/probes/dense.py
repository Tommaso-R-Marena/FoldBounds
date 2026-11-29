"""Principal (density) decomposition of a weighted contact graph via parametric min-cut.
Ground states of the Ising-Go model  max_S  e(S) - g*mu(S)  (scratch probe)."""
import sys, math
from collections import deque
import numpy as np
from isgo import parse_ca, parse_heavy, contacts_ca, contacts_heavy

class Dinic:
    def __init__(s, n):
        s.n = n; s.g = [[] for _ in range(n)]
    def add(s, u, v, c, rc=0.0):
        s.g[u].append([v, c, len(s.g[v])]); s.g[v].append([u, rc, len(s.g[u]) - 1])
    def bfs(s, src, snk):
        s.lv = [-1] * s.n; s.lv[src] = 0; q = deque([src])
        while q:
            u = q.popleft()
            for v, c, _ in s.g[u]:
                if c > 1e-12 and s.lv[v] < 0:
                    s.lv[v] = s.lv[u] + 1; q.append(v)
        return s.lv[snk] >= 0
    def dfs(s, u, snk, f):
        if u == snk: return f
        while s.it[u] < len(s.g[u]):
            e = s.g[u][s.it[u]]; v, c, r = e
            if c > 1e-12 and s.lv[v] == s.lv[u] + 1:
                d = s.dfs(v, snk, min(f, c))
                if d > 0:
                    e[1] -= d; s.g[v][r][1] += d; return d
            s.it[u] += 1
        return 0.0
    def maxflow(s, src, snk):
        fl = 0.0
        while s.bfs(src, snk):
            s.it = [0] * s.n
            while True:
                f = s.dfs(src, snk, float("inf"))
                if f <= 0: break
                fl += f
        return fl
    def sink_reach(s, snk):
        # vertices that can reach snk in residual graph
        rev = [[] for _ in range(s.n)]
        for u in range(s.n):
            for v, c, _ in s.g[u]:
                if c > 1e-12: rev[v].append(u)
        seen = {snk}; q = deque([snk])
        while q:
            v = q.popleft()
            for u in rev[v]:
                if u not in seen: seen.add(u); q.append(u)
        return seen

def ground_set(n, E, mu, g):
    """maximal maximiser of e(S) - g*mu(S)"""
    d = np.zeros(n)
    for i, j, w in E: d[i] += w; d[j] += w
    M = d.max() + 1.0
    D = Dinic(n + 2); s, t = n, n + 1
    for i in range(n):
        D.add(s, i, M); D.add(i, t, M + 2 * g * mu[i] - d[i])
    for i, j, w in E:
        D.add(i, j, w, w)
    D.maxflow(s, t)
    reach = D.sink_reach(t)
    S = [i for i in range(n) if i not in reach]
    return S

def principal_sequence(n, E, mu, tol=1e-7):
    eS = lambda S: sum(w for i, j, w in E if i in S and j in S)
    out = []
    S_prev = set()
    # densest value
    lo, hi = 0.0, max(sum(w for i, j, w in E if k in (i, j)) for k in range(n)) / min(mu) + 1
    # sweep g downward, collecting distinct maximal maximisers
    gs = np.linspace(hi, 0.0, 4001)
    last = None
    for g in gs:
        S = frozenset(ground_set(n, E, mu, g))
        if S != last:
            out.append((g, S)); last = S
    return out

if __name__ == "__main__":
    PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
    for name in sys.argv[1].split(","):
        for mode in ("ca", "heavy"):
            if mode == "ca":
                X = parse_ca(PDB + name + ".pdb"); n = len(X); E = contacts_ca(X)
            else:
                R = parse_heavy(PDB + name + ".pdb"); n = len(R); E = contacts_heavy(R)
                me = np.mean([w for *_, w in E]); E = [(i, j, w / me) for i, j, w in E]
            mu = np.ones(n)
            seq = principal_sequence(n, E, mu)
            tot = sum(w for *_, w in E)
            print(f"{name}/{mode}: n={n} e(V)/n={tot/n:.3f}")
            prev = frozenset(); prev_e = 0.0
            for g, S in seq:
                if not S: continue
                eS = sum(w for i, j, w in E if i in S and j in S)
                newv = sorted(S - prev)
                dens = (eS - prev_e) / max(1, len(S) - len(prev))
                print(f"   g<= {g:.3f}: |S|={len(S):3d} (+{len(newv):3d})  marginal density={dens:.3f}  e(S)/|S|={eS/len(S):.3f}  new residues={newv[:12]}{'...' if len(newv)>12 else ''}")
                prev, prev_e = S, eS
