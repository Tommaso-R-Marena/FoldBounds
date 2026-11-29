"""Ising-Go feasibility probe for Phase II candidate C1 (scratch, not project code).

Model: sigma_i in {0 (unfolded), 1 (native)} per residue,
  w(sigma) = prod_i x^{sigma_i} * prod_{(i,j) in C} exp(b * eps_ij * sigma_i sigma_j).
Exact Z(x) by variable elimination (complex x allowed), order-parameter distribution
P(m = #native) by evaluating Z on a circle and inverting the DFT.
"""
from __future__ import annotations
import math, sys, itertools
import numpy as np

def parse_ca(path, chain=None):
    coords, seen, ch0 = [], set(), None
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA" or line[16] not in " A":
            continue
        ch = line[21]
        if chain is None and ch0 is None:
            ch0 = ch
        if ch != (chain or ch0):
            continue
        key = (line[22:27])
        if key in seen:
            continue
        seen.add(key)
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords)

def parse_heavy(path, chain=None):
    res, order, ch0 = {}, [], None
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM"):
            continue
        if line[16] not in " A":
            continue
        el = line[76:78].strip() or line[12:16].strip()[0]
        if el == "H":
            continue
        ch = line[21]
        if chain is None and ch0 is None:
            ch0 = ch
        if ch != (chain or ch0):
            continue
        key = line[22:27]
        if key not in res:
            res[key] = []
            order.append(key)
        res[key].append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return [np.array(res[k]) for k in order]

def contacts_ca(X, cut=8.0, sep=3):
    n = len(X)
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    return [(i, j, 1.0) for i in range(n) for j in range(i + sep, n) if D[i, j] < cut]

def contacts_heavy(R, cut=4.5, sep=3):
    n = len(R)
    out = []
    for i in range(n):
        for j in range(i + sep, n):
            d = np.linalg.norm(R[i][:, None] - R[j][None], axis=-1)
            c = int((d < cut).sum())
            if c:
                out.append((i, j, float(c)))
    return out

def elim_order(n, edges):
    adj = [set() for _ in range(n)]
    for i, j, _ in edges:
        adj[i].add(j); adj[j].add(i)
    alive, order, width = set(range(n)), [], 0
    while alive:
        best, bf = None, None
        for v in alive:
            nb = adj[v] & alive
            fill = sum(1 for a, c in itertools.combinations(nb, 2) if c not in adj[a])
            key = (fill, len(nb))
            if bf is None or key < bf:
                best, bf = v, key
        nb = adj[best] & alive
        width = max(width, len(nb))
        for a, c in itertools.combinations(nb, 2):
            adj[a].add(c); adj[c].add(a)
        alive.remove(best)
        order.append(best)
    return order, width

LET = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"

def logZ(n, edges, b, xs, order, clamp=None):
    """xs: array of per-site activities (complex ok). clamp: dict site->0/1.
    Returns (log|Z| + i arg) as complex log."""
    factors = []
    for i in range(n):
        f = np.array([1.0 + 0j, xs[i]])
        if clamp and i in clamp:
            f = f * (np.arange(2) == clamp[i])
        factors.append(((i,), f))
    for i, j, e in edges:
        t = np.ones((2, 2), dtype=complex); t[1, 1] = math.exp(b * e)
        factors.append(((i, j), t))
    logc = 0j
    for v in order:
        inv = [f for f in factors if v in f[0]]
        factors = [f for f in factors if v not in f[0]]
        vs = sorted(set().union(*[set(f[0]) for f in inv]))
        lab = {u: LET[k] for k, u in enumerate(vs)}
        out = [u for u in vs if u != v]
        expr = ",".join("".join(lab[u] for u in f[0]) for f in inv) + "->" + "".join(lab[u] for u in out)
        t = np.einsum(expr, *[f[1] for f in inv], optimize=True)
        s = np.abs(t).max()
        if s == 0:
            return complex(-np.inf)
        t = t / s
        logc += math.log(s)
        factors.append((tuple(out), t))
    tot = 1 + 0j
    for f in factors:
        tot *= complex(f[1])
    return logc + np.log(tot)

def m_distribution(n, edges, b, r, order):
    N = n + 1
    w = np.exp(2j * np.pi * np.arange(N) / N)
    vals = np.array([logZ(n, edges, b, np.full(n, r * wk), order) for wk in w])
    ref = vals.real.max()
    zs = np.exp(vals - ref)
    c = np.fft.fft(zs) / N   # c[m] = (1/N) sum_k Z(r w^k) w^{-km}
    c = c.real
    return c, ref  # c[m] proportional to c_m r^m

def midpoint(n, edges, b, order, lo=-60.0, hi=10.0):
    # bisection on log x so that <m> = n/2, using real evaluations and finite differences
    def mean_m(lx):
        h = 1e-4
        f1 = logZ(n, edges, b, np.full(n, math.exp(lx + h)), order).real
        f0 = logZ(n, edges, b, np.full(n, math.exp(lx - h)), order).real
        return (f1 - f0) / (2 * h)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if mean_m(mid) < n / 2:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
