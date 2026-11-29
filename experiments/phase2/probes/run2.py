import sys, math, time
import numpy as np
from isgo import *
PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
name = sys.argv[1]; mode = sys.argv[2]
if mode == "ca":
    E = contacts_ca(parse_ca(PDB + name + ".pdb")); n = len(parse_ca(PDB + name + ".pdb"))
else:
    R = parse_heavy(PDB + name + ".pdb"); n = len(R)
    E = contacts_heavy(R)
    mean_e = np.mean([e for *_, e in E])
    E = [(i, j, e / mean_e) for i, j, e in E]   # normalise mean contact energy to 1
deg = np.zeros(n)
for i, j, e in E: deg[i] += e; deg[j] += e
order, tw = elim_order(n, E)
print(f"{name}/{mode}: n={n} contacts={len(E)} mean weighted deg={deg.mean():.2f} tw={tw}", flush=True)
for b in [float(s) for s in sys.argv[3].split(",")]:
    t0 = time.time()
    lx = midpoint(n, E, b, order)
    c, ref = m_distribution(n, E, b, math.exp(lx), order)
    P = np.clip(c, 1e-300, None); P /= P.sum(); F = -np.log(P)
    pnat = P[int(0.85 * n):].sum(); punf = P[:int(0.15 * n) + 1].sum()
    # full free-energy profile summary at deciles
    prof = " ".join(f"{F[int(q*n)] - F.min():.1f}" for q in np.linspace(0, 1, 11))
    print(f"  b={b:.1f} P(m>=.85n)={pnat:.3f} P(m<=.15n)={punf:.3f} P(between)={1-pnat-punf:.3f} "
          f"argmax m={int(np.argmax(P))}  F(m)-Fmin at m/n=0,.1..1: {prof}  ({time.time()-t0:.0f}s)", flush=True)
