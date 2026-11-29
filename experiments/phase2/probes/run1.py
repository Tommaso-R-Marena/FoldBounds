import sys, math, time
import numpy as np
from isgo import *
PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
for name in sys.argv[1].split(","):
    X = parse_ca(PDB + name + ".pdb")
    n = len(X)
    E = contacts_ca(X)
    deg = np.zeros(n)
    for i, j, _ in E: deg[i] += 1; deg[j] += 1
    order, tw = elim_order(n, E)
    print(f"{name}: n={n} contacts={len(E)} meandeg={deg.mean():.2f} maxdeg={deg.max():.0f} tw(minfill)={tw}", flush=True)
    for b in [float(s) for s in sys.argv[2].split(",")]:
        t0 = time.time()
        lx = midpoint(n, E, b, order)
        c, ref = m_distribution(n, E, b, math.exp(lx), order)
        P = np.clip(c, 1e-300, None); P = P / P.sum()
        F = -np.log(P)
        # bimodality: locate minima in left/right halves and the max between
        half = n // 2
        iL = int(np.argmin(F[:half])); iR = half + int(np.argmin(F[half:]))
        iB = iL + int(np.argmax(F[iL:iR + 1])) if iR > iL else iL
        barrier = F[iB] - max(F[iL], F[iR])
        pnat = P[int(0.75 * n):].sum(); punf = P[:int(0.25 * n) + 1].sum()
        pint = 1 - pnat - punf
        print(f"  b={b:.2f} -logx_mid={-lx:.3f} per-contact-balance={-lx/ (deg.mean()/2) / b:.3f} "
              f"minima m={iL},{iR} barrier={barrier:.2f}kT P(m>=.75n)={pnat:.4f} P(m<=.25n)={punf:.4f} P(interm)={pint:.2e} "
              f"negP={int((c < -1e-12*abs(c).max()).sum())} t={time.time()-t0:.1f}s", flush=True)
