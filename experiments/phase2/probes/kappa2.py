"""Calorimetric cooperativity kappa2 of Ising-Go: exact (finite T) vs principal-partition prediction."""
import sys, math
import numpy as np
from isgo import parse_ca, contacts_ca, elim_order, logZ
from dense import principal_sequence
PDB = "/home/user/wt-pka/data/coupled_pka/raw/pdb/"
name = sys.argv[1]; s = float(sys.argv[2])  # entropy cost per native residue (k_B units)
X = parse_ca(PDB + name + ".pdb"); n = len(X); E = contacts_ca(X); mu = np.ones(n)
order, tw = elim_order(n, E)
eV = sum(w for *_, w in E)
def lnZ(beta):  # w(N) = exp(beta*e(N) - s|N|);  b = beta (eps=1), x = e^{-s}
    return logZ(n, E, beta, np.full(n, math.exp(-s)), order).real
# heat capacity C(beta) = beta^2 Var(e) = beta^2 d^2 lnZ/dbeta^2 ; scan in T = 1/beta
Ts = np.linspace(0.15, 1.2, 211); h = 2e-3
C = []; U = []
for T in Ts:
    b = 1 / T
    f0, fp, fm = lnZ(b), lnZ(b + h), lnZ(b - h)
    var = (fp - 2 * f0 + fm) / h**2; mean = (fp - fm) / (2 * h)
    C.append(b * b * var); U.append(mean)
C = np.array(C); U = np.array(U)
k = int(np.argmax(C)); Tmax = Ts[k]
dH_vH = 2 * Tmax * math.sqrt(C[k])
dH_cal = U[0] - U[-1]   # <e(N)> low T minus high T  (enthalpy released = contacts formed)
# Kaya-Chan also use the baseline-subtracted calorimetric enthalpy; we report the raw ratio
kappa2 = dH_vH / dH_cal
# principal partition prediction: largest layer enthalpy fraction
seq = principal_sequence(n, E, mu)
prev_e, layers = 0.0, []
for g, S in seq:
    if not S: continue
    eS = sum(w for i, j, w in E if i in S and j in S)
    layers.append((g, len(S), eS - prev_e)); prev_e = eS
pred = max(l[2] for l in layers) / eV
peaks = [(Ts[i], round(C[i], 1)) for i in range(1, len(C) - 1) if C[i] > C[i - 1] and C[i] > C[i + 1]]
print(f"{name} s={s}: n={n} e(V)={eV:.0f}; exact: T_max={Tmax:.3f} C_max={C[k]:.1f} dH_vH={dH_vH:.1f} dH_cal(range)={dH_cal:.1f} "
      f"kappa2={kappa2:.3f}; C peaks={peaks}")
print(f"   principal layers (t, |S|, dH): {[(round(a,3), b_, round(c,1)) for a, b_, c in layers]}")
print(f"   zero-T prediction kappa2 -> max layer dH / e(V) = {pred:.3f};  predicted T_j = s/rho_j: {[round(s/a,3) for a,_,_ in layers if a>0]}")
