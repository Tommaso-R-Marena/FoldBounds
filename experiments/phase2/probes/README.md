# Phase II exploratory probes (2026-11-27/29)

These are the scratch scripts behind the numbers in `docs/phase2/DECISION_RECORD.md`, kept
exactly as run. They are exploratory, not the certified engine.

* They read PDB files from `/home/user/wt-pka/data/coupled_pka/raw/pdb/` (the Phase I pKa data
  directory); edit `PDB` to reproduce elsewhere.
* Each structure's first chain, first model and Cα atoms are used, with Cα contacts < 8 Å and
  |i−j| ≥ 3.

| script | what it computes |
|---|---|
| `isgo.py` | exact Ising-Gō partition function by variable elimination (complex activity allowed), and the order-parameter distribution by DFT |
| `run1.py`, `run2.py` | midpoint scans of the order-parameter distribution (two-state test) |
| `dense.py` | density decomposition (principal sequence) by bisection over a grid of `t` with Dinic max-flow |
| `hx_test.py` | exact per-residue unfolding free energies against the zero-temperature min-cut values |
| `kappa2.py` | exact calorimetric κ2 against the strong-coupling prediction |
| `wsme_dense.py` | principal sequences of pairwise-Gō and WSME energies (max-closure) |

The breakpoints found here are only located to the grid spacing in `t`; exact rational
breakpoints and certificates are the job of the Phase II engine.
