# Phase II specification: supermodular native-centric models

Status legend: **[classical]** known result restated for this setting; **[new?]** not found in a
search-limited prior-art check; **[conj]** conjecture; **[verified]** checked numerically only.
Nothing here is kernel-checked yet.

## 0. Setting

* `V` is a finite set of residues, `n = |V|`.
* `μ : V → ℝ_{>0}` is the per-residue conformational-entropy cost, with `μ(S) = Σ_{v∈S} μ_v`.
* `f : 2^V → ℝ` is the native energy gain, with `f(∅) = 0`.
* **Supermodular** means `f(A∪B) + f(A∩B) ≥ f(A) + f(B)`.
* For a control parameter `t ≥ 0` (temperature-like) define
  `F_t(S) = f(S) − t·μ(S)`, `φ(t) = max_S F_t(S)`, and `M(t) = argmax_S F_t(S)`.
* The Gibbs measure at coupling `b > 0` is `p_{b,t}(S) = exp(b·F_t(S)) / Z_{b,t}`.

  *Thermal parametrisation.* Write `w(S) = exp(β f(S) − s μ(S))`. Then `b = β` and `t = s/β`,
  so `t` grows with temperature, and strong coupling means `s → ∞`.

Examples, all supermodular for nonnegative weights (**T7**):
* pairwise Gō: `f(S) = Σ_{ij∈C} ε_ij [i∈S][j∈S]`;
* WSME / Muñoz–Eaton single-sequence native stretch: `f(S) = Σ_{ij∈C} ε_ij [{i,…,j} ⊆ S]`;
* any AND-hyperedge energy `Σ_h ε_h [h ⊆ S]`;
* any `Σ_h c_h(|S∩h|)` with each `c_h` convex.

## 1. Exact zero-temperature structure

**T1 (lattice) [classical].** If `f` is supermodular, `M(t)` is closed under `∪` and `∩`. It
therefore has a largest element `S⁺(t)` and a smallest element `S⁻(t)`.

**T1b (strong monotonicity) [classical, Topkis-type].** If `f` is supermodular and `t < t'`,
then every `A ∈ M(t')` and every `B ∈ M(t)` satisfy `A ⊆ B`.
*Proof sketch.*
`0 ≥ F_t(A∪B) − F_t(B) ≥ F_t(A) − F_t(A∩B) = [F_{t'}(A) − F_{t'}(A∩B)] + (t'−t)·μ(A∖B) ≥ (t'−t)·μ(A∖B)`.
Since `μ > 0`, this forces `A ∖ B = ∅`.

**T2 (principal sequence) [classical: Fujishige 1980; Picard–Queyranne 1982].** Let `f` be
supermodular, and assume `max_S f(S) > 0`. Then there are:
* a chain `∅ = P_0 ⊊ P_1 ⊊ … ⊊ P_k`;
* breakpoints `ρ_j = (f(P_j) − f(P_{j−1})) / (μ(P_j) − μ(P_{j−1}))`, strictly decreasing
  `ρ_1 > ρ_2 > … > ρ_k`.

They satisfy:
1. `M(t) = {P_j}` for every `t ∈ (ρ_{j+1}, ρ_j)`, writing `ρ_0 = +∞`, `ρ_{k+1} = 0`, and
   intersecting the interval with `t > 0`;
2. `{P_{j−1}, P_j} ⊆ M(ρ_j)`;
3. `ρ_1 = max_{S≠∅} f(S)/μ(S)`, and `P_1` is the largest set attaining it;
4. `φ` is convex and piecewise linear, with slope `−μ(P_j)` on the `j`-th piece.

The *layers* are `L_j = P_j ∖ P_{j−1}`. These are the model's folding stages in the
strong-coupling limit.

**T3 (two-state criterion) [new? as a statement about folding].** Let `f(∅) = 0` and `f(V) > 0`,
and let `ρ_V = f(V)/μ(V)`. Supermodularity is **not** needed here.
* (a) `M(t) = {∅}` for all `t > ρ_V` and `M(t) = {V}` for all `t < ρ_V` ⇔ `V` has maximum
  density: `f(S) ≤ ρ_V μ(S)` for every `S`.
* (b) If, in addition, `M(ρ_V) = {∅, V}`, then the folding is **strictly two-state**. This
  holds ⇔ `f(S) < ρ_V μ(S)` for every `S ∉ {∅, V}`, i.e. `V` is the *unique* densest set (the
  hypergraph is "strictly balanced" with respect to `μ`).

*Proof.*
* `t > ρ_V`: for every `S ≠ ∅`, `F_t(S) ≤ (ρ_V − t)μ(S) < 0`.
* `t < ρ_V`: for every `S ≠ V`, `F_t(V) − F_t(S) ≥ (ρ_V − t)·μ(V∖S) > 0`.
* `t = ρ_V`: `M(ρ_V) = {∅} ∪ {S ≠ ∅ : f(S) = ρ_V μ(S)}`.

**T4 (concentration) [classical-elementary].** Let
`γ(t) = φ(t) − max{F_t(S) : S ∉ M(t)} > 0`. Then
`p_{b,t}(S ∉ M(t)) ≤ (2^n − |M(t)|)·e^{−bγ(t)} / |M(t)|`.

**T5 (per-residue unfolding free energy) [new? in this form].** Define
`ΔG_v(t) = φ(t) − max_{S∌v} F_t(S) ≥ 0`. Then

    b·ΔG_v(t) − (n−1)·log 2  ≤  −log p_{b,t}(v ∉ N)  ≤  b·ΔG_v(t) + n·log 2,

so `−(1/b) log p_{b,t}(v ∉ N) → ΔG_v(t)` as `b → ∞`. Moreover `ΔG_v(t) = 0` ⇔ `v ∉ S⁻(t)`.
`ΔG_v` is a rooted submodular minimum, because `φ − F_t` is submodular. For graph and
AND-hyperedge energies it is computable by one min-cut.

**T6 (unfolding units) [new?; proved part only].** Let `f` be supermodular. Fix `t`, and let
`A_v` be the largest maximiser of `F_t` over `{S : v ∉ S}`. Define `D_v = V ∖ A_v`, the residues
unfolded in the cheapest way of unfolding `v`. Then:
* (i) `u ∈ D_v ⇒ D_u ⊆ D_v` and `ΔG_u ≤ ΔG_v`. Unfolding `v` requires unfolding the whole
  units of less-or-equally stable residues.
* (ii) `u ∈ D_v` and `v ∈ D_u` ⇒ `D_u = D_v` and `ΔG_u = ΔG_v`. The equivalence classes of this
  relation are called **foldons**.

*Proof of (i).* Write `g = φ − F_t`, which is submodular. Then
`g(A_u∪A_v) ≤ g(A_u) + g(A_v) − g(A_u∩A_v) ≤ g(A_u)`, because `A_u∩A_v ∌ v`. If `u ∉ A_v`, then
`A_u∪A_v ∌ u`, so it is feasible for `u`'s problem and hence optimal. Maximality of `A_u`
then gives `A_v ⊆ A_u`. The `ΔG` inequality holds because `A_v` is feasible for `u`.

* **[conj] T6c:** `{D_v}` is a laminar family. This is open; search for counterexamples.
* This is the formal analogue of Englander's hierarchical foldons in native-state HX: residues of
  one foldon share `ΔG_HX`, and a foldon's unfolding unit contains the less stable foldons. As
  `t` varies, `ΔG_v(t)` is a minimum of affine functions, hence concave and piecewise linear in
  `t`. Different residues' isotherms merge as `t` approaches the global transition.

**T8 [conj; numerically supported].** Assume the thermal parametrisation, distinct `μ(L_j)`, and
`M(t)` a singleton between breakpoints. Use the Kaya–Chan definition
`κ2 = ΔH_vH / ΔH_cal`, with `ΔH_vH = 2 T_max √(k C_max)` and no baseline subtraction. Then

    lim_{s→∞} κ2(s) = ΔH_{j*} / f(V),   where ΔH_j = f(P_j) − f(P_{j−1}) and j* = argmax_j μ(L_j).

The heuristic: the heat-capacity peak of layer `j` has height `ΔH_j² / (4kT_j²)`, and
`ΔH_j / T_j = s·μ(L_j)`.

## 2. Certificates (for the computational work)

* **Graph and AND-hyperedge energies.** `max_S F_t(S)` is a maximum-closure problem. The
  network is: source → hyperedge node with capacity `ε_h`; hyperedge node → each vertex in `h`
  with capacity ∞; vertex → sink with capacity `t·μ_v`.
  * Max-flow/min-cut duality gives a certificate: a feasible flow of value `Σε − F_t(S)`
    certifies that `S` is optimal.
  * The breakpoints `ρ_j` and sets `P_j` follow from parametric max-flow
    (Gallo–Grigoriadis–Tarjan) or from bisection with exact rationals.
* **Independent checker.** It must re-verify every claim in exact rational arithmetic and fail
  closed:
  * flow conservation, capacities, and that the flow value equals the cut value;
  * the nesting of the `P_j`;
  * the strictly decreasing `ρ_j`;
  * the two-state criterion (T3b), via a certificate that no `S ∉ {∅,V}` attains density
    `ρ_V`. This is the maximality claim at `t = ρ_V` plus the uniqueness claim. The minimal
    and maximal maximisers at `t = ρ_V` must both lie in `{∅, V}`, and both are computable from
    residual-graph reachability.

## 3. Questions for the computational and validation work

* **Q1.** Is the pairwise contact graph of any real protein strictly balanced? Seen so far: no
  for 1PGA and 1UBQ. Check sensitivity to the contact definition: Cα 8 Å versus heavy-atom 4.5 Å
  counts, and the sequence-separation cutoff.
* **Q2.** For which proteins is the WSME energy strictly balanced? Seen so far: 1PGA yes; 1UBQ
  core 72/76, tail last. Does this agree with experimental two-state versus multi-state
  classification? Use independently sourced labels with citations and no invented data.
* **Q3.** Finite-`b` accuracy:
  * per-residue `ΔG_v` (T5) near the transition, not only under native conditions;
  * per-residue melting points against layer densities;
  * the rate in T8.

  Use exact oracles: junction tree for pairwise models (treewidth about 10 for small proteins),
  and the exact transfer matrix for WSME.
* **Q4.** The foldon structure (T6) on proteins with published foldon assignments, e.g.
  cytochrome c.
* **Q5.** Baselines: contact number, contact order, k-core decomposition, and exact WSME at
  finite temperature. A structural descriptor only counts if it beats these.
* **Q6.** Connection to Phase I, as a remark: in the strong-coupling limit the Gibbs measure is a
  point mass between breakpoints and a two-point mixture at a breakpoint. So the global
  information needed for local ratio certification is the principal set plus, at a breakpoint,
  one mixture weight.
