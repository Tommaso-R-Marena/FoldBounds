# Phase II decision record (2026-11-27 to 2026-11-29)

Phase I (PR #96) is frozen. Its strongest limitation was Theorem 2.8: a local certificate for a
relative free energy converges if and only if the model has weak spatial mixing, so local
certificates fail at phase coexistence. Phase I conjectured that global two-state folding is the
protein analogue of that coexistence. Phase II started from that limitation.

## 1. Triage of the three candidates

Full notes are in `PRIOR_ART_TRIAGE.md`; that search was targeted, not exhaustive.

| Candidate | Novelty risk | Main problem |
|---|---|---|
| C1. Certified phase-restricted cluster expansions (Pirogov–Sinai on finite protein contact graphs) | medium; HIGH at the method level (algorithmic Pirogov–Sinai, Helmuth–Perkins–Regts; Cannon–Helmuth–Perkins) | feasibility unknown: does a protein model even have two phases? |
| C2. Low-rank / multipole separators for electrostatics | medium; Ferrez–Fukuda–Liebling covers the optimisation half | narrow; outside the folding question |
| C3. Certification complexity (AM / sumcheck, telescoping corollary) | medium; the corollary is folklore-level and its first draft was mis-stated | low practical value: exact Z is cheap on small contact graphs |

The triage ranked C1 first, conditional on a numerical feasibility check on real contact maps.

## 2. The feasibility check falsified C1's premise

The check used probes in `experiments/phase2/probes/`, with exact variable elimination and no
sampling. The model is the simplest native-centric (Ising-Gō) model: `σ_i ∈ {0,1}`, weight
`x^{#native} · Π_{contacts} exp(b·ε_ij σ_i σ_j)`. Contacts are Cα pairs within 8 Å with
`|i−j| ≥ 3`, or heavy-atom counts within 4.5 Å.

* **Contact graphs have small treewidth.** Min-fill treewidth is 10–11 for 56–76 residues, so
  exact inference takes about a second. Certification is therefore not the bottleneck for
  binary residue-level models of small proteins.
* **The model is not two-state at its midpoint.** At ⟨#native⟩ = n/2 the order-parameter
  distribution is dominated by partially folded states:
  * protein G (1PGA): 80–99% intermediate weight for b = 0.5…3;
  * ubiquitin (1UBQ): bimodal between unfolded and a ~70%-native state, not the fully native one.

  There are therefore no two coexisting phases, and C1 as formulated does not apply. This matches
  the known insufficient cooperativity of pairwise Gō models (Kaya & Chan).

## 3. What the check revealed instead (the new direction)

The partially folded states are not arbitrary.

**Zero-temperature structure.** The ground state of the model at control parameter `t` maximises
`f(N) − t·μ(N)`, where `f(N)` is the contact energy inside the native set N. `f` is
supermodular, so the maximisers form a nested chain as `t` decreases. This chain is the
*principal partition*, or density decomposition, of the weighted contact graph. That
combinatorial fact is classical (Fujishige 1980; Picard–Queyranne 1982; Goldberg 1984).
Consequences:

* the folding stages of the model are the layers of the density decomposition;
* the model is two-state in the strong-coupling limit if and only if the native structure is
  the unique densest set of its own energy function ("strictly balanced").

**Finite temperature.**

* **Per-residue unfolding free energies.** For ubiquitin, the zero-temperature min-cut values
  agree with the exact values to within a mean of 0.01–0.35 contact energies. Their Spearman
  correlation is 0.98–0.99 for b = 1…5.
  * Caveat: under native conditions plain contact number does almost as well (0.97–0.98),
    because single-residue fluctuations dominate there.
* **Calorimetric cooperativity κ2.** The exact κ2 tends towards the strong-coupling prediction
  (largest-layer enthalpy fraction), but slowly:
  * ubiquitin: 0.38 (s = 3) and 0.68 (s = 5), against a limit of 0.82;
  * protein G: 0.38 and 0.57, against a limit of 0.72.

**Pairwise Gō versus WSME.** The same contacts were scored two ways: the pairwise energy, and the
WSME energy, in which a contact counts only if the whole intervening chain segment is native.

| protein | pairwise: densest core | WSME: densest core |
|---|---|---|
| protein G | 37/56, so not two-state (limit κ2 → 0.72) | **56/56, one transition: two-state** |
| ubiquitin | 56/76 (limit κ2 → 0.82) | 72/76, then the C-terminal tail 73–76 (limit κ2 → 0.98) |

The combinatorial criterion thus separates the known non-cooperative model from the known
cooperative one, from the contact structure alone. The late-folding WSME layer of ubiquitin is
its known flexible C-terminal tail.

**Prior art.** Three targeted searches found no work linking native-centric folding cooperativity
to densest-subgraph or principal-partition structure. The nearest work is densest-subgraph
hot-spot prediction on residue networks (Li et al. 2022) and min-cut titration-state
minimisation (Purvine et al. 2016). A deeper check is pending. The mathematics itself is
classical; whatever is new is the identification and its consequences.

## 4. Decision

Phase II concentrates on: **a combinatorial (submodular) theory of cooperativity in native-centric
folding models, with certificates.** The work items are:

1. **Theorems.** Precise statements are in `SPEC.md`:
   * the principal-sequence structure of supermodular native-centric models;
   * the two-state criterion;
   * explicit finite-temperature concentration and sandwich bounds;
   * the per-residue unfolding limit.

   These will be formalised in Lean, standard axioms only.
2. **Certificates.** Principal sequences via parametric max-flow, with exact-rational
   flow/cut certificates and an independent fail-closed checker.
3. **Computation and validation.**
   * pairwise versus WSME versus other supermodular energies, across a protein set with
     experimentally known folding behaviour (two-state versus multi-state);
   * exact finite-temperature comparisons (junction tree; transfer matrix for WSME);
   * the κ2 limit conjecture;
   * sensitivity to the contact definition.
4. **Connection to Phase I.** In the strong-coupling limit, the breakpoints of the principal
   sequence are exactly the points where the local certificates of Theorem 2.8 stop
   converging. Between breakpoints the model is in a single "phase".
5. **Adversarial review and deeper prior-art check** before any claim of novelty.

C1, C2 and C3 are not abandoned as mathematics, but they get no resources now. C1 is retained in
modified form: a cluster expansion around the principal set S(t), rather than around "all
native", remains a possible certified method away from breakpoints.
