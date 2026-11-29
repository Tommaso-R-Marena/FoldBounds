# Phase II prior-art triage: C1, C2, C3

Date 2026-11-27. Method: web search plus arXiv/Crossref lookups. About 25 tool calls; targeted, not exhaustive.
**[verified]** = title/authors/venue/id confirmed in a Crossref record, an arXiv API record, or a publisher/arXiv page returned by search.
**[unverified]** = from memory or secondary summary. Absence claims ("nobody has done X") are search-limited and should be read as "not found in about 5 queries".
Risk scale: high = essentially known; medium = known ingredients, possibly new combination; low = nothing found.

---------------------------------------------------------------------------------------------------
## C1. Certified phase-restricted cluster expansions ("certified Pirogov-Sinai" on finite heterogeneous graphs)

### (1) Established
**Core theory**
- Kotecky & Preiss (1986), *Cluster expansion for abstract polymer models*, Commun. Math. Phys. 103, 491-498, doi:10.1007/BF01211762 [verified, Crossref]. The checkable criterion sum_{Y incompatible with X} |w(Y)| e^{a(Y)+d(Y)} <= a(X) is exactly the instance-checkable condition C1 needs. Dobrushin (1996) variant and Fernandez-Procacci (2007) improvement [unverified citations; named in search results only].
- Procacci, *Cluster expansion methods in rigorous statistical mechanics*, arXiv:2308.06380 [verified, arXiv]. Survey of explicit constants.
- Friedli & Velenik, *Statistical Mechanics of Lattice Systems* (CUP 2017), cluster-expansion chapter [unverified edition details]. Textbook treatment of polymer-gas criteria with explicit truncation error.

**Algorithmic Pirogov-Sinai (question i)**
- Helmuth, Perkins & Regts, *Algorithmic Pirogov-Sinai theory*, Probab. Theory Related Fields 176 (2020) 851-895, doi:10.1007/s00440-019-00928-y [verified; arXiv:1806.11548; STOC 2019]. Contour representation + Barvinok truncated Taylor series. FPTAS/sampling for low-temperature models on finite subsets of Z^d and the torus. Constants are "sufficiently low temperature", not instance-certified.
- Jenssen, Keevash & Perkins, *Algorithms for #BIS-hard problems on expander graphs*, SODA 2019, arXiv:1807.04804 [verified]. Hard-core at high fugacity and ferromagnetic Potts on bounded-degree (bipartite) expanders via abstract polymer models + cluster expansion. Graph-class result; expansion assumption is a global graph property; constants are asymptotic in Delta/q.
- Chen, Galanis, Goldberg, Perkins, Stewart & Vigoda, *Fast algorithms at low temperatures via Markov chains*, APPROX/RANDOM 2019, doi:10.4230/LIPIcs.APPROX-RANDOM.2019.41, arXiv:1901.06653 [verified]. Rapid mixing of a Markov chain on polymer models; same expander applications.
- Carlson, Davies, Fraiman, Kolla, Potukuchi & Yap, *Algorithms for the ferromagnetic Potts model on expanders*, Combin. Probab. Comput. 33 (2024) 487-517, doi:10.1017/S0963548324000087, arXiv:2204.01923 [verified]. Weakens expansion requirement (hypercube suffices). Same flavour.
- Borgs, Chayes, Helmuth, Perkins & Tetali, *Efficient sampling and counting algorithms for the Potts model on Z^d at all temperatures*, STOC 2020, doi:10.1145/3357713.3384271 (journal: Random Struct. Algorithms 63(1), 130-170, doi:10.1002/rsa.21131), arXiv:1909.09298 [verified]. Large q, all temperatures on Z^d.
- Cannon, Helmuth & Perkins, *Pirogov-Sinai theory beyond lattices*, arXiv:2411.07809 (2024) [verified]. Contours via cycle-basis connectivity; hard-core model; PS conclusions on much more general graphs. Closest to "PS on non-lattice graphs", but qualitative/asymptotic (large fugacity), hard-core only, not a per-instance certificate.
- Mann & Minko, *Algorithmic cluster expansions for quantum problems*, arXiv:2306.08974 [verified]. Quantum extension.
- Wu (2026), *Approximate counting for mixed p-spin glasses in weak external fields via cluster expansion*, arXiv:2610.37630 [verified existence; author attribution not confirmed]. Shows cluster expansion applied on random heterogeneous (disordered) instances; still probabilistic over the disorder.

**Bottom line for (i).** All proofs hold for graph families (Z^d, expanders, bounded degree) with "q or beta large enough" thresholds. None provides a per-instance, numerically checkable certificate for an arbitrary finite heterogeneous graph with a Peierls/isoperimetric condition checked by computation. I found no paper stating that.

**(ii) Protein folding models.** No cluster-expansion, Pirogov-Sinai or Peierls treatment of Go/WSME/Munoz-Eaton/COREX models found. What exists is exact or semi-exact and different in kind:
- Bruscolini & Pelizzola, *Exact solution of the Munoz-Eaton model for protein folding*, Phys. Rev. Lett. 88 (2002) 258101, arXiv:cond-mat/0205646 [verified existence via search; venue from memory, [unverified]]. Transfer-matrix partition function under the model's (single-sequence) assumptions.
- Lee (2013), *Exact partition function zeros of the WSME protein model*, Phys. Rev. Lett. 110, 248101, arXiv:1305.3063 [verified via ADS/arXiv]; Lee, arXiv:1209.5846 and arXiv:1407.5681 [verified]. Partition-function zeros / phase diagram for hairpin WSME, uniform couplings. This is the nearest "phase-transition rigour" for WSME, but analytic and homogeneous, not heterogeneous contact graphs.
- Fan, Wang & Wang, arXiv:cond-mat/0103385; Kaya & Chan, arXiv:cond-mat/0302306 [verified existence]: debates on whether pairwise Go models are cooperative enough (two-state). Relevant caveat: finite-size two-state transitions are not true phase transitions, so "coexistence" is a finite-volume bimodality statement.
- Ooka, Liu & Arai (2022) WSME review (PMC9319528) [verified existence].
Caveat: search-based; COREX and Henry-Eaton were not found in any rigorous-methods context, but were not searched individually.

**(iii) Formalization.** No Lean/Coq/Isabelle/HOL formalization of the general Kotecky-Preiss or Dobrushin convergence theorem found. Related hits:
- Novickis, *A machine-checked proof of the strong-coupling mass gap in U(1) lattice gauge theory*, Zenodo 20547250 (2026) [verified listing only; single-author, non-peer-reviewed; keywords mention Kotecky-Preiss and polymer expansion; I did not open the code, so whether it formalizes the KP theorem in reusable generality is UNKNOWN. Must check before claiming priority].
- `lgt` (reservoir.lean-lang.org/@mrdouglasny/LGT): U(n) strong-coupling mass gap via Dobrushin uniqueness [verified listing only].
- No Mathlib cluster/Mayer expansion found.

**(iv) Computer-assisted/interval-certified cluster expansions.** None found for abstract cluster expansions. Adjacent: Ebel, Kennedy & Rychkov, *Tensor renormalization group meets computer assistance*, arXiv:2506.03247 [verified existence]: rigorous computer-assisted RG bounds (different method). Classical interval-arithmetic computer-assisted proofs (Hales, sphere packing) exist but not for polymer expansions [unverified relevance]. Gap appears genuine but search was short; also check Fernandez-Procacci and rigorous "convergence radius" tabulations for explicit lattice computations.

**(v) Lee-Yang / Barvinok / Patel-Regts.**
- Liu, Sinclair & Srivastava, *The Ising partition function: zeros and deterministic approximation*, J. Stat. Phys. 174 (2019), arXiv:1704.06493 [verified; FOCS 2017]. FPTAS for ferromagnetic Ising on bounded-degree graphs, all interactions and fields except zero-field-type |lambda|=1.
- Buy, Galanis, Patel & Regts, arXiv:2006.14828 [verified]: #P-hard (inapproximable) on the arc of |lambda|=1 where zeros are dense; FPTAS on the complementary arc.
- Barvinok & Barvinok, *More on zeros and approximation of the Ising partition function*, Forum Math. Sigma 2021, arXiv:2005.11232 [verified via search]: zero-free for site-varying fields if Re b_i > 0 (one sign).
Reading: all these cover a **single sign** of field (positive/ferromagnetic, uniform sign) and are degree-bounded with degree-dependent constants. Mixed-sign fields (the folding midpoint, where "unfolded" and "native" biases balance) are NOT covered by Lee-Yang zero-freeness [inferred from the statements; the sources do not discuss mixed sign explicitly, so mark as inference]. Also, Delta-dependent runtime n^{O(log n)} with huge constants, not an instance certificate. Note that in the Go model the sign structure of h_v is a modelling choice; a gauge/flip could sometimes restore single-sign fields: check this.

### (2) Genuinely new in C1
- A per-instance, checkable KP/Dobrushin certificate (finite arithmetic, explicit truncation) for each phase-restricted polymer gas on a given heterogeneous contact graph, including a Peierls/isoperimetric inequality verified for that graph.
- Phase-wise ddG certification at the midpoint (the two cluster expansions are separate; the claim is about log-ratio of restricted partition functions, with interface states bounded separately).
- Lean formalization of KP (or Dobrushin) in general polymer-gas form, if the Novickis/lgt work does not already provide it.
- Application to Go/WSME contact graphs (no precedent found).
Concern: protein contact graphs are small (10^2 to 10^3 nodes), moderately dense, and the Peierls condition (defect cost exceeds entropy) may simply fail numerically for realistic J_e; that is a feasibility, not novelty, issue.

### (3) Novelty risk
- Method/theory level: **HIGH** (algorithmic PS is exactly this machinery; Cannon-Helmuth-Perkins extend to non-lattice graphs).
- Instance-certified + protein application: **MEDIUM** (nobody found doing it, but it is a "specialization" of known theory; a reviewer will say HPR+KP).
- Lean formalization of KP: **LOW-MEDIUM** (nothing general found; Novickis preprint is a risk).
Overall: **MEDIUM**.

### (4) Single most important paper
Helmuth, Perkins & Regts, *Algorithmic Pirogov-Sinai theory* (arXiv:1806.11548), with Cannon-Helmuth-Perkins (arXiv:2411.07809) as the second read for graph generality.

---------------------------------------------------------------------------------------------------
## C2. Low-rank / zonotope separators for long-range interactions

### (1) Established
- Ferrez, Fukuda & Liebling, *Solving the fixed rank convex quadratic maximization in binary variables by a parallel zonotope construction algorithm*, Eur. J. Oper. Res. 166(1) (2005) 35-50, doi:10.1016/j.ejor.2003.04.011 [verified, Crossref]. PSD quadratic of fixed rank d: maximizer is a vertex of a d-dim zonotope; enumerate via hyperplane arrangement / reverse search in O(n^{d-1}). Directly the optimization half of C2 (max-type, convex case). Note: needs PSD sign for maximization; Ising partition functions need log-sum-exp not max, and mixed-sign couplings are not covered. (Rank/sign restriction is my reading of the abstract.)
- Mean-field with dense weak interactions, explicit-constant status:
  - Chatterjee & Dembo, *Nonlinear large deviations*, Adv. Math. 299 (2016) 396-450 [venue from Eldan's reference list; verified via secondary source]. Constants depend on covering/complexity quantities, usable in principle but not tuned.
  - Basak & Mukherjee, *Universality of the mean-field for the Potts model*, Probab. Theory Related Fields 168 (2017) 557-600 [verified via search]. Asymptotic (average degree -> infinity).
  - Eldan, *Gaussian-width gradient complexity, reverse log-Sobolev inequalities and nonlinear large deviations*, Geom. Funct. Anal. 28 (2018), arXiv:1612.04346 [verified]. Non-asymptotic, Gaussian-width; bounds are of form o(n) error in log Z with named constants.
  - Jain, Koehler & Mossel, *The mean-field approximation: information inequalities, algorithms, and complexity*, COLT 2018, arXiv:1802.06126 [verified]. Explicit non-asymptotic bound in terms of ||J||_F, plus NP-hardness of approximating within (n||J||_F)^{1-delta}. Closest to "explicit constants usable for certification", but additive error scale n^{?}||J||_F-type, far larger than 1/poly relative accuracy on a 10^2-node local ratio [consequence inferred].
  - Koehler, Lee & Risteski (low-rank + mean-field accuracy) [mentioned in search summary, title not captured: unverified].
- Low-rank Ising / FPT in rank: no dedicated paper found in two arXiv queries and one web query. Related classical fact: Hubbard-Stratonovich turns a rank-k PSD (ferromagnetic-sign) coupling into a k-dim Gaussian integral over a product-measure partition function; this is textbook [unverified citation]. Likely appears in mean-field literature for rank-1 (Curie-Weiss), but a systematic "partition function of rank-k Ising to explicit epsilon, FPT in k" was not found [search-limited].
- Rank structure and sampling/learning: Koehler et al. line (above); also Boolean-quadratic "low-rank MAX-CUT" PTAS results (Barvinok 1995 style, Goemans-Williamson context) [unverified, from memory].

### (2) Genuinely new in C2
- Interpreting the exterior influence as a point in a zonotope Z and certifying Z_B/Z_A by optimizing a linear-fractional functional over Z (k-dim), with explicit separation to the local part. This connection to Phase I separator bounds appears unrecorded.
- Explicit-constant, finite-size HS/Laplace error bounds for rank-k couplings (with k small, e.g. multipole truncation at l <= 2 or 3). Also the truncation error of the multipole expansion as a rigorous remainder, which the rank-k literature ignores.
- Handling mixed-sign (non-PSD) low-rank coupling, where FFL's convexity argument fails.
Weak point: true electrostatics is not exactly low rank; the multipole remainder is full rank but decaying, so one needs a certified rank-k plus small-norm perturbation split. Standard in fast-multipole analysis (error bounds in FMM literature, [unverified citations]).

### (3) Novelty risk
**MEDIUM-HIGH for the optimization idea (FFL is essentially it); MEDIUM for the certification framing; LOW for rigorous low-rank + multipole-remainder partition-function bounds (nothing found).** Overall: **MEDIUM**.

### (4) Single most important paper
Ferrez, Fukuda & Liebling (EJOR 2005); read together with Jain-Koehler-Mossel (arXiv:1802.06126) to see what a general mean-field certificate currently costs.

---------------------------------------------------------------------------------------------------
## C3. Certification complexity of free energies (AM / sumcheck / verifiable computing)

### (1) Established
- Lund, Fortnow, Karloff & Nisan, *Algebraic methods for interactive proof systems*, J. ACM 39 (1992), doi:10.1145/146585.146605 [verified, Crossref]. Sumcheck; gives IP protocol for #P (so exact Z, including permanent-style sums, certified in polynomially many rounds).
- Boppana, Hastad & Zachos, *Does co-NP have short interactive proofs?*, Inform. Process. Lett. 25(2) (1987) 127-132, doi:10.1016/0020-0190(87)90232-8 [verified, Crossref]. co-NP in AM implies PH collapses to second level.
- Goldwasser & Sipser, *Private coins versus public coins in interactive proof systems*, STOC 1986 [unverified]; Stockmeyer, approximate counting in BPP^NP (1983/85) [unverified]. Together: constant-factor lower bounds on a #P count are in AM; this is the standard "approximate counting is in AM-ish" folklore. Upper bound side: Sipser/Stockmeyer give approximate counting in the second level (BPP^NP), so constant-factor approximation of #P functions is in AM (hence *two-sided* constant-factor *approximation* of counts is in AM via promise formulations). Important: this means the corollary under test needs a careful statement. Two-sided *certificates* (a prover convincing a verifier of Z within constant factor) are in AM for NP-witness counts by Goldwasser-Sipser lower-bound + the set-lower-bound protocol applied to the complement, and the known BHZ obstacle applies only to *upper-bounding* an NP-count with the prover's help when the instance is a "no" instance of a co-NP type question (conflict: see "Risk of error" below). **Action: re-derive carefully before asserting.**
- Hashing-based counting: Ermon, Gomes, Sabharwal & Selman, *Taming the curse of dimensionality: discrete integration by hashing and optimization (WISH)*, ICML 2013 (PMLR 28(2):334-342), arXiv:1302.6677 [verified]. Randomized constant-factor approximation of discrete integrals with O(n log n) MAP-oracle calls. Soundness depends on honest oracle optimality; with an *untrusted* optimizer only one direction (lower bounds from found solutions) is certifiable. This is the same asymmetry as Goldwasser-Sipser [reading, not stated in WISH].
- Sumcheck / GKR / SNARKs for scientific computing: no work found applying them to partition functions, free energy or MD. Adjacent: *A survey of interactive verifiable computing*, arXiv:2501.05500 [verified existence]; a NYU paper on verifiable computing of *approximate* numerical functions (cs.nyu.edu/~zd2131/papers/25-2152.pdf) [verified listing only; title/authors not captured]. LeanLJ (arXiv:2505.09095, *Benchmarking energy calculations using formal proofs*) [verified existence] formally verifies Lennard-Jones energy code, not a runtime proof system.
- Lean formalization of sumcheck: ArkLib (Verified-zkEVM/ArkLib, lean-lang.org/use-cases/arklib) lists sum-check, IOR, FRI/STIR/WHIR, Fiat-Shamir as scope; status "in development"; completion of the sumcheck proof NOT confirmed [verified existence; status unverified]. Related: arXiv:2605.30106 (Rust-to-Lean pipeline, Verified zkEVM) [verified existence].
- Corollary under test (two-sided certification of Z_B/Z_A to 1/poly accuracy not in AM unless PH collapses, via telescoping): **not found stated anywhere**. Nearest are BHZ and the general "approximate counting of upper bounds not in AM" folklore. [search-limited].

### Risk of error in the corollary (flag for the team)
Telescoping needs the *ratio* certificates to compose multiplicatively, which is plausible, but the claim "Z upper bound to constant factor is not in AM unless PH collapses" is the BHZ-type statement being invoked, and its precise form needs care: BHZ shows co-NP-complete problems (e.g. "|S| = 0") lack AM proofs; an *approximate upper bound* on |S| to within constant factor is a promise problem (|S| <= T vs |S| >= 2T) that IS in AM via Goldwasser-Sipser/Stockmeyer-type protocols applied to S itself. The hard direction is exact/near-exact (1/poly) ratios, which indeed is the regime of the corollary, and for which no AM protocol is known. So the corollary is plausible only for 1/poly (or finer) relative accuracy, and the argument must go through a promise-problem hardness (e.g. UNSAT reduces to Z_B/Z_A = 1 vs 1 + 2^-n tradeoff), not through constant-factor upper bounds. I did not verify any published statement; treat the corollary as an unproved conjecture until derived.

### (2) Genuinely new in C3
- A clear complexity-theoretic positioning of "local certificates" vs "interactive certificates" for free energies/ratios in the molecular setting, with the telescoping corollary stated rigorously.
- A concrete protocol: sumcheck for exact Z of a bounded-treewidth/graph-structured Gō model, with a SNARK-able verifier, plus a Lean-verified verifier (if ArkLib sumcheck lands).
- Using untrusted solvers + hashing (WISH-like) for *one-sided* verified bounds on Z_B/Z_A.
Caution: for the actual protein graphs (small, low treewidth in the WSME single-sequence approximation), exact Z is directly computable by transfer matrices, so interactive certification adds little practical value; the interesting regime is large systems where nobody can recompute.

### (3) Novelty risk
- Complexity folklore and sumcheck for #P: **HIGH** (classical).
- Corollary as stated: **MEDIUM-LOW** if correct (nothing found), but possibly wrong as noted.
- Application to molecular thermodynamics / verifiable computation: **LOW** (nothing found), but also low demonstrated demand.
Overall: **MEDIUM** on the theory side, **LOW** for the application side.

### (4) Single most important paper
Lund, Fortnow, Karloff & Nisan (J. ACM 1992) for the positive protocol; read Boppana-Hastad-Zachos alongside it for the negative result.

---------------------------------------------------------------------------------------------------
## Ranking (originality x feasibility x usefulness for certified molecular thermodynamics)

1. **C1.** Per-instance certified cluster expansions are the only candidate that attacks exactly the Phase I gap (coexistence) with a deliverable that is machine-checkable, and a general Lean KP theorem plus an explicit Gō-model application appear unclaimed. Risk: the Peierls condition may fail on real contact graphs, so run a numerical feasibility study (compute KP sums on 2-3 real protein contact maps) before committing.
2. **C3.** The sumcheck/hashing framing is conceptually cheap to formalize and the corollary, if proved correctly, is a clean theorem, but practical usefulness is limited because exact Z is cheap for small contact graphs and the corollary is currently not safe to assert.
3. **C2.** Directly overlaps Ferrez-Fukuda-Liebling and mean-field literature; the novel part (certified rank-k plus multipole remainder for log-sum-exp, mixed sign) is real but narrow, and it targets electrostatics that Phase I treated as out of scope.
(C2 vs C3 are close; C2 would rise if a rigorous low-rank-plus-remainder bound is shown to be tight for a realistic electrostatic benchmark.)
