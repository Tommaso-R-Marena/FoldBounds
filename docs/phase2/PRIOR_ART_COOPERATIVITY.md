# Phase II prior art: folding cooperativity, principal partitions, and validation data

Date 2026-11-29. About 38 tool calls. Search-limited: the absence claims below mean "not found in these searches",
not "does not exist". The search backend (PubMed, eutils, and a general web search with summarised snippets) is weak for
mathematics journals (Fujishige, Picard-Queyranne, Goldberg are not indexed in PubMed), so the math side is mostly [unverified].

Tags. **[verified]** = I saw title, authors or venue in a record returned in this session (PubMed record, PMC XML, or a web
result listing). **[snippet]** = title or content seen only in a web-search summary. **[unverified]** = cited from memory;
treat as a lead only.

## 1. Bottom line

Nothing found connects protein folding cooperativity, Gō/WSME/COREX, or native-state HX to densest subgraph, principal
partition, parametric max-flow or supermodular optimisation. The closest hits are:

1. Random-field Ising ground states via min-cut (d'Auriac, Preissmann, Rammal 1985; Ogielski 1986): the same mathematics
   (nested ground states via a closure problem) in a different field.
2. Kaya and Chan 2003 and related: the empirical statement that additive native-centric contact models lack calorimetric
   two-state cooperativity. This is the phenomenon the strictly balanced criterion (T3) explains combinatorially.
3. Englander's foldons: the experimental phenomenon that T5/T6 formalise.

| Claim | Novelty risk | Why |
|---|---|---|
| Identification (zero-T stages = principal partition of (f, mu)) | Low for the folding application; the underlying math is classical (state it so) | No folding paper found. The RFIM literature has the identical construction (ground states nested in field via min-cut) [see 4]. A physicist could call the identification "known from RFIM". |
| T3 two-state criterion (V is the unique densest set) | Low-medium | Not found for folding. The criterion is a restatement of "V is the unique maximiser of f(S)/mu(S)" (strictly balanced; Goldberg 1984 / Fujishige). Kaya-Chan show the phenomenon empirically, not the criterion. Risk: the statement is elementary and may be seen as trivial. The contact-map result (pairwise Gō never strictly balanced; WSME is) is the novel content. |
| T5/T6 per-residue and foldon structure | Medium | The ingredients (rooted min-cut for per-vertex quantities; laminar/nested structure) are classical. The mapping to Englander foldons/ NHX PUFs is not found in the literature, but COREX (Hilser-Freire) already computes per-residue stability from an ensemble, and WSME papers already compute per-residue free-energy profiles. T6c (laminarity) is open. |
| T8 kappa2 limit (largest-layer enthalpy fraction) | Low | No analogue found. It rests on a thermodynamic argument unique to this setting. Needs a precise definition match to Kaya-Chan's kappa2 (baseline treatment). |

## 2. Hit list (what each shows, and how much of our claim it covers)

### Task A.1: folding cooperativity and graph density / principal partition
- Li R, Lee J-Y, Yang J-M, Akutsu T. "Densest subgraph-based methods for protein-protein interaction hot spot prediction."
  BMC Bioinformatics 2022;23:451, doi:10.1186/s12859-022-04996-1 [verified, PubMed 36316653]. Densest-subgraph (LP-based)
  on a residue interaction network to predict binding hot spots on 67 SKEMPI complexes. Covers: use of densest subgraph on
  residue networks. Does not cover: any folding model, energy-function supermodularity, stages, or HDX. Coverage of our
  claim: about 0%, but the nearest "densest subgraph + residue network" paper; cite as distinct application.
- Search for protein-folding papers with "principal partition", "parametric max-flow", "maximum closure",
  "supermodular": no relevant hit [web search, 5 queries]. Nearest by technique: Krivov and Karplus, balanced min-cut for free-energy
  surfaces [snippet] (min-cut on a kinetic graph of microstates, not an energy-function structure), and Aspnes et al.,
  "A Combinatorial Toolbox for Protein Sequence Design and Landscape Analysis in the Grand Canonical Model",
  arXiv cs/0101015 [verified title only via web listing; snippet says it uses LP/network flow and all-minimum-cuts for
  sequence design in a lattice HP-type model, and mentions Kleinberg's submodular-fitness extension]. This is the
  closest prior use of network-flow/min-cut and submodularity on a protein model. It addresses lattice sequence design and
  landscapes, not stages or two-state criteria. Worth reading in full before submission.
- Classical math sources [unverified from memory, not found by my searches except where noted]: Fujishige, "Principal
  structures of submodular systems" Discrete Appl Math 2 (1980); Fujishige, "Theory of Principal Partitions Revisited"
  [verified title via web listing, Kyoto repository]; Picard and Queyranne, "On the structure of all minimum cuts in a network
  and applications" (1980) and "Selecting..." (1982) [unverified]; Goldberg, "Finding a maximum density subgraph" UC Berkeley
  TR (1984) [unverified]; Gallo, Grigoriadis, Tarjan, "A fast parametric maximum flow algorithm" SIAM J Comput 1989
  [unverified]; Kishi-Kajitani 1968 as origin of principal partition [snippet]. Strictly balanced graphs are Erdős-Rényi
  random-graph terminology (Rucinski-Vince 1986) [unverified].

### Task A.2: ground-state / combinatorial analyses of WSME and Ising-like Gō
- Bruscolini P, Pelizzola A. Exact solution of the Muñoz-Eaton model for protein folding (arXiv cond-mat/0205646)
  [snippet; authors and journal (PRL 2002) not seen in a record, so venue is unverified]. Transfer-matrix exact partition
  function; single/double/triple-stretch approximations. Covers: exact finite-T treatment, not ground states or a
  combinatorial stage structure. Coverage about 5%.
- Ooka K, Liu R, Arai M. "The Wako-Saitô-Muñoz-Eaton Model for Predicting Protein Folding and Dynamics." Molecules
  2022;27:4460, doi:10.3390/molecules27144460 [verified, PubMed 35889332]. Review. A reading of the abstract finds no
  zero-temperature/combinatorial analysis. Gopi S, Aranganathan A, Naganathan AN, Curr Res Struct Biol 2019;1:6-12
  (block WSME, RNase H intermediates) [verified]; Naganathan AN, J Chem Theory Comput 2012;8:4646 (WSME with
  electrostatics, DSC fitting) [verified]. These show WSME predicts intermediates and per-residue free-energy profiles
  numerically; none derives them from the density decomposition. Muñoz-Eaton PNAS 1999 (original), Wako-Saitô 1978
  [unverified; mentioned in snippets only].
- Not found: any paper deriving WSME folding order as a nested chain of maximisers. Risk that one exists in the
  Japanese/Italian WSME literature (Itoh-Sasai, Pelizzola, Bruscolini) that my search did not surface: moderate.

### Task A.3: criteria for two-state cooperativity from the contact map
- Kaya H, Chan HS. "Solvation effects and driving forces for protein thermodynamic and kinetic cooperativity: how adequate
  is native-centric topological modeling?" J Mol Biol 2003;326:911-931, doi:10.1016/s0022-2836(02)01434-1 [verified, PubMed
  12581650]. Shows additive Gō contact energies in CI2 continuum models are insufficient for calorimetric two-state
  cooperativity; local conformational preferences are needed. Covers: the empirical claim our T3 criterion explains for
  pairwise energies. Does not give a contact-map criterion. Coverage of T3: phenomenon only.
- Kaya H, Chan HS. "Simple two-state protein folding kinetics requires near-Levinthal thermodynamic cooperativity."
  Proteins 2003 (PMID 12910451) [verified]; "Contact order dependent protein folding rates: kinetic consequences of a
  cooperative interplay between favorable nonlocal interactions and local conformational preferences" Proteins 2003
  (PMID 12910452) [verified]; "Towards a consistent modeling of protein thermodynamic and kinetic cooperativity" J Mol
  Biol 2002, doi:10.1006/jmbi.2001.5266 [verified]; "Energetic components of cooperative protein folding" Phys Rev Lett
  2000;85:4823 [verified; lattice four-helix-bundle model]. Also Kaya-Chan Biophys J 2005 (PMC1366551, chevrons)
  [verified title]. The definition kappa2 = dH_vH/dH_cal follows this line (I could not view the formula in full text; the SPEC's
  definition should be checked against the 2000-2003 papers).
- Cieplak M, "Cooperativity and contact order in protein folding" (arXiv q-bio/0401017) [verified title]: contact order
  and contact-formation order in Gō models, kinetic not equilibrium.
- Malhotra and Udgaonkar [snippet]: criteria for two-state are also met by multistate folders with unstable intermediates.
  Relevant to interpreting T3 experimentally.

### Task A.4: RFIM ground states via min-cut (the classical physics prior art)
- d'Auriac JC, Preissmann M, Rammal R. "The random field Ising model: algorithmic complexity and phase transition."
  J Phys Lett (Paris) 46 (1985) L173 [snippet; found as a core.ac.uk "Le Journal de Physique-Lettres" PDF; year and venue
  from a secondary description]. Ground state of the ferromagnetic RFIM is a polynomial min-cut problem in any dimension.
- Ogielski AT, PRL 57:1251 (1986) [unverified; a snippet says he applied network-flow algorithms to RFIM ground states].
- Bastea and Duxbury (all ground states of the (+-h) RFIM; degeneracy as min-cut degeneracy) [snippet]; Mainou, Fytas,
  Weigel (2D RFIM algorithm comparison) [snippet]; Middleton, Fisher, Alavi-Seffens et al. on RFIM ground-state monotonicity
  in the field [unverified]. Covers: the claim that ground states of a ferromagnet with site fields are min-cut solutions and
  are monotone (nested) in the field, which is T1/T2 in our setting. Coverage of the identification: the mathematical
  engine fully; the protein reinterpretation (f = contact energy inside the native set, mu = per-residue cost, field =
  temperature-like control t) not at all. Our T2 should explicitly cite RFIM monotone ground states (and Picard-Queyranne).

### Task A.5: foldons
- Maity H, Maity M, Krishna MMG, Mayne L, Englander SW. "Protein folding: the stepwise assembly of foldon units." PNAS
  2005;102:4741-4746, doi:10.1073/pnas.0501043102 [verified]. Cyt c = five foldons; sequential stabilisation; four other
  proteins similar.
- Maity H, Maity M, Englander SW. "How cytochrome c folds, and why: submolecular foldon units and their stepwise sequential
  stabilization." J Mol Biol 2004;343:223-233 [verified]. Foldon names in order of increasing unfolding free energy:
  nested-Yellow, Red, Yellow, Green, Blue. Mutation Glu62Gly destabilises the Yellow unit and those above.
- Krishna MMG, Maity H, Rumbley JN, Lin Y, Englander SW. J Mol Biol 2006;359:1410-1419 [verified]: the last two foldons
  do not unfold in an obligatory sequence (parallel/branching). Krishna et al., Protein Sci 2007;16:1946-1956 [verified]: branching
  between an omega loop (18 residues) and a helix (10 residues). These tell us foldon nesting is not strictly linear,
  consistent with a laminar rather than chain structure (T6c).
- Hu W, Kan Z-Y, Mayne L, Englander SW. PNAS 2016;113:3809-3814, doi:10.1073/pnas.1522674113 [verified]. HX pulse
  labelling: 95% or more of the population folds through the same foldon-dependent intermediates as in uphill unfolding.
- Chamberlain AK, Handel TM, Marqusee S. "Detection of rare partially folded molecules in equilibrium with the native
  conformation of RNaseH." Nat Struct Biol 1996;3:782-787, doi:10.1038/nsb0996-782 [verified, abstract only]: two partially
  folded species; the first region to fold is the thermodynamically most stable portion; resemble kinetic intermediates
  and the molten globule. Residue ranges not visible to me.
- Mathematical models of foldon nesting: none found. Bai-Englander 1995 Science and Englander reviews [unverified]. The
  Hilser-Freire COREX literature (PNAS 1998 "Structure-based calculation of the equilibrium folding pathway of proteins:
  correlation with hydrogen exchange protection factors", and Hilser, Dowdy, Oas, Freire PNAS 1998 on cooperative
  interactions) [snippet] computes per-residue stability from an ensemble of folded/unfolded block states (a different,
  sampled ensemble; a direct competitor for T5 as a model of HX protection). COREX is the main thing to compare against for
  T5/T6; it was not shown here to use a principal-partition structure.

### Task A.6: densest subgraph / k-core / rigidity folding cores
- Li et al. 2022 (above) is the only densest-subgraph residue-network paper found.
- Rader AJ, Bahar I and co-workers compared GNM fast-mode and FIRST rigid-cluster "folding cores" with HX data
  [snippet; authors/year not confirmed]; Hespenheide, Kuhn, Thorpe on FIRST and the hydrogen-bond network [snippet];
  a later cyclophilin A folding-core study (arXiv 1407.4440) [snippet]. These give structure-based predictions of the
  folding core that correlate with HX, via rigidity percolation, not a density decomposition. Covers: "a structure-derived
  core predicts HX-protected residues", an empirical precedent for the WSME-core-vs-late-layer prediction. No k-core hit
  found. Our T5/T6 should be compared with these on HX protection correlation.

## 3. The three most important overlaps
1. RFIM min-cut ground states (d'Auriac et al. 1985; Ogielski 1986): the mathematics of T1/T2, so claim only the folding reading.
2. Kaya-Chan 2000-2003: the observation that additive Gō contact energies are insufficiently cooperative; T3 is
   the combinatorial explanation, and must be compared with their calorimetric numbers.
3. Englander foldons together with COREX (Hilser-Freire): the T5/T6 experimental target and the nearest computational competitor.
   Also Aspnes et al. (network flow and submodularity for lattice protein landscapes) as the nearest technical precedent.

## 4. Validation data obtained (see `data/phase2/README.md`)
- (a) Partial only: `data/phase2/pfdb_tables_manavalan2019.csv`, 29 rows (12 two-state, 3 non-two-state with PDB IDs; 14 ln kf rows
  covering 10 PDB IDs). Source: PFDB paper tables 2-4, open access. The full 141-protein PFDB (89 two-state, 52 non-two-state)
  and the Plaxco 1998, Ivankov 2003, Maxwell 2005, Garbuzynskiy 2013, Kamagata 2004 tables were not accessible; they need the
  publisher PDFs. Note 1PGB is labelled non-two-state there.
- (b) None. Foldon residue ranges (cyt c, RNase H PUFs) are not in any full text I could see; get them from Maity 2005
  PNAS / Krishna 2006 / Chamberlain 1996 (and Start2Fold when it works).
- (c) Start2Fold homepage reachable (57 entries, 2026-11-29); entry/API pages all return a shell page, so nothing downloadable now.
  RCSB downloads work.
- Coordinator addendum: no kappa2 or dH_vH/dH_cal table was visible (Privalov-Khechinashvili 1974 JMB, doi
  10.1016/0022-2836(74)90188-0 [verified record]; Makhatadze-Privalov 1995 Adv Protein Chem 47 [verified record]; Kaya-Chan are
  not in PMC). ProThermDB reachable but no download link found. These need the PDFs. I did not enter any values.

## 5. Recommended next steps
- Obtain PDFs of Kaya-Chan 2000-2003, Maity 2005, Chamberlain 1996, Plaxco 1998, and Ivankov 2003 and transcribe tables by hand.
- Read Aspnes et al. (cs/0101015), Bruscolini-Pelizzola, and the Hilser-Freire COREX papers fully before any novelty claim.
- Ask a submodular-optimisation expert whether T3 is already a standard "strictly balanced" statement (Goldberg 1984 style).
