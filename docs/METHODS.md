# Methods and boundaries

These are independently implemented methods associated with PHYLIP workflows. The names do not imply identical search paths, defaults, numerical output or full program compatibility. Every workflow has a runnable example. All algorithms run in JavaScript.

## Distance and tree fundamentals

DNA p-distance uses pairwise-comparable A/C/G/T sites. JC69 applies −3/4 ln(1−4p/3). K2P distinguishes transitions P and transversions Q: −1/2 ln(1−2P−Q)−1/4 ln(1−2Q). Undefined corrections fail. Protein Poisson uses −ln(1−p), with 20 standard amino acids.

UPGMA updates intercluster distances using cluster-size weights and assigns node heights at half the join distance. NJ minimizes Q=(n−2)d(i,j)−sum(d(i,*))−sum(d(j,*)). It preserves negative inferred limbs. Its arbitrary degree-two display root has no biological interpretation.

`fitch` uses nonnegative **unweighted** ordinary least squares, not weighted Fitch–Margoliash defaults. Each topology is fit by up to 100 coordinate sweeps. Search ≤7 taxa. `kitsch` uses rooted binary topologies with constrained node heights and 12 coordinate sweeps; ≤5 taxa. Both return one best encountered tree. Equal-length paths in clock trees reflect a constraint, not an independently tested clock hypothesis.

## Parsimony and compatibility

`dnapars`, `pars`, `mix`, `penny`, `dnapenny`, `dollop`, `dolpenny`, `dnacomp` share a Sankoff dynamic-programming scorer, with workflow-specific alphabets, costs and objectives:

- DNA: unordered, equal-cost nucleotide changes, missing bases unconstrained.
- Digit traits: unordered changes or ordered |state A−state B| steps; states 0–9.
- Binary Wagner: symmetric 0↔1 cost one.
- Irreversible/Camin–Sokal: 0→1 allowed, 1→0 forbidden. Virtual root ancestor 0; each gain costs one.
- Dollo: root ancestor 0, at most one gain per character, unlimited losses. Both gains and losses cost one. A DP tracks the total gain budget. This explicit convention can differ from legacy treatment of ancestral states or gain accounting.
- DNA compatibility: maximize columns scoring exactly number-of-observed-states minus one (with zero minimum for missing-only sites), rather than minimize total steps.

Exhaustive search enumerates all binary unrooted trees with a fixed display outgroup (≤7 taxa) or all rooted trees for root-sensitive methods (≤6). It is **enumeration, not branch-and-bound**. Up to 2,000 characters. A heuristic option in `dnapars`, `pars`, `mix`, `dollop` accepts ≤30 taxa: fixed-order stepwise addition followed by at most ten strict-improvement NNI rounds. It does not guarantee a global optimum. Reports include evaluated candidates and tied-best count for exhaustive runs; only one best tree is exported. No parsimony branch lengths or support are inferred.

`protpars` uses standard-code amino-acid adjacency: amino acids are connected when some sense codon pair differs at one base; synonymous transitions are free. Shortest paths define nonsynonymous step costs. Sankoff uses all 20 amino-acid ancestral states. Exhaustive ≤6 taxa/300 sites, no alternative genetic codes. This is not an empirical substitution-rate model.

`dnamove`, `move`, `dolmove` score a supplied tree, list NNI neighbors and optionally take one strictly improving move. Inputs are JSON with `tree` and `data` strings. DNA uses unordered changes, binary move uses unordered changes, and dolmove uses the Dollo convention above. ≤30 taxa/2,000 sites. NNI swaps require binary parent/child groups; no graphical drag-and-drop editing or automatic global optimization.

`clique` returns one maximum pairwise-compatible binary-character subset under the four-gamete criterion. Missing observations are omitted for each pair. ≤32 characters and one million recursive search nodes. With missing data, pairwise compatibility is not a guarantee of a jointly completed perfect phylogeny. No explicit compatibility tree is inferred.

`factor` uses additive threshold coding: state x maps to indicators x≥1,…,x≥maximum observed state. Output includes the source-character/threshold map. It preserves ordered step distances, not arbitrary unordered-state distances.

## Discrete-state likelihood

`dnaml`/`dnamlk` implement JC69; `proml`/`promlk` implement equal-frequency, equal-exchangeability Poisson-20. Felsenstein pruning scales conditional vectors, groups repeated column patterns, and sums stationary root probabilities. Missing observations are unconstrained. Site independence is assumed.

All binary topologies are enumerated for ≤5 taxa without a clock or ≤4 with a clock; alignments ≤1,000 sites. Branches are fitted using three coordinate sweeps with golden-section line search. Nonclock branch bounds are [1e−8,5] substitutions/site. Clock node heights are bounded by children/parent and a root ceiling of 5. Output is the best encountered topology under this numerical procedure, **not guaranteed globally optimized maximum likelihood**. No gamma heterogeneity, empirical protein matrices, unequal frequencies, model selection, likelihood-ratio testing or confidence intervals.

`restml` models a known restriction motif of length r (1–10). Its hidden state is the number of mismatches to the motif. Each base follows JC69; transitions are computed by convolving the binomial mismatch distributions for initially matched and mismatched bases. The stationary root distribution is Binomial(r, 3/4). Leaf state 1 permits zero mismatches, state 0 permits one or more. Pruning marginalizes hidden states. Same bounded branch optimizer, exhaustive unrooted topologies, ≤4 taxa/200 sites.

**Restriction ascertainment is not implemented.** Data must represent a known site universe including positions absent from all taxa. Do not use an observed-only matrix where all-absent sites were discarded. No fragment data, motif mixtures, rate heterogeneity or legacy PHYLIP restriction-model parity is claimed.

`restdist` offers the shared-site no-regain approximation −ln(2 shared/(present A+present B))/r, not the complete PHYLIP correction. Pairwise missing sites are omitted; no shared present sites yields an error. Recognition length 1–20 at the API (the UI uses 1–10).

## Continuous and population data

Numeric table format: `taxa columns` header, followed by whitespace-free name and finite values of absolute magnitude ≤1e100 per row (rescale larger units). Generic parsing supports ≤100 taxa/1,000 columns; each method may narrow it.

`gendist` supports **one locus**, with all allele frequencies supplied and each row summing to one. Nei is −ln(dot(p,q)/sqrt(dot(p,p)dot(q,q))). Chord length is sqrt(2(1−sum(sqrt(pq)))). Reynolds is sqrt(sum((p−q)²)/(2(1−dot(p,q)))). Infinite Nei distances fail. No sampling corrections, multiple loci or missing frequencies.

`contrast` implements standardized independent contrasts under independent Brownian traits. A binary rooted tree with all positive non-root lengths ≤1e100 is required. Contrasts are (x₁−x₂)/sqrt(v₁+v₂); ancestral means are inverse-variance weighted, with propagated variance v₁v₂/(v₁+v₂). Covariance is the uncentered contrast cross-product divided by the number of contrasts. Contrast signs depend on child ordering. No regression significance tests.

`contml` optimizes the independent-trait Brownian **contrast likelihood**, integrating ancestral means under a flat measure. The product of Gaussian contrast densities is invariant to arbitrary placement of a degree-two root. Output also reports the weighted ancestral mean at the display root. Enumerates unrooted binary topologies ≤5 taxa/20 traits, with four coordinate sweeps over log branch variances. Bounds [1e−6, min(1e8,100·max(1,max|data|)²)]. Boundary solutions can occur, especially with constant traits. No cross-trait covariance fitting, gene-frequency likelihood, confidence intervals or guaranteed global numerical optimum.

## Invariants, resampling and tree utilities

`dnainvar` is limited to JC69 **pair-correlation quartet invariants**, not Lake/Cavender tests. For four taxa it uses complete-case sites, fᵢⱼ=1−4pᵢⱼ/3, and reports fₐ꜀fᵦᵈ−fₐᵈfᵦ꜀ for each candidate split ab|cd. No significance tests, topology guarantee or legacy invariant-spectrum output.

`seqboot` samples columns jointly across taxa with seeded xorshift32. Bootstrap samples with replacement; jackknife retains max(1,floor(sites·fraction)) unique columns, preserving their order. ≤1,000 replicates and five million estimated output characters. RNG is not PHYLIP-compatible. Output contains FASTA blocks separated by `; Replicate` comments; split them before reuse. No branch-support inference or permutation modes.

`consense` counts rooted clades. Strict accepts 100%; majority accepts >50%. All trees need the same taxa and meaningful common rooting. Frequencies are percentages, not confidence estimates. No unrooted/extended-majority consensus or branch-length averaging.

`treedist` counts symmetric differences between nontrivial rooted clades or canonical unrooted splits. Unrooted degree-two display roots are suppressed implicitly by split deduplication. Distances are unnormalized, lengths ignored. No branch-score metric.

`retree` ladderizes, strips lengths or reroots at half the selected outgroup edge. Existing degree-two nodes are suppressed while preserving known path lengths. No midpoint-rooting heuristic or arbitrary edge dragging. `drawgram`/`drawtree` export rectangular/radial SVG **topology** diagrams; edge depths, not branch lengths. Radial output keeps input rooting and is not a reproduction of PHYLIP’s unrooted equal-angle plotter. SVG labels are escaped.

## Verification boundary

Local automated evidence: 446 Node/DOM cases and 44 real Chromium checks. All 35 default examples run through real Web Workers. Analytical fixtures, model-transition properties and algorithm invariants are tested. Original PHYLIP output comparisons, Firefox/Safari, large biological reference datasets and numerical convergence studies remain outstanding. Scientific assumptions, model adequacy and input rooting remain the user's responsibility.

## Audit precision and reference conventions

See [independent validation](audit/VALIDATION.md) and the [program compatibility matrix](audit/COMPATIBILITY.md). DNACOMP's report explicitly maximizes compatible columns; `parsimonyChanges` is a separate diagnostic (legacy `score` remains that change count). Standard-code protein parsimony keeps disconnected serine codon families distinct while observed S permits either. Unrooted NNI suppresses the degree-two display root; root-sensitive Dollo/irreversible NNI retains the root. Moved topologies do not inherit branch lengths or support as if these were refitted.

Equal-rate likelihood uses `expm1` for tiny transition probabilities and rescales after each child. This reduces cancellation/underflow but does not provide arbitrary precision. Newick/matrix exports preserve numeric roundtrip precision rather than rounding small nonzero edges to zero. Brownian branch units above 1e100 are rejected; unsafe nonfinite reports fail rather than silently becoming JSON null. PHYLIP CONTML omits a Gaussian normalization constant that Phoenix includes: only compare after explicitly accounting for `(n−1)p ln(2π)/2`, not by relabeling raw scores.
