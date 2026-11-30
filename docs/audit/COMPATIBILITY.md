# PHYLIP compatibility matrix

Status describes the **specified subset**, never complete menu/program parity. All 35 workflows remain available. Definitions:

- **Implemented and independently validated**: an independent scientific oracle covers the named kernel; not all options/input sizes.
- **Implemented, partially validated**: executable, tested, but independent evidence is incomplete for that workflow.
- **Documented subset**: intentionally narrower mathematical operation than the original program.
- **Not implemented**: no implementation of the named feature.
- **Requires further validation**: implementation exists but the stated scientific claim lacks adequate independent evidence.

| Program | Status | Implemented model / search | Evidence and material omissions |
|---|---|---|---|
| dnaml | Implemented, partially validated | JC69; exhaustive small unrooted topologies; bounded coordinate branch fit | R-DNA-LIKELIHOOD, R-TINY-JC validate fixed-tree kernel, not optimizer/global optimum; no richer DNA models/rate mixtures. |
| dnamlk | Implemented, partially validated | JC69; rooted enumeration, bounded clock-height fitting | Same kernel oracle; clock optimizer convergence requires further validation. |
| dnapars | Implemented and independently validated | Unordered DNA; exhaustive or stepwise + NNI | R-FITCH-81, R-DNAPARS-PHYLIP, tree counts; no full PHYLIP search/ancestral reporting. |
| dnapenny | Implemented and independently validated | Exhaustive equal-cost DNA parsimony | Same references; exhaustive enumeration, **not** original branch-and-bound algorithm. |
| dnacomp | Implemented and independently validated | Maximize compatible DNA columns; changes diagnostic only | R-DNACOMP and original DNACOMP. Small-data search; no full legacy options. |
| dnainvar | Documented subset | JC69 quartet pair-correlation residuals | R-INVARIANTS; Lake/Cavender statistics and significance tests **not implemented**. |
| dnadist | Implemented, partially validated | p, JC69, K2P distances; pairwise deletion | Existing hand analytical fixtures; no full model/frequency/rate repertoire. |
| proml | Implemented, partially validated | Poisson-20, bounded nonclock ML | R-PROTEIN-LIKELIHOOD fixed kernel only; empirical matrices/rate mixtures absent. |
| promlk | Implemented, partially validated | Poisson-20, bounded clock ML | Same kernel reference; no global optimum/convergence equivalence. |
| protpars | Implemented and independently validated | Standard-code nonsynonymous state costs; split serine families | R-PROTPARS-SERINE, original PROTPARS, N–W regression; alternate codes and complete search controls absent. |
| protdist | Documented subset | p and Poisson protein distance | Analytical fixtures; empirical protein models absent. |
| restdist | Documented subset | Shared-site no-regain restriction approximation | Existing hand distance tests; not complete PHYLIP restriction fragment/site models. |
| restml | Implemented, partially validated | JC69 independent-base motif mismatch CTMC, bounded fitting | R-RESTRICTION-FULL-MOTIF validates dimer kernel; no observed-only ascertainment/fragment model. |
| fitch | Documented subset | Nonnegative **unweighted** OLS tree fit | R-OLS-KKT; weighted Fitch–Margoliash criterion and legacy search not implemented. |
| kitsch | Implemented, partially validated | Nonnegative clock-constrained unweighted OLS | Existing ultrametric fixtures; weighted criterion/optimizer equivalence absent. |
| neighbor | Implemented, partially validated | NJ, size-weighted UPGMA | Existing additive distance/topology/limb fixtures; negative NJ limbs preserved. No full legacy options. |
| gendist | Documented subset | Single-locus normalized allele-frequency distances | Existing analytic fixtures; not multilocus PHYLIP normalization/model coverage. |
| contml | Documented subset | Independent-trait fixed-rate Brownian integrated-mean likelihood; bounded search | R-BROWNIAN-GAUSSIAN, R-CONTML-PHYLIP (constant conversion); gene-frequency likelihood absent. |
| contrast | Implemented and independently validated | Standardized PIC, ancestral mean, uncentered covariance | R-PIC and original CONTRAST; no complete regressions/tests/covariance fitting. |
| pars | Implemented and independently validated | Unordered multistate parsimony; exhaustive/heuristic | R-FITCH-81 covers binary/missing kernel; general multi-state coverage partial. |
| mix | Documented subset | Ordered, unordered or irreversible model selection | Fixed-model analytical fixtures; per-character mixed legacy regimes absent. |
| penny | Implemented, partially validated | Exact enumeration under selected trait model | Binary unordered oracle; general model combinations only partially validated; not legacy branch-and-bound. |
| move | Documented subset | Score tree or one improving NNI | Quartet/five-tip regressions, explicit input/output objectives; not full interactive editor. |
| dollop | Documented subset | Root-sensitive Dollo event parsimony; ancestor zero; ≤1 gain | R-DOLLO-81; reported gains+losses differ from PHYLIP loss-only steps. |
| dolpenny | Documented subset | Exact rooted enumeration of same Dollo objective | R-DOLLO-81 plus rooted counts; not PHYLIP branch-and-bound/reporting convention. |
| dolmove | Documented subset | Rooted Dollo scoring/one NNI move | Rooted NNI and direct-assignment kernel tests; not terminal editor parity. |
| clique | Implemented and independently validated | Maximum binary four-gamete compatible character set | R-CLIQUE; bounded clique search, not general state-tree compatibility. |
| factor | Documented subset | Ordered thresholds for a **linear** state tree | R-FACTOR; arbitrary state-tree graph input absent. |
| seqboot | Documented subset | Seeded column bootstrap/jackknife datasets | Sampling/determinism/property tests; no permutation, block/gene-frequency schemes or automatic support pipeline. |
| consense | Documented subset | Rooted strict/majority (>50%) clade consensus | Existing known-tree analytical fixtures; no unrooted or extended majority consensus. |
| treedist | Documented subset | Unnormalized rooted/unrooted RF | Known-split tests; branch-score distances absent. |
| retree | Implemented, partially validated | Reroot/outgroup/ladderize/scale/prune subset | R-REROOT distance preservation; not full editing/menu parity. |
| drawgram | Documented subset | Rectangular standalone topology SVG | Real browser rendering/download/XML/escaping; not legacy layout controls. |
| drawtree | Documented subset | Radial standalone topology SVG | Same browser tests; lengths/layout do not imply full original plotting modes. |
| dnamove | Documented subset | DNA scoring or one improving unrooted NNI | Quartet split regression, explicit selected output score; not full legacy editor. |

## Cross-cutting feature status

| Feature | Status | Limit |
|---|---|---|
| Full original PHYLIP program parity | Not implemented | All names designate explicitly scoped JavaScript subsets. |
| Global ML optimizer/convergence equivalence | Requires further validation | Bounded coordinate fitting is heuristic; fixed-tree likelihood oracle is not optimizer proof. |
| General rooted multi-state irreversible regime | Requires further validation | Existing small analytical fixtures, no broad independent regime suite. |
| Empirical protein matrices / DNA rate mixtures | Not implemented | Equal-rate kernels only. |
| Firefox / WebKit compatibility | Requires further validation | No installed executable in this environment; Chromium evidence must not be generalized. |
| Large biological datasets / numerical stress beyond budgets | Requires further validation | Explicit budgets and numeric rejection are not scientific validation at arbitrary scale. |
