# Implementation status

## Delivered
- [x] Browser-only runtime, existing theme, core DNA tree builder.
- [x] 35 executable scoped JavaScript workflows, forms and examples.
- [x] DNA/protein distances, NJ and size-weighted UPGMA.
- [x] OLS and clock-constrained OLS topology searches.
- [x] JC69/Poisson-20 likelihood with optional clock, bounded optimization.
- [x] Restriction recognition-site likelihood and shared-site distance approximation.
- [x] DNA, trait, irreversible/Dollo and genetic-code protein parsimony.
- [x] Exact enumeration and bounded stepwise/NNI heuristics.
- [x] Compatibility objective, maximum pairwise-compatible clique, threshold coding.
- [x] Brownian continuous-trait likelihood, independent contrasts, single-locus frequency distances.
- [x] JC69 quartet pair-correlation invariants (not Lake/Cavender).
- [x] Seeded bootstrap/jackknife datasets, rooted consensus, RF comparisons.
- [x] NNI topology exploration, outgroup rerooting, ladderization, SVG diagrams.
- [x] Workers, cancellation, timeouts, direct-file work guards, draft retention and downloads.
- [x] 476 Node/DOM tests and 47 real Chromium tests pass locally.
- [x] Mobile tree-rendering overflow fixed; 320/375/768/1440px checked.
- [x] README, detailed methods and Kiro project notes updated.
- [x] GitHub Actions configuration added; baseline PR check passed remotely (audit command record pins head).

## Full-PHYLIP-parity backlog
- [ ] Empirical protein matrices, richer DNA models, rate heterogeneity and model fitting.
- [ ] Alternate genetic codes, full ancestral/mixed character conventions.
- [ ] Legacy branch-and-bound algorithms and complete search/menu behavior.
- [ ] Ascertainment-corrected restriction likelihood and fragment models.
- [ ] Multi-locus gene-frequency likelihood/distance models.
- [ ] Full Lake/Cavender invariants and statistical tests.
- [ ] Extended/unrooted consensus, branch-score distance and remaining utilities.
- [ ] Full interactive topology editors and legacy plotting options.
- [ ] Bootstrap support pipeline, automatic chaining and persistence.
- [x] Small PHYLIP-reference fixtures and independent oracle ledger in docs/audit/.
- [ ] Convergence studies and larger real datasets.
- [ ] Firefox/Safari, accessibility audit and broader visual testing.

Catalog availability means a documented executable subset. It must never be used as proof of whole-program parity.
