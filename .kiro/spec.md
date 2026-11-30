# Phoenix specification

## Goal
Browser-only independent JavaScript phylogenetics; preserve cream/sage theme, no terminal/native installation/backend for users. Full legacy PHYLIP parity remains a long-term target, not a current claim.

## Current scope
All 35 PHYLIP-named entries have executable, documented JavaScript workflows and runnable examples. These are bounded subsets of the related methods: core distances/NJ/UPGMA; Sankoff/exhaustive and heuristic parsimony; compatibility/cliques; standard-code protein parsimony; JC69/Poisson-20 and restriction recognition-site likelihood; ordinary/clock least squares; independent Brownian likelihood/contrasts; gene-frequency distances; quartet pair-correlation invariants; threshold coding; resampling; consensus/RF; NNI exploration; rerooting and SVG plots.

Read docs/METHODS.md for exact objective functions, ancestral-state conventions, limits and omitted legacy functionality. Do not equate all entries being runnable with full PHYLIP compatibility.

## Acceptance evidence
- 476 numerical/parser/task/worker-protocol/jsdom tests pass locally.
- 47 real Chromium checks pass, including every example in a real Web Worker, cancellation, downloads, SVG rendering and 320–1440px overflow checks.
- CI runs both suites on Ubuntu/Node 22; baseline check passed (see docs/audit/COMMANDS.md).
- 18 independent scientific cases pass, including five original-PHYLIP comparisons; conventions and limits are recorded in docs/audit/. Firefox/WebKit remain untested.

## Quality bar
No placeholder results or silently substituted algorithms. Display exact models/search limits before Run. Keep all data in browser memory. Preserve signed NJ limbs, rooting caveats, reproducible seeds and correct axis units. Require inclusion of all-absent positions for unascertained restriction likelihood. Never call resampled datasets or clade frequency inferred confidence. Keep README factual and maintain tests alongside methods.
