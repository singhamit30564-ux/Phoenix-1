# Design

## Interface
Keep sage/cream/forest colors, serif hero emphasis, numbered cards and restrained copy. The browser lab has a search/category list and per-workflow form with scope, example, input, typed options and outputs. Available entries are explicitly labeled JS SUBSET. SVG output has an image preview and standalone download. Tree inference/consensus/edit outputs use a branch-aware view; SVG plot exports are explicitly depth-based.

## Modules
- analysis.js: core UMD parsers, distances, NJ/UPGMA, consensus/RF, resampling and task dispatch.
- advanced.js: independent parsimony, likelihood, trait, compatibility, plotting and editing methods; registers one extension task runner with the core.
- programs.js: shared 35-entry capability catalog.
- workflows.js: typed extended forms, scientific scope and deterministic examples.
- app.js: main alignment/tree UI and reusable SVG rendering.
- suite.js: workflow drafts, examples, typed controls, workers and downloads.
- worker.js: loads core/advanced modules, returns plain task-result or error objects.

No native bridge, WASM or analysis network API. Runtime is static and dependency-free. npm packages are development-only.

## Method architecture
Parsimony uses Sankoff with model-specific costs and a gain-budget DP for Dollo. Exact searches enumerate rooted/unrooted binary trees; heuristic searches use stepwise insertion + NNI. Likelihood uses scaled pruning, pattern grouping and bounded coordinate optimization. Restriction-state transitions convolve independent JC69 motif mismatch distributions; no ascertainment correction. Brownian contrast likelihood integrates root means under a flat measure, keeping display-root invariance. All specifics are in docs/METHODS.md.

## Execution/resource lifecycle
Hosted analyses use fresh workers, terminated on completion, cancellation, invalidating changes or 60 seconds. Direct-file fallback is synchronous and restricted by text size plus search-specific limits. Parsers and searches enforce independent dimension budgets. Output previews truncate but downloads preserve content. Drafts/results are memory-only. Main builder and lab can run independently.

## Verification
Node tests cover analytical fixtures, dynamic programming, exact topology counts, optimization invariants, parser errors, resampling and jsdom integration. Separate real Chromium tests use actual workers, downloads and viewport checks. A self-contained test HTTP server serves only runtime assets. CI is configured for Linux/Node 22. Numerical parity with PHYLIP and browser coverage beyond Chromium are not established. Node source coverage does not instrument evaluated DOM scripts completely; real-browser tests provide a separate check.
