# Phoenix

Browser-only phylogenetics in JavaScript. Load an alignment, infer a tree, explore alternative methods and download your results. No backend, native PHYLIP installation or terminal is needed to use the app.

Open `index.html` for small analyses, or publish the folder on a static host such as GitHub Pages for cancellable Web Worker execution. No runtime build step or package installation. Google Fonts is optional; local font fallbacks are provided.

## Workflows

All **35 PHYLIP-named workflows** now have runnable examples and independent JavaScript implementations. Each implements a **defined subset**, not every PHYLIP model, menu or search strategy. Read the scope shown above each editor before using your own data.

| Area | Workflows | Implemented scope |
| --- | --- | --- |
| DNA/protein distances | `dnadist`, `protdist` | DNA p/JC69/K2P; protein p/Poisson. |
| Distance trees | `neighbor`, `fitch`, `kitsch` | NJ/UPGMA; nonnegative ordinary least squares, with or without a clock. |
| DNA likelihood | `dnaml`, `dnamlk` | JC69 pruning, exhaustive small-topology search, bounded branch optimization; optional clock. |
| Protein likelihood | `proml`, `promlk` | Equal-frequency Poisson-20, bounded topology/branch search; optional clock. No empirical matrices. |
| DNA parsimony/compatibility | `dnapars`, `dnapenny`, `dnacomp` | Sankoff scoring; exhaustive or stepwise/NNI search; maximum homoplasy-free character objective. |
| Protein parsimony | `protpars` | Standard genetic-code adjacency with shortest nonsynonymous costs; exhaustive search. |
| Discrete traits | `pars`, `mix`, `penny`, `dollop`, `dolpenny` | Unordered/ordered traits, irreversible binary gains, single-gain Dollo; explicit ancestral-state assumptions. |
| Restriction sites | `restdist`, `restml` | Shared-site distance approximation; hidden-mismatch JC69 recognition-site likelihood for a known site universe. |
| Continuous/frequency data | `contml`, `contrast`, `gendist` | Independent Brownian contrast likelihood, standardized independent contrasts; single-locus Nei/chord/Reynolds distances. |
| Invariants/compatibility | `dnainvar`, `clique` | JC69 quartet pair-correlation residuals; maximum pairwise-compatible binary-character subset. |
| Data utilities | `factor`, `seqboot` | Ordered threshold coding; seeded column bootstrap/jackknife datasets. |
| Tree comparison | `consense`, `treedist` | Rooted strict/majority consensus; rooted/unrooted Robinson–Foulds distance. |
| Topology exploration | `dnamove`, `move`, `dolmove` | Score supplied trees, inspect neighboring NNI scores, take one improving move. |
| Editing/plotting | `retree`, `drawgram`, `drawtree` | Ladderize, remove lengths, outgroup-reroot; rectangular/radial SVG topology diagrams. |

**Not full PHYLIP parity:** no alternate genetic codes, empirical protein matrices, gamma rates, general substitution-model fitting, PHYLIP-compatible RNG, full branch-and-bound implementation, terminal emulation or exhaustive legacy menu coverage. Numerical searches are bounded; optimality is not guaranteed for branch optimization or heuristic topology search. See [methods and limits](docs/METHODS.md).

## Use

1. Start with the aligned-DNA tree builder, or select a workflow in the browser lab.
2. Load its example. The editor label and scope explain the required format and assumptions.
3. Set typed options and run. Hosted analyses use a disposable worker, with cancellation and a 60-second timeout.
4. Inspect the result, tree or SVG, then download the output files.

Distance output can be copied into `neighbor`, `fitch` or `kitsch`. Semicolon-terminated tree outputs can be combined for `consense` or `treedist`. JSON-based contrast/topology tools include ready-to-run examples with separate `tree` and `data` text fields.

Draft inputs/options are retained per workflow in memory. Editing input invalidates stale results. Reloading clears the session; downloads are the only persistent run record. There is no alignment step, automatic pipeline chaining or bootstrap branch-support inference.

## Input and resource limits

- Aligned FASTA or **sequential** PHYLIP: 2–100 unique taxa, equal nonempty lengths, ≤100,000 sites. Classic ten-column or relaxed PHYLIP names accepted; wrapped continuation lines must be single sequence tokens. No interleaved PHYLIP.
- DNA uses A/C/G/T; N, `?`, `-` are excluded pairwise. Protein ambiguity X/B/Z/J, `?`, `-` is treated as missing. Unsupported symbols and undefined distance corrections are rejected.
- Matrices must be full, finite, square, symmetric and nonnegative with zero diagonals. Export requires whitespace-free taxon names; names are never silently changed.
- Newick supports quoted labels, comments, multifurcations, signed/scientific lengths. Up to 100 taxa/tree and 1,000 trees; RF comparisons ≤100 trees. Individual methods may require binary trees or positive lengths.
- Exact topology search is deliberately small: ordinary parsimony ≤7 taxa, rooted irreversible/Dollo ≤6, protein parsimony ≤6; likelihood ≤5 without a clock/≤4 with a clock. Additional method-specific limits appear in the UI and [methods](docs/METHODS.md).
- Inputs/uploads ≤2 MiB; resampling output ≤five million estimated characters. Previews truncate at 50,000 characters; downloads retain full output.

Direct-file mode uses a bounded synchronous fallback because browsers usually block file-based workers. It cannot cancel a running computation. Larger, combinatorial and longer resampling jobs require the static-hosted version; they still run entirely on the user's device.

## Privacy and interpretation

No sequence uploads, remote analysis API or telemetry. Page assets and optional web fonts still use the network. NJ is unrooted; its display root is arbitrary, and negative limbs are preserved. UPGMA assumes a molecular clock. Rooted consensus requires meaningful, consistent rooting. Resampled datasets and consensus frequencies are **not** inferred statistical confidence.

Restriction likelihood is **unascertained**: it requires a known site universe including all-absent columns. It is not appropriate for observed-only restriction-site matrices. These independent implementations are exploratory, not clinically validated.

## Development and verification

Node.js 22+ is for development only:

```sh
npm ci
npm test                 # 476 numerical, parser, task, worker-protocol and DOM tests
npm run test:browser     # 47 real Chromium checks, including every workflow in a Web Worker
npm run test:coverage
```

The bundled test browser targets Linux; browser dependencies stay in `node_modules`, never in runtime assets. GitHub Actions is configured to run both suites on Ubuntu. The baseline PR check passed remotely; see [audit execution evidence](docs/audit/COMMANDS.md) for the exact head and local remediation results.

**523 tests pass locally.** Tests include analytical likelihood/distance fixtures, additive-tree reconstruction, topology counts, parsimony/contrast formulas, restriction-transition semigroup checks, resampling invariants, format failures, cancellation, downloads and mobile overflow checks. Browser tests use real Chromium/workers; DOM tests use jsdom. Firefox/WebKit remain untested here. Eighteen independent scientific cases, including five original-PHYLIP comparisons with explicitly scoped conventions, are recorded in the [validation ledger](docs/audit/VALIDATION.md); this is not full program parity. Test count alone is not proof of scientific equivalence.

## Scientific audit

[Audit and confirmed fixes](docs/audit/PR4-AUDIT.md) · [independent reference evidence](docs/audit/VALIDATION.md) · [35-program compatibility matrix](docs/audit/COMPATIBILITY.md). Rebuild the machine-readable ledger with `node validation/run.cjs`. DNACOMP reports compatible sites as its maximized objective; parsimony changes are diagnostic only. Search/optimizer and model limits remain explicit.

## Source map

`analysis.js`: core formats, distances, trees and resampling. `advanced.js`: extended search, likelihood and trait algorithms. `worker.js`: computation worker. `app.js`: tree builder/SVG view. `programs.js`, `workflows.js`, `suite.js`: catalog, examples, forms and outputs. `.kiro/`: specification, design and implementation status.

## Attribution

Inspired by [PHYLIP](https://phylipweb.github.io/phylip/), created by Joseph Felsenstein. Phoenix is independent, does not incorporate PHYLIP source code, and is not affiliated with or endorsed by PHYLIP. See `LICENSE`.
