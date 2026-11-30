# PR #4 scientific audit

## Baseline and inspection (before code changes)

- Audited PR head: `2a4c8fad91e7e51310ed29b1ad0f92fbad85abb1`; base `main`; PR remains open.
- Read the complete 3,017-line GitHub diff, including runtime code, tests, documentation, package lock and CI. No architecture replacement is planned.
- Runtime: `analysis.js` pure core + `advanced.js` extension, `worker.js` task boundary, `suite.js`/`workflows.js` lab, `app.js` tree builder, 35-entry `programs.js` catalog.
- Existing evidence: 446 Node/DOM cases, 44 Chromium cases. Many analytical fixtures exist, but there is no per-fixture provenance/results ledger; smoke examples are not numerical reference validation. Existing tests missed the defects below. Baseline GitHub Actions check for this head was observed passing.
- Authoritative manuals fetched from `phylipweb/phylip` at `2592b68dc8f2c94892ba115493772d1d9db9771e`. Original PHYLIP 3.697 archive is accessible at that revision (SHA-256 `9a26d8b08b8afea7f708509ef41df484003101eaf4beceb5cf7851eb940510c1`). Reference compilation/results will be recorded separately, not presumed.

## Confirmed defects and reproductions

| ID | Baseline reproduction | Defect / focused remedy |
|---|---|---|
| D1 | DNACOMP on a=AAA,b=AAC,c=CCA,d=CCC: JSON compatible=2, score=4; summary emphasizes “4 changes”. | Objective is maximizing compatible columns, not minimizing/reporting changes as the compatibility score. Add explicit objective/counts, diagnostic changes, and UI/export agreement tests. |
| D2 | All four `nniNeighbors(((a,c),(b,d)))` candidates have the **same** unrooted split ac\|bd. MOVE cannot reach the better ab\|cd quartet in one NNI. | Degree-two display root hides the central unrooted edge. Suppress it for unrooted NNI; retain rooted NNI for Dollo; report selected output score separately. |
| D3 | Fixed protein star (a,b,c), states F,S,N scores 2; independently enumerated sense-codon graph requires 3. N–W pair costs 2 instead of 3. | Serine's disconnected TC* and AG[TC] codon families were merged. Manual explicitly requires two serine states. Split ancestral serine states; observed S permits either. |
| D4 | JC69 on (a:1e-20,b:1e-20), observed A,C returns −Infinity, although the analytic probability is positive (~t/6 for total path t). | Cancellation in `1-exp(-x)`; use `expm1`, and scale each child multiplication to avoid multifurcation underflow. Audit motif transitions similarly. |
| D5 | Export (a:1e-8,b:1e-8) becomes zero-length branches; finite mismatch log L (~−20.21244) becomes −Infinity on reimport. | Fixed decimal rounding changes scientific results. Preserve nonexactly representable branch/matrix values while keeping exact short decimal formatting. |
| D6 | Brownian calculation on branches 1e308 serializes −Infinity as JSON null; finite but huge products may also overflow intermediate arithmetic. | Reject unsafe branch units, stabilize weighted variance/mean calculations, and reject nonfinite report numbers rather than emit null. |
| D7 | SEQBOOT catalog advertises permutation datasets; no permutation mode exists. | Correct catalog description; retain bootstrap/jackknife functionality. |
| D8 | Any unrooted result is described by the SVG accessibility label as “neighbor-joining”, including likelihood and OLS trees. | Use method-neutral unrooted wording. |

## Validation gaps, not confirmed equivalence claims

- DNAMOVE/MOVE/DOLMOVE are scoring/NNI subsets, not complete interactive PHYLIP programs.
- DNAINVAR pair-correlation residuals are not Lake/Cavender tests; FACTOR threshold coding is only a linear state-tree case; FITCH supports only unweighted OLS.
- JC69/Poisson-20 searches use bounded coordinate optimization; exact topology enumeration does not imply globally optimal numerical likelihood.
- CONTML's Brownian contrast objective needs independent multivariate-normal checks, not only comparison with its own contrasts routine.
- Restriction likelihood requires a known universe including all-absent sites; no ascertainment correction.
- Missing-state conventions, deletion states, ambiguity handling, RNG, rooting and legacy model coverage differ. A per-program compatibility matrix must distinguish documented subsets from independently verified kernels.
- Worker runtime failure/recovery, stale messages, timeout recovery, budget exhaustion and XML parsing require additional tests. Firefox/WebKit must be reported as unavailable unless actual binaries can be launched.

## Remediation evidence

See `VALIDATION.md`, `COMPATIBILITY.md`, `validation-results.json` and `COMMANDS.md` for fixture definitions, independent calculations, actual values, tolerances, source provenance and final execution results. Those documents distinguish local tests from full PHYLIP parity and remote CI results.

### Completed focused corrections

D1–D6: `advanced.js` now separates objective/counts, corrects unrooted versus rooted NNI and MOVE output metadata, splits latent serine families, stabilizes equal-rate and motif transitions/childwise scaling, and rejects unsafe Brownian/nonfinite numeric exports. D5 additionally fixes `analysis.js` Newick/matrix precision. D7: `programs.js` no longer advertises absent permutations. D8: `app.js` uses a method-neutral unrooted accessibility label. Theme, 35 workflow forms, workers/cancellation, validation, budgets and SVG export are retained. No native runtime or new dependency was added.

Final local evidence: 476 Node/DOM + 47 Chromium tests pass, 18 independent reference cases pass; see linked command record. No expected numerical result was weakened or existing test removed. Browser/DOM additions distinguish actual Chromium execution from simulated timeout/startup failures. Final review inspected the runtime patch and new test/evidence files for scope, unsupported claims, objective consistency, generated artifacts and whitespace.
