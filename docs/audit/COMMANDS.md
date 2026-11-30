# Audit execution record

Environment: Linux, Node v22.22.3. Audit conducted on existing PR #4 branch; no merge. Native tools used only as development reference oracles. Final scientific/reference sources are pinned in VALIDATION.md.

| Command / check | Actual result |
|---|---|
| `gh pr diff 4` | Full starting 3,017-line diff inspected before remediation. |
| `gh pr checks 4` at starting head 2a4c8fa | Test check passed; [GitHub Actions job](https://github.com/singhamit30564-ux/Phoenix-1/actions/runs/46263467510/job/141348102608). This is **baseline**, not evidence for the remediation commit. |
| `node --test tests/reference.test.js` before fixes | 17 cases: 15 pass, 2 fail (split serine and tiny JC). Preserved expectations, repaired production code. |
| `node validation/run.cjs` after fixes | 18/18 independent cases pass; checked-in machine-readable ledger. |
| `npm test` final | 476 pass, 0 fail, 0 skipped (includes 18 independent cases, 10 focused regressions and worker/DOM coverage). |
| `npm run test:browser` final | 47 pass, 0 fail, 0 skipped; actual headless Chromium and Web Workers. |
| `npm run test:coverage` final | 476 pass; all instrumented files 99.50% lines, 97.24% branches, 99.61% functions. Core: analysis 99.74% lines/97.79% branches; advanced 99.81%/95.30%. Eval-loaded UI is not fully instrumented; DOM/browser tests provide separate evidence. |
| Firefox / WebKit executable probes | Playwright executable paths do not exist; neither browser executed. No Safari/Firefox coverage claimed. |

Browser coverage includes all 35 runnable examples, main UPGMA/NJ, cancellation, validation recovery, JSON/Newick/SVG downloads, hostile-label SVG XML parsing and 320/375/768/1440 px page overflow checks. Worker startup errors and a simulated 60-second timeout/retry are DOM integration tests (not a real 60-second browser run). Existing budgets remain enforced. No network analysis API or native end-user runtime was introduced.

One added browser test initially clicked an already-open details summary shut, hiding its download button; fixed the test interaction, then all 47 passed. An added CONTML reference initially supplied a trifurcating display to the binary-only Brownian kernel; changed its **input representation**, not the oracle, to the identical-distance bifurcating tree documented in VALIDATION.md. Final coverage and Node suites were rerun after that correction.

Run `git diff --check` for whitespace integrity. Remote checks for a new commit must be distinguished from the baseline job above; they may still be pending when the branch is pushed.
