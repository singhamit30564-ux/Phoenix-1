# Independent scientific validation

## Reproduce

From the repository root, run `node validation/run.cjs` and `node --test tests/reference.test.js` (Node 22+). The first writes [validation-results.json](validation-results.json); the second asserts every case against its independent expectation. **18/18 pass.** Each ledger entry contains the mathematical definition, complete input, oracle derivation, independent expected result, actual result, tolerance, verdict, and what the case establishes/does not establish. Numerical tolerance is `tol × max(1, |expected|)`, checked componentwise; nonfinite actual results fail. Oracle functions never call Phoenix kernels to produce expected answers.

| Case | Independent evidence |
|---|---|
| R-FITCH-81 | All 81 binary/missing quartet patterns; direct exhaustive internal assignments and missing completions, not Fitch/Sankoff recursion. |
| R-DOLLO-81 | Same 81 patterns; direct event counting, virtual ancestor zero, at most one gain; gains **and** losses cost one. Not PHYLIP's loss-only reporting convention. |
| R-DNACOMP | Hand-computed compatible-column objective 2/3; four diagnostic parsimony changes. Original DNACOMP agrees on two compatible sites. |
| R-DNAPARS-PHYLIP | Four-tip single-change DNA alignment; original DNAPARS reports 1. |
| R-PROTPARS-SERINE | F/S/N star requires three codon-graph steps, not two. Original PROTPARS reports 3. |
| R-DNA-LIKELIHOOD | Direct summation of all four root states under JC69; no production pruning in oracle. |
| R-PROTEIN-LIKELIHOOD | Direct summation of all 20 root states under uniform Poisson-20. Not empirical PROML equivalence. |
| R-TINY-JC | Closed-form two-tip semigroup at positive 1e−20 lengths; expected −47.84346132910897. |
| R-BROWNIAN-GAUSSIAN | Anchor differences (2,4), covariance [[2,1],[1,3]], determinant 5, quadratic 28/5; normalized log density −5.442596022626395. Independent of contrasts implementation. |
| R-CONTML-PHYLIP | Original fixed-length CONTML reports −3.60472. After **explicit** Gaussian constant conversion Phoenix gives −3.60471895621705. Raw likelihood values are not equal. |
| R-PIC | Hand standardized contrasts −√2 and −3/√2.5; root 2.8, uncentered covariance 2.8. Original CONTRAST covariance 2.8000. |
| R-RESTRICTION-FULL-MOTIF | Enumerate all 16 two-base ancestral DNA words directly and sum exact independent-base transitions; compare mismatch-count compressed likelihood. Retains absence observations without ascertainment conditioning. |
| R-CLIQUE | Four-gamete enumeration gives maximum compatible set of size 1. |
| R-INVARIANTS | Hand pair correlations for six columns give residuals −8/81, 16/81, 8/27. Not Lake/Cavender tests. |
| R-FACTOR | Hand threshold encoding for linear ordered states; exact expected binary strings. |
| R-REROOT | Independent edge-path traversal verifies preserved patristic matrix, not rerooting the output twice as oracle. |
| R-ENUMERATION | Labeled tree counts (2n−5)!! unrooted and (2n−3)!! rooted. Does not establish completeness for every taxon count or optimal numerical branch lengths. |
| R-OLS-KKT | Distances ab=ac=1, bc=5: boundary limbs (0,2,2), SSE=3; hand KKT boundary solution. |

Additional regression tests cover two alternative unrooted quartet NNI splits, four five-tip neighbors, root-sensitive NNI, MOVE output-score agreement, N–W protein cost, 100-child JC scaling, branch/matrix precision, rejection of unsafe Brownian units, UI/download objective agreement, worker recovery/time budgets and SVG XML parsing. Existing analytical and format tests remain intact.

## Original PHYLIP reference provenance

Official repository: https://github.com/phylipweb/phylip at revision `2592b68dc8f2c94892ba115493772d1d9db9771e`.
Archive: `download/phylip-3.697.tar.gz`, SHA-256 `9a26d8b08b8afea7f708509ef41df484003101eaf4beceb5cf7851eb940510c1`.
Original C source was extracted **outside the repo**, built for development evidence only:

```sh
cd /tmp/phylip-3.697/src
make -B -f Makefile.unx CFLAGS='-O2 -fcommon' dnapars dnacomp protpars contrast contml
```

`-fcommon` accommodates old common-symbol definitions on modern GCC. [phylip-reference/](phylip-reference/) contains each exact infile, input commands, console transcript and outfile; CONTRAST and fixed CONTML also include intree. To repeat, run the corresponding original binary in a fresh directory with those inputs and feed commands.txt on stdin. Do not reuse existing outfile without handling the original overwrite prompt. No native source, binaries or native execution are shipped to end users.

For CONTML, PHYLIP's trifurcating unrooted `(a:1,b:1,c:2)` and Phoenix's required bifurcating display `((a:1,b:1):1,c:1)` have identical path distances. Original `contml.c:sumlikely` omits the constant `−(n−1)p ln(2π)/2`; Phoenix retains it. The ledger converts explicitly, never relabels the raw objective. An earlier CONTML search attempt produced only a header and was not used as evidence. The useful reference is the fixed-tree run with commands C/U/L/Y.

## Limits and unresolved validation

These small, diverse oracles validate specified kernels, not complete PHYLIP programs. No broad empirical-dataset equivalence, convergence study, full legacy option/model coverage, statistical calibration, biological adequacy or global numerical optimum is established. Exact topology enumeration plus bounded coordinate branch fitting is not globally optimized ML. Heuristic searches use fixed insertion order and NNI and can get stuck. Dollo uses a fixed ancestor and event-count convention. Missing/ambiguous states are missing sets, not fractional observations; multi-state ambiguity and explicit deletion-state models are absent. Arbitrary-root display is not biological rooting.

Protein standard-code parsimony now preserves both serine families; alternate codes remain absent. DNA likelihood is JC69; protein likelihood is equal-frequency/equal-rate Poisson-20, not JTT/PMB/PAM. Restriction likelihood is unascertained; it requires a known universe including all-absent columns. Brownian is a fixed-rate independent-trait integrated-mean model, with branch units >1e100 rejected and nonfinite reports blocked; it is not full gene-frequency CONTML. FACTOR is linear threshold coding. DNAINVAR implements pair-correlation residuals, not legacy tests. See [COMPATIBILITY.md](COMPATIBILITY.md) and [../METHODS.md](../METHODS.md).
