# Maintenance prompt

Read README.md, docs/METHODS.md and the Kiro spec/design/requirements/tasks first.

The user prioritizes hackathon readiness and scientific quality, requires browser-only operation without terminal/native dependencies, and prefers independent JavaScript. Preserve the cream/sage theme and restrained writing. All 35 named workflows now execute defined subsets, but full PHYLIP parity is not achieved. Never advertise complete compatibility or invented functionality.

Keep algorithms in analysis.js/advanced.js and UI scope/examples in workflows.js. Add methods only with explicit objectives, assumptions, bounds and numerical fixtures. No native executables, remote analysis API or WASM without user agreement. Do not silently treat an approximation as a legacy method.

Preserve signed NJ limbs, correct rooting/axis units, pairwise missing-data semantics, explicit Dollo ancestor/gain accounting and restriction ascertainment caveats. Brownian continuous-trait likelihood integrates ancestral means with a flat measure; do not replace it with an arbitrary-root-dependent profile objective without redesign. Resampling datasets and clade frequencies are not inferred confidence.

Run npm test, npm run test:browser and npm run test:coverage. Current local evidence: 476 Node/DOM tests and 47 Chromium tests. Browser tests exercise real workers and downloads; jsdom tests use worker doubles. See docs/audit/ for 18 independent mathematical/reference cases and five original-PHYLIP comparisons. Full parity and Firefox/WebKit remain unverified. Baseline CI passed; distinguish new-head checks from baseline evidence. Add substantive fixtures, not test-count padding.

Maintain bounded workers, stale-result invalidation, draft retention, safe text/SVG escaping and direct-file work guards. Test mobile tree-rendering overflow. Document omissions and numerical optimizer limits honestly.

Audit protocol: preserve independent expected values and provenance in validation/scientific-cases.cjs and docs/audit/. Rebuild the ledger after numerical changes. DNACOMP maximizes compatible sites; never conflate that count with changes. Preserve two latent serine families, childwise likelihood scaling, roundtrip numeric precision and explicit nonfinite-export errors. Root-sensitive NNI is distinct from unrooted display-root suppression.
