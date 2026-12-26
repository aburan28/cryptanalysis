# Resume: fixed-six implicit hashed factor bases

## Goal
Test whether an explicit classical routine can replace PR #354's conditional six-summand decomposition oracle for cold single-target ordinary prime-field ECDLP. This cycle screens independent affine-hashed implicit factor bases and the strongest direct 3+3 table fallback. A Boolean tensor contractor is an external unverified premise.

## Lead / hypothesis
Akshima et al. (2026), opencryptology.org/2026/3187.pdf, prove hashed-base coverage and condition a subexponential reduction on OpenAI's Theorem D.1. Test finite fixed-six coverage and direct fallback cost on four new prime-field curves. The direct fallback has Θ(N^3) setup and space with N≈r^(1/6), hence Θ(r^(1/2)) before linear algebra.

## Spec
Operative protocol research/prime_m6_hashed_btn_20261222/PROTOCOL.md, pre-outcome corrected manifest SEED_MANIFEST_v2.txt, hash-prime-selection.json. Branch codex/prime-m6-hashed-btn-20261222, worktree /Users/adamburan/.codex/worktrees/prime-m6-hashed-btn/cryptanalysis, draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3328, Conductor T-14144 and T-14145. p panel 2027, 8087, 32003, and untouched 131111. Public seeds only; Q is coordinate-only and outside all bases.

## State
Branch codex/prime-m6-hashed-btn-20261222, draft PR #3328. Protocol and v2 public seed manifest frozen before curve outcomes; curve selection and FactorDB trail frozen before relation trials. Development candidate outputs committed before audit, development decision commit 07bd84e4ea before holdout, holdout candidate commit 79fb62f0b9 before audit. Four exact-support audits and same-Q cold rho log recoveries completed. Best favorable direct/rho ratios: 2.781, 6.110, 5.084, 4.579 (last p=131111 holdout). Negative result is scoped to explicit direct 3+3 fallback, with asymptotic Theta(r^(2/3)/p_rel) relation-query work; BTN premise inconclusive. All records closed, including two invalid rho controls and invalid first shell attempt. Development and holdout candidate/audit TSVs replay byte identically. Final REPORT.md/PDF/SVG and NEGATIVE_RESULTS.md are ready; latest material still needs commit/push and PR body update. Focused rustc 4 tests pass. Full suite build attempted but fails on missing unrelated fixture paths in sparse checkout; global benchrec gate cannot inspect omitted historical raw artifacts. Research prepush gate passes.

## Next steps
1. Stage only this cycle's final report, metrics, holdout raw files, replay files, closed records and regenerated benchmarks/progress. Run PCC prose lint, focused rustc tests, lab parity and research prepush gate; commit and push. Check changed records for errors; global benchrec gate is blocked by sparse checkout's absent historical raw artifacts.
2. Update draft PR #3328 body with exact scope, ratios, citations and limitations. Inspect CI, fix failures attributable to this branch; mark ready and enable auto-merge only if repository gates pass. Keep PR tracking spaced at about 50 minutes.
3. For the standing ECDLP goal, design a distinct next mechanism after this negative ledger, pre-register natural targets and cold matched rho, then build a minimal cost/yield screen before solver plumbing.

## Runs in flight
None. Curve selection, development, holdout, audits and deterministic replays are complete; all benchmark records are closed.

## Stop and success conditions
No planted scalar, extension field, anomalous/supersingular curve, synthetic oracle, or batch amortization. Count setup, failed attempts, roots, Fp M/S/A/I, hash work, memory, LA and descent boundary. Four fields only; no exponent extrapolation. Preserve failed seeds and branches. Direct fallback may be scoped negative; unimplemented BTN premise remains inconclusive. A cold cube-root claim needs explicit contractor, runtime proof, sparse LA bound and matched growing-size natural targets.
