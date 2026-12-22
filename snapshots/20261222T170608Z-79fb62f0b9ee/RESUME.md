# Resume: fixed-six implicit hashed factor bases

## Goal
Test whether an explicit classical routine can replace PR #354's conditional six-summand decomposition oracle for cold single-target ordinary prime-field ECDLP. This cycle screens independent affine-hashed implicit factor bases and the strongest direct 3+3 table fallback. A Boolean tensor contractor is an external unverified premise.

## Lead / hypothesis
Akshima et al. (2026), opencryptology.org/2026/3187.pdf, prove hashed-base coverage and condition a subexponential reduction on OpenAI's Theorem D.1. Test finite fixed-six coverage and direct fallback cost on four new prime-field curves. The direct fallback has Θ(N^3) setup and space with N≈r^(1/6), hence Θ(r^(1/2)) before linear algebra.

## Spec
Operative protocol research/prime_m6_hashed_btn_20261222/PROTOCOL.md, pre-outcome corrected manifest SEED_MANIFEST_v2.txt, hash-prime-selection.json. Branch codex/prime-m6-hashed-btn-20261222, worktree /Users/adamburan/.codex/worktrees/prime-m6-hashed-btn/cryptanalysis, draft PR https://github.com/isogeny-labs/cryptanalysis/pull/3328, Conductor T-14144 and T-14145. p panel 2027, 8087, 32003, and untouched 131111. Public seeds only; Q is coordinate-only and outside all bases.

## State
Curve selection frozen at 196711c0e1; raw candidate lists and FactorDB trail selected r=2069,7951,31907,131267. Counted Rust screen committed and pushed at 0c5f0290d7; direct rustc tests pass. Development candidate runs for p=2027,8087,32003 completed under benchrec record 20261222T1652Z-m6-hashed-direct-development.json; hashes are in candidate-output-freeze.json. First audit record 20261222T1655Z invalid: exact support passed p=2027, but three-way rho exhausted 64 restarts at p=8087. Second rho control failed from negation fruitless two-cycles and is preserved invalid. Signed-point 16-jump rho with negation-aware collision comparison committed at HEAD; third audit record 20261222T1659Z closed measured after three same-Q rho log recoveries; exact support verified every candidate query. Development decision and negative ledger frozen in DEV_DECISION.md and NEGATIVE_RESULTS.md; candidate outputs remain frozen; holdout candidate p=131111 run and frozen in holdout-output-freeze.json; audit record 20261222T1706Z-m6-hashed-holdout-audit.json open. Full suite build fails from missing unrelated fixtures in sparse checkout. Curve-selection retry benchmark record closed; first shell-quoting attempt preserved invalid.

## Next steps
1. Commit Rust curve enumerator; direct compile/test with rustc.
2. Push checkpoint and gate before run; enumerate 256 nonsingular candidates per p to raw TSV; FactorDB lookup of each order until first P excluding r=p,p+1; save trail and commit before relations.
3. Implement Fp-counted inverse-hash bases and 3+3 query in Rust; freeze code/output; independent exact support audit and matched same-Q cold rho; development decision before holdout.
4. Close bench.record/v1, progress report, report/SVG/PDF, negative ledger, research gate, push and update PR #3328.

## Runs in flight
None. No curve, relation, audit, or rho run has started.

## Stop and success conditions
No planted scalar, extension field, anomalous/supersingular curve, synthetic oracle, or batch amortization. Count setup, failed attempts, roots, Fp M/S/A/I, hash work, memory, LA and descent boundary. Four fields only; no exponent extrapolation. Preserve failed seeds and branches. Direct fallback may be scoped negative; unimplemented BTN premise remains inconclusive. A cold cube-root claim needs explicit contractor, runtime proof, sparse LA bound and matched growing-size natural targets.
