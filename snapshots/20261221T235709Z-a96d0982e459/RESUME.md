# Resume: flat-base six-point addition-chain screen

## Goal
Test whether a full-point affine six-summand addition-chain presentation supplies an explicit cold single-target prime-field decomposition routine below rho, under the user's strict goal. This local cycle only screens the proposed bounded-degree sparse Macaulay shortcut. Draft PR: https://github.com/isogeny-labs/cryptanalysis/pull/3239. Worktree: /Users/adamburan/.codex/worktrees/prime-m6-addition-chain/cryptanalysis. Conductor task T-14063.

## Lead / hypothesis
Auxiliary intermediate point and slope variables keep all group-addition equations quadratic, so perhaps a degree-3 or degree-4 elimination reveals a flat-base relation. The falsifier is that flat-base membership has degree N and is absent at any Macaulay cap D<N. The generic addition fiber without membership has dimension five, so such truncation cannot isolate a finite base relation.

## Spec
Frozen protocol: research/prime_m6_addition_chain_20261221/PROTOCOL.md at commit a96d0982e4. Reused four public toy curves from cryptanalysis PR #3238; FactorDB P status checked again 2026-12-21 UTC. Rust harness: suite/examples/prime_m6_addition_chain_gate.rs. Its rank measurement is at D=3 on the generic affine chart, including all 30 variables. No randomness or secret target scalar is used. The fourth rung is an untouched code holdout until one complete run.

## State
Branch and draft PR pushed. Protocol frozen. Rust harness written but not yet tested or run. Previous 3+3/Plucker evidence remains in PR #3238 and is not copied as a new attack claim. Global benchrec gate has 3183 historical missing-artifact failures in the sparse checkout, unrelated to this new record. No PCC claim or performance result exists yet.

## Next steps
Run `rustc --edition=2021 --test suite/examples/prime_m6_addition_chain_gate.rs -o /tmp/prime_m6_chain_test` and execute the tests. Run `rustc --edition=2021 -O suite/examples/prime_m6_addition_chain_gate.rs -o /tmp/prime_m6_chain_gate`, then the binary under a benchmark record and save CSV. Verify row count, exact modular rank with an independent small-case control, and inspect all four rungs. Write the scoped negative ledger and report if the frozen falsifier holds. Push result to PR, run repository checks, leave a draft if evidence remains incomplete.

## Runs in flight
None.

## Stop and success conditions
No claim of a cube-root ECDLP solver without a terminating explicit relation backend, full cost/memory accounting, and cold held-out log recovery versus matched rho. For this component, success means exact D=3 sparse rank and Fp operation ledger on all four rungs, with the D<N input-degree obstruction correctly scoped. Stop the component and preserve a negative if D=3 cannot access flat-base constraints. Censor resource failures, never equate them with mathematical failure.

## Open questions
Whether an implicit full-degree sparse solver, multihomogeneous order, or different factor-base encoding can exploit the chain at cost below rho is untested. Exceptional addition branches and root recovery must be covered before a full solver claim.
