# Resume: SAC 2020 ECC2K-130 port

## Goal
Move the useful, independently checked Rust SAC 2020 ECC2K-130 work from aburan28/certicom-ecc-challenges PR #1 into aburan28/cryptanalysis PR #4. Integrate with the existing suite instead of replacing its stronger implementations. No public-target DLP or speedup is claimed.

## Lead / hypothesis
The standalone crate's cofactor-projected normal-weight-two factor base is distinct from the destination's subgroup-filtered fixed profile: 32 signed Frobenius columns and 8384 subgroup points versus 14 columns and 3668 points. Check this through the native suite factor-base builder.

## Spec
Source: /workspace/scratch/certicom-ecc-challenges/ecc-oracle-rust, especially SAC2020.md and sac2020_normal_basis.jsonl. Destination: suite/src/cryptanalysis/ecc2k130_index_calculus.rs and existing suite/docs/ic/FIXED_PARAMETERS.md. Deterministic exact-parameter control; no random seeds, new performance claim, or benchmark admission. PR #4 is the draft tracking record.

## State
Branch codex/sac2020-ecc2k130-port-20261221 is based on origin/main. Tracking line in docs/ACTIVE.md and draft PR #4 are pushed. Existing suite has Semaev, descent, Groebner, Frobenius orbit, and normal-basis machinery. The projected_hamming_weight_two_factor_base, the 32-column/8384-point exact test, the native binary S6 resultant, and both toy and exact ECC2K-130 S6 group-witness controls passed. Source crate separately recorded those properties, but its claims remain unverified under this repo's PCC rules. Repository-wide clippy fails on 33 unrelated existing diagnostics; draft PR remains blocked on that gate.

## Next steps
The code and gate record are pushed to PR #4, and the misplaced source PR is closed with a pointer. The projected weight-two base has a rigorous five-summand uniform-target coverage ceiling below 6.09e-20, so seek a substantially wider base with an affordable coordinate-input decomposition oracle. Resolve the repository-wide clippy baseline before marking this PR ready. No merge while the gate fails.

## Runs in flight
None. Passed: cargo test --release --lib projected_weight_two_base_matches_independent_reference; cargo test --release --lib five_slot_s6_descent_matches_group_witness_and_direct_truth_table; cargo test --release --lib s6_exact_ecc2k130_group_witness; cargo build --release --bin ca-icx. Full workspace cargo fmt --all --check found widespread preexisting drift; touched Rust files pass rustfmt --check. Required clippy command fails on 33 unrelated existing warnings, none in changed files.

## Stop and success conditions
Success: destination suite contains the nonduplicate projected factor-base path, its exact controls pass, the source techniques are mapped to native capabilities or recorded as inapplicable, documentation and PR are accurate, and the destination PR is merged or explicitly blocked. No ECC2K-130 solve is implied. Stop on a concrete authorization or infrastructure blocker after reasonable alternatives.

## Open questions
The projected base reproduces the independent 32/8384 count using the suite's checkpoint normal basis. Challenge-scale five-term relation yield and a cheaper decomposition oracle remain open. The existing repository clippy baseline blocks a ready PR under the project rules.

## Current continuation
The projected weight-two base's five-sum uniform-target coverage is bounded by 8384^5/N < 6.09e-20; this was added to the existing problem record and PR #4 at commit 7e6c040e2. The misplaced source PR is closed. A new exact n=131 invariant-factor representation and small-base unit test uncovered that `kernel_basis_of` truncates both images and preimages to u64. The first release test failed when the small base returned None. An uncommitted full-width BigUint elimination branch now fixes that path. Next run: `cd suite && cargo test --release --lib exact_field_invariant_factor_degrees_and_small_base` after checkpoint push and gate. This is a deterministic correctness control, no performance or public-log claim.

The first rerun passed after the BigUint fix. The test now additionally checks that the small invariant base has no prime-subgroup points and that the degree-130 factor yields a 130-dimensional trace-zero kernel. Rerun this strengthened test after checkpoint push and gate before committing.

The strengthened exact-field test passed (0.05s test after release build). The degree-one base contains no prime-subgroup points; the other invariant factor has degree 130. Update the existing problem record and PR, run required build and clippy gate, then commit and push. Do not claim a usable relation oracle.

The latest `ca-icx` release build passed. Required clippy still fails on the same 33 existing diagnostics, with none in the two touched Rust modules; touched-file rustfmt and diff whitespace checks pass. Commit and push the exact-field invariant-factor fix to draft PR #4 and update its body. The no-yield result applies to the linearized invariant factors, not to arbitrary nonlinear Frobenius-invariant bases.

## SAT-domain continuation
The exact invariant-factor fix is pushed at 50c6aa7a6 in draft PR #4. Inspection of `sat_decompose_union_s4` found that it truncated every allowed 131-bit abscissa to its low u64 before building the SAT domain. The generic m>=4 polynomial-reuse path returns None for n>64 and previously reported default stats, not exhaustion. Uncommitted Rust changes add a BigUint domain trie for the S4 explicit-orbit path, set `exhausted` for unsupported system construction, and test collisions above bit 63. Next run: `cd suite && cargo test --release --lib wide_domain_trie_distinguishes_high_coordinate_bits` after checkpoint push and gate. This is a correctness test only; it does not establish that full exact S4 encoding is affordable or that m=5 is supported.

The new wide-domain test passed, as did the existing small-domain trie test. Next: release binary build, check lint for changed-file diagnostics, then push the SAT correction to draft PR #4. The exact m>=4 polynomial-reuse path remains unavailable because it rejects n>64; no exact five-term relation yield or public scalar is claimed.

The latest `ca-icx` release build passed. Required clippy still reports the same 33 existing warnings outside changed files. Commit and push the full-width S4 SAT domain correction, update PR #4, then seek a scalable exact five-term coordinate-input evaluator. No challenge solve or speed claim is supported.

## Weight-three continuation
The SAT domain fix is pushed at 80b2d32f4 in draft PR #4. An uncommitted native exact-curve census now enumerates normal-basis x-orbits of weight <=3, cofactor-projects each curve lift, and counts distinct projected signed Frobenius columns and points without materializing the full base. The independent source control reports 2,862 candidate x-orbits, 1,392 signed columns, and 364,704 projected subgroup points. Next run after checkpoint push and gate: `cd suite && cargo test --release --lib projected_weight_three_census_matches_independent_reference`. This is a deterministic correctness control; five-sum coverage remains bounded well below one for uniform targets and no relation query is claimed.

First release test failed: native candidate count 2,861 versus 2,862 because the zero-coordinate orbit was missing from the new weight-three enumeration. Added that orbit; rerun the same exact census test after checkpoint push and gate. No result is accepted until all three counts match.

Corrected release test passed: 2,862 candidate x-orbits, 1,392 signed projected columns, 364,704 projected subgroup points (0.64s test after release compile). Deterministic counting gives five-sum coverage <= 364704^5/N < 9.49e-12 for uniform targets; at least 58,421,660 base points are needed before the five-sum counting ceiling reaches one. Record this limit in existing docs, run `cargo build --release --bin ca-icx` and the required clippy gate, then commit/push to draft PR #4. No five-term oracle or challenge scalar is claimed.

The latest `ca-icx` release build passed. Clippy still fails on the same 33 existing diagnostics, none in the changed census module; touched-file rustfmt and diff whitespace checks pass. Commit and push the census and bounded negative result to draft PR #4. No speed or challenge-solve claim.

## Projected-membership continuation
The weight-three census and its negative coverage bound are pushed at 3bb24cfbc in draft PR #4. New uncommitted code implements coordinate-input projected normal-weight membership: invert [4] on the prime subgroup and test all four preimages obtained by adding E(F2)=ker[4] against the normal-basis weight predicate. A deterministic unit test compares every signed weight-two orbit representative against the materialized base, checks the public Q is outside weights two and three, and checks a projected weight-three seed. Next run after checkpoint push and gate: `cd suite && cargo test --release --lib projected_low_weight_membership_matches_materialized_orbits`. The preimage method removes explicit storage for membership queries but does not itself find five-point decompositions or improve the five-sum coverage ceilings.

The projected-membership release test passed (0.24s test after release build). Update existing docs with the exact query operations and limits, run `cargo build --release --bin ca-icx` plus the required clippy gate, then push to draft PR #4. No relation yield, speedup, or challenge scalar is claimed.

The latest `ca-icx` release build passed. Clippy still fails on the same 33 diagnostics outside the changed module. Commit/push the membership predicate to PR #4. The inverse-cofactor check costs scalar multiplications and tests membership of an already given point; it does not make the normal-weight condition cheap to impose inside a Semaev witness search.

## Rational-doubling continuation
The coordinate-input membership implementation is pushed at 84824be12 in draft PR #4. Sampled GitHub Actions jobs on PR #4 and unrelated PR #3 fail before any runner is assigned (empty `runner_name` and `steps`), separately from the local 33-warning clippy baseline; cause is not visible with current Actions permissions. A native `cofactor_four_abscissa` now composes `x([2]P)=x(P)^2+b/x(P)^2` twice, so factor-base construction and census avoid scalar multiplication when projecting lifted x candidates. Uncommitted code tests the formula against exact curve `[4]` group multiplication and reuses it in weight-two construction and weight-three census. Next run after checkpoint push/gate: `cd suite && cargo test --release --lib cofactor_four_abscissa_matches_exact_group_doubling`, followed by the two existing projected-count tests. This is a correctness and construction-cost improvement, not a five-sum relation oracle or measured speedup.

All three focused release tests passed: rational x([4]) versus exact group doubling, weight-two base census, and weight-three projected census. Document the algebraic construction and separate CI infrastructure blocker, then run the release binary build and clippy gate before pushing to draft PR #4. This does not reduce five-sum witness search complexity.

The latest `ca-icx` release build passed. Required clippy still fails on the same 33 diagnostics outside the changed ECC2K module. Commit and push the rational construction to draft PR #4, update its body with exact scope, and leave the challenge-solving goal active. The next mathematical obligation remains a scalable five-point decomposition oracle for a base with sufficient ordinary-target coverage.

## Weight-four counting continuation
The rational x([4]) construction is pushed at 7742341e8 in draft PR #4. Exact integer arithmetic gives `M=sum_{j=0}^4 C(131,j)=12,091,432` candidate normal-basis abscissae; each has at most two curve lifts and projection cannot increase the count. Any projected weight<=4 base therefore has B<=24,182,864 points, and five-sum uniform-target coverage is <=B^5/N<0.01216 even with distinct sums. This is a deterministic upper bound for this base family and arity, not a global ECDLP obstruction. Record inline in existing problem file and PR; no new benchmark or standalone gate.

## Wide S3 circuit continuation
The active goal is now exact ECC2K-130 ordinary-target relation finding. The existing S3 descent accepts a linear subspace, whereas the cofactor-projected Frobenius base is an explicit orbit union. Uncommitted Rust adds `binary_semaev_s3_circuit.rs`: a full-width SAT Boolean circuit for S3 with two exact finite abscissa domains, sharing the existing high-bit-preserving trie. Its current control uses deterministic two distinct high-bit abscissae from the exact projected weight-two base, sets x3 from their group sum, and checks SAT, direct S3, and exact group addition. A perturbed x3 must be UNSAT. This is a constructed-witness correctness control, not an ordinary-target yield or speed claim; there are no randomized seeds or challenge-scalar inputs. The exact next command after checkpoint push and gate is `cd suite && cargo test --release --lib binary_semaev_s3_circuit::tests::exact_curve_constructed_pair_and_negative_coordinate -- --nocapture`. Then run formatting, release binary build, and the required clippy gate. If the circuit is too large or fails correctness, retain the error and fix or reject it before updating draft PR #4. No experiment or benchmark is running.

The exact release test passed with Rust 1.88.0, 1 test passed, 4223 filtered out. Rust 1.87.0 could not build the current lockfile because `sha2@0.11.3` requires 1.88.0. The deterministic test completed in 0.23 s after a long first release compile; that is not a query benchmark. The new Rust file was formatted, and the fixed-parameter guide and existing problem record now distinguish this encoding control from ordinary-target yield. Next commands after a fresh checkpoint push/gate: `cd suite && cargo build --release --bin ca-icx`, then `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`. Record any baseline lint diagnostics separately. No run is in flight.
