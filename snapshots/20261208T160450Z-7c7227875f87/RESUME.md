# Resume: P-224 translated Kummer replay

## Goal
Turn the unlabelled P-224 Tian divisor pairs into the actual destination bridge: recover the signed level-2/Kummer marking on the retained fixture lattice, then continue toward the generic Tian lift, selected kernel, transpose, and an executable proof of `pi^dagger*pi=[3]`. This finite replay remains producer-unverified and establishes no DLP speedup.

## Lead / hypothesis
The committed anchored sign atlas freezes 23 edges `X --A--> Y`. For each raw Tian candidate `T` over `X`, exact Khuri--Makdisi addition and comparison against both Tian signs over `Y` realizes `K(T+A)=K(pi(Y))`. The hypothesis is that exactly one candidate matches on every edge, namely the frozen selected source sign, and that the translated class is the selected neighbor sign. Three frozen mutations must fail for arithmetic reasons. This is finite actual destination arithmetic, not a generic two-lift theorem or rational formula.

## Spec
`experiments/nist-333-transfer-20261120/P224_TRANSLATED_KUMMER_REPLAY_PROTOCOL.md`, frozen in commit `2392b9ce1`. Producer and tests are in commit `7c7227875`: `src/p224_translated_kummer_replay.py` and `tests/test_p224_translated_kummer_replay.py`. Branch `codex/nist-p224-generic-signed-chart-20261208`; draft PR #2519 stacked on #2515.

## State
The protocol, producer, and tests are committed and pushed. Static compilation and the pure decision-helper smoke test pass. The producer reconstructs the 46 raw Tian source candidates and both neighbor signs from hash-bound artifacts, runs 46 fixture translations plus 6 mutation translations with six fork workers, and writes restart-safe operational cache entries under the untracked `runs/translated-kummer/local-cache`. No translated replay artifact exists yet. Predecessor anchored certificate SHA-256: `97206914c3124b7708100108f5c1f20238ecb5ed0570c0bedc049ed88fc17cad`.

## Next steps
1. Run from the experiment directory with `SYMPY_GROUND_TYPES=python python3 src/p224_translated_kummer_replay.py --jobs 6 --progress --local-cache-dir runs/translated-kummer/local-cache --out artifacts/p224_translated_kummer_replay.json`.
2. Inspect all raw match sets and mutation behavior; do not promote the artifact on a failed or ambiguous edge.
3. Run the new tests, targeted predecessor tests, then the full pinned suite.
4. Wire a passing artifact into README/report/requirements/attempts, the assessment and follow-on builders, and docs/ACTIVE.md. Update PR #2519 and the private research ledger, keeping producer-unverified standing and the explicit generic/composition/complexity boundaries.
5. The next mathematical obligation after this finite replay is the generic localized `{D,-D}` theorem/rational translated-Kummer formula, then exceptional charts and selected-kernel signed verification before constructing the transpose and checking `pi^dagger*pi=[3]`.

## Runs in flight
None yet. The next command is the 52-task replay above. The local cache directory was absent when the producer was frozen, so a clean initial completion should report 52 misses and `fresh_destination_arithmetic_executed=true`.

## Stop and success conditions
This milestone succeeds only if all 23 edges have exactly one Kummer-matching source candidate, it is the frozen selected source sign, the result is the selected neighbor sign, and all three mutations are arithmetically rejected. Hash drift, rank failure, ambiguity, inverse-only neighbor match, selected-sign mismatch, missing edge, or a surviving mutation kills the certificate. Keep the larger goal active after this milestone; a pass does not verify the generic Tian fiber, exceptional locus, selected kernel, transpose, composition, P-256, Frobenius, or any complexity reduction.

## Open questions
Whether the finite atlas extends to a generic rational chart remains open. The selected 27-element kernel is not yet verified in this signed backend. No transpose has been constructed, so `pi^dagger*pi=[3]` remains open. The same-field destination is still soft-`O(p)`, much worse than Pollard rho; only a smaller base field or a genuinely sub-`p^(1/2)` genus-3 relation mechanism could change the complexity.
