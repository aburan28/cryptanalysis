# Resume: P-224 generic signed chart

## Goal
Turn the retained unlabelled P-224 Tian fibers into the actual destination bridge: certify the generic `{D,-D}` fiber independently of the producer Groebner census, then derive a rational translated-Kummer sign formula, cover exceptional/addition charts, verify the selected 27-element kernel in the signed backend, construct the polarized transpose, and execute `pi^dagger*pi=[3]`. No DLP speedup is claimed. Branch `codex/nist-p224-generic-signed-chart-20261208`, draft PR #2519.

## Lead / hypothesis
On the invariant divisor chart `U=X^3-s1*X^2+s2*X-s3`, `V=v0+v1*X+v2*X^2`, exact expansion gives `omega^2=v2^2*disc(U)`. Thus `disc(U)*v2 != 0` is the distinct-support, non-collinear locus. Riemann--Roch makes a non-collinear effective degree-three divisor the unique representative of its Jacobian class, while the invertible destination level-2 bridge identifies the projective Tian coordinates with the Kummer quotient, whose generic fibers are inversion orbits. This should certify exactly `{D,-D}` on the dense chart intersection without using the 23 producer root counts to infer degree. It does not select a rational sign.

## Spec
`experiments/nist-333-transfer-20261120/P224_GENERIC_TWO_LIFT_PROTOCOL.md`, frozen and pushed at commit `acced6222`. Producer: `experiments/nist-333-transfer-20261120/src/p224_generic_two_lift.py`. Inputs are the retained evidence, descended quartic, symmetric lift space, destination Weil bridge, symbolic Tian graph, finite sign obstruction, and translated replay artifacts; all are hash-bound by the output. Test source is prepared but uncommitted until the artifact exists.

## State
The prior finite translated-Kummer milestone is complete at `dd44e3470`: 23/23 edges, 46 candidate-plus-anchor additions, 92 neighbor-sign comparisons, all frozen signs selected, three mutations rejected, full pinned suite 141 tests in 3527.161 seconds. Research records are reconciled. Latest PCC/research gates are green; the long exact-replay CI job remains in progress. The generic two-lift protocol and producer are committed and pushed at `acced6222`. No generic certificate run has started yet. Operational cache remains under ignored `experiments/nist-333-transfer-20261120/runs/` and must never be committed.

## Next steps
1. Push this checkpoint and run `scripts/checkpoint.sh gate`.
2. Execute `SYMPY_GROUND_TYPES=python python3 experiments/nist-333-transfer-20261120/src/p224_generic_two_lift.py --out experiments/nist-333-transfer-20261120/artifacts/p224_generic_two_lift.json`.
3. Run the focused test `SYMPY_GROUND_TYPES=python python3 -m unittest experiments/nist-333-transfer-20261120/tests/test_p224_generic_two_lift.py -v` from the repository root, inspect/mutate the artifact, and integrate the exact generic result into README/report/assessment/follow-on status without closing rational sign or exception obligations.
4. Run targeted integration tests, commit and push the result, update draft PR #2519 and the research ledger, then continue to the rational translated-Kummer formula.

## Runs in flight
none

## Stop and success conditions
This certificate succeeds only if it recomputes exact bridge rank eight, verifies the determinant/discriminant identity symbolically, admits the principal-polarization and nonempty-open hypotheses, rejects singular-bridge/non-isotropic-kernel/missing-chart-factor mutations, and records generic symmetric fiber cardinality two without using finite root counts as the degree proof. Stop this rung on any failed hypothesis and leave the generic obligation open. Even on success, keep rational sign selection, exceptional charts, selected-kernel signed verification, transpose/compositions, P-256, point counts, and complexity reduction open.

## Open questions
The retained bridge and all new output remain producer-unverified. A theorem-backed `{D,-D}` result does not itself give an executable rational signed map. The next hard step is expressing a translated Kummer comparison rationally in source/divisor coordinates and covering its poles and `disc(U)*v2*h0*G0=0`.
