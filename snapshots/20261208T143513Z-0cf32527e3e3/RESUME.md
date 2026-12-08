# Resume: cryptanalysis @ codex/nist-p224-generic-signed-chart-20261208

## Goal
Promote the retained P-224 `(3,3,3)` Tian divisor pairs from a finite
unlabelled/sign-oriented set toward an actual signed destination bridge. The
current bounded task constructs and audits an anchored-Kummer sign chart,
while preserving the longer path to the generic signed correspondence,
exceptional atlas, transpose, and executable `pi^dagger*pi=[3]`.

## Lead / hypothesis
For an oriented destination anchor `A=pi(P)`, select between Tian candidates
`{D,-D}` by comparing `K(D+A)` with the independently predicted Kummer class
of `pi(X+P)`. If both signs matched then either `2D=0` or `2A=0`; neither can
occur for nonzero points in the odd prime-order P-224 subgroup. This gives a
conditional generic sign chart wherever Tian's fiber is exactly `{D,-D}` and
the relevant source/Tian/addition charts are defined. A frozen signed anchor
atlas should replay all 23 retained fixtures from coefficient identities.

## Spec
Frozen protocol:
`experiments/nist-333-transfer-20261120/P224_ANCHORED_KUMMER_SIGN_PROTOCOL.md`.
It binds by SHA-256 the basis homomorphism, symbolic Tian graph, sign
obstruction, additive ladder, interpolation orientation, and weight-four
orientation artifacts. Primary anchor is `pi(P)`; finite priority is signed
`P,Q,R,P+Q+R`. The protocol freezes three mutation controls and all evidence
boundaries before the producer runs.

## State
Draft stacked PR #2519 is open against parent branch
`codex/nist-p224-rational-odd-section-20261208`. The protocol has been written
but the producer and tests have not run. Prior exact evidence: all 23 retained
fixtures reconstruct from `pi(P),pi(Q),pi(R)` under the destination group law,
and their negatives match the alternate Tian lifts. Local ledger search found
the existing NIST transfer blocker/task but no prior anchored-Kummer chart
record. No Lean project exists in this repository, so the abstract uniqueness
lemma must remain an explicit formalization obligation or be routed to the
sibling formalization repository. Integration PR #2515 is blocked by missing
`gate` and broken `records` repository checks; issue #2517 tracks it. Raw
`experiments/nist-333-transfer-20261120/runs/` is preexisting untracked output
and must not be committed.

## Next steps
1. Commit and push the frozen protocol with
   `BENCHREC_SKIP="non-benchmark symbolic correspondence work; no benchmark record" git push origin HEAD`.
2. Push this checkpoint with
   `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push`, then run
   `scripts/checkpoint.sh gate`.
3. Implement `src/p224_anchored_kummer_chart.py` as a deterministic,
   hash-bound derived certificate. Derive every neighbor from `(P,Q,R)`
   coefficients, replay exact receipt endpoints, emit anchor coverage and the
   uniqueness conditions, and reject all three frozen mutations.
4. Run the producer and its tests, retain the JSON artifact, update report,
   assessment/status builders and tests without claiming a fresh arithmetic
   run or generic two-lift theorem.
5. Push the result to draft PR #2519 and update the private research ledger as
   producer-unverified. Keep the PR draft until all local gates pass.

## Runs in flight
none

## Stop and success conditions
Success for this bounded stage requires exact replay of all six input hashes,
23 coefficient-derived anchor edges, non-2-torsion/unique-sign deductions, and
three killed mutations. Stop and report failure on any hash drift, uncovered
fixture, torsion collision, ambiguous sign, or surviving mutation. The result
must remain producer-unverified and must not claim generic two-lift structure,
exceptional coverage, a transpose/composition certificate, DLP reduction, or
speedup.

## Open questions
The finite atlas is a derived algebraic certificate over prior exact
destination arithmetic; it is not a fresh group-law run. A true generic chart
still needs an independent proof that the localized Tian fiber is precisely
`{D,-D}`, exact Kummer compatibility after translation, and charts for
`disc(U)*v2*h_pivot*G_pivot=0`, addition poles, and the identity. Whether the
simple uniqueness lemma belongs in a future sibling Lean PR remains open.
