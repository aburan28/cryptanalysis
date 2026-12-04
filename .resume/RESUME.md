# Resume: implicit section-incidence operator

## Goal

Test whether the exact genus-two arity-four section family admits a compact
target-conditioned relation evaluator and whether it supplies enough coverage
for `p^o(1)` end-to-end prime-field Jacobian DLP.

## Lead / hypothesis

For target `T=(a,b)`, the transformed coordinate
`z_T(P)=(y+b)/(x-a)` turns a section zero into an affine-line incidence
`z=-c*x-d`. Pair-line hashing should recover every seed-contained relation in
`O(B^2)` work without scanning `p^2` sections. Capacity still predicts that
constant target coverage needs `B=p^(1/2-o(1))`.

## Spec

- `experiments/prime-field-subexponential/implicit_section_incidence_protocol.md`
- `experiments/prime-field-subexponential/implicit_section_incidence_control.py`

The protocol freezes the conjugate tangent limit, exhaustive equality check,
coverage calculation, and two-part falsifier before execution.

## State

- Repository: `/workspace/fixed-genus-inversion-20261204`
- Branch: `codex/implicit-incidence-operator-20261204`
- Draft PR: #2290 targeting `main`
- Tracking commit: `e8db893ab`
- Protocol/script commit: `e05bf75e6`
- Parent result PR #2289 is merged.
- Checkpoint gate passed at
  `snapshots/20261204T084636Z-e05bf75e64e9/`.
- The exact run and byte-for-byte replay completed.
- All relation sets agree for every affine target and all 76 height panels over
  `p=11,31,53,61`: 17,314 relations total, including 1,354 using the conjugate
  tangent limit and one Weierstrass target. No four-point bucket was rejected.
- The evaluator is `O(B^2)` for an explicit seed, but mixing capacity
  `B^4/p^2` requires `B=p^(1/2-o(1))`; query and sparse seed-log linear
  algebra therefore retain exponent at least one.
- The inherited hosted AWS credential failures and historical benchmark-record
  damage remain external. Local untimed-symbolic pushes use only the documented
  scoped `BENCHREC_SKIP`; correctness gates are unchanged.

## Next steps

1. Commit the output, result note, README, and narrowed problem record.
2. Push a fresh checkpoint, run the local research gate, and land PR #2290.
3. Continue with a compressed dual incidence action on a structured large
   logged set; stop any representation that materializes `p^epsilon` states.

## Runs in flight

None. The exact incidence run and replay completed successfully.

## Stop and success conditions

The explicit-seed evaluator succeeds only as a primitive; it does not satisfy
the end-to-end goal. Promote the lane only with a `p^o(1)` representation and
evaluation of a sufficiently large logged set, `p^-o(1)` target success,
compressed extraction of the log sum, and complete setup/linear-algebra/
verification accounting. The overall goal remains incomplete.
