# Frozen short Abel-orbit sourcing control

Question: can the first `p` *known* positive multiples of a rational genus-two
degree-one class provide a large arity-four source on the same Abel curve?
This examines a suggested way to realize the group progression bound from
PR #3198 using curve points. Prior art in this tree:
`known_log_fiber_sourcing_limit.md` treats consecutive doubling and uniform
scalar sampling, but does not inventory additive orbit prefixes.

Run the committed `known_log_abel_orbit.py` on the deterministic quintic in
`toy_jacobian.py` over exactly `p = 11, 31, 53, 61`. For every affine rational
point `A`, form `[n]A` by repeated Jacobian addition for `1 <= n <= p`.
Look up each result among all affine degree-one Abel classes. Count both
scalar hits and unique affine classes, retaining the first scalar per class.
Count distinct abscissae and the fourth elementary symmetric sum of the
per-abscissa multiplicities. This last quantity counts four-point choices
with four different abscissae; it is a *supply bound*, not a verified target
relation or a decoding runtime. Enumerate the whole toy Jacobian only to
provide its cardinality. Charge all `p * #affine points` group additions.
There is no randomness or hidden holdout.

Candidate survival criterion for this finite screen: at both `p=53` and
`p=61`, at least one starting point has four distinct abscissae among its
unique prefix hits **and** at least `#J/10` distinct-abscissa four-words.
Otherwise this particular `p`-step additive orbit source fails the frozen
screen. This criterion is only a finite control; passing it would still
require an asymptotic construction, charged setup, a target inversion method,
and end-to-end exponent proof. A failing result does not rule out longer or
adaptively chosen orbits, higher-degree atoms, other curves, or genus `>2`.

After checkpoint gate, run
`python3 experiments/prime-field-subexponential/known_log_abel_orbit.py > experiments/prime-field-subexponential/known_log_abel_orbit.json`.
Replay with the same command and byte comparison. Keep all generator rows,
including failures. This is a small public toy control, not a performance
benchmark or PCC claim. [pcc:unverified]
