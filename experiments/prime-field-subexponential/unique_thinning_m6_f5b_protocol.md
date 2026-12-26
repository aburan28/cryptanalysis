# Frozen F5B alternative on the six-point signed panel

The [six-point Buchberger control](unique_thinning_elimination_limit.md)
completed panel selection and equation construction but timed out
inside elimination at 120 seconds. This alternative uses the identical
`p=31`, eleven-point signed base, first unique regular six-point target,
four-variable chart, and signed equations. It changes only the
elimination method to SymPy 1.14's F5B implementation in lex order.
The fixed time limit remains 120 seconds. [pcc:unverified]

Instrument processed F5B S-polynomials, reductions, and the maximum
raw S-polynomial degree and term count. Emit flushed markers after
panel selection, equation construction, basis completion, and
verification. Verify planted equations, the norm-root factor, unique
signed target, Jacobian replay, and basis vanishing at the planted
coordinates. A linear rank-four basis certifies one geometric chart
point; otherwise report the basis without a full zero-set claim.
The operational question is whether F5B completes within the same
budget, not whether its final basis is linear. A timeout is censored
with its last stage and is not rerun. [pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and pass
the checkpoint gate before the command below. If successful, replay
JSON and markers byte-for-byte. F5B completion on one toy panel does
not prove `p^{o(1)}` inversion or an improved DLP exponent.
[pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_m6_f5b.py > experiments/prime-field-subexponential/unique_thinning_m6_f5b.json 2> experiments/prime-field-subexponential/unique_thinning_m6_f5b.stderr
~~~
