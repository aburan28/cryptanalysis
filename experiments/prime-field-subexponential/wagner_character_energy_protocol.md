# Frozen quadratic-character bucket control

Test one high-degree, small-circuit coordinate-filter candidate left open by
the low-degree rational-defect screen. This is a deterministic finite control
on the existing public synthetic genus-two cyclic subgroups `(p,r)=(31,179)`
and `(53,2719)`, with the latter as the primary fixture. It is not a
discrete-log attack on a challenge or production key. [pcc:unverified]

Reuse `wagner_differential_crossfield.py`, `wagner_partition_control.py`,
`toy_jacobian.py`, and `wagner_bucket_energy.py`, pinned by the SHA-256 map in
the script. Reuse the previous energy JSON pinned by SHA-256 there. Enumerate
the full prime-order subgroup as before. Scalar indices are used solely for
exact group-addition measurements and the hidden-scalar positive control;
the proposed labels use only public Mumford coefficients. No PRNG, seed,
selected subset, or adaptive parameter choice is used. [pcc:unverified]

For each group element with Mumford coefficients `u0,u1,v0,v1` in `F_p`, set
`a=u0+1`, `b=u1+2*v0+3`, and `c=v1+3*u0+5*u1+7` modulo `p`. Let each bit be
one exactly when its input is a quadratic nonresidue, and zero for a square
or zero. The eight-bucket label is `bit(a)+2*bit(b)+4*bit(c)`. All three
quadratic-character bits cost `O(log p)` field multiplications by repeated
squaring. The explicit constants are frozen before outcome inspection.
Report per-bucket size, ordered-pair count, sumset size, exact additive
energy, normalized energy `E(A)/|A|^3`, and doubling `|A+A|/|A|`.
Report the number of zero inputs to each bit. Empty buckets retain a row
with null normalized metrics; medians use nonempty buckets. [pcc:unverified]

Pair the character family with the prior hidden-scalar interval and balanced
hash labels on the *same* subgroup and require their recomputed raw rows to
equal the pinned prior JSON. Prediction on the order-2719 fixture: the
character family's median normalized energy is `<0.25` and median doubling
is `>6`, resembling the balanced hash more than the scalar interval.
Either inequality failing is a positive finite signal for follow-up; fewer
than six nonempty character buckets is an imbalance finding, not a pass.
The prior positive control is expected to retain median energy `>0.55` and
doubling `<2.1`, and the balanced hash energy `<0.25` and doubling `>7`.
The order-179 fixture is a replication with no numeric threshold. No
asymptotic inference or exponent change is licensed by this toy panel.
[pcc:unverified]

Freeze this protocol and script in a pushed commit. Push a complete
`.resume/RESUME.md` checkpoint using the Git transport and pass
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` before the one run.
The run has a 120-second wall cap and preserves raw stdout, stderr, and
exit status, including failure. Successful output is replayed byte-for-byte
with the same command. Push a post-run checkpoint before interpretation.
[pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/wagner_character_energy.py > experiments/prime-field-subexponential/wagner_character_energy.json 2> experiments/prime-field-subexponential/wagner_character_energy.stderr
~~~
