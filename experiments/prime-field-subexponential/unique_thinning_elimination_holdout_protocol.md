# Frozen denser holdout for signed elimination

The first [signed elimination control](unique_thinning_elimination_limit.md)
used nine sampled points and passed its finite S-pair prediction. Its
`binom(9,4)=126` candidate subsets occupy only about one tenth of the
`#J=1253` target classes. This holdout changes only the deterministic
pool size to the first twelve unramified split abscissae over `F_31`,
retaining the smaller ordinate at each. Then
`binom(12,4)=495`, about `0.395#J`, closer to the half-occupancy regime.
This density choice and the selection rule below are frozen before the
holdout output is inspected. [pcc:unverified]

Use the same curve, chart, equations, SymPy 1.14 Buchberger
instrumentation, and independent grid and Jacobian checks as in
[the parent protocol](unique_thinning_elimination_protocol.md). Select
the first lexicographic four-subset with a unique signed target and a
regular normalized chart. If no such subset exists, record it and stop.
The prediction is again that the signed system processes at most half
the unsigned S-pairs and has no larger maximum raw S-polynomial term
count. The unsigned system on the identical target and pool is the
control. A failure of either inequality rejects the finite prediction
for this holdout. Final basis degree is not a success observable.
[pcc:unverified]

The script is `unique_thinning_elimination_holdout.py`; its output is
`unique_thinning_elimination_holdout.json`. Commit the protocol and
script, push a complete checkpoint, and pass the checkpoint gate before
running the command below with a 120-second limit. Preserve timeouts,
no-panel outcomes, and disagreements. If successful, replay the JSON
byte-for-byte. No timing, asymptotic, or DLP speedup claim follows from
this finite holdout. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_elimination_holdout.py > experiments/prime-field-subexponential/unique_thinning_elimination_holdout.json
~~~
