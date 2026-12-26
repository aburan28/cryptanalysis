# Frozen colored-linear comparison on the six-point signed panel

Reuse exactly the deterministic `p=31, K=11, m=6` point and target
selection in `unique_thinning_m6.py` (SHA-256
`de73005631d343ff62ec1efa8fb8f3d45889c02ad4e771907eb158c7b9299967`).
The previous signed Buchberger run timed out after building equations
at 120 seconds, and F5B also timed out. This comparison changes only
the equations to balanced products of signed point evaluations on
the same panel. Its positive and empty arms are both designed using
the selected witness, so neither is a random-color sample.
[pcc:unverified]

For the chart variables `(b0,b1,c0,c1)` and target `(u,v)`, use
`ell_i=(b0+b1*x_i)*(y_i-v(x_i))-u(x_i)*(x_i^2+c1*x_i+c0)`.
In the positive arm, assign the six planted witness indices, in
increasing order, colors `0,...,5`, then the five nonwitness indices,
in increasing order, colors `0,...,4`. In the empty arm, assign the
first two witness indices color `0`, the other four witness indices
colors `1,...,4`, and the five nonwitness indices colors
`5,1,2,3,4`. Each arm has class sizes `(2,2,2,2,2,1)`.
Form one product of `ell_i` per color. This selection rule is frozen
before either elimination result is inspected. [pcc:unverified]

Run the existing instrumented SymPy 1.14 Buchberger lex routine on
each arm separately, with one 120-second limit per arm. Record stage
markers, input equation/term/degree sizes, S-pairs, peak raw
S-polynomial degree/terms, and basis. The positive arm should contain
the planted point; if its basis is linear with coefficient rank four,
that certifies the unique geometric chart point. Check its planted
norm selector, signed target uniqueness, and Jacobian addition as in
the prior script. The empty arm should have the unit basis. These
are correctness predictions; there is no directional solver-cost
prediction. Preserve timeouts and failures without changing settings
or retrying. The large-parameter inverter bound remains open.
[pcc:unverified]

Commit this protocol and script, push a complete remote checkpoint,
and pass `scripts/checkpoint.sh gate` before each command:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_m6_colored.py positive > experiments/prime-field-subexponential/unique_thinning_m6_colored_positive.json 2> experiments/prime-field-subexponential/unique_thinning_m6_colored_positive.stderr
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_m6_colored.py empty > experiments/prime-field-subexponential/unique_thinning_m6_colored_empty.json 2> experiments/prime-field-subexponential/unique_thinning_m6_colored_empty.stderr
~~~

On success, replay JSON and stderr byte-for-byte. On failure, retain
exit status, output, and last stage. Checkpoint after results arrive.
[pcc:unverified]
