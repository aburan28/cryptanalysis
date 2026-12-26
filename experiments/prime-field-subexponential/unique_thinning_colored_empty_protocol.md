# Frozen empty colored-linear control on the signed genus-two panel

Use the identical `p=31, K=9, m=4` panel as
`unique_thinning_colored_linear_protocol.md`, with pinned panel SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
Freeze the balanced colors `(0,1,2,3,0,1,2,3,0)`, with class sizes
`(3,2,2,2)`. The unique signed witness indices `(0,1,2,4)` repeat
color zero, so the full signed panel predicts no colorful solution.
This is a designed negative control, not a random-color sample.
[pcc:unverified]

Use the same linear forms
`ell_i(b,c)=b*(y_i-v(x_i))-u(x_i)*(c+x_i)` and one product per color.
Run instrumented SymPy 1.14 Buchberger lex on the four products with
a single 120-second limit. Record input and S-polynomial sizes,
S-pairs, basis, exact `30*31` chart-grid zeros, and stage markers.
Correctness prediction: the basis is the unit ideal and both source
and basis have no regular chart zero. No performance improvement is
predicted; a timeout is censored and retained without a changed retry.
This toy result does not bound empty-instance cost as `p` grows.
[pcc:unverified]

Commit protocol and script, push a complete remote checkpoint, pass
`scripts/checkpoint.sh gate`, then run:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_colored_empty.py > experiments/prime-field-subexponential/unique_thinning_colored_empty.json 2> experiments/prime-field-subexponential/unique_thinning_colored_empty.stderr
~~~

On success replay JSON and stderr byte-for-byte; on timeout or error,
preserve stdout, stderr, exit status, and last stage. [pcc:unverified]
