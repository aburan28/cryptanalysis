# Frozen directional Hasse control on the signed genus-two panel

Reuse `unique_thinning_elimination.json`, SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
The fixed signed `p=31, K=9, m=4` panel has unique regular chart
point `(b,c)=(6,10)`. The full ten-equation Hasse system previously
gave that point, rank-two local Jacobian, 350 expanded input terms,
and 115 SymPy Buchberger S-pairs. This is a designed deterministic
control, not a random-direction probability experiment; there is no
seed. [pcc:unverified]

For each sampled signed point construct
`ell_i(b,c)=b*(y_i-v(x_i))-u(x_i)*(c+x_i)`.
Scan `t=0,1,...,30`, retaining `(1,t)` exactly when its dot product
with the nonconstant linear part of **every** `ell_i` is nonzero.
Freeze the first four retained directions. The `single` arm uses
only the first; the `four` arm uses all four. For each direction build
the four coefficients through `T^3` of
`prod_i(ell_i(b,c)+T*L_i(direction))`, by truncated multiplication
over `F_31[b,c]`. Use the existing instrumented SymPy 1.14
Buchberger lex routine separately in each arm, with one 120-second
limit per arm. Record directions, slopes, input equation/term/degree
sizes, S-pairs, peak raw S-polynomial sizes, basis, local Jacobian
rank, exact source and basis zeros on the `30*31` regular grid,
and stage markers. [pcc:unverified]

Correctness predictions: the source equations in either arm vanish
only at `(6,10)` on the exact grid and its target divisor replays.
The single arm has Jacobian rank one there; the four arm has rank two
because its four distinct slopes interpolate every degree-at-most-
three directional derivative in two variables. If a basis completes,
its grid zeros match the source. No S-pair improvement is predicted.
Preserve a timeout/error, exit status and last stage without changing
the run. A finite panel does not bound the growing solver.
[pcc:unverified]

Commit protocol and script, push a complete checkpoint, and pass
`scripts/checkpoint.sh gate` before each run:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_directional.py single > experiments/prime-field-subexponential/unique_thinning_directional_single.json 2> experiments/prime-field-subexponential/unique_thinning_directional_single.stderr
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_directional.py four > experiments/prime-field-subexponential/unique_thinning_directional_four.json 2> experiments/prime-field-subexponential/unique_thinning_directional_four.stderr
~~~

On success replay JSON and stderr byte-for-byte and push a post-run
checkpoint. [pcc:unverified]
