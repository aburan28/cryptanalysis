# Frozen colored-linear control on the signed genus-two panel

Use `unique_thinning_elimination.json` exactly, SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
The panel has `p=31`, `K=9`, `m=4`, target `(u,v)`, chart variables
`(b,c)`, planted witness indices `(0,1,2,4)`, and planted chart
point `(6,10)`. The previously recorded signed system on the same
panel needed 38 SymPy Buchberger S-pairs. This is a designed positive
control, not a random-color sample or an asymptotic benchmark.
[pcc:unverified]

Freeze colors by index as `(0,1,2,0,3,1,2,3,0)`; their class sizes
are `(3,2,2,2)`, and the four planted indices have distinct colors.
For point `(x_i,y_i)`, let
`ell_i(b,c)=b*(y_i-v(x_i))-u(x_i)*(c+x_i)` in `F_31[b,c]`.
Build one product `F_j=prod_(i:color(i)=j) ell_i` for each color
`j=0,1,2,3`. Run the same instrumented SymPy 1.14 Buchberger lex
routine used in `unique_thinning_elimination.py`. Record input terms,
max input degree, S-pairs, maximum raw S-polynomial degree and terms,
basis, all chart zeros on the `30*31` grid, and stage markers.
[pcc:unverified]

Correctness prediction: the planted point satisfies the four products;
the grid and computed basis each have precisely that one regular
zero, which replays to the target divisor. The study is descriptive
for solver size: no S-pair improvement is predicted. An empty or
larger basis, timeout, or mismatch is retained and investigated.
The single run has a 120-second limit, with no parameter changes or
retry after the outcome. Preserve stdout/stderr and exit status on
timeout. On success replay JSON and stderr byte-for-byte. No finite
trace proves a `p^o(1)` inversion algorithm. [pcc:unverified]

Commit this protocol and script, push a complete remote checkpoint,
and pass `scripts/checkpoint.sh gate` before running:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_colored_linear.py > experiments/prime-field-subexponential/unique_thinning_colored_linear.json 2> experiments/prime-field-subexponential/unique_thinning_colored_linear.stderr
~~~
