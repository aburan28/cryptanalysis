# Frozen Hasse-multiplicity control on the signed genus-two panel

Reuse `unique_thinning_elimination.json` exactly, SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
Its signed `p=31, K=9, m=4` target has unique planted regular chart
point `(b,c)=(6,10)`. Prior signed Buchberger elimination took 38
S-pairs; a designed positive colored-linear system took five. This
control evaluates the distinct high-multiplicity formulation on the
same target. There is no random seed. [pcc:unverified]

For each stored signed point `(x_i,y_i)`, form the affine linear
section evaluation
`ell_i(b,c)=b*(y_i-v(x_i))-u(x_i)*(c+x_i)`.
Let `P(b,c)=prod_i ell_i(b,c)`. Build all ten Hasse derivative
polynomials `D^[a,b]P` with `a+b<4` using the truncated Taylor
product `P((b,c)+(z_b,z_c)) mod (z_b,z_c)^4`; do not use ordinary
derivatives divided by factorials. Compute their values and
Jacobian rank at `(6,10)`, and their exact zero set on the
`30*31` regular chart grid. Run the same instrumented SymPy 1.14
Buchberger lex routine as the signed baseline, recording input term
counts, maximum input degree, S-pairs, peak raw S-polynomial size,
basis, and basis grid zeros. The single solver run has a 120-second
limit. [pcc:unverified]

Correctness predictions: all ten equations vanish at the planted
point, their Jacobian there has rank two, and their exact chart-grid
zero set is only `(6,10)`. If elimination completes, its basis has
the same grid zero set; a linear rank-two basis proves the sole
geometric chart solution. No S-pair improvement is predicted. Retain
a timeout/error with exit status and last stage without changing the
run. One finite result does not prove a growing-field solver.
[pcc:unverified]

Commit protocol and script, push a complete remote checkpoint, and
pass `scripts/checkpoint.sh gate` before this command:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_hasse.py > experiments/prime-field-subexponential/unique_thinning_hasse.json 2> experiments/prime-field-subexponential/unique_thinning_hasse.stderr
~~~

On success replay JSON and stderr byte-for-byte. Checkpoint after
the result. [pcc:unverified]
