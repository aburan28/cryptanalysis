# Frozen empty-target directional Hasse control

Reuse the public synthetic genus-two panel in `unique_thinning_elimination.json`
(SHA-256 `6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`)
and the coefficient routine in `unique_thinning_directional.py` (SHA-256
`a3b916eb8b172e5d4a57d908f73d8b700ebe621a69602ecceed94f90bf7487dc`).
The prime is 31, the base has nine points, and representation length is four.
There is no random seed. [pcc:unverified]

Start with the panel's negative target `T0` and the first panel point divisor
`P0`. For `k=1,...,30`, set `T_k=T0+k P0`; retain the first target whose
reduced Mumford `u` has degree two, with `u(x_i)!=0` for all nine sampled
abscissae, and for which `-T_k` differs from every four-subset sum of the
nine fixed points. If none qualifies, record selection failure and stop.
The support restriction makes the raw affine evaluation formula valid at all
sampled points. The target selection is fixed before observing any solver
result. [pcc:unverified]

For the selected target use the regular chart `H=b`, `C=X+c`, with `b!=0`,
and forms `ell_i=b*(y_i-v(x_i))-u(x_i)*(c+x_i)`. Scan `t=0,...,30`, retaining
direction `(1,t)` if it is nonorthogonal to every nonconstant form normal.
The `single` arm uses the first retained direction and the `four` arm the
first four. Each uses coefficients of order 0 through 3 of
`prod_i ell_i((b,c)+T*direction)` as equations. This is the same construction
as the positive directional control. [pcc:unverified]

Predictions: exact enumeration of all 126 four-subsets excludes the target;
both arms have no zeros on the 930-point regular chart grid. If Buchberger
completes, its basis has the same empty grid and should be `[1]` if the
geometric ideal is empty. The latter is an observation to check, not an
assumption. No S-pair improvement is predicted. Compare the recorded
single/four positive controls of 199/111 S-pairs. One 120-second limit is
allowed per arm; retain timeout/error, status, stdout, stderr and last stage.
No adaptive target or direction choice is permitted. [pcc:unverified]

Freeze protocol and script in a pushed commit, push a complete resume
checkpoint, and pass `scripts/checkpoint.sh gate` before each run. Commands:

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_directional_empty.py single > experiments/prime-field-subexponential/unique_thinning_directional_empty_single.json 2> experiments/prime-field-subexponential/unique_thinning_directional_empty_single.stderr
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_directional_empty.py four > experiments/prime-field-subexponential/unique_thinning_directional_empty_four.json 2> experiments/prime-field-subexponential/unique_thinning_directional_empty_four.stderr
~~~

Replay successful stdout/stderr byte-for-byte, record status, and push a
post-run checkpoint. This finite test cannot prove a growing-degree bound.
[pcc:unverified]
