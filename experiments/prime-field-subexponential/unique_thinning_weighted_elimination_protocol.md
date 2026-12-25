# Frozen weighted-elimination comparison on the four-point panel

Use the committed `p=31, K=9, m=4` signed-versus-unsigned panel in
`unique_thinning_elimination.json`, SHA-256
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
Keep its nine split abscissae, target pair `(u,v)`, chart variables
`(b,c)`, and planted chart point `(6,10)`. The prior unsigned
remainder-equation SymPy 1.14 Buchberger arm processed 792 S-pairs,
with maximum raw S-polynomial degree 369 and 618 terms; its four
`F_31` chart zeros are the baseline. There is no random seed.
[pcc:unverified]

Construct the monic norm-root polynomial `U_(b,c)` using the exact
existing `unique_thinning_elimination.system` function. At each
sampled abscissa put `b_i=U_(b,c)(x_i)`. For `r=0,1,2,3`, choose
weights `a_i^r` with `a_i=i+1`, and form the four coefficients of
`prod_i(T+a_i^r*b_i) mod T^4`. Use their sixteen equations as the
weighted arm. Compute only its SymPy 1.14 Buchberger lex basis,
instrumenting the same S-pair, largest raw S-polynomial degree,
and term counters as the baseline. Record input-equation and term
counts, basis, exact field-grid zeros, and stage markers. The single
run has a 120-second limit. [pcc:unverified]

Correctness predictions: the planted chart point satisfies all
weighted equations; the weighted and original unsigned systems have
identical zero sets on the fixed `30*31` regular chart grid; and the
weighted basis has that same grid zero set. The performance hypothesis
is that weighting reduces the 792 S-pair baseline, but a larger count
or a timeout is preserved as negative/censored finite evidence.
Input terms and peak raw polynomial size must be reported alongside
S-pairs; no ratio is an end-to-end work bound. Do not replace the
panel, weights, method, or time limit after seeing output.
[pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and
pass `scripts/checkpoint.sh gate` before the command below. On a
successful run, replay JSON and stderr byte-for-byte. On timeout or
error, preserve exit code and last stage in a censored status JSON
without a changed retry. Run focused prose, syntax, whitespace, and
local research checks. One finite SymPy trace cannot establish an
asymptotic inverse or DLP exponent improvement. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_weighted_elimination.py > experiments/prime-field-subexponential/unique_thinning_weighted_elimination.json 2> experiments/prime-field-subexponential/unique_thinning_weighted_elimination.stderr
~~~
