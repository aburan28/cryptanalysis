# Frozen weighted zero-slot tangent control

Use the committed `p=31, K=11, m=5` genus-two panel in
`unique_thinning_m5.json`, SHA-256
`ecca70e2679df3a4eeecac39a3f5eb70f31cca09ce28aa23b7e1f9f1260cc9af`.
Its planted indices are `(0,1,2,3,4)` and its normalized chart
coordinates are `(b,c0,c1)=(13,17,22)`. This control reuses the frozen
panel without selecting another target or changing its signs. There is
no random seed. [pcc:unverified]

For the target pair `(u,v)`, compute `w=(f-v^2)/u` and the odd-chart
norm polynomial `U=w*(x+b)^2-2*v*(x+b)*(c0+c1*x)-u*(c0+c1*x)^2`.
At each of the eleven abscissae, let `b_i=U(x_i)`. Choose distinct
nonzero weights `a_i=i+1` in `F_31`. For each `r=0,...,4`, compute
the first five coefficients of `prod_i(T+a_i^r*b_i)`, with their
derivatives in the three chart coordinates, by truncated dual-number
polynomial multiplication. Compare the observed derivative of the
`T^4` coefficient with the independently calculated formula
`(prod_(j not in S) a_j^r*b_j)*sum_(i in S) a_i^r*d b_i`.
[pcc:unverified]

The frozen predictions are: exactly the planted five `b_i` vanish;
all five truncated coefficients vanish for every weighting; every
derivative formula agrees; the unweighted coefficient Jacobian has
rank at most one, while the five-weight Jacobian has rank three.
The direct Jacobian sum of planted curve points must replay the
stored target. Failure of any check falsifies this finite tangent
control. Record both ranks, all top-coefficient gradient rows, the
zero set, formula matches, and target replay; assert the remaining
checks. Do not replace the panel or weights.
[pcc:unverified]

The single run has a 30-second limit. Commit the protocol and script,
push a complete checkpoint, and pass `scripts/checkpoint.sh gate`
before running. Preserve a timeout or exception as a censored status
instead of retrying with altered inputs. On success, replay the JSON
byte-for-byte and run focused prose, syntax, whitespace, and local
research checks. This finite identity test cannot bound growing-
parameter solving cost or establish a DLP exponent improvement.
[pcc:unverified]

~~~sh
timeout 30s python3 experiments/prime-field-subexponential/unique_thinning_weighted_tangent.py > experiments/prime-field-subexponential/unique_thinning_weighted_tangent.json 2> experiments/prime-field-subexponential/unique_thinning_weighted_tangent.stderr
~~~
