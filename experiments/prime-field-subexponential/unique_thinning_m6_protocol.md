# Frozen six-point signed-section control

The completed [five-point control](unique_thinning_elimination_limit.md)
used eleven sampled points and a three-variable genus-two section chart.
This next fixed panel uses the identical `p=31` curve and the same first
eleven unramified split abscissae with smaller ordinates. Six-subsets
number `binom(11,6)=462`, exactly the previous five-subset count, so the
candidate density remains `462/#J`. Enumerate six-subsets
lexicographically and choose the first with a unique signed target and
a regular normalized chart. Record and stop if none exists. This rule
is frozen before elimination output is inspected. [pcc:unverified]

For target Mumford pair `(u,v)`, write `f=v^2+uw`. Use the degree-six
section chart

`F=(b0+b1*x)(y-v) - u*(x^2+c1*x+c0)`

with monic norm-root selector

`U=u*(x^2+c1*x+c0)^2 + 2*v*(b0+b1*x)*(x^2+c1*x+c0) - w*(b0+b1*x)^2`.

For `G` the product over the eleven abscissae, divide symbolically
`G=UV+R`. The signed system consists of six coefficients of `R` and
the eleven equations `V(x_i)F(x_i,y_i)=0`. Compute only this system's
SymPy 1.14 Buchberger basis in lex order. Record input size, S-pair
count, maximum raw S-polynomial degree and terms, final basis, target,
and stage markers. [pcc:unverified]

Verify that the planted coordinates satisfy every signed equation,
that their `U` equals the product of the six planted root factors,
that the target has exactly one representation in the sampled signed
base, and that direct Jacobian addition replays it. The basis must
vanish at the planted coordinates. A linear rank-four basis certifies
one geometric chart point; otherwise report its shape without a full
zero-set claim. A timeout is censored with its last stage marker and
is not rerun. The single run has a 120-second limit. [pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and pass
the checkpoint gate before the command below. If successful, replay
JSON and markers byte-for-byte. A finite completion or timeout does
not prove a `p^{o(1)}` inverter or change the DLP exponent.
[pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_m6.py > experiments/prime-field-subexponential/unique_thinning_m6.json 2> experiments/prime-field-subexponential/unique_thinning_m6.stderr
~~~
