# Frozen five-point signed-section control

The completed [four-point signed-first control](unique_thinning_elimination_limit.md)
kept the section chart dimension fixed at two while increasing its base
from nine to twelve points. This control changes the section length to
five and uses the first eleven unramified split abscissae of the same
genus-two curve over `F_31`, with the smaller ordinate at each. The
candidate density is `binom(11,5)/#J=462/1253`, close to the preceding
`binom(12,4)/#J=495/1253`. Enumerate five-subsets lexicographically and
choose the first whose signed target occurs exactly once and whose
normalized section chart is regular. Stop and record if none exists.
This selection is fixed before seeing elimination results.
[pcc:unverified]

For target Mumford pair `(u,v)`, write `f=v^2+uw`. A degree-five section
has chart `F=(x+b)(y-v)-u(c0+c1*x)`. Its monic norm-root polynomial is

`U=w*(x+b)^2 - 2*v*(x+b)*(c0+c1*x) - u*(c0+c1*x)^2`.

Let `G` be the product over the eleven sampled abscissae and divide it
by `U`, obtaining quotient `V` and five remainder equations. The signed
system consists of those remainders and the eleven equations
`V(x_i) F(x_i,y_i)=0`. Compute only this system's SymPy 1.14 Buchberger
basis in lex order; record S-pair count, largest raw S-polynomial degree
and term count, input size, final basis, and selected target. Emit
flushed stage markers after panel selection, equation construction,
basis completion, and exact replay. [pcc:unverified]

Correctness checks: the planted coordinates satisfy every signed
equation; their `U` equals the product of the five planted root factors;
the signed base contains exactly one representation of the target; and
direct Jacobian addition replays it. The basis must vanish at the
planted coordinates. A linear rank-three basis would certify a single
chart point; a nonlinear basis is reported without a uniqueness claim
about its full geometric zero set. Completion within 120 seconds is
the finite operational question. A timeout or failure is recorded with
its last stage, without retry or changed inputs. [pcc:unverified]

Commit this protocol and script, push a complete checkpoint, and pass
the checkpoint gate before the command below. If successful, replay
JSON and markers byte-for-byte. This one small panel cannot establish
`p^{o(1)}` inversion or improve the DLP exponent. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_m5.py > experiments/prime-field-subexponential/unique_thinning_m5.json 2> experiments/prime-field-subexponential/unique_thinning_m5.stderr
~~~
