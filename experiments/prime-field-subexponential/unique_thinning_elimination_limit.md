# Signed uniqueness reduces one toy Buchberger trace

The [frozen protocol](unique_thinning_elimination_protocol.md) fixes the
genus-two curve over `F_31`, nine unramified split abscissae, the smaller
ordinate at each abscissa, and the first unique regular four-point target.
It compares the same target's unsigned factor condition `U|G` with the
signed condition that also forces the sampled ordinate at each selected
root. The [raw JSON](unique_thinning_elimination.json) pins the points,
target, equations' work counters, bases, and field zero sets.
[pcc:unverified]

| Exact observable | Unsigned | Signed |
| --- | ---: | ---: |
| Input equations | 4 | 13 |
| Input terms | 211 | 619 |
| Largest input total degree | 12 | 12 |
| Processed Buchberger S-pairs | 792 | 38 |
| Largest raw S-polynomial total degree | 369 | 13 |
| Largest raw S-polynomial term count | 618 | 59 |
| `F_31` chart solutions | 4 | 1 |

The signed solution is `(b,c)=(6,10)` and replays to the selected target
from indices `(0,1,2,4)`. The unsigned grid has three additional chart
solutions. The final signed reduced basis is linear, as expected for a
single reduced chart point; that output shape is not evidence of cheap
elimination. The frozen finite prediction passed: signed S-pairs are less
than half unsigned and the largest raw S-polynomial has fewer terms.
Both equation systems and their reduced bases agree on all `30*31` chart
pairs. A second run reproduced the JSON byte-for-byte; stderr was empty.
The JSON SHA-256 is
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
[pcc:unverified]

This is one small panel with `binom(9,4)=126` candidate subsets versus
`#J=1253`, below the half-occupancy long-sum regime. The counters describe
SymPy 1.14's Buchberger S-polynomial calls and raw S-polynomial size;
they do not charge every internal reduction, memory use, or target setup.
They give no bound as `p`, base size, or section dimension grows. A denser
holdout near half occupancy was the next discriminating control. No
`p^{o(1)}` inverter or improved DLP exponent follows. [pcc:unverified]

The [frozen denser holdout](unique_thinning_elimination_holdout_protocol.md)
used the first twelve split points, so `binom(12,4)=495` candidates were
about `0.395#J`. Its single 120-second run exited `124` with empty stdout
and stderr. The [status record](unique_thinning_elimination_holdout.json)
preserves that censoring. Because the script printed only at completion,
the active elimination stage and the signed-versus-unsigned S-pair ratio
are unknown. The panel was not rerun or replaced. The positive nine-point
trace therefore has no supporting result at the denser occupancy scale;
the timeout is not a lower bound on any solver. [pcc:unverified]

The subsequent [frozen signed-first diagnostic](unique_thinning_signed_first_protocol.md)
kept that same twelve-point pool and target but computed only the signed
basis. It completed its exact `30*31` grid and Jacobian replay. Its
[raw JSON](unique_thinning_signed_first.json) records 191 S-pairs, a
largest raw S-polynomial of 150 terms and total degree 105, and the sole
chart solution `(b,c)=(6,10)`. All four [stage markers](unique_thinning_signed_first.stderr)
appeared. Both files replayed byte-for-byte. Their SHA-256 digests are
`bf8d372675bfc181b5ab7e8ac6e44d4ca4f270b1e6c3c1cb4d71b6fdcb76247b`
and
`5b946d1508f446b0482848aba28c1029f473250b0a906c7f933208fb03ef40fd`,
respectively. This shows that the signed solve finishes on this denser
toy panel even though the prior unsigned-first pipeline timed out. It
does not identify the exact point of that pipeline's timeout. From nine
to twelve points the signed S-pair count rose from 38 to 191 and peak
raw degree from 13 to 105, with no family-uniform work bound.
[pcc:unverified]

The [frozen five-point control](unique_thinning_m5_protocol.md) raised
the genus-two section chart from two to three variables while keeping
similar candidate density: `binom(11,5)=462` versus `binom(12,4)=495`.
Its [JSON](unique_thinning_m5.json) records a completed signed basis
with 334 S-pairs, maximum raw S-polynomial total degree 175 and 251
terms. The basis `b-13, c0+14, c1+9` has linear rank three, certifying
one geometric point of this chart; the independently enumerated signed
base has exactly one representation of the selected target. The planted
norm-root factor and Jacobian sum replayed exactly. All four
[stage markers](unique_thinning_m5.stderr) appeared, and both artifacts
replayed byte-for-byte. Their SHA-256 digests are
`ecca70e2679df3a4eeecac39a3f5eb70f31cca09ce28aa23b7e1f9f1260cc9af`
and
`f6acfb0942cd20bd1fdaf4d0f6ce81af748e5a1235f3ad5122c312fecb1eee74`.
One more section variable did not prevent completion on this toy panel,
but these finite counts do not bound the growing-dimension solver.
[pcc:unverified]

The next [frozen six-point control](unique_thinning_m6_protocol.md) kept
the same eleven sampled points, so `binom(11,6)=462` candidates again,
but raised the chart to four variables. Its 120-second run exited `124`.
The [stage log](unique_thinning_m6.stderr) contains only
`panel-selected` and `equations-built`; stdout was empty. The
[status JSON](unique_thinning_m6.json) records the censored outcome.
Thus selection and symbolic equation construction completed, while
SymPy Buchberger elimination did not finish within the fixed limit.
There is no S-pair count, basis, or full target replay for this panel.
The panel was not retried. This is a negative operational result for
that implementation and budget, not a lower bound on other solvers or
an asymptotic exponent. [pcc:unverified]

The [frozen F5B alternative](unique_thinning_m6_f5b_protocol.md) used
the identical six-point signed equations and 120-second limit, changing
only SymPy's elimination method. It also exited `124` with zero stdout
bytes and a [stage log](unique_thinning_m6_f5b.stderr) ending after
`equations-built`. The [status record](unique_thinning_m6_f5b.json)
preserves the censored result. Neither method produced a basis or
S-polynomial count on this panel. The matched failures rule out a
simple claim that switching from this Buchberger implementation to
this F5B implementation resolves the finite bottleneck. They do not
rule out other algebraic algorithms or prove a growing-`m` lower
bound. [pcc:unverified]

The [frozen weighted-tangent protocol](unique_thinning_weighted_tangent_protocol.md)
reused the committed `p=31, K=11, m=5` panel to check the completed
fiber elementary-symmetric circuit at its regular planted solution.
Here `U(x_i)` is the product of the two section evaluations in the
split fiber up to the fixed nonzero factor `-1/u(x_i)`.
The [exact result](unique_thinning_weighted_tangent.json) has norm
zeros precisely at indices `0..4`; every truncated coefficient
vanishes; and all five independently calculated top-coefficient
derivatives agree. The unweighted coefficient Jacobian has rank one
in the three chart variables, while five Vandermonde reweightings
raise its rank to three. Direct Jacobian addition replays the stored
target. The single 30-second run exited zero with empty stderr;
JSON and stderr reproduced byte-for-byte. The JSON SHA-256 is
`e4fe5f7d899360340da9fc605e8455ce816dac93f073e132ddcdd509bec60c7c`.
This validates the local tangent calculation at one toy witness,
not reducedness for all panels, quotient-construction cost, a
growing-parameter solving bound, or a DLP improvement.
[pcc:unverified]

The [frozen weighted-elimination comparison](unique_thinning_weighted_elimination_protocol.md)
used the earlier `p=31, K=9, m=4` target and nine split abscissae.
The single 120-second SymPy Buchberger run exited `124` after the
`panel-loaded` and `equations-built` markers. Its [status](unique_thinning_weighted_elimination_status.json)
records zero stdout bytes, 29 stderr bytes, and **no** basis or
weighted S-pair count; the earlier unsigned-remainder baseline's
792 S-pairs cannot be compared with an unreported count. This is a
censored operational result for that implementation and budget.
[pcc:unverified]

A separate [frozen post-timeout diagnostic](unique_thinning_weighted_input_diagnostic_protocol.md)
called no Gröbner solver. Its [raw result](unique_thinning_weighted_input_diagnostic.json)
replayed byte-for-byte with empty stderr. On the `30*31` regular
chart grid, the original unsigned remainder equations, four
unweighted elementary-symmetric equations, and sixteen Vandermonde-
weighted equations all had the same four zeros. Input sizes were:

| Fixed equation input | Equations | Terms | Maximum total degree |
| --- | ---: | ---: | ---: |
| Unsigned remainder baseline | 4 | 211 | 12 |
| Unweighted symmetric | 4 | 538 | 18 |
| Vandermonde weighted | 16 | 2,154 | 18 |

The diagnostic JSON SHA-256 is
`e50ac886911eaaea3356506f00f897c6db99d3467c90dfa129911dafc82323ee`.
The weighted input is substantially larger in this finite expanded
SymPy representation, while the grid check confirms its expected
field-point set. These observations do not explain the timed-out
elimination's S-pair path, rule out a circuit-aware solver, or bound
growing-parameter work. [pcc:unverified]

The [frozen colored-linear control](unique_thinning_colored_linear_protocol.md)
used the same `p=31, K=9, m=4` **signed** panel and a designed
balanced coloring that puts the four planted witness indices in
distinct classes. Its four product-of-linear-form equations contain
25 expanded terms with maximum total degree three. SymPy Buchberger
returned the basis `b-6, c-10` after five S-pairs, with maximum raw
S-polynomial degree four and seven terms. All `30*31` regular chart
points were checked: the only zero is `(6,10)`, which replays to the
stored target. The prior signed panel's basis required 38 S-pairs;
the unsigned remainder panel required 792. The
[raw JSON](unique_thinning_colored_linear.json) and
[stage log](unique_thinning_colored_linear.stderr) replayed
byte-for-byte; their SHA-256 digests are
`c1778d9d0748b4730c64c6e59bb9042d974144ef641e0b4e4abf83923deb558f`
and
`91f2f6da6be9570a5c0668dbcbd227660fda70bb9f718baa0e1696d2f64851dc`.
The coloring was fixed to retain a known witness. This one positive
toy solve does not measure the random coloring success rate or the
cost of certifying empty systems, and its S-pair reduction does not
establish a growing-parameter bound. [pcc:unverified]

The [frozen empty-coloring control](unique_thinning_colored_empty_protocol.md)
kept the same panel but assigned colors so the unique signed witness
repeats a color. Four products of linear forms had 26 expanded terms
and maximum degree three. SymPy Buchberger returned the unit basis
`1` after five S-pairs; the largest raw S-polynomial had degree four
and nine terms. Both source equations and basis had no zeros on the
`30*31` regular chart grid. The
[raw JSON](unique_thinning_colored_empty.json) and
[stage log](unique_thinning_colored_empty.stderr) replayed
byte-for-byte; their SHA-256 digests are
`bedb4898d4754e88432306b3ea78850a8bfb988200a11892ae78e28db9eed766`
and
`2f2706ea041d7fc28b34b9845bb2bcb731c9a3a91183f908aab53276e75e73ae`.
This is one designed empty toy case. It shows neither a typical
empty-coloring cost nor a growing-parameter bound. [pcc:unverified]

The [frozen six-point colored comparison](unique_thinning_m6_colored_protocol.md)
reused the deterministic `p=31, K=11, m=6` signed panel on which both
the signed Buchberger and F5B runs had timed out at 120 seconds. Its
designed balanced color classes have sizes `(2,2,2,2,2,1)`. The
[positive arm](unique_thinning_m6_colored_positive.json) had six
product-of-linear-form equations, 74 expanded input terms, and maximum
degree two. SymPy Buchberger returned the rank-four linear basis
`b0+8, b1-1, c0+11, c1-14` after 51 S-pairs, with maximum raw
S-polynomial degree 26 and 31 terms. The planted section, norm-root
selector, unique signed target, and direct Jacobian sum replayed.
The [empty arm](unique_thinning_m6_colored_empty.json) used the same
target with one repeated witness color; its six equations had 72
terms and maximum degree two. It returned the unit basis after 49
S-pairs, with maximum raw degree 26 and 30 terms. Both runs exited
zero and their JSON and stderr replayed byte-for-byte. JSON SHA-256
digests are
`36b34545d3ae28db8b89b3bccdcc23e3fa12bdbf085f4e9fc5debb3c30a50d81`
and
`a9fbe9ed3ebf23f7146c6842f5ec44ace2a69501a5fb99a4ddf426cf33e91c61`.
This finite completion does not turn either earlier censored timeout
into a numeric speedup ratio. In the asymptotic schedule each color
class has `K/m` growing subexponentially, while these toy classes
have size at most two. No `p^o(1)` bound for the colored solver or its
empty instances follows. [pcc:unverified]

The [frozen Hasse-multiplicity control](unique_thinning_hasse_protocol.md)
used the `p=31, K=9, m=4` signed target without coloring. All ten
Hasse derivatives of the product of signed point evaluations through
order three vanished at `(b,c)=(6,10)`. The order-three Jacobian had
rank two, and the exact `30*31` regular chart grid had only that one
zero. SymPy Buchberger returned the linear basis `b-6, c-10` after
115 S-pairs; its ten expanded input equations had 350 terms and
maximum total degree nine, while the largest raw S-polynomial had
degree 91 and 98 terms. On this same panel the prior signed equations
took 38 S-pairs and the designed positive colored equations took
five. The [raw JSON](unique_thinning_hasse.json) and
[stage log](unique_thinning_hasse.stderr) replayed byte-for-byte;
their SHA-256 digests are
`6ff80066fd005400adb21ac62e5cbacf4aa893d370dbcdc9cdbbfcf5553b4e1c`
and
`8436bd846a611e42535032ec9de4669bc813d125b97621150ae700b42268dd70`.
This validates one finite multiplicity and tangent calculation, while
the larger expanded SymPy input gives no evidence of an elimination
speedup. It does not bound a circuit-aware solver as parameters grow.
[pcc:unverified]

The [frozen directional Hasse control](unique_thinning_directional_protocol.md)
used the same `p=31, K=9, m=4` signed target. A deterministic scan
found the first transversal direction `(1,1)`. Its four Taylor
coefficient equations had 155 expanded terms and maximum degree
nine; their sole regular grid zero was `(6,10)`, but the local
Jacobian had rank one. SymPy Buchberger returned
`b-8*c+12, c^2+11*c+7` after 199 S-pairs, with maximum raw
S-polynomial degree 143 and 184 terms. Over `F_31` the quadratic is
`(c-10)^2`, so this is one nonreduced geometric point, as the
one-direction tangent calculation predicts. The
[single-arm JSON](unique_thinning_directional_single.json) SHA-256
is `229ecdce39994dae9b4bd4d85a3510441ccaa8c29893dd4865cd0a79463277eb`.
[pcc:unverified]

The first four transversal directions were `(1,1),(1,3),(1,4),(1,5)`.
Their sixteen equations had 629 expanded terms and maximum degree
nine. They retained the same sole chart zero, restored Jacobian rank
two, and returned the reduced basis `b-6, c-10` after 111 S-pairs;
the maximum raw S-polynomial had degree 99 and 106 terms. The
[four-arm JSON](unique_thinning_directional_four.json) SHA-256 is
`8474f5f23040c3875a70d9b01272921a0fd3c00885764598bd03c6f843520afa`.
Both arm outputs and stage logs replayed byte-for-byte. The full
ten-equation Hasse baseline took 115 S-pairs with 350 input terms;
the four-direction arm has a slightly lower finite S-pair count but
a larger expanded input. No growing-parameter solver conclusion
follows. [pcc:unverified]

The [frozen empty-target directional control](unique_thinning_directional_empty_protocol.md)
shifted that same target by the first panel point and selected the
first regular target absent from all 126 four-subset sums. It selected
shift two, target `u=(4,12,1), v=(19,18)`; all 126 subset sums were
distinct. The exact 930-point regular chart grid was empty for both
arms. The single-direction system had four equations, 157 expanded
terms and maximum input degree nine; Buchberger returned the unit
basis after 197 S-pairs, with maximum raw S-polynomial degree 143 and
186 terms. The four-direction system had sixteen equations, 631
expanded terms and the same maximum input degree; it returned the
unit basis after 123 S-pairs, with maximum raw degree 105 and 120
terms. Positive controls on the same base had 199 and 111 S-pairs.
Both arms exited zero within the 120-second cap; their
[single JSON](unique_thinning_directional_empty_single.json) and
[four JSON](unique_thinning_directional_empty_four.json), stderr and
status files replayed byte-for-byte. The JSON SHA-256 digests are
`f64f36b65a8aab23e1a5dc59da5eaee0e52458ba76de16646eed305940ee994a`
and `641862885f9e52a402143a0773d2bc358b4f08261b302f00ff01f8c3dd7e0be8`.
The finite empty certificate completes at a similar S-pair count to
the positive solve. This does not bound empty-instance solving cost
as `p,K,m` grow, and no improved end-to-end exponent follows.
[pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_elimination.py > /tmp/unique_thinning_elimination_replay.json
cmp experiments/prime-field-subexponential/unique_thinning_elimination.json /tmp/unique_thinning_elimination_replay.json
~~~
