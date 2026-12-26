# Prime-field subexponential index-calculus research

The [research note](prime_field_subexponential.md) gives written arguments for an embedding-degree-one family of absolutely simple genus-two Jacobians and an order-free complexity bound for growing imaginary hyperelliptic genus. It also proves a coverage threshold for sums over a small random factor base and reduces fixed-genus index calculus to finding those sums. The general inversion algorithm remains open. The genus-two pairing reduction is classical, and the family argument assumes that the curve and subgroup are supplied. [pcc:unverified]

## Wagner merge-partition protocol

A generalized-birthday tree would give subexponential work if the large
prime-order Jacobian component exposed a computable ladder of balanced coarse
partitions whose cells compose under addition. The exact algebraic question is
whether the cell of `x + y` is determined by the cells of `x` and `y`. Such a
partition is a group congruence; on a prime-order cyclic component it must be
either the one-cell partition or equality. The remaining experimental question
is whether natural Mumford-coordinate partitions have sufficiently small
*ambiguity* to support a branching analogue.

For completeness, let `x ~ y` mean that `x` and `y` share a cell. Merge
compatibility makes `~` stable under addition. The cell `H` of zero is closed
under addition; finiteness supplies additive inverses, so `H` is a subgroup.
Adding `-y` to `x ~ y` gives `x-y` in `H`, and adding `y` to `x-y ~ 0` gives
the converse. Thus the cells are exactly the cosets of `H`. A group of prime
order has only `H={0}` and `H=G`, proving the exact obstruction.

The prospective control uses the existing genus-two curve over `F_31` and its
prime-order 179 subgroup. For 2, 4, 8, and 16 buckets it exhausts every ordered
pair and records the number of possible output buckets. Hidden scalar residue
and interval labels are oracle positive controls; a seeded balanced random
labeling is the negative control. The prediction is that hidden scalar labels
have constant ambiguity while each computable Mumford coefficient has full or
near-full ambiguity. This prediction is falsified if a natural coordinate
family retains subpolynomial output ambiguity as the bucket count grows. The
run is capped at this fixed 179-element subgroup, records no timings, and makes
no asymptotic claim. [pcc:unverified]

The exhaustive result supports the prediction. At 8 buckets every tested
Mumford coefficient had weighted ambiguity at least 7.975, and at 16 buckets
the range was 14.708--15.868; the balanced-random control was 15.977. Both
hidden-scalar controls stayed at ambiguity 2. The exact census found only the
one-cell and equality partitions among all 52 partitions of a 5-cycle and all
877 partitions of a 7-cycle. This rules out exact coarse Wagner merges on a
prime-order component and rejects these natural coordinates as low-ambiguity
surrogates on the toy instance. It does not rule out a different computable
approximate quotient or prove an asymptotic lower bound. [pcc:unverified]

The [ambiguity ledger](wagner_ambiguity_limit.md) converts this observation
into a conditional exponent criterion. If a depth-`a` merge carries at most
`A` compatible states, the modeled work is
`2^a N^(1/(a+1)) A^a`. Hence a subexponential route requires
`a log(A)=o(log N)`. Constant ambiguity is admissible; ambiguity comparable
to the bucket count is not. [pcc:unverified]

## Differential-state partition protocol

Theta and Kummer addition formulae suggest carrying information about `x-y`
when merging `x` and `y`. The prospective control compares the support of
`q(x+y)` conditioned on `(q(x),q(y))` with its support conditioned on
`(q(x),q(y),q(x-y))`. It exhausts the same order-179 subgroup and bucket
families as the partition control. Hidden-scalar labels are positive controls;
the balanced-random labeling measures the support reduction caused only by
splitting pairs among more keys. Each row reports key occupancy so the sparse
16-bucket case cannot be mistaken for structure.

The prediction is that the Mumford-coordinate reduction will track the random
control whenever keys remain adequately occupied. It is falsified by a stable
natural-coordinate advantage over the random control at multiple bucket
counts. Independently, a useful merge algorithm must know the difference
bucket before enumerating a pair: computing `q(x-y)` after selecting `x` and
`y` is already quadratic. This is an exhaustive algebraic diagnostic on one
toy subgroup, not an asymptotic bound or a performance experiment.

The result is a weak structural signal, not a viable merge filter. With eight
buckets, the random differential control retains weighted output support
7.992 of 8. The three `u`-coordinate families retain 7.479--7.601, a 5--6%
reduction, while both `v` families retain at least 7.965. Four buckets remain
fully ambiguous. Sixteen-bucket reductions are confounded by median key
occupancy of only 3--8 output pairs. Every natural family still reaches the
full output support at eight buckets, so none approaches the constant
ambiguity required by the exponent ledger. Moreover, the difference bucket is
known only after selecting a pair, leaving the quadratic lookup obstruction
unchanged. Repeating the `u`-coordinate signal on larger prime-order fixtures
remains an open diagnostic. [pcc:unverified]

## Cross-field differential replication protocol

The prospective replication fixes eight buckets and exhausts three
prime-order groups on the same genus-two curve: order 233 over `F_11`, the
order-179 discovery subgroup over `F_31`, and order 2719 over `F_53`. It tests
the hidden-scalar interval, a separately seeded balanced-random labeling, and
the five Mumford coefficient families. The prediction is that the 5--6%
`u`-coordinate advantage on the discovery group will collapse toward the
random control on both independent fields. The prediction is falsified if an
`u` family beats the random weighted-support ratio by at least 0.05 on both
independent fixtures while median differential-key occupancy exceeds 20.
Every ordered pair is included, but the result remains a finite diagnostic;
the difference bucket still becomes available only after pair selection.

The replication supports the null prediction. On the order-233 group, the
best natural ratio is 0.960 versus 1.000 for the random control, below the
predeclared 0.05 advantage. On the order-2719 group every natural and random
family has ratio exactly 1.000 and full support 8, with median differential-key
occupancy above 14,000. Thus the order-179 `u` reduction is a finite-size
effect under this test, and differential-coordinate bucketing does not supply
the required low-ambiguity ladder. [pcc:unverified]

## Kummer incidence protocol

The [Kummer incidence note](kummer_incidence_limit.md) separates forward
ambiguity from reverse merge indexing. Full Kummer coordinates have an exact
two-valued addition correspondence but about `N/2` labels, much finer than a
Wagner list. The prospective control tests whether negation-invariant Mumford
`u` buckets retain the quotient-like requirements `A=O(1)` and `D=O(B)` after
coarsening to 8 and 16 balanced labels. Full scalar Kummer orbits and hidden
scalar intervals are positive controls; a balanced random labeling is the
negative control. [pcc:unverified]

The exact census confirms the granularity gap. Full Kummer orbits have 90
labels on the 179-element group, forward maximum `A=2`, and reverse
`D/B<2`. Oracle scalar intervals retain `A=2,D/B=2` after coarsening.
In contrast, each natural Mumford family has `A=8,D/B=8` at eight buckets;
at sixteen buckets it has `A=16,D/B>=15.625`. Thus the computable coarse
labels are essentially the complete incidence relation, while the useful
two-valued law remains confined to near-element resolution. [pcc:unverified]

## Torsion-character protocol

The [torsion-character note](torsion_character_limit.md) tests whether small
auxiliary torsion or a pairing can supply the missing coarse character. A
prime-order source has no nontrivial homomorphism to a target whose order is
not divisible by that prime. A nontrivial pairing therefore lands in the full
order-`r` roots of unity and inherits embedding degree `ord_r(p)`. The frozen
ledger computes this degree for the existing fixtures and locates the
target-field `L(1/3)` boundary; it records no timings. [pcc:unverified]

The exact fixture ledger separates the special and generic-looking cases. The
order-seven witness has embedding degree one. The prime components of orders
233, 179, 2719, and 2083 have degrees 232, 89, 1359, and 1041 respectively,
equal to one-half or all of `r-1`. The constant-free target-field proxy trends
to exponent zero for constant and logarithmic degree, remains bounded away
from zero at `k=(log p)^2/(log log p)^2`, and grows above that boundary. Thus
pairings retain the proved special-family result but do not provide a uniform
coarse character for generic fixed-genus inputs. [pcc:unverified]

## Isogeny-model smoothing protocol

The [isogeny smoothing note](isogeny_smoothing_limit.md) asks whether many
isogenous curve models can amplify a rare small-factor-base decomposition. If
each visited model succeeds with probability at most `p^-beta`, `M` models
raise it by at most `M`. The frozen ledger uses the generous genus-two
`(2,2)` envelope of 15 neighbors per vertex and degree four per edge. It
compares subexponential graph radius with the radius required to remove a
fixed relation exponent; no timing or empirical distribution claim is made.
[pcc:unverified]

The ledger confirms the asymptotic conservation law. At 4096 base-field bits,
depth 64 visits at most `p^0.061` models and leaves relation exponents 0.189,
0.439, and 0.939 from starting exponents 1/4, 1/2, and 1. Cancelling those
exponents requires depths 263, 525, and 1049 and model counts already equal to
`p^0.25`, `p^0.50`, and `p^1.00`. Blind isogeny expansion therefore cannot
create a generic subexponential inverter; only a separately proved,
recognizable exceptional model could evade the bound. [pcc:unverified]

The [isogeny structural note](isogeny_structural_invariants.md) classifies that
exceptional-model escape hatch. Absolute simplicity prevents every
lower-genus abelian quotient and every curve cover to positive lower genus,
throughout the isogeny class. The common rational endomorphism algebra also
fixes the available torsion symmetries, while Frobenius fixes the embedding
degree. Only coordinate-dependent relation smoothness remains open; it would
need a direct recognizer rather than blind graph expansion. [pcc:unverified]

The [moving-frame note](moving_frame_smoothing_limit.md) tests an adaptive
coordinate recognizer. `PGL_2` can normalize every split degree-two or
degree-three target into a fixed displayed base. If a logged base is
co-transformed, however, membership is exactly invariant. If the displayed
base is held fixed, its pullback is a new target-dependent base with unknown
logs. The frozen finite census distinguishes these two cases without timing
claims. [pcc:unverified]

The census confirms the dichotomy exactly. Adaptive frames hit the fixed
displayed base for all 465 pairs and all 4,495 triples, but create 465 and
4,495 distinct target-dependent pullback bases. Co-transforming the logged
four-point base preserves only the original 6 pair hits and 4 triple hits.
Thus moving frames can certify coordinate smoothness but do not create
reusable factor-base logarithms. [pcc:unverified]

The [moving-base coverage note](moving_base_coverage_limit.md) asks whether
many adaptive bases can share their setup. A base of size `p^alpha` and a
family of `p^mu` logged frames cover all split degree-`g` targets only if
`mu+g*alpha>=g`. The minimax choice is
`alpha=mu=g/(g+1)`, still polynomial, while one universal shared log table
contains `Omega(p)` atoms. The frozen ledger records the tradeoff for genera
2--7. [pcc:unverified]

The ledger gives minimax exponents `2/3,3/4,4/5,5/6,6/7,7/8` for genera
2--7. Minimizing total base entries instead chooses the universal table and
retains exponent one. Hence neither many small adaptive bases nor a shared
atom table turns the moving-frame construction into `p^o(1)` setup.
[pcc:unverified]

The [flat-descent note](flat_descent_limit.md) tests avoiding all precomputed
logs by recursively decomposing the target-dependent atoms. Each rewrite
replaces degree-one points by degree-one points, so no norm or degree falls.
The frozen mixing ledger records that subexponential depth explores only
`p^o(1)` atoms; generic cycles still appear at `p^(1/2)` and full coverage at
`p`. A structured recursion with a new monotone invariant remains outside
this model. [pcc:unverified]

At 4096 base-field bits and depth 64, the ledger reaches only exponents 0.016
through 0.045 for genera 2--7, leaving random-target miss exponents 0.984
through 0.955. The birthday and coverage thresholds remain 1/2 and 1. Thus
recursive moving frames do not become an individual-logarithm descent merely
by being iterated. [pcc:unverified]

The [small-coordinate descent note](small_coordinate_descent_limit.md) tests
least-residue coordinate height as the missing invariant. On the genus-two
controls, distinct-abscissa triples produced zero degree-one targets in all
four fields, even when the triple load reached 10.98 per Jacobian class and
the sums covered 4,098 of 4,166 classes. This is an exact geometric
degeneracy: `L(T+2*infinity)=L(2*infinity)`, so every three-to-one rewrite is
the target padded by a hyperelliptic inverse pair. Fixed arity also requires
factor-base exponent at least `g/k`; subexponential bases force growing
arity. The remaining small-coordinate lane is a complete growing-arity
circuit inverter with `p^-o(1)` success and `exp(O(k^2))` work, not the
already-closed two-variable Coppersmith/Semaev proposal. [pcc:unverified]

The [arity-four height note](arity_four_height_limit.md) then tests the first
nondegenerate rewrite. The exact section family
`(y+b)/(x-a)+c*x+d` produces abundant split quartics, all replayed in the
source Jacobian. Recursive height closure is not stable across fields: the
least full seed is `H=7=0.962*sqrt(p)` at `p=53` but `H=3=0.384*sqrt(p)` at
`p=61`, so the frozen two-fixture falsifier fails. The small-seed successes
are first-bridge cascades in a global relation hypergraph, not consistent
strict contraction: only 32/50 and 49/67 large-fixture targets have any
strictly lower-height rewrite. Random arity-four relations are an exact cheap
primitive, but on-demand use remains flat recursion and global use touches
`Theta(p)` point unknowns. [pcc:unverified]

The [bootstrap-percolation note](bootstrap_percolation_limit.md) charges the
first-bridge cascade itself. In the frozen independent-child model the exact
transition constant is `(k-1)^(k-1)/k^k`; an explicit seed of size `p^alpha`
needs `p^((k-1)(1-alpha)-o(1))` alternatives per root. Balancing a global
edge table against seed linear algebra gives `alpha=k/(k+1)` and exponent
`2k/(k+1)`, hence `8/5` for arity four. The finite calibration also retains
large errors, up to `0.910`, between mean-field closure and the exact curve
hypergraph. Explicit bootstrap is therefore not a subexponential descent;
the surviving obligation is a `p^o(1)` implicit relation operator that
supplies the alternatives without enumerating edges or point unknowns.
[pcc:unverified]

The [implicit section-incidence note](implicit_section_incidence_limit.md)
constructs that operator for an explicit seed. Mapping a child `P=(x,y)` to
`(x,(y+b)/(x-a))`, with the exact conjugate tangent limit, turns each
arity-four section into a four-point affine line. Pair-line hashing therefore
recovers all seed-contained sections in `O(B^2)` work and state. It agrees
with exhaustive enumeration on every target and all 76 height panels over
`p=11,31,53,61`, including 1,354 tangent-limit relations, with no rejected
four-point bucket. The compression does not solve coverage: `B^4/p^2`
mixing capacity requires `B=p^(1/2-o(1))`, charging exponent at least one for
both the query and sparse seed-log linear algebra. The next obligation is a
compressed large logged set and log functional, not another explicit small
seed. [pcc:unverified]

The [known-log progression note](known_log_progression_limit.md) checks a
compact large-set candidate. A rank-`d` scalar grid with `M` parameter
tuples has at most `k^d M` distinct `k`-fold sums, although it has `M^k`
formal words. At arity four, an interval of known multiples reaches at most
`4M-3` group targets. Subexponential grid size therefore has subexponential
fourfold coverage, even if its logs are supplied for free. [pcc:unverified]

| Fixture | Scope |
| --- | --- |
| [Frey–Rück script](frey_ruck_witness.py) and [output](frey_ruck_witness.txt) | Point counts, pairing, bilinearity and discrete logarithm in one subgroup of order seven over $\mathbb F_{29}$ |
| [Evaluation-code script](subexp_code_check.py) and [output](subexp_code_check.json) | Evaluation-code rank versus direct Jacobian addition on 3,906 subsets of a fixed point list over $\mathbb F_{29}$ |
| [Wagner partition script](wagner_partition_control.py) and [output](wagner_partition_control.json) | Exact partition census and exhaustive merge ambiguity on a prime-order 179 subgroup over $\mathbb F_{31}$ |
| [Wagner ambiguity ledger](wagner_ambiguity_ledger.py) | Conditional exponent accounting for ambiguity retained through a merge tree |
| [Differential-state script](wagner_differential_control.py) and [output](wagner_differential_control.json) | Exhaustive support of `q(x+y)` with and without carrying `q(x-y)` on the order-179 fixture |
| [Cross-field differential script](wagner_differential_crossfield.py) and [output](wagner_differential_crossfield.json) | Exact eight-bucket replication on prime-order groups 233, 179, and 2719 |
| [Kummer incidence script](kummer_incidence_control.py) and [output](kummer_incidence_control.json) | Forward ambiguity, reverse degree, balance, and granularity for exact and coarse Kummer labels |
| [Torsion-character ledger](torsion_character_ledger.py) and [output](torsion_character_ledger.json) | Exact fixture embedding degrees and a symbolic target-field complexity boundary |
| [Isogeny smoothing ledger](isogeny_smoothing_ledger.py) and [output](isogeny_smoothing_ledger.json) | Model-count, graph-depth, composite-degree, and relation-exponent tradeoff |
| [Isogeny structural ledger](isogeny_structural_ledger.py) and [output](isogeny_structural_ledger.json) | Lower-genus quotient, cover, symmetry, Frobenius, and coordinate-smoothing decision matrix |
| [Moving-frame script](moving_frame_smoothing_control.py) and [output](moving_frame_smoothing_control.json) | Adaptive fixed-display smoothing versus covariant transport of a logged factor base |
| [Moving-base coverage ledger](moving_base_coverage_ledger.py) and [output](moving_base_coverage_ledger.json) | Base-size, base-family, union, and coverage exponents for genera 2--7 |
| [Flat-descent ledger](flat_descent_ledger.py) and [output](flat_descent_ledger.json) | Recursive breadth, random-target, birthday, and full-coverage thresholds for genera 2--7 |
| [Small-coordinate descent control](small_coordinate_descent_control.py) and [output](small_coordinate_descent_control.json) | Exact genus-two triple contraction census plus fixed- and growing-arity capacity ledgers for genera 2--7 |
| [Arity-four height control](arity_four_height_control.py) and [output](arity_four_height_control.json) | Exhaustive normalized sections, direct Jacobian replay, strict contraction, and recursive height closure on four genus-two prime fields |
| [Bootstrap-percolation ledger](bootstrap_percolation_ledger.py) and [output](bootstrap_percolation_ledger.json) | Exact AND--OR transition constants, fully charged exponents, genus 2--7 comparison, and finite calibration against the arity-four controls |
| [Implicit section-incidence control](implicit_section_incidence_control.py) and [output](implicit_section_incidence_control.json) | Exact pair-line reconstruction versus exhaustive sections on every target and retained seed, including tangent and Weierstrass cases |

## Reproduce the exact checks

Use the checked Sage launcher from the repository root. For a source checkout without the launcher, follow the [Sage release instructions](../../docs/SAGE_RELEASE.md).

```sh
fixture_dir=experiments/prime-field-subexponential
replay_dir="$(mktemp -d)"
./sage -python "$fixture_dir/frey_ruck_witness.py" > "$replay_dir/frey_ruck_witness.txt" &&
  diff -u "$fixture_dir/frey_ruck_witness.txt" "$replay_dir/frey_ruck_witness.txt"
./sage -python "$fixture_dir/subexp_code_check.py" > "$replay_dir/subexp_code_check.json" &&
  diff -u "$fixture_dir/subexp_code_check.json" "$replay_dir/subexp_code_check.json"
python3 "$fixture_dir/wagner_partition_control.py" |
  diff -u "$fixture_dir/wagner_partition_control.json" -
python3 -m py_compile "$fixture_dir/wagner_partition_control.py"
python3 "$fixture_dir/wagner_ambiguity_ledger.py" |
  diff -u "$fixture_dir/wagner_ambiguity_ledger.json" -
python3 -m py_compile "$fixture_dir/wagner_ambiguity_ledger.py"
python3 "$fixture_dir/wagner_differential_control.py" |
  diff -u "$fixture_dir/wagner_differential_control.json" -
python3 -m py_compile "$fixture_dir/wagner_differential_control.py"
python3 "$fixture_dir/wagner_differential_crossfield.py" |
  diff -u "$fixture_dir/wagner_differential_crossfield.json" -
python3 -m py_compile "$fixture_dir/wagner_differential_crossfield.py"
python3 "$fixture_dir/kummer_incidence_control.py" |
  diff -u "$fixture_dir/kummer_incidence_control.json" -
python3 -m py_compile "$fixture_dir/kummer_incidence_control.py"
python3 "$fixture_dir/torsion_character_ledger.py" |
  diff -u "$fixture_dir/torsion_character_ledger.json" -
python3 -m py_compile "$fixture_dir/torsion_character_ledger.py"
python3 "$fixture_dir/isogeny_smoothing_ledger.py" |
  diff -u "$fixture_dir/isogeny_smoothing_ledger.json" -
python3 -m py_compile "$fixture_dir/isogeny_smoothing_ledger.py"
python3 "$fixture_dir/isogeny_structural_ledger.py" |
  diff -u "$fixture_dir/isogeny_structural_ledger.json" -
python3 -m py_compile "$fixture_dir/isogeny_structural_ledger.py"
python3 "$fixture_dir/moving_frame_smoothing_control.py" |
  diff -u "$fixture_dir/moving_frame_smoothing_control.json" -
python3 -m py_compile "$fixture_dir/moving_frame_smoothing_control.py"
python3 "$fixture_dir/moving_base_coverage_ledger.py" |
  diff -u "$fixture_dir/moving_base_coverage_ledger.json" -
python3 -m py_compile "$fixture_dir/moving_base_coverage_ledger.py"
python3 "$fixture_dir/flat_descent_ledger.py" |
  diff -u "$fixture_dir/flat_descent_ledger.json" -
python3 -m py_compile "$fixture_dir/flat_descent_ledger.py"
python3 "$fixture_dir/small_coordinate_descent_control.py" |
  diff -u "$fixture_dir/small_coordinate_descent_control.json" -
python3 -m py_compile "$fixture_dir/small_coordinate_descent_control.py"
python3 "$fixture_dir/arity_four_height_control.py" |
  diff -u "$fixture_dir/arity_four_height_control.json" -
python3 -m py_compile "$fixture_dir/arity_four_height_control.py"
python3 "$fixture_dir/bootstrap_percolation_ledger.py" |
  diff -u "$fixture_dir/bootstrap_percolation_ledger.json" -
python3 -m py_compile "$fixture_dir/bootstrap_percolation_ledger.py"
python3 "$fixture_dir/implicit_section_incidence_control.py" |
  diff -u "$fixture_dir/implicit_section_incidence_control.json" -
python3 -m py_compile "$fixture_dir/implicit_section_incidence_control.py"
```

The two frozen outputs are retrospective producer fixtures from the research workspace, using Conda SageMath 10.10 and Python 3.14.10. The scripts pin their random seeds. Both scripts were replayed in that environment before the import, with byte-for-byte agreement against the frozen outputs. The repository’s patched Sage launcher was unavailable for that replay. The outputs cover exact finite-field arithmetic with no timings. The evaluation-code script uses exhaustive enumeration. [pcc:unverified]

## Proof status

The written proofs and their hypotheses are in the research note. A Lean formalization remains open. It would need the abelian-surface classification and pairing results for the genus-two family, the character estimates and Riemann–Roch evaluation for the coverage result, and the small-place generation and exact subgroup relation arguments for the growing-genus bound. The mathematical claims and finite fixtures have unverified PCC standing. [pcc:unverified]


## Fixed-genus strategy ledger

The [genus 2--7 strategy ledger](best_strategy_genus_2_7.md) separates three end-to-end exponents: Pollard rho, balanced smoothness-only index calculus, and the proved double-large-prime method. Under a bounded-degree plane model and a cyclic degree-zero class group (or known class-group structure), the last has expected time \(\widetilde O(p^{2-2/g})\). It improves the accounted exponent in genera 3--7 and ties rho in genus 2, but remains exponential in \(\log p\); it is not the requested fixed-genus subexponential breakthrough. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/strategy_exponents.py" |
  diff -u "$fixture_dir/strategy_exponents.json" -
python3 -m py_compile "$fixture_dir/strategy_exponents.py"
```


## Fixed-genus oversampling controls

The [oversampling regularity note](oversampling_regular_limit.md) tests whether deliberately creating multiple transverse branch-product solutions lowers Macaulay stabilization degree. The large-field controls plant up to ten solutions over $\mathbb F_{101}$, exhaust every branch assignment, and record the cumulative quotient through degree six. They do not establish an asymptotic solving-degree bound or a subexponential algorithm. [pcc:unverified]

The [semi-regular branch analysis](semiregular_branch_barrier.md) compares those degrees with the Hilbert/Krawtchouk prediction and records genus 2–7 ledgers for branch degrees two through four. It identifies the low-degree-syzygy requirement for a successful direct algebraic attack; it is a model calculation, not a lower bound. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/high_density_branch_regular.py" |
  diff -u "$fixture_dir/high_density_branch_regular.json" -
python3 "$fixture_dir/multiplanted_branch_regular.py" |
  diff -u "$fixture_dir/multiplanted_branch_regular.json" -
python3 "$fixture_dir/semiregular_krawtchouk_ledger.py" |
  diff -u "$fixture_dir/semiregular_krawtchouk_ledger.json" -
python3 "$fixture_dir/semiregular_branch_degree_ledger.py" |
  diff -u "$fixture_dir/semiregular_branch_degree_ledger.json" -
```

## Structured split-abscissa control

The [structured-abscissa note](structured_abscissa_limit.md) compares every split-fiber arithmetic-progression set on the genus-two control curve over $\mathbb F_{101}$ with matched random panels. All 112 systems certify at degree four. This is finite negative evidence, not an asymptotic lower bound or a subexponential algorithm. [pcc:unverified]

The run also fixes a sparse-row bug for zero planted parameters and includes a one-variable regression.

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/certificate_zero_regression.py"
python3 "$fixture_dir/structured_abscissa_search.py" |
  diff -u "$fixture_dir/structured_abscissa_search.json" -
python3 -m py_compile \
  "$fixture_dir/binary_graeffe_macaulay.py" \
  "$fixture_dir/binary_split_norm_control.py" \
  "$fixture_dir/toy_jacobian.py" \
  "$fixture_dir/multisection_span_control.py" \
  "$fixture_dir/structured_abscissa_search.py" \
  "$fixture_dir/certificate_zero_regression.py"
```

## Growing-genus cover transfer

The [cover-lift note](cover_lift_limit.md) records why pulling a fixed-genus DLP into a growing-genus cover does not compose with the existing all-small-place algorithm to give $p^{o(1)}$ work. The transfer is injective away from the cover degree, but degree-one base setup costs $p^{1-o(1)}$; partial lifts pay the Prym dimension, and complete fibers collapse to the source relation problem. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/cover_lift_tradeoff.py" |
  diff -u "$fixture_dir/cover_lift_tradeoff.json" -
```

## Folded split-fiber list recovery

The [folded list-recovery note](folded_list_recovery_limit.md) rewrites norm inversion as recovery in $RS_b\times RS_c$ from coordinate lists that are unions of two lines. Folding $\Theta(\sqrt{\log p})$ coordinates gives subexponential explicit input and expected output, but ordinary folded-RS recovery sees lists of size $2^f$ and requires the impossible condition $f=\Omega(2^f\log^2p)$. This is a conditional target, not an algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/folded_list_recovery_ledger.py" |
  diff -u "$fixture_dir/folded_list_recovery_ledger.json" -
python3 "$fixture_dir/folded_split_blocks.py" |
  diff -u "$fixture_dir/folded_split_blocks.json" -
python3 "$fixture_dir/cartesian_folded_linear.py" |
  diff -u "$fixture_dir/cartesian_folded_linear.json" -
```

## Composed split-root controls

The [composed-root note](composed_root_limit.md) tests complete multiplicative cosets, giving root polynomials $P(X^2)$, $XP(X^2)$, $P(X^4)$, and $XP(X^4)$. All 70 composed panels have the same certificate degrees as 70 matched random controls. Sparse right-hand sides alone do not create an early rank surplus. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/composed_abscissa_search.py" |
  diff -u "$fixture_dir/composed_abscissa_search.json" -
```

## Projective two-line decoder target

The [projective subspace-list note](projective_subspace_list_limit.md) shows why treating each two-line symbol as one subspace erases the constraint, while ordinary affine list recovery incurs a mandatory factor of $p-1$ from scalar copies. All seven exact split panels have a one-dimensional homogeneous kernel: 101 affine vectors, 100 nonzero representatives, and one projective orbit. A positive decoder must preserve the union and quotient scalar orbits. This is a scope result, not a new decoder or subexponential algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/projective_scaling_control.py" |
  diff -u "$fixture_dir/projective_scaling_control.json" -
```

## Paired hyperplane-transversal scope

The [paired-transversal note](paired_hyperplane_transversal.md) identifies the projective inverse with a non-spanning transversal of $m=d+g-1$ Vandermonde/RS row pairs. Every exact genus-two panel has one deficient signing and one projective kernel. Fixed excess alone cannot supply a generic decoder: a determinant reduction embeds Subset Sum in arbitrary prime-field row pairs with $m=d+1$. The reduction uses projectively repeated forcing pairs and does not establish hardness for the structured curve rows. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/paired_hyperplane_control.py" |
  diff -u "$fixture_dir/paired_hyperplane_control.json" -
python3 "$fixture_dir/paired_subset_sum_control.py" |
  diff -u "$fixture_dir/paired_subset_sum_control.json" -
```

## Scalar RS two-list limit

The [scalar two-list note](rs_two_list_subset_sum.md) proves that exact Reed--Solomon list recovery from two values per coordinate is modular Subset Sum at redundancy one. Two exhaustive panels over $\mathbb F_{101}$ verify that the subset equation, dual syndrome, and augmented-Vandermonde rank test agree on all 128 choices. This does not establish hardness for the coupled hyperelliptic product code; it shows that RS structure and list size two alone are not enough. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/rs_two_list_subset_sum.py" |
  diff -u "$fixture_dir/rs_two_list_subset_sum.json" -
```

## Conjugate-center Hankel quotient

The [conjugate-center note](conjugate_hankel_quotient.md) splits each branch slope as $-v/u\pm y/u$. The sign-independent Hankel term satisfies the order-$g$ recurrence defined by $u$, so it has rank at most $g$. In the growing genus-two panels, quotienting that center leaves a maximal-rank $(q-1)\times q$ signed matrix for every signing and reduces the final test to two residual equations. Their multilinear supports are nevertheless almost maximal: 63/62 of 63, 91/92 of 92, and 253/252 of 255 available monomials. The residual truth-table cut ranks reach 8 at seven slots and 16 at nine slots, attaining the full central-cut width and matching the meet-in-the-middle state scale. Exhausting all balanced bipartitions shows that both nine-slot residuals have rank 16 on all 126 cuts; the width is therefore unchanged by variable reordering. This is a compressed determinant formulation, not an exponent improvement. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/conjugate_hankel_quotient.py" |
  diff -u "$fixture_dir/conjugate_hankel_quotient.json" -
```

## Polynomial Cornacchia limit

The [Cornacchia note](polynomial_cornacchia_limit.md) rewrites signed-fiber norm inversion as rational reconstruction from a chosen CRT square root of \(f\bmod U_0\). The reconstruction is efficient after the signs are known, but the critical degree budget gives \(m\) homogeneous equations in \(m+1\) coefficients for every allocation. Across all 1,016 sign assignments in the seven exact genus-two panels, every reconstruction kernel has projective dimension one; only the final target congruence isolates the planted regular candidate. This is a scope control, not a subexponential norm solver. [pcc:unverified]

~~~sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/polynomial_cornacchia_control.py" |
  diff -u "$fixture_dir/polynomial_cornacchia_control.json" -
python3 -m py_compile "$fixture_dir/polynomial_cornacchia_control.py"
~~~

## Structured residual tensor-width census

The [structured tensor-width note](structured_tensor_width_limit.md) exhausts every distinct split-fiber arithmetic or geometric progression of lengths seven through nine on the genus-two control curve over $\mathbb F_{101}$, together with matched random panels. Across 41 structured and 41 random panels, progression structure does not lower the minimum balanced flattening rank. This is finite negative evidence, not an asymptotic lower bound or a subexponential algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/structured_tensor_width_search.py" |
  diff -u "$fixture_dir/structured_tensor_width_search.json" -
python3 -m py_compile "$fixture_dir/structured_tensor_width_search.py"
```


## Structured residual displacement-rank census

The [displacement-rank note](structured_displacement_rank_limit.md) tests four standard Stein/Sylvester operators, cyclic and nilpotent shifts, and every binary/Gray/bit-reversed row-column order pair on the 41 structured residual panels and 41 matched random controls. Seven- and nine-slot tables have full row displacement rank; eight-slot minima are 14 or 15 out of 16 in both arms. Standard one-dimensional displacement generators do not compress these finite tables. This is finite negative evidence, not an asymptotic lower bound or a subexponential algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/structured_displacement_rank.py" |
  diff -u "$fixture_dir/structured_displacement_rank.json" -
python3 -m py_compile "$fixture_dir/structured_displacement_rank.py"
```


## Elliptic-DLP reduction to every fixed hyperelliptic genus

The [elliptic-quotient note](elliptic_quotient_reduction.md) gives an explicit degree-$d$ map from a genus-$g$ hyperelliptic curve to any supplied elliptic curve, with $d=\lceil(g+1)/2\rceil$. A bounded shift search produces exactly $2g+2$ branch points, and norm after pullback is multiplication by $d$. Consequently, a universal $p^{o(1)}$ algorithm for fixed-genus hyperelliptic Jacobians would imply a classical subexponential elliptic-curve DLP algorithm. For $g\ge3$, the constructed curve has a rational branch point, so the implication already applies to universal odd-degree hyperelliptic algorithms. This is a scope reduction, not a DLP algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/elliptic_hyperelliptic_cover_control.py" |
  diff -u "$fixture_dir/elliptic_hyperelliptic_cover_control.json" -
python3 -m py_compile "$fixture_dir/elliptic_hyperelliptic_cover_control.py"
```


## Paired evaluation-arrangement state count

The [paired-arrangement note](paired_arrangement_cohomology_limit.md) enumerates the complete evaluation-row matroid in all seven binary genus-two panels. At nine slots, 43,401 of 43,758 maximal subsets are bases, and the top Orlik--Solomon dimension is 19,098 versus the uniform maximum 19,448. Every balanced slot cut also has full matroid connectivity. Thus both the standard hyperplane-arrangement recurrence and pair-preserving matroid DP retain exponential state width rather than $p^{o(1)}$. This is a finite state-space diagnostic, not an arithmetic-circuit lower bound. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/paired_arrangement_mobius.py" |
  diff -u "$fixture_dir/paired_arrangement_mobius.json" -
python3 -m py_compile "$fixture_dir/paired_arrangement_mobius.py"
The [dimension ledger](elliptic_locus_dimension.md) bounds this cover locus inside hyperelliptic moduli. Its codimension is at least 1, 2, 2, 4, 4, and 6 in genera 2–7, respectively, so the reduction does not obstruct a carefully quantified density-one theorem. Such a theorem must state its curve distribution and bound the exceptional set. [pcc:unverified]

```sh
python3 "$fixture_dir/elliptic_locus_dimension.py" |
  diff -u "$fixture_dir/elliptic_locus_dimension.json" -
```


## Paired transversal span-state census

The [span-state note](paired_span_state_limit.md) tests whether partial branch assignments merge when keyed by their canonical evaluation-row span. Every balanced partial transversal is injective through twelve slots, including all 1,638 balanced subsets in three extended planted panels. In the twelve-slot panel, every ten-slot subset still has 955–987 distinct spans among 1,024 assignments. Full-rank branches collapse only at saturation, after the exponential frontier has been enumerated. This is a finite diagnostic, not a lower bound on every paired-transversal algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/paired_span_state_control.py" |
  diff -u "$fixture_dir/paired_span_state_control.json" -
python3 -m py_compile "$fixture_dir/paired_span_state_control.py"
```


## Self-adjoint interpolation-projection principal minors

The [interpolation-projection note](interpolation_projection_principal_minors.md) gives a sharper curve-specific form at saturation. Relative to an invertible base signing, branch flips satisfy $M_S=(I+\operatorname{diag}(1_S)K)E$, where $K=\operatorname{diag}(c)P$, $P^2=P$, and $\operatorname{rank}P=\lfloor h/2\rfloor$. Explicit Lagrange-residue weights make both $P$ and $K$ diagonally self-adjoint. All 4,092 square assignments through $h=11$ verify $\det M_S=\det(E)\det((I+K)_{S,S})$; the deficient counts by depth are $1,1,1,1,1,3,3,7,14,22$. This is a new structured search target, not yet a subexponential algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/interpolation_projection_control.py" |
  diff -u "$fixture_dir/interpolation_projection_control.json" -
python3 -m py_compile "$fixture_dir/interpolation_projection_control.py"
```


The singular-minor condition has an exact theta-divisor interpretation. A deficient square signing reconstructs a norm cofactor of degree at most $g-1$ and a residual effective divisor completing the partial sum to the Jacobian target. All 4,092 assignments were checked: at $h=11$, 22 theta hits occur versus the mixed-model prediction $2048/101=20.28\ldots$, but only one hit uses the supplied remaining slot. Random theta probing therefore costs $\widetilde O(p)$ and is not a subexponential DLP algorithm. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/principal_minor_jacobian_equivalence.py" |
  diff -u "$fixture_dir/principal_minor_jacobian_equivalence.json" -
python3 -m py_compile "$fixture_dir/principal_minor_jacobian_equivalence.py"
```


The principal-minor pullback has Boolean degree $\lfloor h/2\rfloor$ but is not sparse or low-width in the measured panels. At $h=11$, 1,013 of 1,024 degree-allowed coefficients and 792 Walsh coefficients are nonzero, while 461 of 462 balanced cuts have maximum flattening rank 32. This rules out ordinary sparse interpolation and bounded-width tensor contraction as explanations for a speedup in these controls. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/principal_minor_spectrum_control.py" |
  diff -u "$fixture_dir/principal_minor_spectrum_control.json" -
python3 -m py_compile "$fixture_dir/principal_minor_spectrum_control.py"
```


The compressed rank-one branch updates generate the full matrix algebra rather than a commutative or bounded-block algebra. In every panel, the natural first $q=\lfloor h/2\rfloor$ updates and every balanced subset generate $M_q(\mathbf F_{101})$. At $h=11$, 378 of 462 five-update subsets have a direct outer-product basis certificate, and exact closure proves all 462 full. Simultaneous diagonalization and fixed small-block recurrences therefore do not explain a speedup in these controls. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/principal_minor_update_algebra.py" |
  diff -u "$fixture_dir/principal_minor_update_algebra.json" -
python3 -m py_compile "$fixture_dir/principal_minor_update_algebra.py"
```


The theta-hit signings show no affine-code, Hamming-cluster, or exceptional-Fourier structure in the largest control. The 22 hits at $h=11$ affinely span $\mathbf F_2^{11}$, have no one-bit edges, and have maximum Walsh magnitude 16, equal to the median of 64 matched random subsets; their pair-XOR multiplicity is also inside the random range. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/theta_solution_geometry.py" |
  diff -u "$fixture_dir/theta_solution_geometry.json" -
python3 -m py_compile "$fixture_dir/theta_solution_geometry.py"
```


Projection structure alone is insufficient: modular Subset Sum embeds in singular-principal-submatrix search even when $P$ is a symmetric idempotent of exactly half ambient rank and $K=DP$ is diagonally self-adjoint. The rank-one block gives $\det((I+K)_{S,S})=1-T^{-1}\sum_{i\in S}w_i$; identity padding attains half rank without introducing zeros. Three exhaustive controls verify every determinant. A positive solver must use the actual interpolation kernel beyond these abstract properties. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/scaled_projection_subset_sum.py" |
  diff -u "$fixture_dir/scaled_projection_subset_sum.json" -
python3 -m py_compile "$fixture_dir/scaled_projection_subset_sum.py"
```


The interpolation flip matrix is Cauchy-like: every curve panel through $h=11$ satisfies $\operatorname{rank}(XK-KX)=2$, and every principal submatrix has displacement rank at most two. This accelerates evaluation of a specified determinant but not the search: the half-rank Subset Sum gadgets have the same rank-two displacement under distinct diagonal nodes. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/interpolation_projection_displacement.py" |
  diff -u "$fixture_dir/interpolation_projection_displacement.json" -
python3 -m py_compile "$fixture_dir/interpolation_projection_displacement.py"
```


A free residual theta hit does not improve the end-to-end exponent. With factor-base size $p^\beta$ and theta-hit cost $p^\sigma$, collection costs $p^{\sigma+g-1-(g-2)\beta}$ and sparse linear algebra costs $p^{2\beta}$. Random probing ($\sigma=1$) optimizes to exponent 2; even a hypothetical polylogarithmic theta-hit oracle ($\sigma=0$) optimizes only to $2-2/g$, the current baseline. A breakthrough must force the prescribed residual slots or bypass factor-base linear algebra. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/theta_relation_exponent_ledger.py" |
  diff -u "$fixture_dir/theta_relation_exponent_ledger.json" -
```


With the residual fixed, norm inversion is exactly orientation selection among split prime ideals. A flip changes the Jacobian contribution by $-2P_i$, so every orientation has the same image in $J/2J$; on an odd prime-order component the equation is ordinary subset sum after scaling by $-1/2$. All 1,016 full-panel orientations verify the identity and each panel has one target orientation. Cornacchia/Riemann--Roch reconstructs after orientation but does not choose it. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/split_prime_orientation_control.py" |
  diff -u "$fixture_dir/split_prime_orientation_control.json" -
python3 -m py_compile "$fixture_dir/split_prime_orientation_control.py"
```

## Split-prime additive-structure control

The [additive-structure note](split_prime_additive_structure_limit.md) compares the exact fixed-residual orientation instances with uniform elements of (2J) and with doubled classes of distinct random curve points. It exhausts every subset and measures collision counts, balanced-layer buckets, and minimum signed-relation support. Every constructed panel lies inside both matched ranges. The collision-free nine-slot panel is matched by 30 of 256 doubled-point controls, so it is not evidence of an exploitable invariant. This is finite negative evidence, not an average-case hardness result. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/split_prime_additive_structure.py" |
  diff -u "$fixture_dir/split_prime_additive_structure.json" -
python3 -m py_compile "$fixture_dir/split_prime_additive_structure.py"
```

## Split norm Hessian algebra

The [Hessian-algebra note](norm_hessian_algebra_limit.md) tests whether the convolutional quadratic norm equations admit a common eigenbasis or bounded invariant blocks. In every exact split panel with section dimension (r=2,ldots,7), their Hessians generate the full algebra (M_r(mathbf F_{101})); almost every pair is noncommuting. This rules out simultaneous diagonalization and common-block spectral inversion in the measured panels, but not a nonlinear convolutional solver or an asymptotic exponent improvement. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/norm_hessian_algebra.py" |
  diff -u "$fixture_dir/norm_hessian_algebra.json" -
python3 -m py_compile "$fixture_dir/norm_hessian_algebra.py"
```

## Rank-four norm Hessian displacement

The [Hessian-displacement note](norm_hessian_displacement_limit.md) records a surviving positive structure. In homogeneous (B,C) coefficient coordinates, every Hessian of (wB^2-2vBC-uC^2) satisfies (operatorname{rank}(ZQ-QZ^{mathsf T})le4) for the two-block nilpotent coefficient shift. This follows from the block-Hankel form and is independent of section dimension. Exact planted panels verify ranks 0, 2, or 4 through dimension 20. The open target is a subexponential-size displacement representation and solver for the degree-(Theta(r)) Macaulay operator; the input rank bound alone is not an exponent improvement. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/norm_hessian_displacement.py" |
  diff -u "$fixture_dir/norm_hessian_displacement.json" -
python3 -m py_compile "$fixture_dir/norm_hessian_displacement.py"
```

## Affine Macaulay displacement boundary

The [Macaulay-boundary note](macaulay_displacement_boundary_limit.md) tests whether rank-four homogeneous Hessians directly yield a compressed affine Macaulay solve. They do not: truncating multipliers at degree (D) leaves a top-layer single-shift displacement rank of at least (inom{r+D-3}{r-1}) whenever one dehomogenized equation has nonzero constant. The seven panels attain ranks 1, 2, 3, 10, 15, 56, and 84 exactly. At (D=Theta(r)) this is exponential. A positive continuation must retain a homogeneous graded recurrence or quotient the boundary implicitly; the standard truncated Toeplitz/Hankel construction does not improve the exponent. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/macaulay_displacement_boundary.py" |
  diff -u "$fixture_dir/macaulay_displacement_boundary.json" -
python3 -m py_compile "$fixture_dir/macaulay_displacement_boundary.py"
```

## Ramified Hensel branching limit

The [ramified-lifting note](ramified_hensel_limit.md) tests the constant branch-root signature from (R^2-fB^2=-uU_0). Although (Rmod f) has at most (2^{2g+1}) geometric choices, every (Bmod f^{k-1}) determines a unique compatible lift (Rmod f^k) in the generic coprime case. Reaching the bounded global degree therefore leaves (p^{deg B+1}) candidates per first signature. All seven panels verify coprimality and the executable branching ledger. A global continued-fraction or Hilbert–90 method remains open; naive local lifting does not improve the exponent. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/ramified_hensel_branching.py" |
  diff -u "$fixture_dir/ramified_hensel_branching.json" -
python3 -m py_compile "$fixture_dir/ramified_hensel_branching.py"
```

## No Pell-unit infrastructure in odd degree

The [imaginary-unit note](imaginary_unit_rank_limit.md) records that (y^2=f(x)) with (deg f=2g+1) has one point at infinity, so its affine coordinate ring has unit rank zero and units (mathbf F_p^	imes). Norm-one affine units are only (pm1). Consequently the split norm solutions do not form an orbit under a positive-rank Pell unit group. Nonconstant Hilbert–90 parameters require poles whose divisor choices reintroduce the split-prime orientation equation. The note also compares real even-degree models: their rank-one unit orbit changes generators of one principal ideal but cannot change its split-prime orientations, so regulator distance is not an orientation selector. This does not rule out unrelated real-model ideal algorithms. [pcc:unverified]

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/imaginary_unit_rank.py" |
  diff -u "$fixture_dir/imaginary_unit_rank.json" -
python3 -m py_compile "$fixture_dir/imaginary_unit_rank.py"
```

## Homogeneous norm Hilbert-function boundary

The [homogeneous Hilbert note](homogeneous_norm_hilbert_limit.md) follows the
remaining graded route after the affine Macaulay boundary blow-up. Exact
leading-ideal ranks for split norm panels in dimensions 1 through 9 agree with
the semi-regular Hilbert function or differ by one class. Dimension 10 has a
10-class terminal excess, continuing the observed even-dimensional terminal
sequence 2, 4, 8, 16, 32. It enlarges the quotient and does not lower its peak.
The corresponding semi-regular model has exponentially large quotient length.
This is finite evidence, not an asymptotic theorem, a complexity lower bound,
or an exponent improvement. [pcc:unverified]

This import also freezes the previously omitted producer fixture and its
shared signed-Hankel helper, so the dependent controls replay from a clean
checkout.

```sh
fixture_dir=experiments/prime-field-subexponential
python3 "$fixture_dir/binary_split_norm_control.py" |
  diff -u "$fixture_dir/binary_split_norm_control.json" -
python3 "$fixture_dir/homogeneous_norm_hilbert.py" |
  diff -u "$fixture_dir/homogeneous_norm_hilbert.json" -
python3 -m py_compile \
  "$fixture_dir/homogeneous_norm_hilbert.py" \
  "$fixture_dir/signed_hankel_minrank.py"
```

The [norm-tail universality note](norm_hilbert_universality_limit.md) replaces
the curve and target coefficients by independent triples. Four random triples
in every dimension 3 through 8 over each of three primes, plus one sparse
deterministic triple, reproduce the curve-derived profile exactly. This makes
the observed parity tail a stable finite feature of the norm convolution, but
it still enlarges the quotient and gives no exponent improvement.

```sh
python3 "$fixture_dir/norm_hilbert_universality.py" |
  diff -u "$fixture_dir/norm_hilbert_universality.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_universality.py"
```

The [socle note](norm_hilbert_socle_limit.md) computes the common annihilator
of all variables in the deterministic norm quotient through dimension 9. The
even controls are level of types 4, 8, and 16. The odd controls from dimension
5 onward have lower socles of dimensions 3, 14, and 46 in addition to a
one-dimensional terminal component, so they are not Gorenstein. This is an
exact finite structural control, not an asymptotic resolution or an exponent
improvement.

```sh
python3 "$fixture_dir/norm_hilbert_socle.py" |
  diff -u "$fixture_dir/norm_hilbert_socle.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_socle.py"
```

The [Lefschetz note](norm_hilbert_lefschetz_limit.md) tests every power of 16
seeded random linear forms in each deterministic quotient through dimension 9.
All 112 are weak Lefschetz and 111 are strong; one dimension-three form lies on
the strong-Lefschetz discriminant. This gives a generic maximal-rank
one-directional chain decomposition, but its chain count is the peak Hilbert
coefficient and remains exponential in the model. The result is finite
structure, not a simultaneous compression or an exponent improvement.

```sh
python3 "$fixture_dir/norm_hilbert_lefschetz.py" |
  diff -u "$fixture_dir/norm_hilbert_lefschetz.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_lefschetz.py"
```

The [resolution-width note](norm_hilbert_resolution_limit.md) converts each
exact Hilbert numerator into a cancellation-resistant lower bound on the
number of free summands in any explicit graded resolution. At dimension 10,
one shift needs at least 7,492 summands and the total needs at least 25,028.
The semi-regular model trends toward a scale near $4^r$. The exact controls
rule out a small explicit resolution for the measured quotients, not a
succinct patterned complex or an implicit elimination algorithm.

```sh
python3 "$fixture_dir/norm_hilbert_resolution_ledger.py" |
  diff -u "$fixture_dir/norm_hilbert_resolution_ledger.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_resolution_ledger.py"
```

The [module-width note](norm_hilbert_module_width_limit.md) tests whether the
quotient becomes narrow when represented over a subalgebra generated by
generic linear forms. All 105 exact nested-section profiles through dimension
nine match iterated positive Hilbert differences. In the semi-regular model
every fixed positive fraction of remaining directions still needs
exponentially many module generators; subexponential width appears only after
moving $r-o(r)$ directions into the operator algebra. This leaves simultaneous
operator compression open and claims no exponent improvement.

```sh
python3 "$fixture_dir/norm_hilbert_module_width.py" |
  diff -u "$fixture_dir/norm_hilbert_module_width.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_module_width.py"
```

The [joint-operator note](norm_hilbert_joint_operator_limit.md) closes the
explicit side of that tradeoff. For any (k) commuting linear multiplication
operators, the coefficients of ((1-t)^kH_A(t)) lower-bound the Betti width of
every graded free presentation over their polynomial ring. The dimension-ten
total bound is 12,834 for nine operators and 25,028 for ten. In the
semi-regular model, moving (r-O(\sqrt r)) directions into the operator algebra
restores an explicit scale trending toward (4^r). A circuit or oracle for all
differentials at once remains open.

```sh
python3 "$fixture_dir/norm_hilbert_joint_operator_ledger.py" |
  diff -u "$fixture_dir/norm_hilbert_joint_operator_ledger.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_joint_operator_ledger.py"
```

The [normal-form tensor note](norm_hilbert_normal_form_tensor_limit.md) tests
the most direct circuit implementation left by the joint-operator boundary.
At each peak graded layer it computes every balanced operator-Schmidt rank of
the row-echelon monomial normal form. The dimension-ten ranks range from 243
to 652 with median 583, so no variable ordering gives this fixed map a small
middle tensor bond. The complement-independent canonical quotient map still
has ranks 64 to 126 with median 105. This rules out a constant-bond linear
tensor train with a global quotient output on these controls, not a nonlinear
or distributed-output circuit.

```sh
python3 "$fixture_dir/norm_hilbert_normal_form_tensor.py" |
  diff -u "$fixture_dir/norm_hilbert_normal_form_tensor.json" -
python3 -m py_compile "$fixture_dir/norm_hilbert_normal_form_tensor.py"
```

The [higher-genus norm note](higher_genus_norm_hilbert_limit.md) extends the
homogeneous controls to 120 valid-curve profile computations over prime
fields in genera three through seven. Every aggregated panel is stable across
samples and lies coefficientwise above the matching semi-regular model;
structured terminal layers enlarge rather than collapse. For every fixed
genus 2--7, the model's normalized quotient-length logarithm still trends to
one bit per section variable, so the explicit quotient remains polynomial in
$p$ at occupancy.

```sh
python3 "$fixture_dir/higher_genus_norm_hilbert.py" |
  diff -u "$fixture_dir/higher_genus_norm_hilbert.json" -
python3 -m py_compile "$fixture_dir/higher_genus_norm_hilbert.py"
```

The [higher-genus tensor note](higher_genus_norm_tensor_limit.md) measures the
basis-invariant canonical quotient map on two valid curves per genus. At
section dimension nine the minimum balanced rank ranges from 38 in genus
three to 33 in genus seven, while median ranks range from 50 to 45. Extra
fixed-genus equations improve finite constants but do not create a
constant-bond linear tensor train with a global output.

```sh
python3 "$fixture_dir/higher_genus_norm_tensor.py" |
  diff -u "$fixture_dir/higher_genus_norm_tensor.json" -
python3 -m py_compile "$fixture_dir/higher_genus_norm_tensor.py"
```

The [short Abel-orbit control](known_log_abel_orbit_limit.md)
checks the first `p` additive multiples from every affine point on the four
retained toy genus-two fields. Neither `p=53` nor `p=61` supplies four
distinct-abscissa hits in a tested orbit prefix. This is a finite source
limit, not an asymptotic lower bound or a faster DLP algorithm. [pcc:unverified]

```sh
python3 "$fixture_dir/known_log_abel_orbit.py" |
  diff -u "$fixture_dir/known_log_abel_orbit.json" -
```

The [known-log fiber note](known_log_fiber_sourcing_limit.md) rules out a
tempting deterministic shortcut: fibers from $P_i=2^iG$. For genus at least
two, curve points whose doubles are curve points form the proper intersection
$C\cap[2]^{-1}C$, of fixed-genus size $O_g(1)$. The exact genus-two control
has only two such classes among 98 Abel classes and no three-class doubling
chain. Random known-scalar sourcing instead costs $p^{g-1+o(1)}$.

```sh
python3 "$fixture_dir/known_log_fiber_sourcing.py" |
  diff -u "$fixture_dir/known_log_fiber_sourcing.json" -
python3 -m py_compile "$fixture_dir/known_log_fiber_sourcing.py"
```

The [divisor-atom tradeoff note](known_log_divisor_atom_tradeoff_limit.md)
checks the remaining known-log relaxation. Degree-$q$ atoms cost
$p^{g-q+o(1)}$ to source, while their binary norm section has
$qg\log_2p+O_g(1)$ variables and semi-regular quotient scale
$p^{qg+o(1)}$. Degree $g$ removes the setup cost but turns the signs of
$[2^i]G$ into the original signed-binary DLP. Standard enumeration,
meet-in-the-middle, and Macaulay methods retain positive exponents.

```sh
python3 "$fixture_dir/known_log_divisor_atom_tradeoff.py" |
  diff -u "$fixture_dir/known_log_divisor_atom_tradeoff.json" -
python3 -m py_compile "$fixture_dir/known_log_divisor_atom_tradeoff.py"
```

The [unique-thinning note](unique_thinned_longsum_representation.md) uses
first and second factorial moments to show that a random subexponential
prime-field point base has exactly one length-`m` representation of a uniform
Jacobian target with probability at least `1/4-o(1)` after an appropriate
independent thinning. The bound covers fixed-genus hyperelliptic and
non-hyperelliptic curves. It is a representation-supply theorem, not an
efficient inversion algorithm or a discrete-logarithm speedup.
[pcc:unverified]

The note also sources independent completely split fibers from random
functions in `L((2g+2)P_0)` on any fixed-genus curve. Uniformly orienting
each fiber recovers nearly uniform curve points, while a compact
elementary-symmetric circuit detects sections with `m` zero slots.
Vandermonde reweighting removes local tangent nilpotence on the regular
scheme; the [frozen genus-two tangent control](unique_thinning_elimination_limit.md)
checks rank one versus rank three at one planted point. Constructing
or solving the growing scheme in `p^{o(1)}` work remains open.
[pcc:unverified]

Balanced color coding gives a second regular system: one product
equation per color, `O_g(K)` circuit gates, and `m` equations. A fixed
unique witness survives a coloring with probability
`(m!/m^m)*(1+o(1))=p^{-o(1)}`; `p^{o(1)}` trials suffice for constant
retention probability. The expanded Bezout bound remains
`p^{g+o(1)}`, and no `p^{o(1)}` solver for either positive or empty
colored systems is known. On an oriented point base, each factor is
a linear section evaluation, so the same oracle becomes a colorful
intersection problem for affine hyperplanes with one solution on the
signed unique event. [pcc:unverified]

A [frozen colored-linear positive control](unique_thinning_elimination_limit.md)
on the `p=31, K=9, m=4` signed panel gave the same unique chart point
with five SymPy Buchberger S-pairs, versus 38 for the prior signed
equations. Its coloring was chosen to retain that known witness; the
matching [designed empty control](unique_thinning_elimination_limit.md)
also finished in five S-pairs with unit basis. Typical random
colorings and growing-field cost remain open.
[pcc:unverified]

On the earlier `p=31, K=11, m=6` panel, a
[frozen colored comparison](unique_thinning_elimination_limit.md)
completed a designed positive solve in 51 S-pairs and an empty solve
in 49, while both earlier signed Buchberger and F5B arms timed out at
120 seconds after equation construction. The toy color classes have
size at most two; no growing-class solver bound follows.
[pcc:unverified]

For a general-position colored hyperplane arrangement, explicitly
intersecting the first `m-g` color classes yields
`prod_(j<=m-g) k_j=p^(g-o(1))` distinct partial components under the
explicit asymptotic schedule. This screens component enumeration,
while leaving compressed product-circuit solvers open.
[pcc:unverified]

The same oriented-point inversion is a target-conditioned AG-code
minimum-weight search: a length-`K`, dimension-`m-g+1` evaluation
code has designed distance `K-m` and Singleton bound `K-m+g`.
A unique representation is its unique projective word at the designed
distance. Finding or ruling out that word in `p^{o(1)}` total work is
the still-open oracle target. [pcc:unverified]

Standard searches do not settle it: sampling `m-g` candidate zero
positions before linear section reconstruction needs
`p^{g-o(1)}` trials on a unique witness, while half-subset
meet-in-the-middle uses `p^{g/2+o(1)}` time and memory. These are
algorithm-specific screens, not lower bounds on structured decoding.
[pcc:unverified]

A second compact oracle uses the product `P(s)` of all oriented point
evaluation forms. Its Hasse derivatives of order below `m` vanish
exactly at sections with `m` sampled zeros. There are
`binom(2m-g-1,m-g)=4^{m+o(m)}` such equations, constructible as a
`p^{o(1)}` truncated-Taylor circuit; the regular unique solution has
full-rank Jacobian. Finding or excluding roots of that circuit in
`p^{o(1)}` total work is still open. [pcc:unverified]

The [frozen Hasse control](unique_thinning_elimination_limit.md) on the
`p=31, K=9, m=4` signed panel confirmed its unique chart point and
rank-two local Jacobian. Expanded SymPy Buchberger needed 115 S-pairs
and 350 input terms, versus 38 S-pairs for the earlier signed
equations and five for the designed colored equations. This finite
expanded-input result gives no growing-parameter solver bound.
[pcc:unverified]

A fresh random linear normalization of the target-conditioned
Riemann--Roch space misses any fixed witness line with probability
`1/p`. Together with direct evaluation and Jacobian verification,
this makes the Hasse-circuit root-finding requirement an explicit
conditional input to the order-free end-to-end DLP reduction.
The root finder, including empty-instance cost, remains missing.
[pcc:unverified]

A generalized-birthday tree for `N=#J` would need lists of size
`N^(1/(log_2 m+1))=p^{o(1)}` and nested sum filters that survive
addition. The unique-thinning base is too small to feed those lists
directly; replacing the filters with arbitrary coordinate hashes
leaves at most `H^2/N` final-target coverage for `H` retained entries
per side. A coordinate-aware additive or controlled-carry filter is
an open alternative. [pcc:unverified]

For the Hasse oracle, one direction nonorthogonal to all nonconstant
evaluation forms gives `m` one-variable Taylor equations with exactly
the full geometric zero set, in `O(Km)` circuit gates. Such a
direction is found in expected `O(K(m-g))` work because `K=o(p)`.
Using `m-g+2` independently accepted directions also preserves full
local tangent rank at a fixed regular witness with failure
`p^{-2+o(1)}`. Finding or excluding the roots in `p^{o(1)}` total
work remains unresolved. [pcc:unverified]

A [frozen directional control](unique_thinning_elimination_limit.md)
on the `p=31, K=9, m=4` signed panel found the same sole chart point
with one transversal direction, but its basis had a double root and
Jacobian rank one. Four directions restored rank two and a reduced
linear basis. SymPy used 199 and 111 S-pairs respectively, versus
115 for the full Hasse system; no asymptotic solver follows.
[pcc:unverified]

The [frozen empty-target companion](unique_thinning_elimination_limit.md)
selected a regular target outside all 126 four-subset sums of that
base. One and four directions returned the unit basis in 197 and 123
S-pairs respectively, with byte-identical replay. This establishes a
finite negative control, not a bound on empty-call elimination cost.
[pcc:unverified]

The [balanced-gate degree control](unique_thinning_gate_degree_limit.md)
encoded the same one-direction positive and empty targets with 28
auxiliary gates and 32 equations of maximum degree two. Exact sparse
Macaulay reduction found no unit in either degree-two or degree-three
row space; both arms had rank 4,496 after 6,572 degree-three rows.
The separately frozen degree-four follow-up also found no unit in
either arm after 75,392 rows, with rank 42,380 in each. These finite
empty-certificate thresholds do not bound the growing-parameter
circuit-solving degree.
[pcc:unverified]

At a regular witness, the one-direction local ideal is a linear
restriction of the symmetric-group coinvariant ideal, so its length
is at most `m!`. If the system has `Y` geometric roots, its final
quotient dimension is at most `Y*m!=p^{o(1)}` when `Y=p^{o(1)}`.
The frozen single-direction toy has length two. Constructing that
quotient or certifying an empty system may still cost `p^{Omega(1)}`.
[pcc:unverified]

The expanded one-direction equations have exact degrees
`K,K-1,...,K-m+1` on a generic affine chart (`K<p`). A standard
dense Macaulay matrix first acquires rows at degree `K-m+1`, where
its monomial basis already has `p^{g-o(1)}` columns under the
explicit schedule. The small final quotient does not make that
expanded solver subexponential; a circuit-aware construction remains
the open requirement. [pcc:unverified]

An alternate supply schedule with `log B=(log p)^(1/3)` and
`m~g*(log p)^(2/3)` still gives a constant-density unique-witness
event. Using `m-g+2` transversal balanced product trees gives
`O(Km^2)` quadratic gate variables, reduced regular roots with high
probability, and depth `O((log p)^(1/3))`. **If** a complete circuit
solver, including empty instances, had solving degree at most that
depth, its Macaulay matrix would have `p^{o(1)}` size. No such degree
bound is proved; depth alone does not imply it. [pcc:unverified]

The [weighted-elimination holdout](unique_thinning_elimination_limit.md)
on the frozen `p=31, K=9, m=4` panel timed out after equation
construction at 120 seconds, without a basis or S-pair count. A
separate exact grid diagnostic retained the baseline's four field
solutions, but the expanded weighted input had 16 equations and
2,154 terms versus four equations and 211 terms for the unsigned
remainder baseline. This is a finite implementation limit.
[pcc:unverified]
