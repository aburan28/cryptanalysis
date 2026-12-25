# Prime-field single-relation research CLI

This is a focused Rust rebuild after the earlier workspace files were
lost. It has no external dependencies. Run it from this directory with
the workspace-local toolchain:

```sh
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- six-progression --length 3 --rounds 16
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- window-birthday --length 6 --rounds 16
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- window-birthday --field-p 10009 --power-degree 24
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- window-birthday --field-p 10009 --quadratic-shifts 4
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- density-sweep --field-p 10009
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- batch-pdp-toy --field-p 10009 --columns 10 --coverage-audit
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- character-audit --field-p 10009
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- decomposition-toy --x-bound 2
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- decomposition-toy --x-bound 16 --row-audit --distinct-columns --reservoir-witness
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- support-model --width 512 --trials 8
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- cover-audit --x-bound 64
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- prym-surface-audit --field-p 211 --quadratic-shifts 4
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- prym-shift-search --field-p 10009
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- shift-algebra-neighbor3 --field-p 10009
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny3-audit --field-p 10009 --x-start 267
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny3-filter-overlap --field-p 10009 --x-start 267 --second-shift 7356
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-filter-family --field-p 10009 --x-start 267 --second-shift 7356 --third-shift 2832 --fourth-shift 7153
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-filter-birthday --field-p 10009 --x-start 267 --second-shift 7356 --third-shift 2832 --fourth-shift 7153 --length 22 --rounds 16
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-filter-birthday-auto --field-p 10009 --length 22 --rounds 16
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-filter-birthday-fast --field-p 10009 --length 22 --rounds 16
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-filter-rank --field-p 10009 --length 22 --seed 1
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- isogeny-progression-audit --field-p 10009 --length 22 --rounds 128 --seed 1
env RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  /workspace/.cargo/bin/cargo run --release -- probability-sweep
```

`six-progression` uses six independent tagged arithmetic progressions
on `E/F_211: y²=x³+16x+65`, whose group has certified prime order
`q=239`. The CLI counts the points on the curve, checks the primes by
trial division, generates every list, hashes triple sums, charges
failed rounds, and verifies any recovered `d` by recomputing `[d]P`.
The seeded run found `d=77` in round one, with `46` triple sums and
`393` elliptic additions across all phases. Its explicit search is
`Theta(q^(1/2))` under the intended list scaling. The compact lists
prove a supply of relations; they do not provide a cube-root locator.

`window-birthday` tests a sharper **single-relation reduction** using
four independent lists of `n~q^(1/3)` tagged points. Let `S` be the
group points whose `x` coordinate lies in a chosen window, with
`s=|S|~q/n`. Since `S` is closed under point negation, a left pair
sum in `S` can match the negative of a right pair sum in `S`. Exact
first moments are `n²s/q` surviving pairs per side and
`L=n⁴s/q²` cross matches. Distinct pair sums on one side are pairwise
independent. If `M=n²`, the exact second moment of the match count is
`L + 2L(M-1)/q + L²(1-1/M)²`. Hence its match probability is at least
`L² / E[count²]`, and a point-only first-match selector gives an
informative tagged relation with another factor `1-1/q`.
For a nonsingular prime-field cubic and an `x` interval of length
`X~p^(2/3)`, the standard completed character-sum bound gives
`s=X+O(sqrt(p) log p)`, so the required window size holds
asymptotically without counting its points at runtime.
For `n~q^(1/3)` and `s~q/n`, the lower bound tends to `1/2`, so a
successful near-linear reporter would need only a bounded expected
number of independent rounds, including failed ones.
More generally, write `n=q^a` and `s=q^b`. Constant expected match
count requires `4a+b=2`, so the expected qualifying output per side
has exponent `2a+b-1=1-2a`. An output-optimal reporter must take at
least `q^max(a,1-2a)` time to read the lists and emit those pairs.
This lower envelope is minimized at `a=1/3`, where `b=2/3` and both
input and output have size `q^(1/3)`. Explicit pair enumeration costs
`q^(2a)`; its best choice is `a=1/4`, `b=1`, the ordinary
square-root birthday search.

On the toy curve, `n=6` and `x<36` give `s=42`, `L=0.952924`, and a
proved match-probability lower bound `0.434410`. One-round searches
succeeded for 18 of 32 deterministic seeds. Seed `20261206` recovered
and point-verified `d=77` on round three, charging two failed rounds
and 207 pair sums. **The current pair locator enumerates `Theta(n²)`
pairs**, which is `q^(2/3)` under this scaling. A `q^(1/3+o(1))`
solver would require a curve-coordinate algorithm that reports all
`Theta(n)` window pairs in `O(n polylog q)` work per side. The CLI also
counts curve and filter points exactly with `O(p)` quadratic-residue
tables to certify its finite-size numbers; those diagnostic counts
are included in its
work ledger and are not part of the proposed asymptotic locator.
There is no cheap Wagner-style group quotient to supply that
reporter: a homomorphism from a prime-order group to a smaller group
is trivial. The `x` window works for the birthday calculation because
it is invariant under negation, but membership does not reveal which
input pairs enter it. The power-cover character cannot be assembled
multiplicatively from separate labels of the two input points:
any homomorphism from this prime-order `E(F_p)` to `mu_d`, with
`d<q`, is trivial. Finding the pairs is the open problem.

`character-audit` tests the more permissive possibility that the two
individual cover-character labels at least predict filter membership
of their sum. It enumerates every ordered nonidentity pair in the
certified group, counts both outcomes for each input-label pair, and
charges the full `(q-1)²` nonidentity-pair census. At `p=10009`,
624 of 625 nonempty label-pair buckets contain both selected and
rejected sums; none is
purely selected. The best bucket improves hit density by only
`1.225` times: even at that rate, 22 expected hits need about 414
pair checks. The labels convey `0.000076` bits about the
selected/rejected outcome. The `p=211` and `1009` fixtures likewise
have no purely selected bucket. At `p=211`, the only bucket exceeding
twice baseline density contains just 2 of 10,902 selected pairs.
This rules out sorting by these
individual character labels on the tested curves; richer coordinate
data or a different cover could behave differently.

`--power-degree d` replaces the interval with the image of the cyclic
cover `C_d: v²=u^(3d)+a*u^d+b -> E: (x,y)=(u^d,v)`, for `d|p-1`.
Its filter is `x=0` or `x^((p-1)/d)=1`; it is closed under negation
and has the same exact birthday analysis. When `b≠0` and the cubic is
nonsingular, `C_d` has genus `floor((3d-1)/2)`. If `z` is the number
of `E` points with `x=0`, its affine point count obeys the exact
fiber identity `#C_d,affine = d*(s-z)+z`. Hasse--Weil then gives
`s=p/d+O(sqrt(p))`; choosing `d~p^(1/3)` supplies the required
`s~p^(2/3)` without enumerating the cover at runtime. This is a
concrete cover-based *sieve*, not a pair reporter. Requiring its
high-dimensional Prym projection to vanish would add constraints.
It also exposes a simple obstruction to naive lifting: each selected
nonzero-`x` point has exactly `d` rational cover lifts. A side of the
birthday search has about `n²/d~n` qualifying pairs, but expanding
all their lifts produces about `d*(n²/d)=n²` records. The CLI prints
this expected lift count. At `p=10009`, it is `501.59` records per
side versus `n²=484` raw pairs. A cover method must process those
fibers collectively to improve the exponent.

Uniformly sampling pairs is another dead end. If `t_L` and `t_R`
pair IDs are sampled on the two sides, their expected cross matches
are `t_L*t_R*s/q²`. Markov's inequality makes
`t_L*t_R=Omega(q²/s)` necessary for constant success. With balanced
sampling and `s~q/n`, this is `t=Omega(q/sqrt(s))=Omega(n²)` checks
per side. At `p=10009`, the one-expected-match threshold is about
`483` checks, essentially the full `22²=484` grid. The CLI prints
this threshold for each filter.

One algebraic reporter lead comes from the addition formula itself.
For `P_i=(x_i,y_i)` and `Q_j=(u_j,v_j)` with `u_j≠x_i`, the matrix of
pair-sum `x` values is
`X_ij=(y_i²+v_j²-2y_i*v_j)/(u_j-x_i)²-x_i-u_j`.
Equal-`x` pairs can be handled separately by sorting the two input
lists on `x` and using the ordinary point-doubling/negation rules.
It is a sum of three diagonally scaled squared Cauchy matrices and
two rank-one matrices. Such matrices support near-linear
matrix-vector products using rational interpolation and multipoint
evaluation. That does **not** yet report entries selected by an
interval or power-cover predicate: applying the nonlinear predicate
can destroy the compact matrix representation. A breakthrough here
would turn those fast linear transforms into an output-sensitive
reporter for the roughly `n` selected entries, while charging every
failed instance.
For the power filter, the simple polynomial `x^((p-1)/d)-1` already
has degree `(p-1)/d~n²`, and no nonzero polynomial vanishing on every
nonzero `d`th power can have smaller degree. This blocks a naive
low-degree polynomial of the Cauchy matrix, but leaves other
structured reporting methods open.

`density-sweep` certifies three prime-field fixtures by exact point
counts and audits both filters and the cover fiber identity:

| `p`, `#E`, `n`, `d` | interval `s` | cover `s` | `#C_d` |
| --- | ---: | ---: | ---: |
| 211, 239, 6, 6 | 42 | 46 | 268 |
| 1009, 1013, 10, 9 | 94 | 122 | 1083 |
| 10009, 10099, 22, 24 | 446 | 438 | 10468 |

The power-cover birthday run recovered and point-verified `d=77`
on all three fixtures. With seed `20261206`, it used 1, 3, and 1
rounds respectively. Interval runs also succeeded on all three.
The work ledger charges prime and order certification, filter tests,
failed rounds, pair additions, and final point verification. The
diagnostic exact window counts are separately charged; a scalable
solver would rely on the bounds above instead of counting them.

`support-model` tests a separate linear-algebra question. Each row
chooses six distinct columns uniformly and assigns random signs. It
tries to extract a nonzero left-kernel vector with a counted sparse
Krylov and Berlekamp--Massey computation, and verifies every candidate
by sparse matrix multiplication. At width `256`, the seeded eight
trials found three kernels; at width `512`, seven of eight found one.
The reports include all generated supports, duplicate draws,
projection failures, matrix-vector products, field arithmetic, and
prime setup. These are **measurements of the stated row model**, not
measurements of a coordinate factor-base oracle.

`decomposition-toy` runs an actual coordinate factor-base pipeline on
the same prime-field curve. It exhaustively builds a six-point
multiset table, samples tagged targets, keeps their sparse signed
rows, extracts and verifies a left-kernel vector, and then verifies
the recovered discrete logarithm as an elliptic point. At `x<2`,
the table covers 49 of 239 targets. The seeded run charged one failed
lookup among four queries, found three rows, and recovered `d=77`.
Its full ledger includes 209 table additions, 362 elliptic additions
across all phases, point-count setup, sparse work, and final
verification. The exhaustive table is `Theta(q)` under the intended
`q^(1/6)` factor-base scaling, so it is a toy baseline.

`--row-audit` measures the exact signed row for every nonidentity
target in that table. At `x<16`, all 239 group points are covered.
Lexicographic first-witness selection gives 238 nonidentity rows with
support histogram `[0, 2, 46, 133, 57, 0, 0]`; column degrees range
from 28 to 238. Uniform reservoir selection over **all witnesses for
each point** gives `[0, 2, 18, 61, 93, 54, 10]` and degrees 92–113.
Its 100,708 random draws and all 100,947 enumerated multisets are
charged. Thus the initial oracle is visibly unlike the ideal model.

`--distinct-columns` rejects six-tuples that repeat a signed column.
Combined with reservoir selection at `x<16`, its 5,376 admissible
tuples still cover all 239 targets. Every selected nonidentity row has
support six, and column degrees are 151–167, near the uniform
expectation `238*6/9 = 158.7`. The CLI still finds and verifies `d=77`.
This produces a cleaner **toy row distribution**, but enumerating the
squarefree tuples scales as `Theta(f^6) = Theta(q)` at `f~q^(1/6)`.
The necessary new step remains a target-specific locator that avoids
this enumeration and reports witnesses with comparably spread support.
For an *independent exchangeable random* factor base, reservoir choice
is exactly uniform among a target's witnesses. Permuting base labels
then shows that a selected support contains any fixed column with
probability `6/f`, conditional on coverage. This only proves a
one-row marginal; it does not prove independence, rank, or the same
property for the coordinate base on a fixed elliptic curve.

`cover-audit` tests the genus-two double cover
`C: v²=u⁶+16u²+65 -> E: (x,y)=(u²,v)` and its other elliptic
quotient, the Prym curve `E': W²=65t³+16t²+1` with
`(t,W)=(u⁻²,v/u³)`. The CLI checks the short-Weierstrass
transformation, both point maps, nonsingularity, and point counts.
Here `#E=239`, `#E'=225`, `#C=252`, satisfying
`#C=#E+#E'-(p+1)`. With `x<64`, 17 liftable columns yield 792,064
signed squarefree six-tuples: 3,426 sum to zero on `E`, 3,502 on
`E'`, and 26 on both. These are exhaustive small-field counts, not a
fast relation finder. Enforcing Prym zero adds a condition of roughly
one elliptic-group size; a cover route must exploit the algebraic
correlation of the two projections to locate simultaneous relations
without enumerating the tuples.
For a fixed-degree cover, Hasse--Weil gives `#C(F_p)=p+O(sqrt(p))`
at fixed genus, so the cover does not create a superconstant supply
of rational points. If the search requires zero on both elliptic
quotients, it imposes roughly two group-size conditions. Six-point
tuples then need a base of size about `p^(1/3)` merely for constant
expected supply, compared with `p^(1/6)` for zero on `E` alone.
The lead is therefore specific: find a geometric locator on the
cover that computes an `E` relation with useful Prym information in
`p^(1/3+o(1))` total work. If it also requires Prym zero with a
`p^(1/3)` base, the locator itself must take near-linear time in that
base. The point counts alone supply no speedup.

For `f` columns and `f` ideal independent six-sparse rows, the
expected number of untouched columns is
`f(1-6/f)^f ~ f exp(-6)`. Their empty-column indicators have
nonpositive pair covariance, so Chebyshev gives
`Pr(no untouched columns) <= 1/E[untouched]`. Every untouched column
lowers matrix rank, hence creates a left-kernel dependency. A
point-only row selector leaves the combined target coefficient
uniform modulo the prime group order, so a verified nonzero kernel
vector gives an informative final relation with probability
`1-1/q`. The squarefree reservoir experiment supports the row-model
assumption only on this small curve. A scalable locator, rank bound,
and sparse-kernel success bound for actual oracle rows are missing.

`probability-sweep` prints the `m=2..9` asymptotic single-relation
means `2^(m-1)/m!`, proved second-moment existence lower bounds,
separately labeled Poisson heuristics, generic meet-in-the-middle
exponents, and the base-size exponent a cube-root locator would need.
It also prints `many_relation_row` budgets for target decomposition
with a signed factor base: ideal mean `2^m/m!`, ideal second-moment
coverage lower bound, factor-base and sparse-algebra exponents, and
the allowed per-attempt decomposition exponent. These target bounds
average over an ideal independent uniform base and random targets;
they do not certify coverage for one fixed coordinate factor base.
The sweep charges its constant analytic arithmetic work.
In that ideal target model there are `N=2^m*binomial(f,m)` signed
squarefree candidate sums. For uniform target `R`, each candidate
equals `R` with probability `1/q`, so the mean is `L=N/q`.
Distinct candidates have pairwise independent hit indicators after
averaging over the independent base and target. The second-moment
bound is therefore `Pr(hit) >= L/(1-1/q+L)`. The CLI prints the
`f~q^(1/m)` limit. Fixing one coordinate base may introduce strong
row bias and leave gaps in target coverage, as the toy audits show.
At the very short coordinate intervals `B~p^(1/m)` for `m>=6`, a
generic square-root-scale character-sum error is larger than the
factor base itself. The ideal random-base coverage bound therefore
does not transfer to this coordinate base by that standard estimate.
Proving constant coverage for one efficiently searchable base is a
separate requirement from building the PDP locator.
The probability model has `f~q^(1/m)` **independent uniform tagged
points** and uses `m` distinct indices with signs, quotienting each
zero-sum candidate by global sign. There are
`2^(m-1) * binomial(f,m)` candidates. Their zero-sum indicators are
pairwise independent over the prime-order group, because distinct
signed support vectors modulo global sign are not proportional over
`F_q`. Thus with finite-size mean `L=2^(m-1)binomial(f,m)/q`, the
second-moment lower bound is `L/(1-1/q+L)`; the CLI prints its
asymptotic weaker limit `lambda/(1+lambda)`. The coordinate-base
oracle does not satisfy this independence model automatically.

A conditional `q^(1/3+o(1))` many-relation route with six-point
decompositions needs `f=Theta(q^(1/6))` accepted sparse rows and
`O(f² polylog q)` linear algebra. If the fixed factor base has
constant target coverage, `Theta(f)` tagged targets suffice in
expectation. The **total** budget permits `O(f polylog q)` work per
attempted decomposition, including failed lookups, or `O(f² polylog
q)` for an offline batch. The CLI has no such locator.

For `m>=6`, with `f=q^(1/m)` and quadratic sparse algebra, the
per-attempt decomposition allowance is `q^(1/3-1/m)`:

| `m` | factor-base size | linear algebra | decomposition budget per attempt |
| ---: | ---: | ---: | ---: |
| 6 | `q^(1/6)` | `q^(1/3)` | `O(f)` |
| 7 | `q^(1/7)` | `q^(2/7)` | `O(f^(4/3))` |
| 8 | `q^(1/8)` | `q^(1/4)` | `O(f^(5/3))` |
| 9 | `q^(1/9)` | `q^(2/9)` | `O(f²)` |

Thus a genuinely `O(f²)` nine-point PDP algorithm, including misses,
would meet the cube-root total-work budget with the stated sparse
linear algebra; six-point PDP needs `O(f)` per attempt. Generic
meet-in-the-middle decomposition has much larger exponents.
Larger `m` relaxes the per-attempt exponent but reduces the ideal
coverage constant. For example, the `m=9` reciprocal of the ideal
coverage lower bound is about 710; this is not a bound for a fixed
coordinate base. Multiplying the `m=9` base size by 2 changes the
ideal mean to about `0.722` and its second-moment coverage lower
bound to about `0.419`, at four times the quadratic linear-algebra
constant; the exponent is unchanged. A concrete offline lead is to
split a six-point
decomposition into three signed pair-sum grids of size `Theta(f²)`.
Their construction fits the `f²=q^(1/3)` budget, but locating
`Theta(f)` target triples across them within another `O(f²)` is open.
For `m=9`, three triple-sum grids likewise fit `f³=q^(1/3)`;
the remaining batch search would need `O(f³)` total work.

`batch-pdp-toy` makes the six-point offline route concrete. It takes
three disjoint coordinate-base blocks, precomputes all signed
two-point sums within each block in `O(f²)` work, hashes the third
grid, and searches tagged targets by scanning the first two grids.
For three equal blocks, requiring two distinct columns per block
retains asymptotically `10/81` of all signed squarefree six-tuples;
this changes the coverage constant and can be offset by a constant
factor in `f`.
Every recovered row has six distinct signed columns. The CLI then
finds and verifies a sparse left-kernel dependency and recomputes
the challenge point from `d=77`. At `p=10009`, ten columns generate
48 pair-grid entries; the seeded run used 32 targets, had 21 misses,
and charged 3,893 pair-hash probes before recovering the log. The
remaining target search is `O(f^4)` per attempt and `O(f^5)` across
`Theta(f)` attempts, so this baseline is far above the `O(f²)` batch
budget. Failed queries, setup, sparse work, and verification are all
reported.

`--precompute-prefix` provides a second, exact batch baseline. It
hashes every `A+B` pair once, then checks `R-C` for each tagged target.
This takes `Theta(f^4)` group operations and stored entries to build,
then `O(f²)` per target and `O(f³)` across `Theta(f)` target attempts.
The `Theta(f^4)=Theta(p^(2/3))` total remains above the required
`Theta(f²)=Theta(p^(1/3))`. At `p=10009`, `f=12`, `x-start=2000`,
both modes recovered log 77 in 17 queries with four misses. The scan
mode made 5,013 pair-hash probes and 6,080 total EC additions; prefix
precomputation built 576 sums, made 233 target hash probes, stored
576 prefix entries, and used 1,662 total EC additions. Only 572
prefix keys were distinct, so exact collisions compressed little.
The CLI reports builds, duplicate entries, collision pairs, storage,
failed searches, sparse work, and verification separately.

In the ideal independent uniform base model, distinct signed prefix
vectors have uniformly distributed differences. For `N=|A||B|`
prefix entries, the expected number of colliding unordered pairs is
exactly `N(N-1)/(2q)`. The number of distinct keys is at least `N`
minus the number of colliding pairs; at `f~q^(1/6)` this lower bound
has expectation `N-O(q^(1/3))` while `N=Theta(q^(2/3))`. Thus simple
deduplication of an `A+B` table does not remove its leading cost in
that model. A Wagner-style additive bucket map into fewer than `q`
states cannot provide an exact group-compatible shortcut on the
prime-order subgroup: every homomorphism from a group of order `q`
into a group of order less than `q` is trivial. A useful smaller
bucket filter would have to exploit nonhomomorphic geometry and still
prove that it retains enough true matches at low evaluation cost.

`--coverage-audit` separately enumerates the three-grid sums and
charges that diagnostic work. It computes witness multiplicities
`N_R`, collision energy `E=sum_R N_R²`, and the rigorous
Cauchy--Schwarz lower bound `|{R:N_R>0}| >= M²/E`, where `M` is the
number of candidate six-tuples. For an *independent uniform* base,
distinct signed six-tuple sums have uniform differences, so
`E[E]=M+M(M-1)/q` exactly. Measured coordinate-base energies were:

| field and columns | candidates `M` | energy `E` | ideal expected energy | covered nonidentity targets | CS lower |
| --- | ---: | ---: | ---: | ---: | ---: |
| `p=1009`, `f=9` | 1,728 | 4,700 | 4,673.96 | 812/1,012 | 635/1,012 |
| `p=10009`, `f=10` | 3,456 | 4,410 | 4,638.34 | 2,998/10,098 | 2,708/10,098 |
| `p=10009`, `f=12` | 13,824 | 32,112 | 32,745.59 | 7,564/10,098 | 5,951/10,098 |

`--x-start X` moves the coordinate interval before the `f` base
points are selected. On `p=10009`, exact audits at the nine starts
`0, 100, 500, 1000, 2000, 3500, 5000, 7000, 9000` gave:

| columns | nonidentity coverage range | `E / E_ideal` range | CS coverage lower range |
| --- | ---: | ---: | ---: |
| `f=10` | 27.27%–30.48% | 0.913–1.108 | 23.00%–27.92% |
| `f=12` | 72.11%–78.67% | 0.919–1.050 | 55.01%–62.86% |

For example, `cargo run --release -- batch-pdp-toy --field-p 10009
--columns 12 --x-start 2000 --coverage-audit` found 7,944 of
10,098 nonidentity targets and energy 30,104, then recovered log 77
in 17 target queries, including four misses. Moving the interval
changes the energy, whereas translating every group point by the
same point would preserve all equal-sum collisions. These nine
deterministic small-field intervals are evidence of robustness, not
an asymptotic estimate. The exact audit costs `Theta(f^6)` and thus
cannot be used to select a favorable interval within the desired
`Theta(f^2)` offline budget. Random interval selection without an
audit, or a cheap statistical energy certificate, would need a proof.

The exact energies suggest a distinct proof route for **coverage**:
at `f~p^(1/6)`, `M=Theta(p)`, so an `E=O(p)` bound for the fixed
coordinate base would imply constant target coverage. This is a
12-point equal-sum counting problem. The small-field measurements do
not prove that bound asymptotically, and an `O(f²)` batch PDP locator
would still be needed.
For the exponent target `p^(1/3+o(1))`, the weaker
`E<=p^(1+o(1))` would already suffice: it gives coverage
`p^(-o(1))`, so failed target draws add only a subpolynomial factor
to relation collection. In Fourier language this asks for a suitable
mixed twelfth-moment bound for the three signed base blocks, rather
than a uniform pointwise bound for every group character. If `A,B,C`
are the three pair-grid counting measures and hats denote the group
Fourier transform, the exact identity is
`E=(1/q)*sum_chi |Ahat(chi)*Bhat(chi)*Chat(chi)|²`.
For a `q^(1/3+o(1))` **single-relation** route, the four-list window
reduction needs a near-linear coordinate reporter for two pair-sum
grids of size `Theta(q^(2/3))` each but only `Theta(q^(1/3))`
qualifying outputs. The six-progression route instead needs a
near-linear zero-triple reporter for three pair-sum grids of size
`Theta(q^(1/3))` each. Neither reporter is implemented here.

`addition-rank-audit` exposes a specific algebraic lead for the
four-list reporter. For `P=(x,y)` and `Q=(u,v)` on
`y²=x³+ax+b`, with `x!=u`, put `z=x(P+Q)`. Direct expansion of the
addition law gives

```text
z (x-u)² = x²u + x(u²+a) + (au+2b) - 2yv
          = [x², x, 1, y] · [u, u²+a, au+2b, -2v].
```

Thus the matrix of *weighted* pair-sum coordinates has rank at most
four over `F_p`; the denominator matrix `(x-u)²` has rank at most
three. This factorization is exact and gives a point–hyperplane
incidence formulation for a fixed desired `z`. The unresolved step
is reporting all pairs with `z` in a large coordinate set without
enumerating its elements or the input-pair grid. A rank bound on the
weighted values does not give a rank bound on the interval indicator
`1[z<B]`. On 22 seeded, distinct points per side at `p=10009`, the
CLI verified all 484 identities. Weighted and denominator ranks were
4 and 3; the raw coordinate rank was 22. At `B=464`, 22 pairs passed
the filter and its indicator rank was 12. At `B=2000`, 93 pairs
passed and indicator rank was 21. These are finite-field diagnostics,
not an asymptotic rank theorem. The command charges all `n²` pair
additions and `O(n³)` elimination, so it is not itself a locator:

```text
cargo run --release -- addition-rank-audit --field-p 10009 --length 22 --x-bound 2000
```

Processing each desired coordinate separately also misses the work
target. For a coordinate set of size `B=p^b`, a four-list window with
constant expected matches needs `n=p^((2-b)/4)` inputs per list.
Even scanning `n` right-hand points for each `z` costs
`Bn=p^(1/2+3b/4)`, at least square-root work, and `p` work at
`b=2/3`. An incidence method would have to process the coordinate
set implicitly across many `z` values to improve the exponent.

A more structured coordinate set is the **multiquadratic cover sieve**.
Choose distinct shifts `c_1,...,c_K` for which the curve cubic
`f(c_i)=c_i³+ac_i+b` is nonzero, and retain points with
`chi(x-c_i)=+1` for every `i`, where `chi` is the quadratic character
and zeros are excluded. Expanding the product of character tests and
applying the squarefree-polynomial Weil bound gives the explicit
prime-field estimate

```text
|selected affine E points - (q-1)/2^K|
    <= (K + 1 - 2^(-K)) sqrt(p) + K.
```

Indeed, a nonempty subset of `s` shifts contributes two character
sums for `g_S=prod(x-c_i)` and `f*g_S`, bounded by `(s-1)sqrt(p)`
and `(s+2)sqrt(p)`; excluding the `K` zero coordinates costs at most
`K`. Choosing `K=(log_2 p)/3+O(1)` therefore gives a *proved*
`Theta(p^(2/3))`-point coordinate filter: its main term is
`p^(2/3)` and the error is `O(sqrt(p) log p)`. This settles filter
density for this choice, not the pair-location cost.
With `n=Theta(p^(1/3))` tagged points per list, each side has
`Theta(n²/2^K)=Theta(n)` expected filtered pair sums. Because the
sieve depends only on `x`, it is invariant under negation; an
output-sensitive `O(n polylog p)` reporter on both sides, followed by
hash matching, would give the conditional cube-root single-relation
route. The reporter is the missing algorithmic result.

For each shift `c`, the addition factorization above also yields
`chi(x(P+Q)-c)=chi(N-cD)`, since `D=(x-u)²` is a nonzero square;
`N-cD` still has matrix rank at most four. A possible locator would
report the pairs satisfying all `K` bilinear character tests without
materializing the `n²` pair matrix or the `2^K` cover fibers. No such
reporter is known here. `quadratic-density` certifies the finite
bound with a charged full-field census; `addition-rank-audit` charges
both sides of every tested character identity and all pair and rank
work:

```text
cargo run --release -- quadratic-density --field-p 10009 --quadratic-shifts 4
cargo run --release -- addition-rank-audit --field-p 10009 --length 22 --x-bound 625 --quadratic-shifts 4
```

For `p=10009`, `K=4`, the exact sieve contains 624 of 10,098
nonidentity curve points, close to `10,098/16`; the conservative
integer Weil bound certifies 129–1,133. On the seeded 22-by-22 pair
matrix, 30 pairs passed and the sieve indicator had rank 15, versus
rank 13 for the equally dense `x<625` interval. Across five seeds,
the multiquadratic indicator ranks were 14–16 and the interval ranks
were 13–16. All four *individual character matrices* had full rank
22 on each of those five seeds, despite the rank-four bilinear values.
This rules out the direct low-rank matrix shortcut on these fixtures;
it is not an asymptotic rank lower bound.

The sieve is also wired into the four-list `window-birthday` ECDLP
experiment. With `p=10009`, `K=4`, list length 22, and the default
seed, it point-verified log 77 in one round, using 688 explicit pair
sums, 31 filtered left pairs, and 9 filtered right pairs before the
match. Its exact model has 29.91 expected filtered pairs per full
side, 1.433 expected cross matches, and a second-moment informative
success lower bound of 0.568 per round. The implementation charges
the full `O(p)` density census and the `O(n²)` pair scan; its observed
success is a toy validation of the reduction, not a cube-root solver.
Seed 17 required three rounds, including two failed rounds and 2,466
charged pair sums, before recovering the same verified log.

The cover has a precise Prym decomposition that may guide a more
geometric reporter. Let `C` be the fiber product over `E` obtained by
adjoining `w_i²=x-c_i` for all `K` shifts. Each shift branches at two
points of `E`, so Riemann–Hurwitz gives degree `2^K` and genus
`g(C)=1+K*2^(K-1)`. For every nonempty subset `S` of shifts, the
intermediate double cover `C_S: w²=prod_{i in S}(x-c_i)` has genus
`|S|+1`; its Prym has dimension `|S|`. Character idempotents give an
isogeny over `F_p` of `Jac(C)` with `E` times these `2^K-1` Pryms.
At `K=4`, the Rust census reports degree 16, genus 33, and Prym
dimension counts `[4,6,4,1]` for dimensions one through four.
For `K~(log_2 p)/3`, the total dimension is
`Theta(p^(1/3) log p)`, while each Prym dimension is `O(log p)`.

This splitting does not yet turn arbitrary `P,Q in E(F_p)` into
separate useful labels: the canonical pullback of an `E` divisor to
`C` is invariant under the cover group, so every nontrivial Prym
projection vanishes. Choosing a noninvariant rational lift supplies
Prym data only for points already passing the square tests. A viable
cover approach needs a computable correspondence or batch operation
that detects liftability of `P+Q` from the inputs in subquadratic
total work, with the cost of all Prym arithmetic included.
Naively expanding every filtered pair sum to its `2^K` rational lifts
also erases the filtering gain: at the cube-root scaling there are
`Theta(p^(1/3))` filtered pairs per side and `2^K=Theta(p^(1/3))`
lifts each, hence `Theta(p^(2/3))` lift records. The toy window model
reports 29.91 expected filtered pairs but 478.49 expected lift
records per side at `K=4`.

`prym-sweep` counts the four dimension-one Pryms of this cover
directly. For one shift `c`, the intermediate genus-two cover is
`y²=f(u²+c)`; its other elliptic quotient has quartic model
`v²=t*f(t+c)`. The CLI independently counts both curves and checks
`#C_c=#E+#Prym_c-(p+1)`. At `p=10009`, shifts 0–3 give Prym orders
`9,951`, `9,887`, `9,875`, and `9,925`, versus prime `#E=10,099`.
Their Frobenius traces differ from `E`, so these elliptic Pryms are
not `F_p`-isogenous to `E`; their rational point orders are coprime
to `10,099`. Thus any rational-point group homomorphism from `E` to
one of these four Pryms is trivial on this fixture. This says nothing
about the larger Prym factors or a nonlinear pair reporter. The
full-field `O(Kp)` census is charged:

```text
cargo run --release -- prym-sweep --field-p 10009 --quadratic-shifts 4
```

The first four shifts are not representative of all covers. For the
quartic Prym `E'_c: v²=t*f(t+c)`, two rational points lie at infinity,
so

```text
#E'_c(F_p) = p + 2 + sum_{t in F_p} chi(t) chi(f(t+c)).
```

This is the additive circular cross-correlation of two length-`p`
character sequences. `prym-shift-search` computes all `p` shifts
exactly with a modular number-theoretic transform in `O(p log p)`
work and `O(p)` storage, then checks selected shifts by a separate
direct `O(p)` sum. At `p=10009`, it found 65 nonsingular shifts whose
elliptic Prym has order `10,099=#E`; at `p=211` it found three, and
at `p=1009` it found eleven. The first `p=10009` match is `c=145`.
An independent `prym-sweep --field-p 10009 --quadratic-shifts 1
--x-start 145` count gave `#C_145=10,188` and
`#E'_145=10,099`, verifying the cover identity. Equality of
elliptic point counts means `E'_145` is `F_p`-isogenous to `E`, hence
`Jac(C_145)` is isogenous to `E²`. This supplies a concrete split
cover for the relation-locator investigation. The all-shift NTT
still costs more than the desired `p^(1/3)` total budget.

For **bounded-degree isogeny targets**, `shift-algebra-neighbor3`
avoids that all-shift search. Write `F(c)=c³+ac+b`,
`A_2(c)=3c²+a`, `A_4(c)=3cF(c)`, and `A_6(c)=F(c)²`.
The Prym short-model coefficients are

```text
A(c)=A_4(c)-A_2(c)²/3 = a*c²+3b*c-a²/3,
B(c)=A_6(c)-A_2(c)A_4(c)/3+2A_2(c)³/27
    = -b*c³+(2a²/3)*c²+ab*c+b²+2a³/27.
```

For a target `j_0`, the candidate shifts are roots of
`4(1728-j_0)A(c)³-27j_0 B(c)²=0`, a polynomial of degree at most
6. The CLI computes its rational roots with polynomial modular
exponentiation, gcd, and randomized splitting. It then solves a
degree-four scaling equation and checks both short-model
coefficients, rejecting wrong quadratic twists. The degree-three
target itself comes from a rational root of the source's degree-four
3-division polynomial and Vélu's formulas. At `p=10009`, that root
is `1437`, giving the target model `(A,B)=(6631,3388)` and `j=8443`.
The target-`j` equation has actual degree six and roots
`267, 5227, 7356`; the scaling check keeps `267` and `7356` and
rejects `5227`. The source-`j=2408` equation has degree five and
keeps `2832` and `7153`. Thus this fixed-degree algebraic route
recovers exactly the four low-degree shifts used below. Its core
field work is polylogarithmic in `p` for these fixed degrees (with
randomized splitting). The CLI now certifies each toy fixture without
a field census: deterministic 64-bit Miller-Rabin checks `p` and `q`,
the hardcoded generator satisfies `[q]G=O`, and Hasse's upper bound
is below `2q`, forcing `#E=q`. The fast certificate was compared
against exact point counts for all three fixtures. Discovering *growing* families of usable
shifts and locating pair sums remain open.

The CLI also computes the Prym's short model and `j`-invariant.
At `c=145`, `E'_145` has `y²=x³+7823x+4087` and `j=5628`, versus
`j(E)=2408`: the curves are isogenous but not isomorphic. Among the
65 equal-order shifts, `c=267` and `c=7356` have Prym `j=8443`,
matching the rational degree-three neighbor of `E`; `c=2832` and
`c=7153` have `j=2408`. An independent point count at `c=2832`
found an explicit isomorphism scale `4914`.

`isogeny3-audit` constructs and verifies the degree-three map for
`c=267`. Its kernel has `x` coordinate `r=1437`, with
`s²=f(r)=3677` and `t=3r²+a=9346`. Vélu's formulas give

```text
phi_x(x,y) = x + 2t/(x-r) + 4s²/(x-r)²
phi_y(x,y) = y * (1 - 2t/(x-r)² - 8s²/(x-r)³).
```

The target curve is `y²=x³+6631x+3388`; scaling its coordinates by
`(x,y)->(629²x,629³y)` gives the Prym short model
`y²=x³+961x+5898`. The Rust audit checked the map and group law on
all `10,099` rational points of `E(F_10009)`, charging every field
operation and point verification. This is an explicit low-degree
isogeny to the Prym quotient of a split genus-two cover. It remains
a group isomorphism between two prime-order rational point groups: applying
it to individual inputs does not reveal which pair sums satisfy a
cover-character filter. A sub-square-root relation reporter is still
missing.

The CLI now pulls the quartic-cover lift test back through this map.
Write `m=(3c²+a)/3`, `L=629²`, and use `r,t,s²` as above. Away from
the kernel,

```text
U = L*phi_x(x,y)-m = N(x)/(x-r)²,
N(x) = L*[x(x-r)²+2t(x-r)+4s²]-m(x-r)².
```

The original quartic coordinate is `T=f(c)/U`, so its square test is
`chi(T)=chi(f(c)*N(x))` when `U` is nonzero. The Rust audit checked
this identity on all `10,098` nonidentity rational points; two have
`U=0`, and `5,092` passed the square test. For `c=267`,
`m=7899` and
`N(x)=5290x³+2321x²+6619x+2333` over `F_10009`. It has exactly
one rational root, `568`; the remaining quadratic factor has
discriminant `1496`, a nonsquare. Thus the pullback is a genuine
cubic character filter, not a single linear shift. It still has
constant density.

The new `isogeny3_fiber_product` audit counts the actual pullback
`D: y²=f(x), z²=f(c)N(x)` and its three quotient curves. For `c=267`,
`f(c)=7329` is a square, so this curve is also isomorphic to
`z²=N(x)` after scaling `z`. Here `f` is
irreducible over `F_10009` (the prime-order source has no rational
2-torsion), while `N` has one simple rational root and an irreducible
quadratic factor. They are squarefree and coprime, so `D` has genus
four and its Jacobian is isogenous to
`E_f × E_M × Jac(H)`, where `M=f(c)N`, `E_M: z²=M(x)` is elliptic,
and `H: w²=f(x)M(x)` has genus two. The independently counted point
totals are `#E_f=10,099`, `#E_M=9,840`, `#H=10,269`, and `#D=10,188`,
verifying `#D=#E_f+#E_M+#H-2(p+1)`. The count scans all `10,009`
field elements, and the CLI charges its field work, character-table
reads, and integer fiber products. The equality `#D=#C_267=10,188`
also follows because the degree-three isogeny is a bijection on the
prime-order rational point groups, so base change gives one rational
point of `D` above every rational point of `C_267`. Lifting a source
point to `D` still requires the cubic square test, and the resulting quotient
projections do not give an additive map from `E_f` to the other
factors. The decomposition supplies a concrete correspondence to
study, but no fast pair reporter yet.

There is a stronger structural consequence. The degree-three map
`D -> C_267` pulls `Jac(C_267) ~ E_f × E'_267 ~ E_f²` into `Jac(D)`
up to isogeny. Since `#E_M=9,840` differs from `#E_f=10,099`,
`E_M` is not isogenous to `E_f`; the second `E_f` factor must occur
inside `Jac(H)`. The point-count identity then forces its remaining
elliptic factor to have trace `-170`, the negative of `E_M`'s trace
`170`. By the finite-field elliptic isogeny criterion, that factor is
isogenous to the quadratic twist of `E_M`. Thus, over `F_10009`,
`Jac(H) ~ E_f × E_M^twist` up to isogeny. The CLI checks the necessary
trace identity: source trace `-89`, pullback-curve trace `170`, and
genus-two trace `-259=-89-170`. This is a useful explicit split
genus-two correspondence, but its `E_f` factor carries the same
prime-order DLP and does not lower the cost of finding a tagged
relation.

`isogeny3-filter-overlap` runs both complete degree-three audits and
then counts their joint character classes on every affine source
point. For shifts `267` and `7356`, each cubic pullback selects
`5,092` of the `10,098` affine points; their intersection has `2,582`
points, close to the `2,567.683` count predicted by independent
uniform subsets of these sizes. The exact class table is
`[[2496,0,2508],[0,0,2],[2508,2,2582]]`, with rows and columns
ordered nonsquare, zero, square. Thus the two filters give a real
roughly quarter-density intersection, with no evidence of a special
intersection collapse. The CLI charges both isogeny audits and the
additional `p`-element overlap census. Reaching the proposed
`p^(-1/3)` density would require a growing family of usable shifts
and, more importantly, a way to report qualifying pair sums without
enumerating all `p^(2/3)` pairs.

`isogeny-filter-family` extends that census with the two Prym shifts
isomorphic to `E`, namely `2832` and `7153`. Their isomorphisms have
scales `4914` and `3656`, so the quartic lift conditions pull back to
the linear character tests `chi(f(c)*(lambda²*x-m))`. The first two
shifts use the verified cubic pullbacks above. On `E(F_10009)`, every
filter selects `5,092` affine points. The selected counts after one,
two, three, and four filters are `5,092`, `2,582`, `1,354`, and `676`
out of `10,098`, compared with `652.901` expected for four independent
uniform subsets of the observed sizes. The CLI records all 16 square
pass/fail masks, both full degree-three audits, both isomorphism
searches, and the field-wide census. Four filters already give near
`p^(-1/3)` density on this small fixture (`676/10098` versus
`10009^(-1/3)`), but a fixed four filters have constant density as
`p` grows. The asymptotic route needs `K~(log_2 p)/3` usable filters
and a subquadratic reporter for pair sums passing them. Neither the
isogeny maps nor this exact census provide that reporter.

The CLI now verifies a certificate for the filter density that does
not rely on the point census: the four pullback polynomials have degrees
`3,3,1,1`, are squarefree and pairwise coprime, and are coprime to
`f(x)=x³+ax+b`. The audit used 15 polynomial gcd checks and 37
polynomial divisions. For any `K` such factors of total degree `D`,
expanding the product of the quadratic-character indicators and
applying the Weil bound to every nonempty subset gives

```text
| #selected - (#E(F_p)-1)/2^K |
    <= (D+1-2^(-K))*sqrt(p) + 2D.
```

The `2D` term covers the roots where a character vanishes. For this
toy family the center is `631.125` and the error bound is `910.152`,
so the certificate is valid but numerically weak at `p=10009`.
If `K~(log_2 p)/3` and `D` stays polylogarithmic in `p`, the main
term is `Theta(p^(2/3))` and the error is lower order. This provides
a conditional route to a proved filter supply. It still needs that
many distinct usable filters and a fast pair reporter.

`isogeny-filter-birthday` applies these *pulled-back* filters to pair
sums of four independent tagged lists, then checks a matching sum and
recomputes the challenge point from the recovered logarithm. With
`n=22` at `p=10009`, the exact selected set has `676` points, giving
`1.552675` expected cross matches and a second-moment lower bound
`0.587649` for an informative relation in one full round. The seeded
run recovered `d=77` in round one after `527` explicit pair sums and
`999` character-table tests. It logged `18` surviving left sums,
`7` right sums before the match, and `0` failed rounds. Its combined
Rust work counter includes both degree-three map audits, the
isomorphism searches, filter census, list generation, pair scan, and
verification: `3,720,885` field multiplications and `44,456`
elliptic additions in this fixture. A second seed (`--seed 1`)
recovered `d=77` in round five, charging four failed rounds and
`4,717` pair sums (`4,202,907` field multiplications total). The
four shifts are supplied as input. The algebraic discovery command
above finds them with fixed-degree polynomial work, but its work is
separate from this birthday counter; the all-shift NTT is no longer
needed for this bounded-degree family. This is a
complete toy relation recovery for *given shifts*, with a quadratic
pair locator and a field-wide setup. It does not establish a
`p^(1/3)` end-to-end algorithm.

`isogeny-filter-birthday-auto` connects algebraic shift discovery
directly to the same tagged relation run. On the `p=10009` fixture it
found the degree-three neighbor, selected shifts
`[267,7356,2832,7153]`, and recovered `d=77` in round one with no
shift arguments. The discovery phase charged `31,172` field
multiplications, including three fast Hasse certificates; the
combined run charged `3,752,057` field multiplications and `44,525`
elliptic additions. This is a complete *toy* run with discovery
included, but its repeated fixture and cover censuses cost `Theta(p)`
and its explicit pair scan costs `Theta(p^(2/3))` at the proposed list
size. The algebraic candidate search removes the NTT cost; neither
remaining bottleneck has a `p^(1/3)` solution here.

`isogeny-filter-birthday-fast` removes those field-wide diagnostic
audits from the operational path. Algebraic discovery supplies the
degree-three kernel, the four shifts, and their coordinate scales.
Vélu's formulas construct the two cubic pullbacks directly; the two
isomorphisms give linear pullbacks. The resulting coefficients agree
with the full audits: the cubics are `[5290,2321,6619,2333]` and
`[4672,6004,9946,267]` in descending degree, and the linears have
`(slope,intercept)` pairs `(5688,321)` and `(4321,3935)`. The fast
setup verifies squarefreeness and coprimality with 15 polynomial gcd
checks and performs **zero full-field `x` scans**. It uses Euler's
criterion to test pair sums as they are generated, without building
a square-root table. The default seeded run again recovered `d=77`
after `527` pair sums and `999` character tests, charging `157,886`
field multiplications across discovery, setup, lists, search, and
verification. With `--seed 1`, it charged four failed rounds and
`4,717` pair sums before recovering `d=77`, for `790,198` field
multiplications total. The fast command does not know the exact
selected-set size at runtime; its character-sum certificate has center
`631.125` and error `910.152`, which gives no positive lower bound on
this small fixture. The independently audited size is `676`. This
path removes the `Theta(p)` setup bottleneck for a fixed-degree family,
leaving the explicit `Theta(p^(2/3))` pair scan as the unresolved step
toward `p^(1/3)` total work.

`isogeny-filter-rank` checks whether the rank-four weighted elliptic
addition identity survives the four actual Prym character tests. It
forms the `n×n` pair matrix for two independent tagged lists, applies
each cubic or linear pullback character, and runs charged field
elimination on all four character matrices and the final pass/fail
matrix. At `p=10009`, `n=22`, and five seeds (the default plus
`1,2,3,4`), **every individual character matrix had full rank 22**.
The final indicator ranks were `10,17,13,15,13`, with `18,35,30,31,25`
passing pairs. This finite-field evidence rules out a direct
low-rank factorization of these character matrices as the missing
pair reporter. The sparse final indicator still requires locating
its entries; computing its rank by first enumerating all pairs does
not reduce search work. No asymptotic rank lower bound is claimed.

`isogeny-filter-rank-extended` repeats the diagnostic with the degree
five, seven, and eleven pullbacks. It accepts `--filters 4|5|8|11`.
The algebraic discovery commands verify the stored fixture
coefficients. With `p=10009`, `n=22`, and seeds `1,2,3,4`
plus the default, **all eleven individual character matrices had
rank 22** in every run. For seed `1`, the pass matrices after
`4,5,8,11` filters had `35,21,2,0` hits and ranks `17,12,1,0`.
The other four seeds had at most one hit after eleven filters.
The high-degree character pullbacks therefore show no direct
low-rank matrix factorization on these samples. The low rank of the
nearly empty final indicator does not locate its nonzero entries;
the audit explicitly evaluates all `n²` pair sums and charges the
elimination work. This is finite-field evidence, not an asymptotic
lower bound against every reporter.

`isogeny-weighted-rank` exposes a compact algebraic layer underneath
each full-rank character matrix. For (P=(x_P,y_P)) and
(Q=(x_Q,y_Q)), set

```text
D(P,Q) = (x_P-x_Q)^2
N(P,Q) = x_P^2*x_Q + x_P*x_Q^2 + a*(x_P+x_Q) + 2*b - 2*y_P*y_Q.
```

Away from `D=0`, `x(P+Q)=N/D`. For a degree-`d` pullback polynomial
`F`, the weighted numerator `H=D^d*F(N/D)` is defined even when
`D=0`. As a function of `P`, both `N` and `D` have pole order at most
four at the identity. Hence `H` lies in the elliptic Riemann–Roch
space `L(4d*O)`, whose dimension is `4d`; **every weighted pair
matrix has rank at most `4d`**. Since `D` is a square, the quadratic
character of `H` equals that of `F(x(P+Q))` on regular pairs.

The charged audit verifies this formula pair by pair. On independent
`64×64` tagged grids at `p=10009`, degrees `1,3,5,7,11` have
weighted ranks `4,12,20,28,44`, respectively, while each character
matrix has full rank `64`. This recasts the missing reporter as a
quadratic-residue incidence problem for dot products in dimension
`4d`, with several such predicates conjoined. The bounded weighted
rank is exact algebraic structure, but applying the character
destroys the direct low-rank shortcut on these samples. No
subquadratic incidence algorithm is established here.

The same command now audits powers `H^e` with `--power-cap 1..16`.
Since `H^e` lies in `L(4de*O)`, every power matrix has rank at most
`min(n,4de)` on an `n×n` grid. The command computes these ranks,
checks the bound, and charges the extra field operations and rank
eliminations. On the `64×64` fixture at `p=10009`, seed `20261206`,
the measured power ranks match the bound until full rank:

| Pullback degree `d` | Measured ranks of `H^1,H^2,...` | First full-rank power |
| ---: | --- | ---: |
| 1 | `4,8,12,...,64` | 16 |
| 3 | `12,24,36,48,60,64` | 6 |
| 5 | `20,40,60,64` | 4 |
| 11 | `44,64` | 2 |

The character is a much higher power, `H^((p-1)/2)` (up to the
constant twist), so these data explain how the low-rank polynomial
layer can disappear well before character evaluation. This does not
rule out a nonlinear finite-field incidence reporter. Such a reporter
would still need to list the selected pairs, with setup and failed
searches charged, in subquadratic time to improve the present
relation-finding bound. At the proposed list size `n≈p^(1/3)`, a
`p^(1/3+o(1))` end-to-end algorithm needs a near-linear
`n^(1+o(1))` reporter; fixed toy-field filters alone provide no
asymptotic selectivity guarantee.

`isogeny-row-product` tests a different algebraic batch idea for the
degree-one filter. For fixed left point `P_i`, form
`B_i(T)=product_j(T-twist*H(P_i,Q_j))`. The gcd of `B_i(T)` with
`T^((p-1)/2)-1` identifies the **distinct** residue-valued roots;
evaluating that gcd at the original roots locates qualifying pairs.
The charged Rust audit verifies the gcd count against direct
character tests, including duplicate roots and exceptional pairs.
At `p=10009`, `n=16`, it materialized all `256` pair values and made
`256` further locator evaluations. Polynomial processing used
`125,823` field multiplications versus `4,864` for direct character
tests. At `n=32`, it materialized `1,024` values, found `511`
qualifying pairs but only `510` distinct residue root values, and
again made `1,024` locator evaluations. These costs reflect the
implemented dense polynomial arithmetic, not a lower bound against
faster polynomial methods. This audits one filter; conjoining the
`K~(log₂ p)/3` filters needed for the relation search adds another
batching requirement.

The possible lead is a shared symbolic computation of all row
products without expanding `n` polynomials of degree `n`. The
coefficient of `T^(n-k)` in `B_P(T)` is a function of `P` in
`L(4dk*O)` for a degree-`d` pullback. A direct basis expansion can
therefore grow quadratically across the coefficients, while the
unexpanded product remains compact. A useful algorithm would need
to perform the residue gcd and locate roots on that compact
representation in `n^(1+o(1))` total work. The current command
does not do so.

`isogeny-row-coefficient-rank` probes that symbolic expansion more
directly for the eleven fixture pullbacks (`--filter-index 1..11`).
It uses at least `16` right points per row product, increasing to
`4d` for a degree-`d` pullback. It varies the
right-hand list independently across columns and measures each
coefficient as a function of `64` sampled left points. For the
degree-one pullback (`--filter-index 3`), the coefficients of `T^(16-k)` at
`k=1,2,4,8,16` have Riemann–Roch rank bounds `4,8,16,32,64`.
Both seeds `20261206` and `1` attain **all five bounds** on the
`p=10009` fixture after rejecting and charging identity samples.
The `64×64` audit materializes `65,536` weighted pair values and
`69,632` row-product coefficients, then charges the rank
eliminations. This finite-field saturation leaves no observed
low-rank saving in the expanded coefficients. It is not a lower
bound against a compact circuit for the unexpanded product or a
new residue-incidence algorithm.

For a **linear** filter `F(X)=c₀+c₁X` with `c₁!=0`, this saturation
has an algebraic explanation. Expand `H(P,Q)=c₀D(P,Q)+c₁N(P,Q)` in
the `P`-basis `1,x_P,y_P,x_P²`. Its four coefficient functions of
`Q`, expressed in the basis `1,x_Q,x_Q²,y_Q`, form a `4×4` matrix
with determinant

```text
4*c₁^4*f(-c₀/c₁),       f(X)=X³+aX+b.
```

If `F` is coprime to the source cubic, this is nonzero. Provided
`#E(F_p)-1>4`, the rational `Q` evaluations span all of
`L(4O)=<1,x,y,x²>`: a nonzero section in that space cannot vanish
at more than four curve points. For a row product with `n` right
points and `p>n`, vary the right points around a fixed `Q₀`.
Mixed finite differences of its `T^(n-k)` coefficient isolate
`binom(n-r,k-r)*H_Q₀^(k-r)*product_{i=1}^r(H_Qᵢ-H_Q₀)` for every
`0<=r<=k`. These nonzero binomial factors show that the family of
coefficients spans the image of all degree-`k` products of `L(4O)`.
That image is **all** of `L(4kO)`: its `4k` basis monomials are
`x^i` for `0<=i<=2k` and `x^j*y` for `0<=j<=2k-2`, each obtainable
as a product of at most `k` members of `<1,x,y,x²>`.

The Rust command checks this determinant identity and its nonzero
conditions on the fixture. It reports root `7153`, source cubic
value `6366`, and determinant `5207`, along with the measured ranks.
The theorem rules out a universally smaller **linear span** for
these coefficients as right lists vary. It does not rule out a
compact nonlinear product circuit or the required near-linear
residue-incidence reporter.

The finite-difference argument extends to any degree `d`: if the
family of sections `H(P,Q)` as rational `Q` varies spans
`L(4d*O)`, then the `T^(n-k)` row-product coefficients span all of
`L(4dk*O)` for `1<=k<=n<p`. The needed multiplication map is
surjective directly from the monomial bases
`<x^i (0<=i<=2d), x^j*y (0<=j<=2d-2)>` and their analogues at
`4dk`. The CLI certifies the premise on this fixture by finding
`4d` independent sampled `H_Q` columns; this is an exact lower
bound on the function-family span, not an extrapolation from a
regression fit.

For both degree-three pullbacks (`--filter-index 1` and `2`) at
`p=10009`, the sampled base-family rank is `12`, its full
Riemann–Roch dimension. Thus the complete family of their
coefficients has dimensions `12,24,48,96,192` for
`k=1,2,4,8,16` on this fixture. The `64×64` sample matrices attain
their capped bounds `12,24,48,64,64`. Both linear pullbacks also
attain `4,8,16,32,64`. The seven higher-degree registry pullbacks
likewise have full base-family ranks: `20` for degree five, `28`
for degree seven, and `44` for degree eleven. Their sampled
coefficient ranks reach the capped bounds respectively
`[20,40,64,64,64]`, `[28,56,64,64,64]`, and
`[44,64,64,64,64]`. The conditional span lemma therefore
certifies full coefficient-family spans for **all eleven** fixed
toy filters. The command charges the wider pair grids, product
updates, elimination, and identity/duplicate resampling; the seven
extra filter polynomials come from a precomputed fixture registry.
This supplies no fast residue reporter or uniform full-span theorem
for arbitrary prime fields or growing filter families.

`isogeny-circulant-spectrum` tests an exact group-convolution route.
For a predicate `f(kG)` on the certified cyclic group of prime order
`q`, every pair condition is `f((i+j)G)`. The full `q×q` pair matrix
is circulant up to column reversal. If
`F(z)=sum_{k=0}^{q-1} f(kG) z^k`, its rank over `F_p` is exactly
`q - deg(gcd(F(z),z^q-1))`, since `p` does not divide `q`. The CLI
computes this gcd without materializing the matrix and charges the
full orbit scan and polynomial divisions.

On the `p=10009`, `q=10099` fixture, both the character of filter
`3` and the four-filter pass indicator have rank `10099`; the latter
selects `676` points. The character of filter `9` and the
eleven-filter indicator also have rank `10099`, although that
indicator selects only `6` points. Thus exact Fourier sparsity of
these full-group predicates does not supply the missing batch
reporter. These are exact ranks for one certified toy group, not an
asymptotic density or rank theorem. The diagnostic itself scans the
whole group and uses roughly `2.0×10^8` charged field additions and
`2.0×10^8` multiplications for the four-filter case. A genuinely
useful route would need near-linear reporting on the sampled lists
without first scanning the full group or paying for a dense Fourier
transform.

`isogeny-progression-complexity` tests another possible reporter aid:
a short linear recurrence for the filter sequence along
`P_0+tG`. It uses charged Berlekamp–Massey elimination over `F_p`
on each character sequence and the combined pass indicator. At
`p=10009`, length `512`, and seeds `1,2,3`, every individual
character sequence among the eleven filters had linear complexity
`256`, exactly the random binary control's value. The four- and
five-filter indicators also had complexity `256` on all three
windows. Eight-filter indicators had only `1,2,3` hits and orders
`334,208,280`; eleven-filter indicators had `0,0,1` hits, so their
short-window orders are dominated by sparsity. This rules out a
short *linear* recurrence on those tested windows as a direct way
to skip pair-sum intervals. It says nothing about nonlinear or
algebraic block algorithms, and computing the diagnostic itself
costs quadratic time in the window length.

### A degree-five Prym neighbor

`shift-algebra-neighbor5 --field-p 10009` computes the degree-12
5-division polynomial rather than searching all points. Its only
degree-at-most-two factor is `h(X)=X²+5894X+717`, with no rational
linear factor. Reduction modulo `h` verifies that doubling sends a
root to the other root. Thus the pair forms the nonzero x-coordinates
of a Frobenius-stable cyclic order-five kernel. Vélu's symmetric sums
give the target `y²=x³+3001x+651`, with `j=8334`. Eight generator
multiples satisfy both the target equation and the group-law map, and
the image is killed by the certified source order `q=10099`.

Solving the Prym target-j and scale equations yields a new shift
`c=1350` with scale `2838`. The exact isogeny x-map has denominator
`h(X)²`, and its numerator, in ascending coefficient order, is
`[7689,2976,9301,8840,1779,1]`. Consequently the quartic lift test
pulls back to the quadratic character of `4014*F(X)`, where
`F(X)=[8612,2869,6363,2305,8501,7008]` in ascending order. The
denominator is a square, so it does not alter the character away from
zeros. The new degree-five factor is squarefree and coprime to the
source cubic and all four earlier pullback factors: 21 polynomial gcd
checks and 63 divisions verify the six-factor certificate. A charged
full-group toy census finds 334 points passing all five filters,
compared with 676 passing the original four.

This is a concrete fifth independent *toy-field* filter, discovered
with constant-degree algebraic work. It does not establish a growing
family of `~(log₂ p)/3` filters or a subquadratic reporter for pair
sums. The degree-five command includes a separate full-group census
for diagnosis; its work is printed separately from algebraic setup.

### Degree-seven kernel extension

`shift-algebra-neighbor7 --field-p 10009` constructs the degree-24
7-division polynomial from the division-polynomial recurrence. Its
factor of degree at most three has degree six, and randomized
equal-degree splitting separates two irreducible cubics:
`[7271,450,2760,1]` and `[6277,7120,1489,1]`, with coefficients in
ascending order. Doubling a root modulo each cubic stays in that
cubic, certifying a Frobenius-stable cyclic order-seven kernel.
Symmetric Vélu sums give target models `(a,b)=(4441,7957)` and
`(2968,5299)`. The Prym model search finds shift/scale pairs
`(3114,1134)`, `(5200,1546)`, and `(7175,92)`. The CLI constructs
each rational x-map over the square of its cubic kernel polynomial,
checks eight generator images and group-law steps, and verifies each
pulled-back quartic lift character on eight points.

The resulting three degree-seven filters are squarefree and pairwise
coprime with the source cubic and the five earlier filters. A charged
audit performs 45 gcd checks and 192 polynomial divisions. On the
toy group, the selected counts after four, five, and eight filters
are `676`, `334`, and `36` of `10,098` affine points. At list width
`n=22`, the independent-list first moment for cross matches falls
from about `1.55` with four filters to `0.083` with eight. The extra
filters therefore overfilter this small instance. Their potential
role is supplying more independent factors as `p` grows.

For an asymptotic cube-root route, one would need roughly
`(log₂ p)/3` usable filters, total polynomial degree polylogarithmic
in `p`, and a pair-sum reporter below quadratic work. These fixture
computations verify three more factors but prove neither their supply
for general prime fields nor a fast reporter. The full-field census
is diagnostic and is charged separately in the command output.

### Degree-eleven kernel extension

`shift-algebra-neighbor11 --field-p 10009` constructs the degree-60
11-division polynomial using `psi_6=2y*psi_3*(psi_5-4F_6²)` and
`psi_11=psi_7*psi_5³-32*f²*F_6*G_6³`. Iterating the Frobenius map
five times isolates a degree-ten factor, which splits into two
irreducible quintics. The CLI checks that doubling a root remains in
each quintic, computes the Vélu targets, and finds Prym shift/scale
pairs `(357,1746)`, `(3702,3433)`, and `(9380,2894)`.

The generic odd-degree quotient-ring routine constructs each
isogeny's rational x-map over the square of its kernel polynomial.
Eight generator images verify the target curve and group law for
each map; eight more checks verify each pullback character. The
three resulting degree-eleven polynomials are squarefree and coprime
with the source cubic and the previous eight filters. The full
eleven-filter audit uses 78 polynomial gcd checks and 426 divisions.
It selects `6` of `10,098` affine points, compared with `36` after
eight filters and about `4.93` from the uniform `1/2048` benchmark.
The full charged command costs `1,511,303` field multiplications,
including a separate full-group diagnostic census. This remains a
finite-field supply experiment. It supplies no faster pair reporter
or end-to-end sub-square-root discrete-log algorithm.

### Genus and Prym decomposition of the full filter cover

`cover-fiber-genus` uses the certified squarefree, pairwise coprime
pullbacks `F_1,...,F_K` to analyze the cover of `E` obtained by
adjoining every `sqrt(F_i(x))`. Let `D=sum_i deg(F_i)`. Because the
`F_i` are also coprime to the source cubic, their roots give `2D`
distinct branch points on `E` over an algebraic closure. Poles at
the identity have even order. Riemann–Hurwitz therefore gives the
**exact** formula

```text
degree(C/E) = 2^K,
genus(C) = 1 + 2^(K-1)*D.
```

For the fixture prefixes `K=4,5,8,11`, the CLI certifies genera
`65,209,4353,68609`. The high-genus Jacobian has structure: each
nonempty subset `S` defines a double cover with Prym dimension
`D_S=sum_(i in S) deg(F_i)`. Up to isogeny, the full Jacobian splits
into `E` and `2^K-1` such character Pryms. The command enumerates
the subset dimensions and checks that their sum is `genus(C)-1`;
at `K=11` there are `2047` factors, each of dimension at most `67`.
It charges the `2047` subset visits, `11264` degree additions, and
the polynomial gcd work; it performs no field-wide point census.

If a growing family achieved `K~(log₂ p)/3` with polylogarithmic
total degree, this cover would have genus about `p^(1/3)` times a
polylogarithmic factor. The Prym decomposition is a possible route
to aggregate character information, but it does not itself locate
filtered pair sums in cube-root work. The toy Weil density bounds
are numerically vacuous for these larger prefixes.

The extended CLI places cover selectivity in the four-list budget.
Take lists of size `n=p^(1/3)` and `K=alpha*log₂(p)` independent,
balanced quadratic filters, with total degree `D=polylog(p)`.
The selected group set has center `p^(1-alpha)` and Weil error
`O(D*sqrt(p))`. Each side of the four-list meet-in-the-middle has
`n²` pair sums, so its expected surviving output is
`p^(2/3-alpha)`. The expected number of cross-side equalities is
`p^(1/3-alpha)`. Keeping output within `p^(1/3+o(1))` needs
`alpha>=1/3`, while keeping a constant expected match per round
needs `alpha<=1/3`. Thus this construction has a sharp target
`K~(log₂ p)/3`; at that point the cover genus is
`p^(1/3)*polylog(p)` and the Weil error is lower order than its
selected-point center. This certifies only supply under a suitable
growing filter family. It gives no fast way to locate survivors.
The concrete missing step is an output-sensitive reporter that returns
the `Theta(n)` surviving sums among `n²` implicit pairs in
`n^(1+o(1))` work per side, including failed rounds and any
preprocessing. A second-moment success bound is also needed; the
expected cross-match count alone is only a first moment.

At `p=10009`, `n=22`, the audit reports expected survivors per side
of `32.398,16.007,1.725,0.288` for `K=4,5,8,11`, using measured
selected counts. Expected cross matches fall from `1.552675` at
four filters to `0.013781` at eleven. First-moment success per
round is at most `0.013781` in the latter case under the independent
uniform tagged-list model. Every toy Weil-certified lower bound for
the selected count is zero, so these numerical matches rely on the
separately measured census, not the point-count bound.
For eleven filters, the first-moment bound also forces at least
`72.563` expected independent rounds; a model that fully enumerates
both pair sides each round would process at least `70,240.910`
expected pair cells. This full-round figure is not a lower bound
against an early-stopping or implicit reporter.

`cover-trace` computes all character-Prym point-count contributions
from one charged group scan. For a subset `S`, let
`T_S=sum_(P in E(F_p)) chi(product_(i in S) twist_i*F_i(x(P)))`,
using the local leading coefficient at the identity. Then the
associated double cover has `#C_S(F_p)=#E(F_p)+T_S`, and the full
cover has `#C(F_p)=sum_S T_S`. The CLI records the negative-character
mask for every point with no vanishing filter, applies a Walsh
transform to that histogram, and corrects the few zero patterns.
This obtains all `2^K` subset sums in
`O(q*(D+K*log p) + K*2^K + Z*2^K)` field and integer work for
`Z` zero patterns, instead of separately
scanning `q` points for each subset. The leading `q` scan remains.

At `p=10009`, `K=11`, it scanned `10,099` group points, performed
`11,264` transform butterflies and `22,528` zero corrections, and
charged `3,311,622` field multiplications including setup and
certification. Direct lift counts match the transformed sums: the
four-, five-, eight-, and eleven-filter covers have respectively
`10,848`, `10,720`, `9,472`, and `14,336` rational points. The
affine selected counts remain `676,334,36,6`; branch and identity
lifts account for the difference from `2^K` times those counts.
This is a faster *diagnostic for all character traces*, not a
sublinear group scan or a fast pair-sum reporter.

`isogeny-progression-audit` tests pair reporters based on structured
lists. Within each pair, one tagged list has step `R` and the other
has step `kR`, where `1<=k<=n`. Their `n²` index pairs collapse to
`M=(k+1)(n-1)+1` distinct group sums, provided `M<q`; one
representative per sum can be filtered and hashed in `O(n+M)`
group work per side. The CLI constructs the tagged progressions,
charges every list step and filter test, and verifies any recovered
logarithm. With shared steps (`k=1`) and `n=22`, each side has `484`
raw index pairs but only `43` distinct sums. The independent-start first moment, using the
filter's density center, is just `0.011442` cross matches per round.
The certified density upper bound allows at most `1,542` selected
points; Markov's inequality then proves per-round success at most
`0.027956` and at least `35.77` expected rounds for this scheme.
The default seed found no relation in 128 rounds; `--seed 1`
recovered `d=77` in round 43 after 42 failed rounds and `3,660`
distinct-sum checks. This is an entropy tradeoff: in the proposed
regime `n=q^(1/3)` and `s=q^(2/3)`, the expected matches per round
fall to `Theta(n²s/q²)=Theta(q^(-2/3))`. Markov's inequality bounds
per-round success by that first moment, so the expected search needs
at least `Omega(q^(2/3))` rounds at `Theta(n)` work per round, or
`Omega(q)` total. Shared-step compression therefore does not supply
the missing cube-root reporter; in this independent-start birthday
route, a useful reporter must retain roughly `n²` distinct pair sums
while locating their rare filtered members faster than scanning them.

The `--step-ratio K` option tests partial compression. At `n=22`,
ratios `1,4,11,22` give support sizes `43,106,253,484`. For `--seed 1`,
the corresponding runs recovered `d=77` after `43,12,1,1` rounds
and `3,660,2,501,395,626` distinct-sum checks. Ratio `11` saved a
constant factor on this fixture, but the general first moment is
`M²s/q²`; Markov's inequality gives expected work at least
`Omega((n+M)q²/(M²s))`. With `n=q^(1/3)`, `s=q^(2/3)`, and
`M<=n²=q^(2/3)`, this lower bound is minimized at the largest
support and remains `Omega(q^(2/3))`. Partial progression compression
cannot reach cube-root total work under the random-start model.

`prym-surface-audit` checks the dimension-two factors indexed by
pairs of shifts. Their intermediate double covers have genus three.
The CLI counts each cover over `F_p` and `F_(p²)`, using an explicitly
constructed quadratic extension and charged square-root tables. If
`tau_r=#E(F_(p^r)) - #C_S(F_(p^r))`, the Prym's degree-four Weil
polynomial has `a_1=tau_1` and `a_2=(tau_1²-tau_2)/2`. Writing
`t_E=p+1-#E(F_p)`, an `E` isogeny factor would require
`a_2=2p+t_E*(a_1-t_E)`; the CLI also evaluates the Prym order at
`T=1` and checks divisibility by the prime `q=#E(F_p)`.

For the six shift pairs at `p=211` and at `p=1009`, no Prym had an
`E` factor and none had order divisible by `q`. At `p=211` the six
Prym orders were `39,728`, `42,152`, `44,872`, `48,848`, `43,400`,
and `44,716`; at `p=1009` they ranged from `979,888` to
`1,054,448`. This is an exact finite-field obstruction for those
fixtures only. The `Theta(p²)` extension-field census is a diagnostic
and does not fit the proposed ECDLP budget. Dimension-three and
dimension-four factors are not tested by this command.

The distinction between the two routes is essential. A coordinate
factor-base point has an unknown logarithm, so one zero-sum relation
among such points does not reveal the challenge logarithm. Tagged
points `alpha*P+beta*Q` have known coefficients, and one informative
zero-sum relation does reveal it. Random tagged points offer no
small-coordinate box for free: keeping only those whose `x` coordinate
lies in a box of size `B` costs about `p/B` trials per accepted point.
For `B=p^(1/3)` and `B` desired points, this is already `Theta(p)`.

`relation-budget` isolates the explicit meet-in-the-middle bottleneck
for `m=2..9` tagged lists. Split `m` lists into groups of
`floor(m/2)` and `ceil(m/2)`, each list of width `n`. The two sides
have `A=n^floor(m/2)` and `B=n^ceil(m/2)` sums. If an independently
specified filter set has `s` of the `q` group points, the expected
number of filtered equalities is `lambda=A*B*s/q²`. Markov gives the
per-round success upper bound `min(1,lambda)`, so explicit emission
of both sides needs at least `(A+B)/min(1,lambda)` expected sum
computations across failed rounds. The CLI also prints
`1-exp(-lambda)` as a labeled Poisson heuristic, not a guarantee.
Setup, filter evaluation, hashing, coefficient inversion, and final
discrete-log verification add nonnegative work to this lower bound.

For the proposed sparse regime `s=q^(2/3)`, the optimal width for
this *lower bound* is near `n=q^(4/(3m))`. Its asymptotic explicit
work exponent is `4*ceil(m/2)/(3m)`: for `m=2..9`, respectively,
`2/3, 8/9, 2/3, 4/5, 2/3, 16/21, 2/3, 20/27`. Thus changing the
number of lists cannot get this explicit reporter below square-root
work. For even `m`, the general exponent is `1-alpha/2` when
`s=q^alpha`; without a filter (`alpha=1`) it is `1/2`, and with the
cube-root density target (`alpha=2/3`) it worsens to `2/3`. The
filters help only if their geometry permits a faster reporter.
The default command uses the measured four-filter toy count
`p=10009`, `q=10099`, `s=676`; other fixtures require an explicit
`--selected-points S`.

The concrete missing interface is output-sensitive pair reporting:
given two independent tagged lists of width `n=q^(1/3)` and the
algebraically discovered character filters, return all pairs whose
sum passes the filters in `O(n polylog q + output)` expected work.
Each side has `n²=q^(2/3)` raw pairs but only about
`n²*s/q=q^(1/3)` survivors when `s=q^(2/3)`. With such a reporter,
hashing survivors, finding one cross match, and verifying its tagged
coefficient equation would fit the cube-root budget, provided filter
discovery and certification also stay polylogarithmic. The current
CLI enumerates the raw pairs; no output-sensitive reporter has been
constructed.

The new `relation_oracle_query_budget` row makes the required batch
gain explicit. If each side tests only `t` independent, uniform
pair sums one at a time, its expected filtered cross matches are
`t²*s/q²`; Markov bounds success by that number. A constant
expected match needs `t>=q/sqrt(s)`. At `s=q^(2/3)`, this is
`q^(2/3)` individual tests **per side**, versus the desired
`q^(1/3)` work. In the toy fixture (`q=10099`, `s=676`, list width
`22`), 22 tests per side have expected matches `0.003208007`,
while unit expectation needs at least 389 tests per side; the full
484 pair cells per side yield `1.552675409` expected matches.
This is a first-moment barrier for the stated independent uniform
**explicit-query model**. It does not bound an algebraic algorithm
that processes many implicit pair sums in one batch operation.

Two precise single-relation leads remain. The four-list window route
requires fast range reporting for the elliptic addition map
`x(P+Q)=((y_Q-y_P)/(x_Q-x_P))²-x_P-x_Q` on two random point sets.
The six-progression route requires a zero-triple reporter across
three two-dimensional tagged sum grids, each of size `q^(1/3)`;
the existing 3+3 hash search costs `q^(1/2)`. Since generic group
DLP has a square-root lower bound, either faster reporter must use
the prime-field curve representation rather than only group additions
and hashes. The bielliptic cover is one test of extra geometry; its
Prym projection currently adds a condition without a fast reporter.
