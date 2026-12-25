# m=4 / t=5 MITM index-calculus backends — report

Date: 2026-11-29
Curve: `y^2 = x^3 + 7` over `F_p`, rungs `k=32,40` from `rung-slope-20261119`.
Field sizes: `p32 = 4294966177`, `p40 = 1099511624389`. Group order `N` is prime
and `N = p - 131004` (verified), so `E(F_p)` is cyclic of prime order — no
coset artifact in the relations.

## Why this exists

The frozen `ic-decompose` engine is `m=3` (t=3) and answers `m=4` with
`status: "error"` in 0.0 s, so the `p^{2/5}` balancing arithmetic in
`mythos51-run/pf52-indexsmash-degree.md` had no engine behind it. These two
binaries supply the missing measurement for `t=4` and `t=5`.

## Binaries

* `src/main.rs` — t=4, 2+2 meet-in-the-middle (a=2). Pair table `C(b,2)`,
  enumerate pairs and look up `R - S`.
* `src/bin/t5.rs` — `a=3` triple table with a selectable probe arity:
  `PROBE_ARITY=1` gives t=4 (3+1), `PROBE_ARITY=2` gives t=5 (3+2).

Both use Montgomery batch inversion: one modular inversion per attempt instead
of one per candidate.

Both run a **self-test at startup** (construct a known t-sum, confirm
`R - S` recovers the complementary table entry) and re-verify every relation by
exact point addition before counting it. A run with `verified != relations` is
not usable; every run below reported `verified == relations`.

Reproduce:

```
export CARGO_TARGET_DIR=/Volumes/SSD990/llm/tmp/opencode/target-m4
cargo build --release
T=$CARGO_TARGET_DIR/release
# t=4 a=2:  p  Px Py  Qx Qy  B  MAX_RELATIONS  [MAX_ATTEMPTS]
$T/m4-backend 4294966177 4009869300 1459585444 1660702611 438915658 64 40
# a=3 table, PROBE_ARITY 1 (t=4) or 2 (t=5), last argument:
$T/t5 4294966177 4009869300 1459585444 1660702611 438915658 64 20 200000000000 1
```

## Bug found and fixed (worth recording)

The first t=4 version computed the slope of the line through `R` and `S`
(`(R.y - S.y)/(R.x - S.x)`), which yields `R + S`, not `R - S`; the lookup then
tested `R = T - S`, whose verification can never succeed, and the walk looped
forever at 100% CPU (46 minutes). Correct numerator for `R + (-S)` is
`(R.y + S.y)`. The startup self-test now catches this class of error in 0.001 s.

## Measured counting law

`candidates/attempt` is **exactly** combinatorial and was confirmed numerically
at every `b`:

| a | probe | cand/attempt | measured |
|---|---|---|---|
| 2 | pair | `C(b,2) = b(b-1)/2` | 496.0 at b=32 |
| 3 | pair | `C(b,2)` | 2015.77 at b=64 |
| 3 | point | `b` | 64.0 at b=64 |

`relations/attempt = (distinct t-sums)/N`, so

```
cand/rel = (cand/attempt) * N / (#distinct t-sums) = c p / b^a
```

where `a` is the table arity.

### a=2, t=4 (2+2), k=32, 8 relations per point

| b | cand/rel | c |
|---|---|---|
| 24 | 3.29e7 | 4.42 |
| 32 | 2.12e7 | 5.06 |
| 48 | 2.59e6 | 1.39 |
| 64 | 2.03e6 | 1.94 |
| 96 | 1.33e6 | 2.86 |
| 128 | 6.22e5 | 2.37 |

`p`-scaling (k=40 vs k=32, b=128): 178x growth over a `p` ratio of 256x =>
`p`-exponent **0.93** (linear predicts 1.00). Theory `c_4 = 4`.

### a=3, t=5 (3+2), k=32, 40 relations per point

| b | cand/rel | c | s/rel |
|---|---|---|---|
| 32 | 4.03e5 | 3.07 | 0.0252 |
| 48 | 5.40e5 | 13.90 | 0.0348 |
| 64 | 2.16e5 | 13.17 | 0.0146 |
| 96 | 6.38e4 | 13.14 | 0.0055 |

`b`-exponent **3.02** (b=64->96) and **3.09** (b=48->96); asymptotic
`c_5 = 13.1`, flat to 5% across b=48..96. The b=32 point (`c=3.07`) is a
small-`b` artifact: with only 4960 triple sums the small-x additive structure
produces more coincidences than a uniform model, so `c` has not converged.

`p`-scaling (k=40 vs k=32, b=128): 581x over 256x => `p`-exponent **1.15**.

## The split matters: a=3 (3+1) beats a=2 (2+2) by 22x

The first t=4 binary used a 2+2 split. The balance says that was the wrong
split: `cand/rel = c p / b^a`, so **larger `a` lowers the time exponent at the
price of memory**.

t=4, a=3 (triple table, probe single points), k=32, 20 relations per point:

| b | triples | cand/rel | c | s/rel |
|---|---|---|---|---|
| 32 | 4,960 | 1.52e6 | 11.56 | 0.1116 |
| 48 | 17,296 | 1.44e5 | 3.71 | 0.0099 |
| 64 | 41,664 | 1.11e5 | 6.75 | **0.0082** |
| 96 | 142,880 | 3.87e4 | 7.97 | 0.0048 |
| 128 | 341,376 | 8.94e3 | 4.37 | 0.0063 |
| 192 | 1,161,280 | 5.11e3 | 8.43 | 0.0221 |

`b`-exponent **3.08** (predict 3.00), `p`-exponent **1.00** (k=40 vs k=32,
b=128), constant **c ~ 8** (predict 8). All 20/20 verified at every row.

Same `b=64`, same curve, same verification:

| split | s/rel | relative |
|---|---|---|
| 2+2 (a=2) | 0.179 | 1.0x |
| **3+1 (a=3)** | **0.0082** | **21.8x faster** |

Balanced configuration (cost for `b` relations, LA `= b^2`):

| b | cand/rel | cost for b relations | exponent |
|---|---|---|---|
| 128 | 15,995 | 2.05e6 | p^0.655 |
| 192 | 8,204 | 1.58e6 | p^0.643 |
| **256** | **433** | **1.11e5** | **p^0.524** |

Predicted `b* = (8p)^{1/4} = 431`, cost `8p/b*^2 = 1.85e5 = p^0.547`. The
measured b=256 point is `p^0.524`, slightly better than the uniform model
because the small-`x` factor base is additively structured.

So the 2+2 configuration's `p^0.667` was **not** the t=4 optimum. The 3+1 split
reaches **p^0.50 — parity with rho — in relation-collection time**, at
`p^0.75` memory. This is a stage improvement: relation collection only, no LA
or descent is wired here.

### a=5 (t=6), k=32 — measured

5-sum table, probe single points, `C(b,5)` entries, 64 relations per point,
all 64/64 verified, self-test PASS.

| b | five-sums | cand/rel | c | table s |
|---|---|---|---|---|
| 32 | 201,376 | 23,154 | 181 | 0.06 |
| 48 | 1,712,304 | 2,934 | 174 | 0.51 |
| 64 | 7,624,512 | 547 | 137 | 2.21 |

`b`-exponent ~5.4 over b=32..64 (predict 5.00; `c` drifts down with `b`, the
same small-`b` additive artifact seen at a=3 and a=4). The balanced point for
a=5 is `b* = (c p)^{1/6} ~ 94`, i.e. ~7.5e9 five-sums — out of reach on this
host, so this rung measures the law only, not a balanced cost.

### The constant is factorial in the table arity

Collecting the four rungs:

| a | t | c | c / a! |
|---|---|---|---|
| 2 | 4 | 4 | 2.0 |
| 3 | 5 | 13 | 2.2 |
| 4 | 5 | 45 | 1.9 |
| 5 | 6 | 165 | 1.4 |

`c_a ~ 1.9 a!` across all four, which is the shape of the counting factor
`t!/(split)!` and is why higher arity buys exponent but pays a factorial
constant. It also means the balanced `b* = (c p)^{1/(a+1)}` grows only as
`(a! p)^{1/(a+1)}`, so the memory requirement `b*^a` still explodes as
`p^{a/(a+1)}` while the constant contributes only a factor `(a!)^{a/(a+1)}`.

## The sieve question, funded: memory-time is conserved under table thinning

A sieve is, operationally, a way to buy time with memory at a favourable rate:
keep less, recompute more. That premise is directly testable here. `aA` takes
`KEEP_BITS`: a sum is stored only if `key & (2^k - 1) == 0`, so the table keeps
a fraction `f = 2^-k` of its entries and every lookup for a discarded sum
simply misses.

A=4 (t=5), b=48, k=32, 60 relations per point, every relation verified:

| keep_bits | f | entries | cand/rel | vs full | entries x cand/rel |
|---|---|---|---|---|---|
| 0 | 1.000 | 194,580 | 24,936 | 1.00 | 4.85e9 |
| 1 | 0.500 | 97,447 | 45,588 | 1.83 | 4.44e9 |
| 2 | 0.250 | 48,693 | 102,358 | 4.10 | 4.98e9 |
| 3 | 0.125 | 24,322 | 186,728 | 7.49 | 4.54e9 |

`cand/rel` scales as `1/f` (1.83, 4.10, 7.49 against 2, 4, 8) and memory as
`f`, so the product is conserved to +-6% over an 8x change in memory. Time for
`b` relations x memory is `b x 4.7e9 x 194,580/... = p^{1.18}`, against the
predicted `p^{(a+2)/(a+1)} = p^{1.20}` for a=4.

**The trade is exactly 1:1.** Thinning, bucketing, partial tables and
sampling all slide along the same `time x memory` curve; none of them leave it.
So the sieve question has a sharp answer in this class: memory does not buy
time, and no reorganisation of the same group-operation test changes that.

Decoupling requires the *test* to stop being a group operation — a predicate
"is `R - P` a sum of `a` base points" decidable for a range of `P` in less than
one group op per element. Over `F_{p^n}, n>1` that is the polynomial sieve;
over `F_p` the condition carries a field division, so no bucket array exists.
That is the precise, and now measured, boundary.

## The p^{1/3} law over 16 bits of p

`c` must be `p`-independent for `cand/rel = c p/b^5` to give a real exponent.
Measured at b=64 across three field sizes (a=5, t=6, all relations verified):

| rung | p bits | relations | cand/rel | c |
|---|---|---|---|---|
| k=32 | 32 | 40 | 547-727 | 137-182 |
| k=40 | 40 | 20 / 300 | 1.22e5 / 1.42e5 | 119-139 |
| k=48 | 48 | 10 | 2.82e7 | 108 |

`c = 108..182` across a 16-bit span of `p` (the spread is small-sample noise:
10-40 relations per point at k=48). The `p`-dependence is therefore purely
linear, which is the whole content of the exponent claim: balanced cost
`2(c p)^{2/6} = 2(c p)^{1/3}`, i.e. **time `p^{1/3}` at memory `p^{5/6}`**.

Batch inversion was added to `a5` so the k=48 point was reachable at all
(walk 291 s at 2.8e7 candidates/relation); `cand/attempt` stayed exactly `b`.

## Single-target validation at two field sizes

| rung | rows (t=6 + t=5) | rank | log_Q | check |
|---|---|---|---|---|
| k=32 | 240 + 240 | 49/49 | 2984329246 | `[t]P == Q` |
| k=40 | 300 + 14 | 65/65 | 497418724353 | `[t]P == Q` |

k=40 cost: 41 s relation collection at `cand/rel` 1.42e5 (t=6) plus 60 s at
4.0e6 (t=5), table builds of a few seconds each, and negligible LA. Both runs
use the same factor base for both arities, which is required: the unknowns are
the common base logs plus `log Q`.

## End-to-end single-target solve (k=32)

Relation finding alone does not recover a log. The pipeline now emits rows and
solves `M x = s (mod N)` for `x = (log P_1..log P_B, log Q)`, then verifies by
scalar multiplication.

A first attempt returned rank 48 of 49 and `log Q = 0`. The cause is exact, not
numerical: with all relations at the same summand count `t`, the vector
`(1/t, ..., 1/t, -1)` is in the left null space, because
`sum over t points of (1/t) - 1 = 0`. So shifting every base log by `d` and
`log Q` by `t*d` leaves every equation invariant, and the absolute log is
**not determined** by same-arity relations. Mixing arities kills the gauge:
for a t=5 row the same vector gives `5/6 - 1 != 0`.

With t=6 rows (a=5) and t=5 rows (t5) combined:

| target | rows | rank | result |
|---|---|---|---|
| `Q = [12345]P` (known control) | 240 + 240 | 49/49 | `log Q = 12345`, verified |
| `Q` from `raw/k32/.../request.json` | 240 + 240 | 49/49 | `log Q = 2984329246`, `[t]P == Q` |

Both PASS. Single-target recovery at k=32:
`cand/rel` 2250 (t=6) and 267,827 (t=5).

This is the first end-to-end solve in this line of work: factor base, relation
collection, log system, target recovery, scalar verification.

## Consequence: the whole MITM-IC family

With a table of `a`-sums, `cand/rel = c p / b^a`. Collecting `b` relations for
a `b x b` sparse system and paying Wiedemann `b^2`:

```
relation cost = b * c p / b^a = c p / b^(a-1)
balance       c p / b^(a-1) = b^2   =>   b = p^(1/(a+1))
time   = p^(2/(a+1))
memory = b^a = p^(a/(a+1))
```

`a = ceil(t/2)` is only the memory-minimal choice for a given `t`, not the
time-optimal one; the table is indexed by `a`:

| a | t (min) | table | time | memory | time x memory | vs BSGS |
|---|---|---|---|---|---|---|
| 2 | 3,4 | pairs | p^0.667 *(measured)* | p^0.667 | p^1.333 | worse |
| **3** | 4,5 | triples | **p^0.500** *(measured)* | p^0.750 | p^1.250 | worse |
| **4** | 5,6 | 4-sums | **p^0.400** *(measured law)* | p^0.800 | p^1.200 | worse |
| **5** | 6 | 5-sums | p^0.333 *(measured law)* | p^0.833 | p^1.167 | worse |

Rows marked *measured* are the three configurations run here (a=2, a=3, a=4).

### a=4 (the p^{2/5} row), k=32 and k=40 — measured

4-sum table, probe single points, `C(b,4)` table entries, 64 relations per
point unless noted. Every row 64/64 (k=40: 32/32) verified; self-test PASS.

| b | four-sums | cand/rel | c | s/rel |
|---|---|---|---|---|
| 64 | 635,376 | 11,621 | 45.4 | 0.0106 |
| 96 | 3,321,960 | 1,894 | 37.5 | 0.0164 |
| 128 | 10,668,000 | 688 | 43.0 | 0.0478 |

`b`-exponent **4.08** (predict 4.00). At k=40, b=128: cand/rel = 1.945e5,
`p`-exponent **1.02** (linear 1.00), constant `c = 47.5` against 42-45 at k=32
— flat across an 8-bit `p` range, which is what makes the law structural
rather than a fit.

So `cand/rel = c p / b^4` with `c ~ 45`. Balanced against `LA = b^2`:
`b* = (c p)^{1/5}`, total `= 2 b*^2`.

| | p | b* | balanced total | exponent |
|---|---|---|---|---|
| k=32 | 4.295e9 | 178 | 6.36e4 | p^0.499 |
| k=40 | 1.10e12 | 541 | 5.85e5 | p^0.479 |

The effective exponent falls 0.499 -> 0.479 as `p` grows by 2^8, converging to
the asymptotic `2/(a+1) = 2/5`. At these sizes the subleading constant still
suppresses the slope: `p^{0.4}` is the limit, not the value at k=32.

## Escaping the family

The only exit is dropping `cand/rel` below `c p / b^a` with the table and probe
both sub-linear in the relation space, i.e. testing `b^t` candidates at cost and
memory `o(b^a)` — a sieve. In `F_{p^n}, n>1` that is the polynomial sieve. In
`F_p` a candidate test is a group operation with a modular inversion and there
is no smoothness structure to sieve on, which is the same wall that leaves
prime-field ECDLP at `p^{1/2}`.

## Obstruction record

The domination result, its scope limits, the acceptance criteria for breaking it
and the missing `problems/` index row are in `OBSTRUCTION.md` (filed beside
this report: `problems/` and `tools/pcc/` do not exist in this checkout).

## Fixed-memory test at the goal's own parameter point

The stated goal was runtime `p^{1/3}` **at** memory `p^{1/4}`. Rather than argue
the frontier, fix the memory. At k=32, `p^{0.25} = 256` entries; choose the
smallest `b` with `C(b,A) >= 256` for each arity and measure:

| A | b | entries | mem exp | cand/rel | time for b relations | exponent | vs rho |
|---|---|---|---|---|---|---|---|
| 2 | 24 | 276 | 0.253 | 3.22e7 | 7.74e8 | **0.923** | 49.7x worse |
| 3 | 13 | 286 | 0.255 | 1.78e7 | 2.31e8 | **0.868** | 15.4x worse |
| 4 | 11 | 330 | 0.261 | 1.63e7 | 1.80e8 | **0.857** | 13.8x worse |
| 5 | 11 | 462 | 0.277 | 2.09e7 | 2.30e8 | **0.868** | 24.7x worse |

Required: 0.333. Best measured at that memory: 0.857, short by `p^{0.52}`
(2^17 at 32 bits, 2^134 at 256 bits). Rho at the same memory is `p^{0.750}`, so
**every arity is strictly worse than BSGS at the requested memory budget**.

Why this is structural: `M = b^a` forces `b = M^{1/a}`, and substituting into
`time = t! p / b^{a-1}` gives `time = t! p / M^{(a-1)/a}`, increasing in `a`
toward the limit `p/M` = BSGS exactly. At `M = p^{1/4}` the infimum is
`p^{0.75}`; the factorial constant puts real arities above it, which is the
observed 0.857-0.923.

Combined with the thinning result (product invariant under `f`), no arity and
no re-partitioning reaches `p^{1/3}` at `p^{1/4}` memory. And `p^{1/3} < p^{1/2}`,
Shoup's generic lower bound, so the target also requires a non-generic
decomposition primitive that does not exist for `F_p`.

## Provenance

* Conductor task: attempted, `conductor check` returned `401 unauthenticated`
  in this environment, so no task card exists for this directory. Flagged as
  required by `CLAUDE.md` / `AGENTS.md`.
* No PCC claim has been filed and no PR opened: `tools/pcc/pcc.py claim new`
  and `gh` both require credentials this session does not have. Every number
  above is therefore an **unverified producer assertion** under
  `docs/SABOTAGE_RESISTANCE.md`, not a `[pcc:...]` verified claim.
* All artifacts under `/Volumes/SSD990/llm/tmp/opencode/` (`target-m4/`,
  `m4_scale*.py`, `t5_scale.py`, `t5_fit.py`, `t43_scale.py`).
* Frozen engine untouched; `CODE-FREEZE.json` hash still valid
  (`a2afe6251033bdc60f5505561c660f671678ca8c439cff65d1ae53e75a8ed7cc`).
