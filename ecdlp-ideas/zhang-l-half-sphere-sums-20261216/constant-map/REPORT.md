# Getting the constant below the sextic root: what must move, and by how much

Study `zhang-l-half-sphere-sums-20261216/constant-map`, 2026-12-16. Claude
Code, branch `aburan28/admiring-edison-9k3xhl`, PR #2970.

**Goal.** Owner, 2026-12-16 via `/goal`, as recorded in the trunk model
`workspace:docs/decompositions/zhang-sphere-sum/FRONTIER.md`: "asymptotic
constant strictly below sqrt 6 (to c <= 2 or L_q[1/3])", "focus on the speed
ups here to get c to below sextic root". The subject is K. Zhang's sphere-sum
ECDLP algorithm, whose bound is `T <= D* (Y^10 + Y^6 n^{d/2})`, i.e.
`c = sqrt12 = 3.4641` in units of `X_n = sqrt(n log2 n)`. The target is
`sqrt6 = 2.4495`.

**Scope.** An exact re-derivation of the preprint's own cost model with every
stage exponent made variable, plus the integer-parameter layer the asymptotic
model does not have. No curve, no group, no ECDLP run, no measurement of the
algorithm, no implementation of Sections 5-10. Every statement about the paper
is a reading of a primarily AI-generated, unreviewed manuscript whose own
Section 10.5 says "no part of the work has been both checked and understood by
a human". Nothing here is a speedup `[pcc:unverified]` and nothing here is a
statement about any curve's security. `[pcc:unverified]` throughout.

Sources: the preprint (`paper.pdf`, 421,050 bytes, fetched and text-extracted
this session; Sections 1.1, 4.1-4.2, 5.2, 7.4, 8, 9, 10.1-10.5, A), the trunk
decomposition above, the lab assessment of PR #2962, the Stage A instrument of
PR #2964, and the ZS-1a weight-table result of PR #2969.

Instrument: `suite/src/cryptanalysis/zhang_constant.rs` (Rust, 22 unit tests),
tables from `suite/examples/zhang_constant_table.rs`. Every number below comes
from that tool.

## 1. Answer in one paragraph

The constant is set by one term and one trade-off: with `d ~ alpha sqrt(n/log2 n)`
the bound normalises to `max(e_out/alpha, e_node/alpha + alpha/nu)`, whose
minimum is `2 sqrt(e_node/nu)` whenever `e_out <= 2 e_node`, so
`sqrt12 = 2 sqrt(6/2)` is the **sextic** term's own optimum and the decic term
is slack. Consequently: **(a)** nothing that touches only the `Y^10` term
moves the constant — not a RAM machine, not a GPU, not fast series arithmetic;
`e_out` could even grow from 10 to 12 for free, or fall to 4 for nothing.
**(b)** On the trunk model's own option lattice (72 cells, with ZS-1a's killed
option excluded), **no single axis reaches strictly below `sqrt6`**: the best
single change, `smooth-cutoffs`, lands exactly *on* it (`c = 2 sqrt(6/4) =
sqrt6`). **Every two-axis route that gets strictly below `sqrt6` contains
`smooth-cutoffs`**, paired with one of the three node-term options, giving
`c = 2.236` (`linear-degree-weight`), `2.041` (`fewer-levels`) or `1.890`
(`tuple-pruning` at `Y`); without `smooth-cutoffs` at least three axes must
move. The owner's stretch target `c <= 2` is reached by
`smooth-cutoffs + tuple-pruning` (`c = 1.890`) or by
`smooth-cutoffs + fewer-levels + ram-or-multitape` (`c = 2.000` exactly).
**(c)** At every field size the lab measures, the constant is not what decides
anything: the integer rule (4.1) is loose by 8.5 bits at 256 bits, and a lever
that lowers `c` can make the rule-(4.1) bound *worse* (`fewer-levels+ram`
lowers `c` to 2.828 and pushes the rule-(4.1) crossover from 488 bits to
1025). Levers must be scored at searched integer parameters, where the paper's
own crossover is 427 bits rather than 488. `[pcc:unverified]`

## 2. Provenance of `sqrt12`, from the paper

Schedule (10.5): `T <= D* (Y^10 + Y^6 n^{d/2})`, space `D* Y^2` bits,
`D* = 2^{O(sqrt n)}` with no stated constant, `n = 3 + ceil(log2 q)`. The two
terms are the halves of the one-tape interface (10.3),
`(G + N_0 + 1)(1 + S + S_0) + N_0 (L_0 + 1)(1 + S_0)`, filled from (10.4):

| paper bound | what it counts | where it is set |
|---|---|---|
| `G <= D* Y^8` | outer short-record operations | Lemma 10.1 proof: `D* K^4 + NK + N^3 + K + N <= D* Y^8`, `K, N <= D* Y^2`. `K^4` is "recomputing the residual from scratch at all `K` orders" for the five implicit series of Section 5; `N^3` is "ordinary Lagrange interpolation, forming each basis polynomial afresh" |
| `S <= D* Y^2` | live bits one head must traverse | Lemma 10.4 |
| `N_0 <= D* Y^2` | interpolation nodes | (7.4) `N = 1 + E* + 3 K r_0 J_0 <= D* Y^2`, with `K >= 4Y^2` chosen in (5.2) and geometric indices of order `Y^2 D*` in (5.8) |
| `D* Y^4` tuples per node | frequency tuples | Proposition 8.1: `N_f <= D* (B^2 n^{O(1)})^{2g} <= D* Y^4` — the Cartesian product of `2g` low levels, each of per-level Fourier period `Theta(B^2)`, with `Y = B^g` |
| `D* n^{d/2}` per tuple | one Gaussian call | (10.2): `2^{O(sqrt n + d loglog(n+4))} (1 + X_n)^d n^{O(1)} <= D* n^{d/2}`, because "there are at most `d` intervals and `log2(2L) = O(X_n)`" — the dyadic scale counts of the `d` intervals **multiply** |

So `Y^10 = Y^8 x Y^2` is bookkeeping and `Y^6 n^{d/2} = Y^2 x Y^4 x n^{d/2}`
is nodes times tuples times one Gaussian call. The parameter rule (4.1) is
`a = ceil(sqrt n)`, `A_rad = 2^ceil(n/(2a))`, `B = A_rad^2 + 1`,
`d = floor(sqrt(12 n / ceil(log2 n)))`, `g = ceil(a/d)`, `Y = B^g`, with
`B^a > 2^n`, `Y^d >= B^a` and `log2 B = n/a + O(1)`; those covering conditions
force `log2 Y = n/d + O(sqrt n)`. Section 10.5 then reaches
`limsup log2 T / X_n <= max(10/alpha, 6/alpha + alpha/2)` and notes that the
excess of the second branch over `sqrt12` is `(alpha - sqrt12)^2/(2 alpha)`,
so `alpha = sqrt12` minimises it — "This calculation gives no lower bound for
other implementations."

![**Figure 1.** The schedule of (10.4) and the one-tape interface (10.3): which
stage sets which exponent, which trunk option axis moves it, and which of the
two branches is slack at the optimum. Source
`figures/make_figures.py`, data `tables.tsv`.](figures/schedule-structure.svg)

## 3. The constant map

With `Y^{e_out}` for the bookkeeping term, `Y^{e_node} n^{d/nu}` for the local
term and `log2 Y = n/(kappa d)`:

```
    c(alpha) = max( e_out/(kappa alpha),  e_node/(kappa alpha) + alpha/nu )

    c = 2 sqrt(e_node / rho)                   if e_out <= 2 e_node,
    c = e_out / sqrt(rho (e_out - e_node))     otherwise,      rho = kappa nu.
```

**Derived.** This is the trunk model's closed form (`2 sqrt(e_node kappa_trunk)`
with `kappa_trunk = 1/nu`), reached independently here and checked three ways,
each a unit test:

* against a 4,000,000-point grid search over `alpha` on a seven-schedule panel
  (`closed_form_agrees_with_grid_search`);
* the optimiser's own dimension rule reproduces (4.1) exactly at every size —
  `alpha* = sqrt(rho e_node) = sqrt12` gives `d = floor(sqrt(12 n/ceil(log2 n)))`,
  the paper's formula, digit for digit (`integer_rule_reproduces_paper_4_1`);
* the schedule at (4.1) reproduces the cost table of PR #2962 — `a, d, g,
  log2 Y, log2 T` at 16, 24, 128, 256, 1024 bits — and both of its crossovers,
  488 bits (integer rule) and 423 (asymptotic). That assessment computed them
  in Python; this is an independent Rust implementation agreeing to 0.05 bits.
  Two implementations agreeing is a cross-check, not a proof-carrying claim:
  `[pcc:unverified]`.

Only the product `rho = kappa nu` enters, not its factors
(`kappa_and_nu_act_only_through_their_product`). And `kappa <= 1` always: the
two covering conditions give `d log2 Y >= a log2 B > n` for every shape of `B`,
so "denser digit packing" is not a lever but a violation — at searched
parameters a halved radix is worth at most 2.2 bits and moves the crossover
not at all, against the 238 bits the asymptotic model would advertise
(`the_covering_identity_holds_at_both_parameter_rules`,
`a_denser_packing_buys_nothing_once_the_parameters_are_searched`).
**Derived impossibility.**

## 4. The decic term is slack, by a factor of 1.2

At `alpha* = sqrt12` the branches are `10/sqrt12 = 2.887` and `sqrt12 = 3.464`.
The first binds only when `e_out > 2 e_node = 12`. With `e_node = 6` fixed:

| change | `e_out` | `c` |
|---|---:|---:|
| `ram-or-multitape` (drop the `S` traversal of Lemma 10.4) | 8 | 3.4641 |
| `fast-series` (Newton/Hensel for the five implicit series instead of `D* K^4`, fast multipoint interpolation instead of `N^3`) | 6 or 4 | 3.4641 |
| both | 4 | 3.4641 |
| a *worse* bookkeeping stage | 12 | 3.4641 |
| worse still | 13 | 3.4737 |

**Derived**, unit test `outer_term_is_slack_up_to_twice_the_local_exponent`.
The PR #2962 assessment already noted that on a parallel machine the two rows
"would overlap, which does not change the exponent"; the sharper statement is
that it does not change the *constant* either, and the reason is 20% of unused
headroom in the decic branch rather than any overlap.

The corollary is what makes these options matter later: once `e_node` falls
below `e_out/2` the bookkeeping term starts binding, and only then does
reducing it pay. That is the whole difference between `fewer-levels` alone
(`c = 2.887`, bookkeeping binding) and `fewer-levels + ram-or-multitape`
(`c = 2.828`).

## 5. Which option sets reach strictly below `sqrt6`

The trunk model's axes, with ZS-1a's `short-weight-tables` excluded because it
is killed — the per-level Fourier period is `Theta(B^2)` (fitted exponent
`1.97` on `B >= 65`), so the tuple exponent stays `2 x levels`
(`zs1a-weight-tables/RESULT.md`, PR #2969):

| axis | values modelled | effect |
|---|---|---|
| `outer.access` | `single-tape`, `ram-or-multitape` | access exponent 2 or 0 |
| `outer.series-arithmetic` | `schoolbook-horner`, `fast-series` (`Y^6` or `Y^4`) | record-ops exponent 8, 6 or 4 |
| `weights.weight` | `net-omega`, `linear-degree-weight` | node count exponent 2 or 1 |
| `nodes.tuples` | `all-tuples`, `fewer-levels`, `tuple-pruning` | tuple exponent 4, 2 or 1 |
| `nodes.intervals` | `joint-affine-intervals`, `smooth-cutoffs` | `nu` 2 or 4 |

72 cells. Scored by the map of section 3 (**derived**; four unit tests):

| axes | `e_out` | `e_loc` | `nu` | `c` | beats rho from | option set (trunk names) |
|---|---|---|---|---|---|---|
| 2 | 10 | 3 | 4 | **1.8898** | 99 bits | `tuple-pruning(Y)` + `smooth-cutoffs` |
| 2 | 10 | 4 | 4 | **2.0412** | 120 bits | `fewer-levels` + `smooth-cutoffs` |
| 2 | 10 | 5 | 4 | **2.2361** | 149 bits | `linear-degree-weight` + `smooth-cutoffs` |
| 3 | 6 | 3 | 4 | **1.7321** | 81 bits | `fast-series(Y^4)` + `tuple-pruning(Y)` + `smooth-cutoffs` |
| 3 | 10 | 2 | 4 | **1.7678** | 85 bits | `linear-degree-weight` + `tuple-pruning(Y)` + `smooth-cutoffs` |
| 3 | 8 | 3 | 4 | **1.7889** | 87 bits | `fast-series(Y^6)` + `tuple-pruning(Y)` + `smooth-cutoffs` |
| 3 | 10 | 3 | 4 | **1.8898** | 99 bits | `linear-degree-weight` + `fewer-levels` + `smooth-cutoffs` |
| 3 | 8 | 4 | 4 | **2.0000** | 114 bits | `fast-series(Y^6)` + `fewer-levels` + `smooth-cutoffs` |
| 3 | 6 | 2 | 2 | **2.1213** | 131 bits | `fast-series(Y^4)` + `linear-degree-weight` + `tuple-pruning(Y)` |
| 3 | 8 | 5 | 4 | **2.2361** | 149 bits | `fast-series(Y^6)` + `linear-degree-weight` + `smooth-cutoffs` |
| 3 | 8 | 2 | 2 | **2.3094** | 161 bits | `fast-series(Y^6)` + `linear-degree-weight` + `tuple-pruning(Y)` |

Every two-axis set is listed; of the three-axis sets only the cheapest
representative of each distinct `c`. 35 of the 72 cells are strictly below
`sqrt6`; all of them are in [`TABLES.md`](TABLES.md).

* **No single axis reaches strictly below `sqrt6`.** The best single change is
  `smooth-cutoffs`, and it lands exactly *on* the target:
  `2 sqrt(6/4) = sqrt6`. (`no_single_axis_change_reaches_strictly_below_sqrt6`.)
* **Every two-axis route below `sqrt6` contains `smooth-cutoffs`**, paired
  with one of the three node-term options:
  `+ linear-degree-weight -> 2.236`, `+ fewer-levels -> 2.041`,
  `+ tuple-pruning(Y) -> 1.890`.
  (`every_two_axis_route_below_sqrt6_uses_smooth_cutoffs`.)
* **Without `smooth-cutoffs`, at least three axes must move**, and the only
  such routes are `fast-series(Y^4) + linear-degree-weight + tuple-pruning(Y)`
  at `c = 2.121` and the same with `fast-series(Y^6)` or `ram-or-multitape` at
  `c = 2.309`. Each needs the *optimistic* end of `tuple-pruning` (`Y^4 -> Y`,
  not `Y^2`), the option in tension with (5.2), and a bookkeeping lever — three
  results where the `smooth-cutoffs` routes need two.
  (`without_smooth_cutoffs_three_axes_are_needed`.)
* **The owner's stretch target `c <= 2`** is two axes away:
  `smooth-cutoffs + tuple-pruning(Y)` gives 1.890 (asymptotic crossover 99
  bits), and three different three-axis sets give exactly 2.000 (crossover 114
  bits), each being `smooth-cutoffs + fewer-levels` plus one bookkeeping
  lever. (`the_owner_stretch_target_of_two_is_reachable_in_two_axes`.)

So `smooth-cutoffs` — the dyadic scale ladder of Section 9.2/(9.3), where the
`d` interval restrictions each cost `O(X_n)` scales and the counts **multiply**
— is the axis the goal turns on. It is the only one that reaches the target
alone, it is in every cheap route, and the alternatives need either a second
structural result or the optimistic end of an open option.

One ceiling on it, to state plainly: the `(1 + X_n)^d` factor is load-bearing,
not removable. Driving it to 1 would leave `log2 T ~ (e_out + e_node) log2 Y`
with `log2 Y` free to fall to `log2 5 = 2.32` at `B = 5`, i.e. a polynomial
bound — absurd, and the sign that this factor is the only thing stopping the
optimiser from taking a tiny radix with many digits. `smooth-cutoffs` is
therefore a claim about the *rate* at which the `d` scale decompositions
compose — product versus pairwise — not about deleting them. **Derived.**

![**Figure 2.** (a) The paper's bound at the integer rule (4.1), at searched
integer parameters and in its asymptotic form, against matched Pollard rho and
against the asymptotic form of each reachable constant, with the first
crossover size marked on each; the goal `c = sqrt6` is the heavy green line.
(b) The constant over the two exponents that move it, with the goal and the
sizes at which each constant would beat rho as contours, and each lever marked.
`D* = 1` throughout, so every curve is a lower bound on what the preprint's own
analysis allows. Derived from the preprint's cost model, nothing measured:
`[pcc:unverified]`. Source `figures/make_figures.py`, data
`tables.tsv`.](figures/constant-vs-size.svg)

### Levers against the paper's own statements

Per-lever detail, with `xover` the first field size at which the bound falls
below matched rho at `D* = 1`, in the asymptotic form, at the paper's integer
rule (4.1), and at searched integer parameters (section 6):

| lever | `e_out` | `e_loc` | `nu` | `kappa` | `c` | xover asym. | xover (4.1) | xover tuned | standing |
|---|---|---|---|---|---|---|---|---|---|
| `paper` | 10 | 6 | 2 | 1 | **3.4641** | 423 | 488 | 427 | open |
| `ram-or-multitape` | 8 | 6 | 2 | 1 | **3.4641** | 423 | 488 | 427 | no effect |
| `fast-series` | 4 | 6 | 2 | 1 | **3.4641** | 423 | 488 | 427 | no effect |
| `linear-degree-weight` | 9 | 5 | 2 | 1 | **3.1623** | 341 | 372 | 347 | in tension |
| `fewer-levels` | 10 | 4 | 2 | 1 | **2.8868** | 275 | 401 | 284 | open |
| `fewer-levels+ram` | 8 | 4 | 2 | 1 | **2.8284** | 262 | 1025 | 266 | open |
| `smooth-cutoffs` | 10 | 6 | 4 | 1 | **2.4495** | 185 | 401 | 188 | open |
| `denser-packing` | 10 | 6 | 2 | 2 | **2.4495** | 185 | 1601 | 427 | **ruled out** |
| `fewer-levels+smooth-cutoffs` | 10 | 4 | 4 | 1 | **2.0412** | 120 | 401 | 127 | open |
| `fast+fewer-levels+smooth-cutoffs` | 4 | 4 | 4 | 1 | **2.0000** | 114 | 185 | 115 | open |

* `linear-degree-weight` (node count `Y^2 -> Y`) is **in tension** with the
  paper: (5.2) *chooses* `K >= 4Y^2` and Section 5.8 records geometric indices
  "of order `Y^2 D*`", and `N` in (7.4) is `1 + E* + 3 K r_0 J_0`, so the node
  count is bounded below by the truncation degree the degeneration needs. It
  requires redesigning Section 5, not tightening Section 7.
* `fewer-levels` (`(B^2)^{2g} -> (B^2)^g`) is the surviving route to the tuple
  exponent after ZS-1a: the per-level period cannot shrink, so only the level
  count can. Proposition 8.1's `2g` levels come from the two digit systems
  (`v` and `w = A_rad`) per group; whether they can be merged is a question
  about Lemma 6.1's quadratic module, answerable on paper.
* `denser-packing` is **ruled out** by the covering identity (section 3).

For orientation, the constant needed to beat matched rho at a given size
(**derived**, `required_constant_brackets_the_known_targets`;
`[pcc:unverified]`):

| field bits | `X_n` | `c` needed | `e_node/rho` needed |
|---:|---:|---:|---:|
| 64 | 20.16 | 1.579 | 0.623 |
| 79 | 22.83 | 1.722 | 0.742 |
| 112 | 28.06 | 1.990 | 0.990 |
| 128 | 30.35 | 2.103 | 1.105 |
| 131 (ECC2K-130, Certicom) | 30.77 | 2.123 | 1.127 |
| 160 | 34.61 | 2.306 | 1.330 |
| 256 (P-256) | 45.57 | 2.805 | 1.967 |
| 384 | 57.68 | 3.326 | 2.765 |
| 512 | 68.11 | 3.756 | 3.527 |

The paper sits at `e_node/rho = 3.0`; `sqrt6` is 1.5; P-256 needs 1.97 and the
131-bit Certicom challenges need 1.13. **Reaching the goal `c < sqrt6` would
put the asymptotic crossover at 185 bits or below, inside the band between the
lab's 131-bit challenges and P-256 — but only asymptotically, and only with
`D* = 1`.**

## 6. At the sizes the lab measures, the parameter rule decides, not the constant

The constant is a `limsup`. At finite `n` the integer rule (4.1) pays a
quantization penalty larger than the gap between adjacent levers:

| bits | `n` | rule (4.1) `log2 T` | searched `log2 T` | searched `(a, d, g, log2 B)` | asymptotic `sqrt12 X_n` | matched rho |
|---|---|---|---|---|---|---|
| 32 | 35 | 60.3 | **47.6** | (9, 9, 1, 4.09) | 46.4 | 15.8 |
| 64 | 67 | 80.4 | **72.4** | (29, 10, 3, 2.32) | 69.8 | 31.8 |
| 96 | 99 | 103.3 | **91.1** | (13, 13, 1, 8.01) | 88.7 | 47.8 |
| 128 | 131 | 121.7 | **107.8** | (17, 17, 1, 8.01) | 105.2 | 63.8 |
| 160 | 163 | 140.6 | **121.9** | (71, 18, 4, 2.32) | 119.9 | 79.8 |
| 192 | 195 | 148.7 | **134.3** | (84, 17, 5, 2.32) | 133.4 | 95.8 |
| 256 | 259 | 168.2 | **159.7** | (112, 19, 6, 2.32) | 157.8 | 127.8 |
| 384 | 387 | 214.6 | **200.7** | (167, 24, 7, 2.32) | 199.8 | 191.8 |
| 512 | 515 | 252.1 | **237.1** | (26, 26, 1, 20.00) | 235.9 | 255.8 |
| 1024 | 1027 | 357.1 | **351.7** | (252, 36, 7, 4.09) | 351.1 | 511.8 |

The cause is `g = ceil(a/d)` with `a = ceil(sqrt n)`. At 256 bits `d = 18 > a =
17`, so `g = 1` and `log2 Y` stops at `log2 B = n/a = 16` instead of falling to
`n/d`, while the local term still pays `(d/2) log2 n` for a `d` that buys
nothing. Searching `(A_rad = 2^e, g)` directly under the *same* schedule,
taking the least `a` with `B^a > 2^n` and the least `d` with `g d >= a` — the
paper's own covering conditions, no new mathematics — removes it (unit tests
`tuning_the_integer_parameters_never_loses_to_rule_4_1` over 11 sizes and 5
schedules, `tuning_respects_the_covering_conditions`,
`tuning_recovers_most_of_the_asymptotic_promise_at_256_bits`).

1. **The paper's own bound is loose by 8.5 bits at 256 bits** (168.2 -> 159.7,
   `D* = 1`) and its integer-rule crossover moves from 488 bits to 427, within
   4 bits of the asymptotic 423. The search prefers a small radix with many
   digits and `g > 1`: at 256 bits `B = 5`, `a = 112`, `g = 6`, `d = 19`,
   `log2 Y = 13.93`, against the rule's `B = 65537`, `a = 17`, `g = 1`,
   `d = 18`, `log2 Y = 16`. A correction to the preprint's parameter rule, not
   to its algorithm; it brings no size the lab measures into range.
   **Derived.**
2. **A lever that lowers `c` can raise the finite-size bound under (4.1).**
   `fewer-levels + ram-or-multitape` lowers `c` from 3.464 to 2.828 and the
   asymptotic crossover from 423 to 262 bits, yet its rule-(4.1) crossover is
   1025 bits, worse than the paper's 488, because the smaller `alpha` it
   prescribes pushes `g` from 1 to 2 and doubles `log2 Y`. At searched
   parameters it behaves as the asymptotics promise (266 bits). Any future
   claim about a reduced constant must be scored at searched integer
   parameters. **Derived.** `[pcc:unverified]`

## 7. What this does not say

* **`D*` is still unbounded.** `D* = 2^{O(sqrt n)}` multiplies every row;
  `c` is the coefficient of `X_n` and `log2 D* = o(X_n)`, so `D*` is invisible
  to `c` by construction and decisive in practice. At 256 bits `sqrt n = 16`,
  so a combined constant of 5 in that exponent is already `2^80`. Every
  crossover here assumes `D* = 1` and is a lower bound on what the paper's own
  analysis allows. The trunk model's goal (2) — measuring `D*` as `2^{O(d)}`
  rather than `(d+1)^{d+1}` — is untouched by this study and is the other half
  of the owner's goal.
* **No option is an algorithm.** Each axis says what exponent would have to
  change; none says how. One is killed (`short-weight-tables`, ZS-1a), one is
  ruled out (`denser-packing`, here), one is in tension with the paper
  (`linear-degree-weight`), and the rest are open.
* **The counted unit is not the lab's.** ecbench charges group additions and
  this algorithm performs almost none after preprocessing; a measured
  comparison needs `bitop/v1` or a per-stage pricing agreed in advance, with
  the 0, 0.1 and 1 GAE band of AGENTS.md §5a.
* **Nothing was measured and nothing was run.** There is no implementation of
  Sections 5-10 in any lab repository (PR #2962 §5.2: six missing subsystems);
  Stage A (PR #2964) covers Sections 3-4 by brute force only.

## 8. Next step

**`smooth-cutoffs` is the one to attack, and it is a paper question, not an
implementation.** (10.2) states the product over the `d` intervals
explicitly and Section 9.2/(9.3) builds it from `N_G = prod(1 + 2 J_i)` with
`J_i = O(X_n)`; the claim to attack is whether a Gaussian-damped cutoff with
exponential error decay lets the `d` scale ladders share, reducing
`(X_n)^d` to `(X_n)^{d/2}`. If it does, `c` falls to exactly `sqrt6` and one
further axis — `fewer-levels` or `tuple-pruning` — takes it strictly below,
to 2.041 or 1.890.

Second: `fewer-levels`, the only surviving route to the tuple exponent after
ZS-1a — whether Proposition 8.1's `2g` levels can be merged to `g`.

Both are open questions to settle on paper: no run, no checkpoint, no
benchmark record. The scoring layer of section 6 is the gate they should be
measured through when they land. A third, cheaper piece of work: fold this
study's `Options` lattice and the searched-parameter scoring into the trunk
model (`tools/decompose.py`), so the frontier reports crossover bit sizes
rather than constants alone.

## 9. Sources checked

* The preprint (fetched and text-extracted this session).
* `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/ASSESSMENT.md` and
  `cost_table.py` (PR #2962) — reproduced independently, section 3.
* `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs1a-weight-tables/RESULT.md`
  (PR #2969) — the killed `short-weight-tables` option, section 5.
* `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-a/` (PR #2964) — the
  search-layer falsification test; disjoint subject matter.
* `workspace:docs/decompositions/zhang-sphere-sum/{FRONTIER.md,model.json}` on
  branch `feat/upbeat-dirac-429syq` (not yet in the trunk's `main`) — the
  pinned goal, the option axes and the closed form this study reproduces.
* `crypto/docs/zhang-proof-replay.md` — the Lean replay of Theorem 1.1, a
  different algorithm with an unspecified constant.

**Blockers (recorded, not worked around).** The shared `research-kb` MCP
server and CLI are unavailable in this session (`scripts/research-kb`: "no
executable found; set RESEARCH_KB_BIN"; no `research-kb` MCP tool is exposed),
as they were for PR #2962, #2964 and #2969 on 2026-12-16, so prior art was
checked against the three checkouts and the preprint only, and no novelty
claim is made. The crypto-autoresearcher lead atlas is not in this session's
checkouts.

## 10. Evidence in this directory

| file | what |
|---|---|
| `REPORT.md` | this report |
| `TABLES.md` | verbatim output of `cargo run --release --example zhang_constant_table` |
| `tables.raw` | the same output as a plain file |
| `tables.tsv` | the same run's machine-readable rows, the only input to the figures. Over the artifact-store size policy (`docs/artifacts.md`), so it is **not committed**: regenerate it with `cargo run --release --example zhang_constant_table -- --tsv > tables.tsv` |
| `figures/make_figures.py` | layout only; computes nothing |
| `figures/constant-vs-size.svg` | cost against field size by constant, and `c` over the two exponents that move it |
| `figures/schedule-structure.svg` | which stage sets which exponent, and which branch is slack |
| `REPORT.pdf` | the report with both figures, built by `build_pdf.sh`. Over the store policy too, but the research-visuals rule wants it in the PR, so it is committed under the `large-file-ok` label |
| `build.log` | the commands above and a SHA-256 of every artifact, committed and not |

Instrument: `suite/src/cryptanalysis/zhang_constant.rs`,
`suite/examples/zhang_constant_table.rs`.

Claim labels: **derived** (follows from the paper's stated bounds by the
arithmetic in the tool), **independently verified** (reproduces a number
published elsewhere, by a separate implementation), **proposed** (a hypothesis
about what could change). Nothing here is **measured**. `[pcc:unverified]`
