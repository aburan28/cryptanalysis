# ZS-2 protocol: does the (9.3) scale-group product concentrate?

Preregistered 2026-12-16, before any number was computed. Frozen at the commit
that adds this file; a change after the first result is a dated amendment below
and says what it changes and why.

Study `zhang-l-half-sphere-sums-20261216/zs2-scale-groups`, PR #2973, branch
`aburan28/admiring-edison-9k3xhl`. Follow-up to the constant map of PR #2970.

## 1. The question

Zhang's sphere-sum schedule pays `n^{d/2}` per frequency tuple, (10.2):

```
2^{O(sqrt n + d log log(n+4))} (1 + X_n)^d n^{O(1)}  <=  D* n^{d/2}
```

and `(1 + X_n)^d = n^{(d/2)(1+o(1))}` only because `X_n = sqrt(n log2 n)`. The
factor is the scale-group count of (9.3),

```
N_G = prod_i (1 + 2 J_i),    J_i = ceil(log2(2 A_0 L_i)) = O(X_n),
```

from Section 9.2: each of the `d` interval restrictions is smoothed by

```
Phi(x) = int_{-inf}^{x} e^{-pi v^2} dv,          F = Phi - 1/2,
E_sigma(u) = Phi((u - beta)/sigma) - Phi((u - beta - L)/sigma),   beta = a - 1/2,
E_{sigma_0} + sum_{j=1..J} (E_{sigma_j} - E_{2 sigma_j}),         sigma_j = L / 2^j,
```

and the `d` telescopes are **multiplied out**, each scale term split at its two
endpoints, giving `1 + 2J_i` terms per coordinate and `N_G` groups in all.

PR #2970 showed this is the only exponent that matters: `e_outer = 10` is slack,
no single lever reaches strictly below `sqrt6`, and this one (`smooth-cutoffs`,
the `nu` axis) lands exactly on it and appears in every two-axis route below it.

**Question.** Of the `N_G` groups, how many does the error budget actually need?

## 2. Hypotheses

* **H0 (the paper's bound is tight).** The needed count grows like the full
  product: `k(J) ~ J^d`, i.e. fitted `gamma = d`. Then `nu = 2` is real, the
  `smooth-cutoffs` axis is dead as stated, every two-axis route below `sqrt6`
  dies with it, and only the three-axis routes of PR #2970 survive.
* **H1 (scales share).** `gamma <= d/2`, which is the `nu = 4` the constant map
  needs for `c = sqrt6`.
* **H2 (simplex concentration).** `|C_g|` decays geometrically in the *sum* of
  the group's scale indices, `|C_g| <~ 2^{-kappa sum_i j_i}` with `kappa > 0`,
  so the needed groups are the simplex `{sum_i j_i <= A}` with `A` set by the
  precision, not by `J`. Then the needed count is `C(A+d, d)`, the `J`-dependence
  disappears (`gamma = 0`) and the whole factor becomes `2^{O(d log log n)}` —
  already absorbed in `D*`.

H2 implies H1. The mechanism H2 predicts: `E_{sigma_j} - E_{2 sigma_j}` is
supported within `O(sigma_j)` of an endpoint, so a group with scale indices
`(j_1..j_d)` draws on a corner of relative volume `prod_i 2^{-j_i}`.

## 3. Instance family

Lattice `z in Z^d` in a box `|z_i| <= N`, Gaussian weight and quadratic phase as
in Section 9, intervals as the `d` restrictions:

```
W(z) = exp(-pi |z|^2 / R^2) * e(Q(z)),   Q(z) = sum_{i<=k} q_{ik} z_i z_k + sum_i c_i z_i,
restriction i:  z_i in [a_i, a_i + L),    beta_i = a_i - 1/2,
S_sharp  = sum_z W(z) prod_i 1[z_i in [a_i, a_i + L)],
S_smooth = sum_z W(z) prod_i E_{sigma_J}(z_i),
C_g      = sum_z W(z) prod_i T_{t_i}(z_i)   for a group g = (t_1..t_d),
```

with `T_0 = E_{sigma_0}`, `T_{2j-1}` and `T_{2j}` the left and right endpoint
pieces of `E_{sigma_j} - E_{sigma_{j-1}}`, so `sum_t T_t = E_{sigma_J}` exactly
and there are `1 + 2J` terms per coordinate, as in (9.3).

Grid: `d in {1, 2, 3}` (and `d = 4` at a reduced box if it fits in memory),
`L in {1, 2, 4, 8, 16}` so `J = ceil(log2(2 A_0 L))` with `A_0 = 4` sweeps
`J = 3..7`, `R = 24`, `N = 4R = 96`, three instances per cell from the seed
manifest. `q_{ik}, c_i, a_i` drawn uniformly from a seeded splitmix64 stream;
seeds and streams recorded in `seeds.json` before the run (policy
`isogeny-labs/experiment-seeds/v1`).

## 4. Predictions, observables, criteria

| id | observable | prediction | falsified if |
|---|---|---|---|
| P1 | `|S_smooth - S_sharp|` | at most `d * 2 * e^{-pi A_0^2} * sum_z |W(z)|`, the paper's own smoothing bound at half-integer endpoints | any cell exceeds it |
| P2 | `k(J, eps)`, the least `k` with `|sum of the k largest-magnitude C_g - S_smooth| <= eps |S_smooth|`, `eps in {2^-10, 2^-20}` | H2: `gamma ~ 0`; H1: `gamma <= d/2`; H0: `gamma ~ d` | the fitted `gamma` and its spread over instances decide between them |
| P3 | `log2 max{|C_g| : sum_i j_i = m}` against `m` | slope `-kappa` with `kappa >= 1` | slope `> -0.25` (no geometric decay) |
| P4 | simplex rule: least `A` with `{sum_i j_i <= A}` meeting `eps`, and its count `C(A+d, d)` | `A` set by `eps`, not by `J` | `A` grows with `J` at fixed `eps` |

**Positive control (the measurement can see a product).** Replace the telescope
by an equal-mass partition of each interval into `1 + 2J` equal pieces. Every
group then carries comparable mass, so the same pipeline must report
`gamma ~ d`, `kappa ~ 0` and `k ~ N_G`. If it does not, the pipeline cannot
certify concentration anywhere and the run is void.

**Precision floor.** Everything is double precision; a cell whose
`|S_smooth|` is below `2^-30` times the absolute mass is reported and excluded
from the `eps = 2^-20` fits.

## 5. What a result here would and would not mean

Numerics on toy instances cannot establish a worst-case bound. A confirmed H2
is evidence that the `n^{d/2}` factor of (10.2) is an artifact of multiplying
per-coordinate scale counts, and a conjecture — with a stated mechanism — for
the author to prove or refute; it is **not** a proof, not an implementation of
Sections 5-10, and not a measurement of any curve. A confirmed H0 is a negative
result that closes the `smooth-cutoffs` axis and, with it, every two-axis route
below `sqrt6` found in PR #2970. `[pcc:unverified]` either way.

## 6. Artifacts

`PROTOCOL.md` (this file), `seeds.json`, `results.jsonl`, `REPORT.md`,
`TABLES.md`, `REPORT.pdf`, `figures/`. Instrument:
`suite/src/cryptanalysis/zhang_scale_groups.rs` with
`suite/examples/zhang_scale_groups_run.rs`; unit tests cover `Phi`, the exact
telescope identity, the term count `1 + 2J`, P1 on a tiny cell and the control.

## 7. Amendments

### A1, 2026-12-16, before any result: how the positive control is built

§4 asked for "an equal-mass partition of each interval into `1 + 2J` equal
pieces". On this lattice that is not defined for the small cells: at `L = 1` the
interval holds one lattice point and `1 + 2J = 7` pieces, so most pieces would be
empty and the control would read as *concentration* where there is none - the
opposite of what a positive control is for.

The control is therefore built as **equal-mass renormalisation**: the same
`1 + 2J` terms, each rescaled so that every term carries the same absolute mass
over the lattice. The supports are unchanged and no term is small by
construction, which is exactly the property the control must have: a
decomposition whose pieces carry equal mass cannot concentrate, so the pipeline
must report `gamma ~ d`, `kappa ~ 0` and `needed ~ N_G` on it. The control no
longer sums to `E_{sigma_J}`; it is a test of the measurement, not of the
preprint, and its `needed k` is measured against its own total.

Written before the first run. Nothing else in the protocol changes.

### A2, 2026-12-16, after the instrument's first self-test, before any result: `A_0` and the P1 tolerance

The first test run of the instrument failed P1, and the cause is arithmetic,
not the hypothesis: with `A_0 = 4` the preprint's own smoothing bound is
`2 d e^{-pi A_0^2} sum_z |W|` = about `1e-22` times the mass, which is below
what double precision can represent in a sum of thousands of terms. The
observed `|S_smooth - S_sharp| = 2.2e-16` was the f64 round-off floor, and P1 as
written could never pass, whatever the smoothing did.

Changes, both to the instrument:

1. **`A_0 = 3`.** The preprint's bound is then `2 d e^{-9 pi} sum_z |W|`, about
   `1e-12` times the mass, comfortably above the floor. On this study's grid
   `J = ceil(log2(2 A_0 L))` is **unchanged** for every `L in {1,2,4,8,16}`
   (`J = 3,4,5,6,7` either way), so no cell, no group count and no prediction
   moves; a unit test asserts that equality.
2. **The P1 tolerance is `max(the preprint's bound, 8 x the measured
   round-off)`,** where the round-off is measured, not assumed: the same sharp
   sum accumulated forwards and backwards over the box, and the difference
   taken. The run reports all four numbers per cell.

P2, P3, P4, the control and the instance family are untouched, and no result
had been produced when this was written. The failed first P1 and its cause are
reported in `REPORT.md`.

### A3, 2026-12-16, after the `s = d` grid, before the correlated grid: ZS-2b

The grid of §3 gives each interval its own variable (`p_i(z) = z_i`, so the
ambient rank `s` equals the number of intervals `d`). That is the case where the
`d` restrictions are independent, and it is the one most favourable to the
paper's bound: a product of independent conditions really is a product.

The preprint's own setting is not that one. Theorem 9.1 restricts `d` intervals
on linear forms over `s + m + 2 m l` variables, and in the schedule both `d` and
`s` are of order `sqrt n`, so `d > s` is the interesting regime: the `d`
conditions are then correlated, many fine-scale groups pin `z` into an empty or
nearly empty corner, and sharing - if it happens anywhere - happens there.

**ZS-2b.** The same measurement with `p_i(z) = sum_k a_{ik} z_k`, integer
coefficients `a_{ik}` drawn uniformly from `{-2,-1,0,1,2}` (a row of zeros is
redrawn) on a new seeded stream `form_coefficients`, ambient rank `s = 2`, and
`d in {3,4}` over the full `L` sweep plus `d = 5` at `L in {1,2}`. The
contraction is a direct `k^d` accumulation per lattice point, since the term
tables are no longer separable in the summation variables.

P1-P4, the control, the instance count and the error budgets are unchanged, and
`gamma` is still read against `d`. Written before the ZS-2b run; the `s = d`
results already obtained are reported either way.

### A4, 2026-12-17, after ZS-2b's first run, before its re-run: a planted witness, and the floor applied to the fits

ZS-2b's first run is void by §4's own precision floor, and the cause is the
instance family, not the hypothesis: with `d > s` and interval offsets drawn
independently, the `d` conditions on `s = 2` variables are usually **jointly
unsatisfiable**. 23 of 36 telescope cells had `|S_smooth|` below `2^-30` times
the absolute mass - most of them exactly zero - and a "needed group count"
measured against an empty sum is meaningless. It is what produced the absurd
`gamma = 10.8` and `25.5` of that run, well above the `0.9 d` that selecting
*every* group would give.

Two changes, neither touching P1-P4, the hypotheses or the error budgets:

1. **A planted witness.** Each ZS-2b instance draws a lattice point `z*`
   uniformly from the Gaussian core (`|z*_k| <= R/2`) on the existing
   `interval_offsets` stream and sets `a_i = p_i(z*) - (u_i mod L)`, so every
   restriction holds at `z*` and the restricted set is non-empty by
   construction. The real algorithm's intervals come from a sphere condition
   that a solution satisfies, so a non-empty restricted set is the case of
   interest; an empty one measures nothing.
2. **The floor is applied, as §4 already required.** Any cell with
   `|S_smooth| < 2^-30 sum_z |W(z)|` is reported and excluded from the fits.
   The first run did not apply it; that was an omission in the runner, now
   fixed. On the `s = d` grid no cell is below the floor, so no `s = d` number
   moves.

The void first run and its 23 degenerate cells are reported in `REPORT.md`.
