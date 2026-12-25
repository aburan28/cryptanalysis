# Protocol: Adaptive Joint Equidistribution for B4 Low-Degree-Query Remainder (`B4-GAP-20261220`)

- **Study ID:** `B4-GAP-20261220`
- **Branch:** `research/prime-b4-joint-equidistribution-20261220`
- **Origin:** `B4-GAP` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/B4-GAP.md`; `crypto research/b4_low_degree_query_bound_20261213`).
- **Standing:** Public synthetic ordinary prime-order toy curves only (`p in {1009, 4099, 16411}`). Every empirical number and fitted slope carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is constructed).

## 1. Research question

In the B4 low-degree-query lower bound, extending Kohel–Shparlinski equidistribution from `t = 1` to `t >= 2` adaptively chosen linear-combination tuples `T_j(k) = (a_j + b_j k) G` (`j = 1..t`) is the remaining gap. Across ordinary prime-order curves `E: y^2 = x^3 + 3x + b` over `F_p` at `p in {1009, 4099, 16411}` (`r = #E(F_p)` prime, `r != p`, `j != 0, 1728`), do joint `t = 2` and `t = 3` additive character sums

$$S(h_1, \dots, h_t) = \frac{1}{N_{\mathrm{valid}}} \sum_{\substack{1 \le k \le r - 1 \\ \forall j,\, T_j(k) \neq \mathcal{O}}} \exp\!\left(\frac{2\pi i}{p} \sum_{j=1}^t h_j \, x(T_j(k))\right)$$

and `t = 2` two-dimensional box-discrepancy counts obey square-root cancellation `|S| <= C / sqrt(r)` (Kohel–Shparlinski regime) for both independent random tuples and adaptively structured doubling/shifted tuples, or does a non-degenerate tuple family exhibit a counterexample with `|S| >> 1 / sqrt(r)`?

## 2. Curve and generator selection (frozen before measurement)

For each prime `p in {1009, 4099, 16411}`:
- Scan `b = 1, 2, 3, ...` over `F_p` and select the first two curves `E_0, E_1: y^2 = x^3 + 3x + b` (`curve_idx = 0` primary, `curve_idx = 1` A/A replicate) satisfying:
  1. Nonsingular: `4 * 3^3 + 27 * b^2 != 0 (mod p)`.
  2. Non-special: `j != 0, 1728 (mod p)` (automatically satisfied since `a = 3 != 0` and `b != 0` over `p > 3`).
  3. Ordinary prime order: `r = #E(F_p)` is prime and `r != p`.
- Generator `G`: lexicographically smallest affine point `(x, y) in E(F_p)` with `0 <= x < p` and `0 <= y <= (p - 1) / 2`. Since `r` is prime, every affine point has exact order `r`.

## 3. Tuple families (Arms)

Each arm evaluates `16` deterministic seeded tuples per `(p, curve_idx)` cell (`3 primes x 2 curves x 16 tuples = 96` tuples per arm) over `64` deterministic non-zero joint frequencies `H_t` (`h_j in {1, ..., p - 1}` for all `j = 1..t`):

1. **Arm A (`random_t2`, `t = 2`):** Independent seeded `(a_1, b_1), (a_2, b_2) in Z_r x Z_r^*` with non-degenerate distinct affine maps `(a_2, b_2) != +-(a_1, b_1) (mod r)` and distinct projective ratios `a_1 b_1^-1 != a_2 b_2^-1 (mod r)`.
2. **Arm B1 (`adaptive_doubling_t2`, `t = 2`):** Adaptive doubling-and-shift schedule `b_2 = 2 b_1 (mod r)`, `a_2 = a_1 + c (mod r)`, covering both pure doubling (`c = 0` for the first 4 seeds) and shifted doubling (`c != 0` seeded in `Z_r^*` for the remaining 12 seeds).
3. **Arm B2 (`adaptive_shifted_t2`, `t = 2`):** Adaptive constant-shift schedule `b_2 = b_1 (mod r)`, `a_2 = a_1 + c (mod r)` with `c != 0 (mod r)` (so `T_2(k) = T_1(k) + C` for a nonzero constant point `C = c G`).
4. **Arm C (`degenerate_t2`, `t = 2` positive control):** `(a_2, b_2) = (-a_1 mod r, -b_1 mod r)`, so `T_2(k) = -T_1(k)` and `x(T_2(k)) = x(T_1(k))` identically for all `k`.
5. **Arm D (`random_t3`, `t = 3`):** Independent seeded `(a_j, b_j) in Z_r x Z_r^*` (`j = 1, 2, 3`) pairwise non-degenerate (`(a_i, b_i) != +-(a_j, b_j)` and distinct projective ratios).
6. **Arm E (`adaptive_t3`, `t = 3`):** Adaptive multi-step schedules combining doubling/tripling and shifts: 8 tuples with `(b_1, 2 b_1, 3 b_1)` and `(a_1, a_1 + c_1, a_1 + c_2)`, plus 8 tuples with `(b_1, b_1, 2 b_1)` and `(a_1, a_1 + c_1, a_1 + c_2)` (`c_1 != 0`).
7. **Arm F (`degenerate_t3`, `t = 3` positive control):** `(a_2, b_2) = (-a_1 mod r, -b_1 mod r)` and `(a_3, b_3) = (a_1, b_1)`, so `x(T_1) = x(T_2) = x(T_3)` identically.

## 4. Frequency sets and metrics

- **Joint frequency set `H_2` (`64` pairs, all `h_1, h_2 != 0`):** Includes the structured set `{(1, 1), (1, p-1), (1, 2), (2, 1), (1, p-2), (2, p-1), (3, p-3), (1, 3)}` plus `56` seeded pseudo-random pairs in `{1, ..., p - 1}^2`. Note `(1, p-1) in H_2` gives `h_1 + h_2 = 0 (mod p)`, guaranteeing power on Arm C.
- **Joint frequency set `H_3` (`64` triples, all `h_1, h_2, h_3 != 0`):** Includes `{(1, 1, 1), (1, 1, p-2), (1, p-1, 1), (1, 2, p-3), (2, 1, p-3), (1, 2, 3), (1, p-2, 1), (2, 2, p-4)}` plus `56` seeded pseudo-random triples in `{1, ..., p - 1}^3`. Note `(1, 1, p-2) in H_3` gives `h_1 + h_2 + h_3 = 0 (mod p)`, guaranteeing power on Arm F.
- **Primary character-sum metrics per arm and prime `p`:**
  - `max_abs_s`: maximum `|S(h_1, ..., h_t)|` across all `16` tuples and all `64` frequencies in `H_t`.
  - `mean_tuple_max_s`: mean over the `16` tuples of `max_{h in H_t} |S(h)|`.
  - `norm_max_s = sqrt(r) * max_abs_s` and `norm_mean_max_s = sqrt(r) * mean_tuple_max_s`.
  - Log-log decay slope `beta` of `mean_tuple_max_s` (and `max_abs_s`) versus `r` via ordinary least squares of `-log(metric)` on `log(r)` over `p in {1009, 4099, 16411}` (square-root cancellation predicts `beta = 0.50`).
- **`t = 2` box-discrepancy metrics (Arms A, B1, B2, C):**
  - Partition `[0, p)^2` into an `8 x 8` grid (`M_box = 8`) with uniform box widths `floor(u p / 8)..floor((u+1) p / 8)`.
  - Compute `D_box = max_{0 <= u,v < 8} |N_{u,v} / N_valid - |B_{u,v}| / p^2|`, `sqrt(r) * D_box`, and the diagonal mass fraction `diag_frac = sum_u N_{u,u} / N_valid` (expected `~ 1/8 = 0.125` under joint equidistribution vs `1.000` for Arm C).

## 5. Controls and verification

- **Positive control (Arms C & F):** Must fail cancellation with `max_abs_s = 1.000000` (`norm_max_s = sqrt(r)`) and `diag_frac = 1.000000` (`D_box ~ 0.109`), confirming detector power `[pcc:unverified]`.
- **A/A curve replicate (`curve_idx = 0` vs `curve_idx = 1`):** Two independent ordinary prime-order curves at every prime verify that findings are not curve-specific.
- **Group-law & reference cross-check (`cargo test --release`):** Verify exact curve order `r`, `r * G = O`, `x(-P) = x(P)`, exact `|S| = 1.0` on degenerate tuples, and direct naive-trig cross-check against the lookup-table evaluator (`< 1e-12` max error).
- **Otto harness (`otto_lab/`):** Record question, preregistered hypothesis, runs, judge decision, and verify `otto audit` passes.

## 6. Decision rule

- **Square-root cancellation holds (null / no counterexample):** P1 and P2 hold across all non-degenerate `t = 2` and `t = 3` families (`norm_max_s <= 6.0`, decay slope in `[0.42, 0.58]`, degenerate control `|S| = 1.0`, `t = 2` box discrepancy decaying as `O(1/sqrt(r))` with `diag_frac ~ 0.125`). Report exact bounds and note that numerical evidence supports extending Kohel–Shparlinski to `t = 2, 3` adaptive tuples while leaving a general proof open.
- **Open breakthrough lead (falsifier fired):** Any non-degenerate tuple family exhibits `max_abs_s >= 0.10` or decay slope `< 0.30` across all 3 primes; immediately flag as an open breakthrough lead with the exact counterexample tuple family.
