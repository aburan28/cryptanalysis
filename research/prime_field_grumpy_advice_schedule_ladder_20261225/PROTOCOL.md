# Protocol: GRUMPY-ADVICE-SCHEDULE-LADDER-20261225

Date: 2026-12-25
Branch: `research/prime-grumpy-advice-schedule-ladder-20261225`
Directory: `research/prime_field_grumpy_advice_schedule_ladder_20261225/`
Atlas Leads: `LEAD-RHO-grumpy-store-all-schedules` (`EXP-GRUMPY-eb8675`, `EXP-GRUMPY-cd7b82`, `H-GRUMPY-1ead49`), `LEAD-RHO-advice-table-variants` (`EV-ECDLP-f6b3f5`, `EV-ECDLP-60e266`, `H-ECDLP-37dc01`)
Complements (without duplicating): PR `#3351` (`research/prime_field_rho_advice_grumpy_20261222/`, which tested random store-all walks and static `T_sel = 1.00 T` tables at `16..20` bits without the exhaustive `2^10..2^20` covered-set Grumpy Giants ladder, negation-map arm, or `T_sel in {0.65 T, 0.75 T}` batch-reselected elliptic-curve replication).
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Questions

Two open generic ECDLP leads remain after PR `#3351`:

1. **`LEAD-RHO-grumpy-store-all-schedules` (`EXP-GRUMPY-eb8675`):** What are the exact, zero-variance average step constants `E[steps] / sqrt(l)` of deterministic multi-class store-all schedules (Baby-Step Giant-Step, 1-giant interleaved, 2-giant Bernstein–Lange / Galbraith–Ruprai Grumpy Giants, and 3-giant tiered schedules) on `Z / l Z` across `l ~ 2^10..2^20` under BOTH plain matching and the negation-map quotient `±x mod l`? Do independent covered-set counting and per-target simulation agree identically on odd primes, disagree on even composite `NULL-B`, hit the closed-form anchors (`4/3`, `0.5625`, `23/32`), certify constants strictly below `bsgs.negation`'s `1.061` / `1.10` floor in group operations while remaining strictly on the `Theta(sqrt(l))` exponent (`OLS = 0.500`) and `Theta(sqrt(l))` memory floor?
2. **`LEAD-RHO-advice-table-variants` (`EV-ECDLP-f6b3f5`):** On genuine prime-order elliptic curves `E(F_p)` (`20b, 22b, 24b`, `W = 16` Montgomery-batched walks, `100%` verified `[x]P == Q` solves), does batch-reselection at `T_sel in {0.65 T, 0.75 T}` (building a smaller initial table with `25%–35%` less static precomputation and re-selecting the heaviest distinguished-point basins from solved online walks under a strict `<= 2 T` per-admission working-pool cap) replicate `EV-ECDLP-f6b3f5`'s online constant-level efficiency against static `bl_standard_advice` (`T_sel = 1.00 T`), beat the uniform-DP negative control `bl_random_null`, and strictly obey the Corrigan-Gibbs–Kogan `S * T^2 = Omega(N)` TMD lower bound across all `T_sel` when charging offline + online work (`P + T`) and peak working storage?
3. **Formalization (`lean/GrumpyAdviceScheduleLadder.lean`):** Does zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) machine-check the exact discrete layer-cake covered-set identity, difference-set capacity and multi-class `Omega(sqrt(l))` store-all lower bounds (plain and negation), composite-modulus ambiguity (`NULL-B`), and the Corrigan-Gibbs–Kogan `S * T^2` / `T_sel` reselection overhead inequalities?

## 2. Panel 1 — `EXP-GRUMPY-eb8675` Certified Exhaustive Grumpy-Giants Store-All Constant Ladder (`2^10..2^20`)

- **Frozen odd-prime ladder (`6` rungs, preserving `EXP-GRUMPY-eb8675` fixtures `L10, L12, L14`):**
  `l in {1031, 4099, 16411, 65537, 262147, 1048583}` (smallest odd primes near `2^10, 2^12, 2^14, 2^16, 2^18, 2^20`, `gcd(6, l) = 1`).
- **Two strictly independent instruments (zero shared marking code):**
  1. **Exact Covered-Set Counter:** Tracks stored `(class c, offset u)` elements representing `c * Q + u * P = (c * x + u) P` in `Z / l Z`. At each step `t = 0, 1, ..., M - 1`, adds `l - |C_t|` to the exact integer numerator `S_num`, inserts the next schedule element `(c_t, u_t)`, and marks newly solved targets in an `l`-bit bitset via `(c - c') * x = u' - u (mod l)` (plain arm) plus `(c + c') * x = -(u + u') (mod l)` and self-negation `2c * x = -2u (mod l)` (negation-map arm `±x mod l`). Terminates once `|C_M| = l`, returning the exact rational average `E[steps] = S_num / l` (zero sampling variance), coverage at `n = round(1.5 * sqrt(l))`, worst-case horizon `M`, and peak stored entries `M`.
  2. **Per-Target Simulator (independent hash-table group-element collider):** Given an explicit target `x in {0..l-1}`, computes the actual group element `v = (c_t * x + u_t) mod l` (or canonical `min(v, (l - v) mod l)` with sign bit for the negation arm), looks up collisions in an open-addressed table, solves the resulting linear congruence `A * x = B (mod l)` only when `gcd(A, l) = 1`, verifies `x_rec == x`, and records the exact step index `t`.
     - **Exhaustive M1 integer identity check:** Runs over ALL `l` targets on `l in {1031, 4099}` across all `8` schedule-arm pairs (`16` exhaustive checks), verifying `sum_{x=0}^{l-1} steps(x) == S_num` with **exact `0` integer discrepancy**.
     - **Per-target Monte Carlo replication:** Runs `n_mc = 2,048` uniform random targets per `(l, schedule, arm)` across ALL `6` rungs (`48` cells, `98,304` simulated targets), verifying `100%` exact `x_rec == x` recovery and agreement with the exact covered-set mean within sampling standard error (`|z| = |mc_mean - exact_mean| / SE`).
- **Four matched store-all schedules, each evaluated on BOTH Plain (`Z / l Z`) and Negation (`±x mod l`) arms (`48` exhaustive cells):**
  1. `bsgs_standard`:
     - Plain: `m = round(sqrt(l))`; steps `0..m-1` baby `(0, t)`, steps `t >= m` giant `(1, -(t - m) * m)` (`E[steps]/sqrt(l) -> 1.5000`).
     - Negation: `m = round(sqrt(l / 2))`; steps `0..m-1` baby `(0, t)`, steps `t >= m` giant `(1, (2 * (t - m) + 1) * m)` (`E[steps]/sqrt(l) -> 3 / (2 * sqrt(2)) = 1.0607`).
  2. `grumpy_giants_1g` (interleaved `(1, 1, 0)`):
     - Plain: `m = round(sqrt(l))`; alternating `(0, k)` and `(1, -k * m)` (`E[steps]/sqrt(l) -> 4/3 = 1.3333`).
     - Negation: `m = round(sqrt(l / 2))`; alternating `(0, k)` and `(1, (2 * k + 1) * m)` (`E[steps]/sqrt(l) -> 4 / (3 * sqrt(2)) = 0.9428`).
  3. `grumpy_giants_2g` (Bernstein–Lange / Galbraith–Ruprai `(1, 1, 1)`):
     - Plain: `s = round(0.55 * sqrt(l))`, `Delta_2 = floor(5 * l / 8)`; round-robin `(0, k)`, `(1, k * s)`, `(2, Delta_2 + k * (s + 1))`.
     - Negation: `s = round(0.40 * sqrt(l))`, `Delta_2 = floor(11 * l / 16)`; round-robin `(0, k)`, `(1, k * (2 * s))`, `(2, Delta_2 + k * (2 * s + 1))`.
  4. `grumpy_giants_3g_tiered` (3-giant tiered store-all schedule):
     - Plain: `s = round(0.55 * sqrt(l))`, `Delta_2 = floor(11 * l / 16)`, `Delta_3 = floor(7 * l / 16)`; Tier 1 (`t < 3*s`): round-robin `(0, k)`, `(1, k * s)`, `(2, Delta_2 + k * (s + 1))`; Tier 2 (`t >= 3*s`): stops redundant baby steps and interleaves Giants `(1, (s + k) * s)`, `(2, Delta_2 + (s + k) * (s + 1))`, `(3, Delta_3 + k * (s + 2))`.
     - Negation: `s = round(0.40 * sqrt(l))`, `Delta_2 = floor(11 * l / 16)`, `Delta_3 = floor(5 * l / 16)`; Tier 1 (`t < 3*s`): round-robin `(0, k)`, `(1, (2 * k + 1) * s)`, `(2, Delta_2 + k * (2 * s + 1))`; Tier 2 (`t >= 3*s`): interleaves Giants `(1, (2 * (s + k) + 1) * s)`, `(3, Delta_3 + k * (2 * s + 3))`.
- **`EXP-GRUMPY-eb8675` Blocking Controls:**
  - `NULL-B` (composite `l = 2062 = 2 * 1031`): tests `grumpy_giants_2g` plain; verifies unique-`x` recovery fails on class `0 vs 2` collisions (`gcd(2, 2062) = 2 != 1`) so covered-set naive counter vs unique-`x` simulator disagree.
  - `POS-BSGS`: `grumpy_giants_1g` plain hits `4/3` within `2 / sqrt(l)` across all `6` primes.
  - `POS-CLASSICAL`: classical BSGS (`m = round(0.75 * sqrt(l))`) hits coverage `0.5625` within `1 / sqrt(l)` at `n = round(1.5 * sqrt(l))` across all `6` primes.
  - `BL-PIN`: `grumpy_giants_2g` plain achieves coverage `>= 23/32 - 1/sqrt(l)` at `n = round(1.5 * sqrt(l))` across all `6` primes.
- **Exponent & Memory Certification:** Fits OLS log-log slope `beta` of `log2(E[steps])` against `log2(l)` across all `6` rungs for each of the `8` schedule-arm pairs (`beta ~ 0.5000`) and reports peak stored memory `M_peak / sqrt(l)`.

## 3. Panel 2 — Independent Elliptic-Curve `E(F_p)` Replication of `EV-ECDLP-f6b3f5` (`T_sel in {0.65 T, 0.75 T}`, `20b, 22b, 24b`)

- **Curve cohort (`6` genuine prime-order elliptic curves):** For each bit size `b in {20, 22, 24}`, deterministically generate `2` distinct ordinary Short Weierstrass curves `E(F_p): y^2 = x^3 + a x + b` with prime `p`, prime group order `N = #E(F_p)` satisfying `2^{b-1} < N < 2^b`, `j != 0, 1728`, and verified generator `P != O`, `[N]P == O`.
- **Target batch & round structure (`1,536` targets total):** Per curve, draw `U = 256` independent uniform non-zero discrete logarithms `x in [1, N - 1]` and targets `Q = [x]P`, processed in `4` sequential rounds of `64` targets each (`Round 0` cold start, `Rounds 1–2` adaptive reselection, `Round 3` steady-state evaluation).
- **Distinguished-point geometry (`a = 1/4`, `r = 2`, `cap = 8 * W_dp`, `W = 16` Montgomery-batched walks):**
  - `20b`: `S_base = 256`, `W_dp = 32` (DP predicate `x % W_dp == 0`), `cap = 256`.
  - `22b`: `S_base = 512`, `W_dp = 45`, `cap = 360`.
  - `24b`: `S_base = 1024`, `W_dp = 64`, `cap = 512`.
  - Deterministic `32`-step pure-`P` additive walk `X -> X + [a_{h(X)}]P` (`h(X) = x(X) mod 32`) shared identically across all four advice arms so every DP basin is genuinely defined on `E(F_p)`.
  - Online solving uses `W = 16` parallel Montgomery-batched lanes starting from randomized shifts `Q + [r_w]P`, checking every lane against the active advice table on DP hits (`x = (+-log_D - r_w - delta_w) mod N`), independently verifying `[x]P == Q`, and falling back honestly to `cyclefree_pollard_rho_w16` only if a generous walk-wave cap is exceeded (`0` silent failures; `100%` verified solves). Also records `eps_4`: the fraction of targets solved within the first `4` online walks (directly mirroring `EV-ECDLP-f6b3f5`'s `k = 4` online hit rate!).
- **Five matched arms (`1,536` targets each -> `7,680` total verified `[x]P == Q` solves):**
  1. `bl_standard_advice` (`T_sel = 1.00 T`): Runs `2 * S_base` offline `W = 16`-batched walks, accumulates empirical DP hit counts and chain lengths, selects the top `S_base` highest-hit DPs as a fixed static table across all `256` targets.
  2. `bl_reselected_065T` (`T_sel = 0.65 T`): Table slot budget `S_sel = round(0.65 * S_base)`. Initializes from `2 * S_sel` offline walks (`35%` less initial offline precomputation than `bl_standard_advice`). During each online round, every DP reached by solved walks is admitted into a working pool strictly capped at `S_peak <= 2 * S_base` entries per admission (matching `EV-ECDLP-f6b3f5` item `(f)`), and at round boundaries the active table is re-selected to the top `S_sel` highest-hit basins.
  3. `bl_reselected_075T` (`T_sel = 0.75 T`): Identical batch-reselection at `S_sel = round(0.75 * S_base)` (`25%` less initial offline precomputation, working pool strictly capped at `<= 2 * S_base`).
  4. `bl_random_null` (Negative control, `S_base` entries): Populates `S_base` uniform random distinguished points (`x % W_dp == 0` sampled uniformly without walk size-bias; capped at `2` batched online waves before honest `W = 16` rho fallback). Proves that genuine DP basin size-bias — not lookup artifacts — drives advice-table speedup.
  5. `cyclefree_pollard_rho_w16` (Online cold `S = 0` reference): Matched `W = 16` Montgomery-batched cycle-free Pollard rho with `0` offline precomputation and `0` advice storage.
- **Unified operation accounting & TMD audit:** Records `group_ops`, `fp_mul`, `fp_sqr`, `fp_inv`, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, wall `ms`, offline precomputation `P_ops30` / `P_steps`, steady-state (Round 3) and cumulative online `ops30` / steps, `eps_4`, total charged `P + T` (cold 1-target and `U = 256`-amortized), peak working storage `S_peak`, and TMD products `S_eff * T_on_steps^2 / N` and `S_peak * T_on_steps^2 / N`.

## 4. Pre-registered Numeric Falsifier (`FALSIFIER-SUBSQRT-OR-TMD-BREACH`)

The generic constant-factor / `Omega(sqrt(l))` + `S * T^2 = Omega(N)` conclusion is **falsified** (`falsifier_triggered = true`) if **any** of the following occurs:
1. **Panel 1 exponent break or M1 failure:** Any of the `8` Panel 1 `(schedule, arm)` tracks achieves an OLS log-log exponent `< 0.48` across `2^10..2^20`, OR any of the `16` exhaustive `M1` prime checks (`l in {1031, 4099}`) shows a non-zero integer discrepancy between covered-set counter and per-target simulator, OR `NULL-B` (`l = 2062`) fails to show composite unique-`x` ambiguity.
2. **Panel 2 TMD floor breach or null collapse failure:** On any rung (`20b, 22b, 24b`) and any advice arm (`1.00 T`, `0.65 T`, `0.75 T`), the measured TMD product `S_eff * T_on_steps^2 / N` or `S_peak * T_on_steps^2 / N` drops below `0.10`, OR `bl_random_null` matches `bl_standard_advice` online `ops30` within `2.0x` (indicating basin-selection failure), OR any of the `7,680` E2E solves fails `[x]P == Q`.

## 5. Lean 4 Formalization Scope (`lean/GrumpyAdviceScheduleLadder.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) formally proving:
1. **Exact Covered-Set Average-Step Identity (Discrete Layer-Cake Formula):** `sum_{x : Fin l} solveTime x = sum_{t=0}^{M-1} (l - C(t))`, coverage monotonicity, coverage-dominance step ordering, and exact closed-form discrete sums for static BSGS (`3/2`) and interleaved 1-giant (`4/3`).
2. **Difference-Set Capacity Bound & Multi-Class Store-All `Omega(sqrt(l))` Floor:** `|(A - B) mod l| <= |A| * |B|`, negation doubling `<= 2 * |A| * |B|`, exact AM-GM and Newton/Cauchy-Schwarz bounds for 2-class (`4 l <= k^2` plain, `2 l <= k^2` negation), 3-class (`3 l <= k^2`), 4-class (`8 l <= 3 k^2`), arbitrary-class all-pairs (`2 l <= k^2` plain, `l <= k^2` negation), and composite even-modulus two-root ambiguity (`NULL-B`).
3. **Corrigan-Gibbs–Kogan `S * T^2` Advice Floor & `T_sel` Reselection Overhead:** Exact integer algebraic inequalities for `S * T^2 >= c * N`, `P_sel >= r * S_sel * L_min`, working-pool storage charge `S_peak >= S_sel`, amortization monotonicity, and the combined master theorem.
