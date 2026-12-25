# Protocol: WAGNER-KTREE-O2-VARIANCE-20261221

## Experiment Identity
- **ID:** `WAGNER-KTREE-O2-VARIANCE-20261221`
- **Lead:** `LEAD-EXO-four-list-ktree-join` (Wagner `k`-tree / 4-list join on prime-order `E(F_p)`)
- **Directory:** `research/prime_field_wagner_o2_variance_20261221/`
- **Branch:** `research/prime-wagner-o2-variance-20261221`

## Scientific Question
`LEAD-EXO-four-list-ktree-join` asks whether a cheap public coordinate-only bucket filter
`h : E(F_p) -> Z/M Z` can provide sufficient approximate sum-compatibility
`h(P + Q) ≈ f(h(P), h(Q))` to drive a 4-list Wagner `k`-tree join toward `O(r^{1/3})`
ECDLP complexity on prime-order elliptic curves `E(F_p)`.

The load-bearing unmeasured quantity is the **conditional relative bucket variance**
(excess second moment above uniform `1/M` across bucket pairs `(h(P), h(Q)) -> h(P + Q)`):

    W(b1, b2) = M * sum_{b3=0}^{M-1} p(b3 | b1, b2)^2 - 1

and the **conditional bucket mutual information** `I(h(P + Q); h(P), h(Q))` in bits,
measured as `p` grows over four prime-order curves up to `p = 262147`.

## Frozen Curve Panel
Four ordinary, non-anomalous, non-supersingular prime-order elliptic curves
`E(F_p): y^2 = x^3 + a*x + b` with `j not in {0, 1728}`, `a = 1`, and the smallest
`b >= 1` (deterministic search recorded in output JSON) such that `#E(F_p) = r` is prime
and `r != p`, `r != p + 1`:
- `p = 4099`
- `p = 16411`
- `p = 65537`
- `p = 262147`

Generator `G` is the smallest `x >= 1` on `E(F_p)` with the smaller `y in [0, (p-1)/2]`
(since `r` is prime, every non-identity point generates `E(F_p)`).

## Frozen Bucket Counts & Sample Sizes
- Bucket counts: `M in {4, 8, 16, 32}`.
- Sampled pairs `(P, Q)` drawn independently and uniformly from `E(F_p) \ {O}` with
  `P + Q != O`, seeded from `SEEDS.json` via SplitMix64:
  - `p in {4099, 16411, 65537}`: `N_pairs = 65536` per `(p, M, filter)`
  - `p = 262147`: `N_pairs = 131072` per `(p, M, filter)`

## Frozen Filters (5 Public Coordinate-Only + 2 Calibrated Controls)
1. `x_mod_M`: `h(P) = x(P) mod M`.
2. `y_parity_x_bucket`: `h(P) = (y(P) & 1) * (M / 2) + floor((M / 2) * x(P) / p)`.
3. `legendre_x_chain`: 3-bit quadratic-character hash
   `bit(x(P)|p) + 2*bit(x(P)-1|p) + 4*bit(x(P)+1|p)` where `bit(s) = 1` if `s = 1`, else `0`.
   Native support size is `8`, so for `M > 8` we evaluate **both** raw `W(M)` (on `M` buckets)
   and effective-support `W(M_eff)` with `M_eff = min(M, 8)` so bucket-count aliasing cannot
   masquerade as sum-compatibility.
4. `slope_chord_hash`: `h(P) = (y(P) * x(P)^{-1} mod p) mod M` (`0` if `x(P) = 0`).
5. `x_high_bits`: `h(P) = floor(M * x(P) / p)`.
6. `planted_log_mod_M_control` (positive control): discrete-log-oracle filter
   `h(P) = log_G(P) mod M`. Because `r` is prime and `gcd(r, M) = 1`, exact wraparound at
   `r` splits each `(b1, b2)` fiber into at most 2 output buckets (`(b1+b2) mod M` and
   `(b1+b2-r) mod M`), giving `W_cond ≈ M/2 - 1` and `I ≈ log2(M) - 1` bits over all pairs;
   on the non-wrapping subset `log_G(P) + log_G(Q) < r` we also record `W = M - 1` and
   `I = log2(M)` bits to verify the meter detects exact sum-compatibility.
7. `uniform_random_null` (negative control): independent uniform `rng() mod M` assignment.

## Estimators
For each `(p, M, filter)`:
- Plugin conditional relative variance:
  `W_cond_raw = sum_{b1,b2} (n(b1,b2)/N) * (M * sum_{b3} (c(b1,b2,b3)/n(b1,b2))^2 - 1)`
- Finite-sample unbiased collision estimator (for cells with `n(b1,b2) >= 2`):
  `W_cond_unb = sum_{b1,b2: n>=2} w(b1,b2) * (M * sum_{b3} c*(c-1) / (n*(n-1)) - 1)`
- Marginal relative variance `W_marg_raw` and `W_marg_unb` of `h(P)` over sampled points.
- Plugin conditional mutual information `I_cond_raw = H(b3) - H(b3 | b1, b2)` in bits.
- Miller-Madow bias-corrected `I_cond_mm` in bits.
- For each `(M, filter)`, OLS log-log slope of `max(W_cond_unb, 1e-9)` vs `log(p)` across
  `p in {4099, 16411, 65537, 262147}`.

## Charged 4-List Wagner Join Benchmark
For `p in {4099, 16411, 65537}`, `8` independent planted targets `Q = [k]G` (seeds in
`SEEDS.json`), balanced list size `L = ceil(r^{1/3})`:
1. `wagner_x_high_bits`: 4-list join `L1 + L2 + L3 + L4 = Q` bucketed by `x_high_bits`
   with `M = 16`, charging every `F_p` mul/sqr/inv/add/sub and peak memory bytes.
2. `wagner_planted_log_mod_M_control`: same 4-list join using `planted_log_mod_M_control`
   with `M = 16` (positive control demonstrating the join harness exploits sum-compatibility
   when present).
3. `cyclefree_pollard_rho`: Pollard's rho (deterministic 32-branch r-adding walk with
   Brent cycle detection / distinguished-point table) solving the identical targets `Q`,
   charging every `F_p` op and peak memory bytes.

Total charged `F_p` ops = `mul + sqr + inv + add_sub` (we also report each op class
separately and wall time).

## Pre-Registered Falsifier & Decision Rules
- **LARGE-W (falsifies null / triggers further investigation):** Any public coordinate-only
  filter has log-log decay slope of `W_cond_unb(M, p)` against `p` slower than `-0.35`
  (`slope > -0.35`) **AND** `W_cond_unb > 0.05` at `p = 262147`, **OR**
  `I_cond_mm >= 0.05` bits at `p = 262147` (evaluated with `M_eff = min(M, 8)` for
  `legendre_x_chain`), **OR** the charged 4-list Wagner join with `x_high_bits` beats
  `cyclefree_pollard_rho` in mean total `F_p` ops on any prime-order curve in the panel.
- **SMALL-W (null / obstruction confirmed):** None of the above trigger; all public
  coordinate-only filters show `W_cond_unb <= 0.05` and `I_cond_mm < 0.05` bits at
  `p = 262147`, while the planted positive control cleanly separates (`W_cond_unb ≈ M/2 - 1`
  and `I_cond_mm ≈ log2(M) - 1` bits, and `W_nonwrap = M - 1`, `I_nonwrap = log2(M)` bits).
