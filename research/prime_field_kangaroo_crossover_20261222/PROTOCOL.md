# Protocol: Pollard's Kangaroo vs Cycle-Free Pollard's Rho Interval Crossover (`KANGAROO-INTERVAL-CROSSOVER-20261222`)

- **Study ID:** `KANGAROO-INTERVAL-CROSSOVER-20261222`
- **Branch:** `research/prime-kangaroo-crossover-20261222`
- **Research directory:** `research/prime_field_kangaroo_crossover_20261222/`
- **Context:** Direct follow-up to PR `#3379` (`RHO-NEG-ESCAPE-ABLATION-20261222`), which ablated cycle-escape costs in negation-map Pollard's rho on generic ordinary `j != 0, 1728` prime-order curves over `F_p`.
- **Standing:** Public synthetic toy curves only (`20, 22, 24` bits). Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Research question

For bounded-interval ECDLP `Q = [x]G` with `x in [0, W_int]` and `W_int = floor(n^alpha)` across

`alpha in {0.50, 0.70, 0.85, 0.95, 1.00}`,

at what empirical interval-width crossover `alpha*` does **Pollard's Kangaroo (`kangaroo_tw`, classic tame/wild with distinguished points)** beat **`cyclefree_pollard_rho`** (full-group baseline, `alpha = 1.00`) in:
1. exact group steps divided by `sqrt(n)` (`steps / sqrt(n)`),
2. weighted field-operation count **`ops30 = M + S + 30 * I`** (where `M` is field multiplication, `S` is field squaring, and `I` is field inversion in `F_p`), and
3. wall-clock **`ns / solve`**

on ordinary prime-order elliptic curves `E(F_p)` (`j(E) != 0, 1728`, prime order `n`) at bit sizes **`20, 22, 24`** across **blind Stream A** and **independent Stream A'**, with **`n_solves = 200` blind solves per `(stream, bits, alpha)` cell**?

## 2. Theoretical crossover derivation (pre-registered before any run)

- **Plain Pollard's rho (no negation map):** expected group operations $\approx \sqrt{\pi n / 2} \approx 1.253314 \sqrt{n}$.
- **Classic tame/wild Pollard's kangaroo (interval width $W_{\text{int}}$):** expected group operations $\approx 2 \sqrt{W_{\text{int}}}$ (ignoring the small additive distinguished-point tail overhead).
- **Crossover condition:**
  $$2 \sqrt{W_{\text{int}}} < \sqrt{\frac{\pi n}{2}} \iff 4 W_{\text{int}} < \frac{\pi}{2} n \iff 8 W_{\text{int}} < \pi n \iff \frac{W_{\text{int}}}{n} < \frac{\pi}{8} \approx 0.392699.$$
- With $W_{\text{int}} = \lfloor n^\alpha \rfloor$, this corresponds to
  $$\alpha_{\text{th}}^*(n) = 1 - \frac{\log_2(8/\pi)}{\log_2 n} \approx 1 - \frac{1.34848}{\log_2 n}:$$
  - at 20 bits: $\alpha_{\text{th}}^* \approx 0.9326$,
  - at 22 bits: $\alpha_{\text{th}}^* \approx 0.9387$,
  - at 24 bits: $\alpha_{\text{th}}^* \approx 0.9438$.

Because the DP-table overhead adds a small constant-factor/additive tail to `kangaroo_tw`, the empirical crossover `alpha*` in `ops30` and wall-clock `ns/solve` is expected to sit strictly below `alpha_th*`, in the band `[0.80, 0.94]`.

## 3. Curve and instance generation

For each stream (`Stream A`, `Stream A'`) and each bit length `b in {20, 22, 24}`:
- Choose a deterministic prime `p` near `2^b` (`p > 5`) from the frozen seed in `SEEDS.json`.
- Select an ordinary short Weierstrass curve `E: y^2 = x^3 + A x + B` over `F_p` with:
  - nonsingular discriminant `4 A^3 + 27 B^2 != 0 (mod p)`,
  - `A != 0` and `B != 0` (so `j(E) != 0, 1728`),
  - prime group order `n = #E(F_p)` verified by exact order check (baby-step/giant-step or Hasse-bound point count with primality test on `n`), with `n` having bit length `b`.
- Choose a generator `G in E(F_p)` (any non-identity point since `n` is prime).
- Stream A and Stream A' use distinct primes/curves and independent PRNG seeds (`SEEDS.json`).

For each cell `(stream, bits, alpha)` with `n_solves = 200`:
- Set `W_int = floor(n^alpha)` (with `W_int = n - 1` at `alpha = 1.00`, and `W_int = max(16, W_int)`).
- Sample blind secrets `x` uniformly from `[0, W_int]` (for `kangaroo_tw`) and `[0, n - 1]` (for `cyclefree_pollard_rho` baseline, `alpha = 1.00`), compute `Q = [x]G`, and pass only `(curve, G, Q, W_int)` to the solver.
- **Verification invariant:** every single solve must satisfy **`[x_hat]G == Q`** (100% exact verification, 0 failures, 0 hangs).

## 4. Solver arms

Both arms are implemented in zero-dependency `#![forbid(unsafe_code)]` Rust using identical affine `F_p` arithmetic (`u64`/`u128` modular mul/add/sub and extended-GCD inversion) and identical `ops30 = M + S + 30 * I` instrumentation:

1. **`cyclefree_pollard_rho` (full-group baseline, `alpha = 1.00`):**
   - Plain negation-free `R = 16` additive r-adding walk (`S_i = [a_i]G + [b_i]Q`), deterministic partition by `x(P) mod 16`, distinguished-point collision table (or Brent cycle-detection walk without negation; here **DP table with mask `dp_bits = max(1, (b / 2) - 5)`** using a single walk restarted on self-collision or `W_rho = 1`? Better: **classic `W = 16` parallel DP walkers** with plain negation-free r-adding walk, matching the repo convention, or single-walk **distinguished-point** with restart on degenerate `b1 == b2 mod n`). Both arms use the exact same DP hash table and `dp_bits` rule per bit size? Wait: for kangaroo, DP rate is tuned to `sqrt(W_int)` so the tail overhead is bounded at small `alpha = 0.50`.
   - Specifically:
     - `cyclefree_pollard_rho`: `R = 16` additive r-adding walk (`S_i = [a_i]G + [b_i]Q`), `W = 16` interleaved DP walkers with `dp_mask = (1 << max(1, b / 2 - 6)) - 1`, deterministic restart if a self-collision yields `b_1 == b_2 (mod n)` or step budget exceeded.
     - `kangaroo_tw`: classic tame/wild Pollard's kangaroo (`R = 16` power-of-2-scaled jump table `s_i` with mean step `beta ≈ max(1, floor(sqrt(W_int) / 2))`, precomputed `J_i = [s_i]G`), **interleaved tame and wild DP walkers** (`tame` starts at `[W_int]G` with distance `0`, `wild` starts at `Q` with distance `0`), DP mask `dp_mask = (1 << max(0, floor(log2(sqrt(W_int) / 16)))) - 1` (minimum mask `0`, i.e., every point is distinguished when `sqrt(W_int) < 32`). If the wild walk fails to hit a tame DP within the safe bound `max_steps = 8 * sqrt(W_int) + 64 * (dp_mask + 1)`, restart deterministically with shifted tame start `[W_int + restart * max(1, beta / 4)]G` and a perturbed jump table seed.
   - Wait: count **all** group additions performed during the walk (and include jump/r-adding setup scalar-mul ops in `ops30` and wall time; report walk `steps` and total `ops30` separately so overhead is transparent).

## 5. Frozen Falsifier

> **Falsifier:** `kangaroo` (`kangaroo_tw`) beats `cyclefree_pollard_rho` at full interval **`alpha = 1.00`** OR fails to beat `cyclefree_pollard_rho` at **`alpha = 0.70`** in **pooled `ops30` and wall-clock `ns/solve` at `22–24` bits** (across Stream A and Stream A') with **`100%` `[x]G == Q`**.

If neither condition triggers and `100%` of solves verify `[x]G == Q`, the study reports **PASS (CONSISTENT)** and extracts the exact empirical crossover `alpha*` (by linear interpolation of `log(ratio)` between adjacent `alpha` grid points) in each metric (`steps/sqrt(n)`, `ops30`, `ns/solve`).

## 6. Lean 4 proof obligation

`lean/KangarooCrossover.lean` (zero-dependency core Lean 4, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only):
- Prove the exact algebraic equivalence of the squared crossover inequality: `4 * W < (pi/2) * n` iff `8 * W < pi * n` (over rationals `num / den` with positive denominators).
- Prove strict monotonicity in `W` (if `W1 <= W2` and `W2` is below the crossover bound, then `W1` is strictly below; if `W1` is above, then `W2` is above).
- Using the exact rational enclosure `31415 / 10000 < pi < 31416 / 10000`, prove:
  - Lower-bound sufficiency: `80000 * W < 31415 * n` implies `8 * W < (31415 / 10000) * n`.
  - Upper-bound failure: `31416 * n <= 80000 * W` implies `(31416 / 10000) * n <= 8 * W`.
  - Decimal band enclosure: `3926 / 10000 < 31415 / 80000` and `31416 / 80000 < 3927 / 10000`.
  - Exact boundary theorems at `W = n` (full interval `alpha = 1.00`: always above crossover for `n > 0`) and `W = 0` / small `W` (always below crossover for `n > 0`).
  - Concrete check at `20, 22, 24` bits showing `alpha = 0.70` is strictly below the `31415/80000` threshold and `alpha = 1.00` is strictly above `31416/80000`.
