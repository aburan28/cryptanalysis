# Protocol: `STRUCTURED-FB-2CORE-20261222`

**Status:** Frozen (Commit 1) — do not modify after freeze.  
**Study ID:** `STRUCTURED-FB-2CORE-20261222`  
**Research directory:** `research/prime_field_structured_fb_2core_20261222/`  
**Branch:** `research/prime-structured-fb-2core-20261222`

## 1. Research Question

Earlier prime-field index-calculus studies reported that `2`-core `col_G`-pivot + `1LP` gives `12.32x–16.97x` fewer trials/ops than plain IC (`#3251`, `#3273`, `#3341`, `#3357`), yet random factor bases remain `17.9x–22.9x` behind `cyclefree_pollard_rho` at `24` bits (`#3360`) `[pcc:unverified]`.

This study tests whether **structured factor bases** outperform a pseudorandom factor base (`fb_random`) under a blind `m=2` + `1LP` `2`-core `col_G`-pivot collector on ordinary (`j != 0, 1728`) prime-order curves `E(F_p)` at `p in {16, 18, 20}` bits:

- **`fb_random`** (baseline): `K` distinct `x`-canonicalized points `{s_i}·G` with pseudorandom scalars `s_i` (scalars hidden from the solver).
- **`fb_scalar_ap`**: `K` distinct `x`-canonicalized points `{s_0 + i·d}·G` (arithmetic progression in scalar space; `s_0, d` hidden from the solver).
- **`fb_x_window`**: `K` distinct `x`-canonicalized points with consecutive `x`-coordinates `x_0, x_0 + 1, ...` mod `p` for which `x^3 + a·x + b` is a quadratic residue mod `p`.
- **`fb_doubling_chain`**: `K` distinct `x`-canonicalized points `{2^i · s_0}·G` (doubling chain in scalar space; `s_0` hidden from the solver).
- **`control_planted_linear`** (positive detector control): same size `K` as `fb_random`, where `50%` of probes are replaced by planted `m=2` sums `P_i + P_j` from the factor base (scalars still hidden from the solver) to confirm the detector flags genuine non-random yield spikes.
- **`cyclefree_pollard_rho`** (`W=16` walk baseline): 16-branch `r`-adding Pollard rho with cycle-free walk / distinguished-point-free Floyd/Brent collision detection, recovering `x` blindly and verifying `[x]G == Q`.

## 2. Curves, Sizes, and Streams

For each bit length `b in {16, 18, 20}`:
- Select `4` distinct ordinary prime-order short-Weierstrass curves `E: y^2 = x^3 + a·x + b (mod p)` with:
  - `p` prime, `bitlen(p) == b`,
  - `4·a^3 + 27·b^2 != 0 (mod p)`,
  - `j(E) = 1728·4·a^3 / (4·a^3 + 27·b^2) mod p` satisfies `j != 0` and `j != 1728`,
  - group order `r = |E(F_p)|` prime (verified deterministically).
- Factor base sizes `K`:
  - `b = 16`: `K = 32`
  - `b = 18`: `K = 64`
  - `b = 20`: `K = 128`
- Two independent deterministic PRNG streams (`stream_a`, `stream_a_prime`) seeded from `SEEDS.json`.
- `4` blind target instances `Q = [x_true]G` per `(curve, stream)`, giving `16` independent blind solves per `(arm, b, stream)`.
- The solver receives only `(p, a, b, G, r, Q, FB_points)` — never `x_true` and never the factor-base scalars. Every solved `x` is verified independently via `[x]G == Q` (`100%` required).

## 3. Exact Metrics

1. **`yield_per_probe`** (fixed-probe scan): verified `m=2` full relations (`R_t = ±P_i ± P_j` or `R_t = ±P_i`) divided by `N_probes = 2000` random probes `R_t = a_t·G + b_t·Q` on each `(curve, target, stream)`.
2. **`collapse_trial`**: first probe index `t >= 1` at which the weighted union-find / `2`-core `col_G`-pivot solver closes a cycle with `c_Q != 0 (mod r)` and recovers `x` with `[x]G == Q`.
3. **`total_ops30`**: `ceil(total_fp_ops / 30)` where every `F_p` multiplication (`1`), squaring (`1`), and inversion (`exact mul/sqr count of modular exponentiation or extended-GCD equivalent`) performed during cold blind solving (excluding curve generation and post-solve verification) is counted in a Rust counter struct.
4. **`wall_ns_per_solve`**: median wall-clock nanoseconds per cold blind solve.
5. **Ratios:** `yield_ratio = yield(arm) / yield(fb_random)`, `ops30_ratio = ops30(arm) / ops30(fb_random)`, and `rho_ratio = ops30(arm) / ops30(cyclefree_pollard_rho)`.

## 4. Explicit Falsifier Criterion (Frozen)

The null hypothesis `H_0` (structured factor bases do not beat `fb_random` on `2`-core + `1LP` relation yield or cold blind DLP cost) is **rejected** if and only if:

> Any structured factor base (`fb_scalar_ap`, `fb_x_window`, `fb_doubling_chain`) achieves **`>= 1.25x` higher verified `yield_per_probe`** OR **`<= 0.80x` cold `total_ops30`** vs `fb_random`, replicated on **both** `stream_a` and `stream_a_prime` at `p = 20` bits, with **`100%` `[x]G == Q`** verification.

Otherwise `H_0` is **not rejected** (null result for structured factor bases).

The positive control (`control_planted_linear`) must satisfy **both** `>= 1.25x` yield ratio **and** `<= 0.80x` `ops30` ratio on both streams at `p = 20` bits; otherwise the experiment is void.

## 5. Formal Verification & Budget

- Zero-dependency Rust crate (`#![forbid(unsafe_code)]`) in `native/`. Must pass `cargo test --release` and `cargo clippy --all-targets -- -D warnings` with 0 warnings.
- Zero-dependency core Lean 4 package (`leanprover/lean4:v4.34.1`) in `lean/` proving:
  1. AP discrete-log collapse identity (known step `d` collapses `K` unknown logs to `1`).
  2. Doubling-chain discrete-log collapse identity (`P_{i+1} = 2·P_i` collapses `K` unknown logs to `1`).
  3. Exact `m=2` signed pair-sum collision counting bound over a factor base of size `K` in a group of order `r`.
  Zero `sorry`, standard axioms only.
- Total wall-clock measurement budget: `< 90 s`.
- All empirical numbers in markdown reports and PR text carry `[pcc:unverified]`. Zero `PCC-*` IDs minted.
