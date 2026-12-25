# Cycle-Free Canonical-Representative Automorphism-Orbit Pollard Rho (`CYCLEFREE-AUT-ORBIT-RHO-20261221`)

## Executive summary

We investigated the Stage-10 (`PR #2925`) negation-rho fruitless-cycle degradation above `r ~ 2^22` (`105.6 * sqrt(r)` steps at `k = 32` `[pcc:unverified]`) and evaluated canonical-representative `K = 32` mixed-walk Pollard rho with stateless 1-step orbit-stabilizer doubling escape and fruitless-collision re-randomization across `k in {14, 18, 22, 26, 28}` (`16` seeded coordinate-only DLP instances per cell across `ordinary`, `j = 1728` order-4, and `j = 0` order-6 GLV curves; `1,600` solves total, single-threaded runtime `3.665 s`) `[pcc:unverified]`. **No falsifier fired** (`falsifier_fired = false`; every fitted exponent satisfies `beta_hat >= 0.4525 > 0.45`, confirming zero sub-`sqrt(r)` anomaly) `[pcc:unverified]`.

- **Exact coordinate-only recovery & Stage-10 pathology mechanism (P1):** All solver arms achieved `100%` coordinate-only `[d_hat]G == Q` recovery across every cell (`1,600 / 1,600` solves; `0 / 80` replay mismatches at `k = 22`) `[pcc:unverified]`. On `naive_neg_k8` (`K = 8` additive negation without stabilizer escape), single-partition 2-cycles `Z -> -(Z + R_i) -> Z` occur at rate `1 / (2 K) = 1 / 16` per step; once the distinguished-point (DP) interval `W = 2^{max(0, k/2 - 6)}` exceeds `16`, trajectories trap before reaching a DP, driving mean fruitless restarts from `7.00-9.19` at `k = 14` to `4,185.62-4,636.19` at `k = 28`, inflating `S_dp` to `17.61-19.39`, and shifting the scaling exponent to `beta_hat = 0.6986-0.7153` (matching the `O(r^{3/4})` trapping law) `[pcc:unverified]`. Stateless 1-step stabilizer doubling escape eliminates all single-partition `2`-, `3`-, `4`-, and `6`-cycles, keeping mean fruitless restarts at `<= 0.50` (`canon_dp_orbit4`) and `<= 0.19` (`canon_dp_orbit6`) across all `k` `[pcc:unverified]`. On `canon_dp_orbit2`, restarts drop by `> 99.9%` vs `naive_neg_k8` at `k = 28` (`2.44-4.56` vs `4,185.62-4,636.19`), though residual two-partition alternating 4-cycles `(i, -, j, +, i, -, j, +)` of theoretical rate `2 / ((2m)^3 K^2) = 1 / 4,096` per step yield `2.00-4.56` escaped restarts at `k in {26, 28}` (missing P1's tight `< 1.0` sub-clause for `2m = 2` while causing `< 1.2%` step overhead) `[pcc:unverified]`.
- **Canonical `2m`-orbit speedups & `r^{0.50}` scaling (P2 & P3):** Across `k in {26, 28}`, pooled mean `S_dp` ratios over matched `plain_dp_k32` are **`0.7334`** for `canon_dp_orbit2` (`6` cells; theory `1/sqrt(2) = 0.7071`), **`0.5240`** for `canon_dp_orbit4` on `j = 1728` (`0.4773` at `k = 26`, `0.5708` at `k = 28`; theory `1/2 = 0.5000`), and **`0.3844`** for `canon_dp_orbit6` on `j = 0` (`0.4165` at `k = 26`, `0.3523` at `k = 28`, reaching `S_dp = 0.4944` at `k = 28` vs `sqrt(pi/12) = 0.5117`; theory `1/sqrt(6) = 0.4082` — **`2.60x` fewer group steps** than `plain_dp_k32`) `[pcc:unverified]`. After charging all canonicalization `F_p` multiplications (`1` mul via `beta^2 x = -x - beta x` for `2m = 6`, `0.5` mul for `2m = 4`, `0` muls for `2m = 2`), pooled `S_fops` ratios at `k in {26, 28}` are **`0.7348`**, **`0.5488`**, and **`0.4200`** (`2.38x` net `F_p` arithmetic speedup on `j = 0`), confirming **P3** alongside `plain_brent_k20`'s mean Brent-over-DP factor `S_brent / S_dp_k20 = 1.5121` (`range 1.3115-1.6343`) `[pcc:unverified]`. Fitted scaling exponents across `k = 14..28` lie inside `[0.46, 0.54]` for `canon_dp_orbit6` (`0.4710 +- 0.0021`), `canon_dp_orbit4` (`0.4773 +- 0.0045`), and `canon_dp_orbit2` on `j1728`/`j0` (`0.4953`, `0.4882`), with `canon_dp_orbit2` on `ordinary` at `0.4525 +- 0.0112` (slightly below `0.46` from small-`k` initial Shamir amortization; single-cell `N = 16` ratio `0.5074` at `k = 28`) `[pcc:unverified]`.

We inspected `benchmarks/progress/PROGRESS.md` before recording `20261221T0638Z-prime-cyclefree-orbit-rho-r1`.

![Canonical automorphism-orbit Pollard rho scaling and fruitless-cycle suppression up to k=28](REPORT.svg)

## Measured `S_dp`, `S_fops`, and fruitless restarts (`16` instances/cell)

### `j = 0` GLV family (`y^2 = x^3 + b`, `p = 1 mod 3`, prime `#E(F_p) = r`, `2m in {2, 6}`)

| `k` | `r` | `plain_brent_k20` `S_brent` (`S_dp_k20`) | `plain_dp_k32` `S_dp` (`S_fops`) | `naive_neg_k8` `S_dp` (restarts) | `canon_dp_orbit2` `S_dp` (`S_fops`, rst) | `canon_dp_orbit6` `S_dp` (`S_fops`, rst) | `orbit6 / dp32` `S_dp` (`S_fops`) |
|---:|---:|---|---|---|---|---|---|
| 14 | 15,877 | `2.4352` (`1.6305`) | `1.1807` (`1.1897`) | `2.7828` (`9.19`) | `1.1496` (`1.1603`, `0.06`) | `0.6675` (`0.7235`, `0.00`) | `0.5653` (`0.6081`) |
| 18 | 263,431 | `1.8400` (`1.4446`) | `1.6492` (`1.6521`) | `3.4152` (`36.62`) | `1.1059` (`1.1111`, `0.19`) | `0.6036` (`0.6577`, `0.06`) | `0.3660` (`0.3981`) |
| 22 | 4,249,219 | `2.0218` (`1.2630`) | `1.3322` (`1.3331`) | `5.6769` (`208.69`) | `0.9151` (`0.9177`, `0.62`) | `0.5576` (`0.6089`, `0.12`) | `0.4186` (`0.4568`) |
| 26 | 66,473,539 | `1.5974` (`1.0898`) | `1.2750` (`1.2753`) | `11.0566` (`1,417.19`) | `1.0189` (`1.0211`, `2.00`) | `0.5310` (`0.5803`, `0.19`) | `0.4165` (`0.4550`) |
| 28 | 260,578,897 | `2.3396` (`1.4315`) | `1.4034` (`1.4035`) | `19.3897` (`4,636.19`) | `1.0492` (`1.0514`, `4.12`) | `0.4944` (`0.5403`, `0.19`) | `0.3523` (`0.3850`) |

All `400 / 400` primary solves (plus `160 / 160` A/A and `dp_k20` solves) on `j = 0` recovered the exact secret `d` via `[d_hat]G == Q` `[pcc:unverified]`.

### `j = 1728` family (`y^2 = x^3 + a x`, `p = 1 mod 4`, `#E(F_p) = 2 r`, `2m in {2, 4}`) and `ordinary` (`2m = 2`)

| Family | `k` | `r` | `plain_brent_k20` `S_brent` | `plain_dp_k32` `S_dp` | `naive_neg_k8` `S_dp` (restarts) | `canon_dp_orbit2` `S_dp` (rst) | `canon_dp_orbit4` `S_dp` (`S_fops`, rst) | `orbit4 / dp32` `S_dp` (`S_fops`) |
|---|---:|---:|---:|---:|---|---|---|---|
| `j1728` | 14 | 15,823 | `2.7562` | `1.3362` | `2.5346` (`7.69`) | `1.1249` (`0.06`) | `0.8366` (`0.8778`, `0.00`) | `0.6261` (`0.6524`) |
| `j1728` | 18 | 276,841 | `2.5048` | `1.4687` | `3.6847` (`40.25`) | `1.0528` (`0.25`) | `0.7821` (`0.8195`, `0.06`) | `0.5325` (`0.5568`) |
| `j1728` | 22 | 4,067,677 | `1.9968` | `1.1794` | `4.9820` (`179.00`) | `1.1397` (`0.81`) | `0.6884` (`0.7212`, `0.06`) | `0.5837` (`0.6110`) |
| `j1728` | 26 | 66,471,529 | `1.9749` | `1.4554` | `11.2008` (`1,418.88`) | `1.1519` (`2.12`) | `0.6946` (`0.7278`, `0.50`) | `0.4773` (`0.5000`) |
| `j1728` | 28 | 272,649,173 | `2.0711` | `1.1749` | `18.3645` (`4,440.56`) | `0.9974` (`4.56`) | `0.6706` (`0.7023`, `0.50`) | `0.5708` (`0.5977`) |
| `ordinary` | 14 | 16,691 | `1.8948` | `1.3933` | `2.3427` (`7.00`) | `1.3072` (`0.00`) | — | — |
| `ordinary` | 18 | 265,621 | `2.3052` | `1.3314` | `3.5225` (`38.19`) | `1.0367` (`0.12`) | — | — |
| `ordinary` | 22 | 4,297,873 | `2.2676` | `1.3901` | `8.5803` (`310.75`) | `0.8766` (`0.44`) | — | — |
| `ordinary` | 26 | 68,266,243 | `1.9687` | `1.3113` | `13.3143` (`1,709.69`) | `0.9254` (`2.31`) | — | — |
| `ordinary` | 28 | 273,413,567 | `1.9079` | `1.4941` | `17.6061` (`4,185.62`) | `0.7581` (`2.44`) | — | — |

All entries are exact coordinate-only measurements from `results-summary.json` `[pcc:unverified]`.

### Log-log scaling exponents `log(mean_walk_adds) = c + beta_hat * log(r)` (`k = 14..28`)

| Arm | `ordinary` `beta_hat +- SE` (`R^2`) | `j1728` `beta_hat +- SE` (`R^2`) | `j0` `beta_hat +- SE` (`R^2`) | Falsifier `< 0.45` |
|---|---|---|---|---|
| `plain_brent_k20` | `0.4954 +- 0.0137` (`0.9977`) | `0.4663 +- 0.0099` (`0.9987`) | `0.4870 +- 0.0241` (`0.9927`) | `false` |
| `plain_dp_k32` | `0.5037 +- 0.0071` (`0.9994`) | `0.4908 +- 0.0148` (`0.9973`) | `0.5032 +- 0.0181` (`0.9961`) | `false` |
| `naive_neg_k8` | `0.7153 +- 0.0153` (`0.9986`) | `0.6990 +- 0.0269` (`0.9956`) | `0.6986 +- 0.0282` (`0.9951`) | `false` (super-`sqrt(r)` blowup) |
| `canon_dp_orbit2` | `0.4525 +- 0.0112` (`0.9982`) | `0.4953 +- 0.0085` (`0.9991`) | `0.4882 +- 0.0108` (`0.9985`) | `false` |
| `canon_dp_orbit4` | — | `0.4773 +- 0.0045` (`0.9997`) | — | `false` |
| `canon_dp_orbit6` | — | — | `0.4710 +- 0.0021` (`0.9999`) | `false` |

Every cycle-free arm scales as `Theta(sqrt(r))` (`R^2 >= 0.9927`), while `naive_neg_k8` scales near `r^{0.70-0.72}` `[pcc:unverified]`.

## Lean 4 formalization, Otto lab audit, and claim limits

- **Core Lean 4 (`lean/OrbitCanonical.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`) `[pcc:unverified]`. Proves `j0_beta_on_curve`, `j0_phi6_on_curve`, `j0_fast_third_x` (`beta^2 x = -x - beta x`), `phi6Coord_pow6_id`, `j1728_iota_on_curve`, `phi4Coord_pow4_id`, `orbit_collision_scalar_zero` (`(a_1 - lam^e a_2) + d (b_1 - lam^e b_2) = 0`), `orbit_collision_recovers_d`, and the same-partition `2`-, `3`-, and `4`-cycle identities `fruitless_same_step_{two,three,four}_cycle` `[pcc:unverified]`.
- **Otto harness (`otto_lab/`):** Hypothesis `e38ded1bfebd` (`160 / 160` preregistered runs + `160 / 160` validator replay with `0` mismatches, decision `f8dc83b0c55d`, distilled fact `5f5bb6b9dfe5`) is **`corroborated`** (`canon_orbit2` `-258,102 ppm`, `canon_orbit6` `-582,462 ppm` on `s_dp_milli` and `-544,088 ppm` on `s_fops_milli`, A/A `-10,572 ppm`, `naive_neg_k8` `+5,418,017 ppm`); `otto audit` passes (`165` entries, chain intact) `[pcc:unverified]`. Pooled A/A ratio across the six `k in {26, 28}` cells is `0.9714` (`-2.86%`; per-cell `N = 16` draws span `0.8327-1.2037` from Rayleigh collision variance, one `N = 16` cell `1.2037` exceeding P4's `1.15` single-cell band while pooled drift is `2.86%`) `[pcc:unverified]`.
- **Claim ceiling:** Automorphism-orbit Pollard rho reduces only the constant factor by `1 / sqrt(2m)` (`<= sqrt(6) = 2.449x` on `j = 0`), preserving asymptotic `Theta(sqrt(r))` group complexity. All measurements are on public synthetic curves (`k <= 28`); no `PCC-*` identifier is minted.
