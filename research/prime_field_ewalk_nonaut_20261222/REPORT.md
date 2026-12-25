# Experiment Report: EWALK-NONAUT-EQUIV-20261222

**Lead:** `LEAD-RHO-non-automorphism-equivalence` / `H-EWALK-29cb90`
**Branch:** `research/prime-ewalk-nonaut-20261222`
**Measurement Commit:** `f1fb2d585c` (`commit_dirty: false`)
**Verdict:** **Obstruction confirmed** (pre-registered falsifier NOT triggered) `[pcc:unverified]`

## 1. Executive Summary

Walking Pollard rho on equivalence classes `{[h] P : h in H}` for
non-automorphism subgroups `H subset (Z/N)^*` (`|H| > 6`) reduces group steps
as expected, but fails to reduce total charged `F_p` work and admits no
low-degree coordinate invariant `[pcc:unverified]`:

- **Part A (Charged Per-Step Canonicalisation):** `0 / 3` primes with
  `p >= 4099` beat `cyclefree_pollard_rho` in mean total charged `F_p` ops for
  any `|H| > 6` `[pcc:unverified]`. At `h = 48`, charged `F_p` ops are
  `48.49x` worse at `p = 4099`, `82.83x` worse at `p = 16411`, and `74.59x`
  worse at `p = 65537` `[pcc:unverified]`. By contrast, the `j = 0`
  `Aut(E) = mu_6` positive control (where `x -> beta x` costs only `2` `F_p`
  muls) achieves `0.487x–0.554x` total charged ops `[pcc:unverified]`.
- **Part B (Low-Degree `H`-Invariant Coordinate Search):** `0 / 3` primes with
  `p >= 4099` exhibit `H`-orbit variance ratio `< 0.50` for any tested
  non-constant polynomial (`d in {1, 2, 3, 4, 8}`) or shifted Legendre function
  on any `|H| > 6` `[pcc:unverified]`. Every non-automorphism subgroup `h >= 3`
  has exact `F_p` nullspace dimension `0` for `d <= 8`, and minimum variance
  ratio `0.806` across all families (`>= 0.892` for `p >= 4099`), matching the
  uniform permutation null (`0.938–1.123`) `[pcc:unverified]`. Positive controls
  recover `f(x) = x^3` on `j = 0` (`mu_6`) and `f(x) = x^2` on `j = 1728`
  (`mu_4`) with exact variance ratio `0.0000` `[pcc:unverified]`.
- **Lean 4 Proofs (`lean/NonAutQuotient.lean`, `leanprover/lean4:v4.34.1`):**
  Zero `sorry`, standard axioms only (`[propext, Quot.sound]`). Proves `[pcc:unverified]` that
  charging `c_h >= h` field ops per step forces squared work
  `c_h^2 * N / h >= h * N >= N` (strictly worse than `sqrt(N)` for all
  `h > 1`), and that any non-constant `H`-invariant polynomial over orbits of
  size `>= |H| / 2` satisfies `deg(f) >= |H| / 2` (so `deg(f) > 8` whenever
  `|H| >= 18`).

## 2. Part A: Charged `F_p` Cost vs `cyclefree_pollard_rho`

Mean over `32` paired deterministic seeds per cell (`SEEDS.json`), exact
counted `F_p` adds + muls + sqrs + invs `[pcc:unverified]`:

| `p` | `h` | `-1 in H` | Steps (cand / base) | Step ratio | Charged ops (cand / base) | Ops ratio | Ops / step |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1009 | 2 | yes | 33.0 / 53.2 | 0.619x | 349.4 / 532.3 | 0.66x | 10.6 |
| 1009 | 3 | no | 30.6 / 53.2 | 0.575x | 10437.2 / 532.3 | 19.61x | 341.2 |
| 1009 | 6 | yes | 22.8 / 53.2 | 0.429x | 7811.8 / 532.3 | 14.68x | 342.4 |
| 1009 | 9 | no | 17.0 / 53.2 | 0.319x | 23654.8 / 532.3 | 44.44x | 1394.0 |
| 1009 | 12 | yes | 17.4 / 53.2 | 0.328x | 13369.8 / 532.3 | 25.12x | 766.7 |
| 1009 | 24 | yes | 13.7 / 53.2 | 0.258x | 22082.5 / 532.3 | 41.49x | 1609.7 |
| 1009 | 48 | yes | 8.9 / 53.2 | 0.167x | 28518.4 / 532.3 | 53.58x | 3213.3 |
| 4099 | 2 | yes | 33.1 / 139.1 | 0.238x | 351.9 / 1389.7 | 0.25x | 10.6 |
| 4099 | 3 | no | 77.9 / 139.1 | 0.560x | 27065.6 / 1389.7 | 19.48x | 347.3 |
| 4099 | 6 | yes | 32.1 / 139.1 | 0.231x | 11934.7 / 1389.7 | 8.59x | 371.5 |
| 4099 | 12 | yes | 29.7 / 139.1 | 0.214x | 25952.8 / 1389.7 | 18.68x | 873.3 |
| 4099 | 16 | yes | 28.2 / 139.1 | 0.203x | 35064.3 / 1389.7 | 25.23x | 1242.6 |
| 4099 | 24 | yes | 27.4 / 139.1 | 0.197x | 53492.7 / 1389.7 | 38.49x | 1951.8 |
| 4099 | 48 | yes | 16.6 / 139.1 | 0.120x | 67387.0 / 1389.7 | 48.49x | 4053.4 |
| 16411 | 2 | yes | 53.3 / 239.1 | 0.223x | 566.7 / 2390.9 | 0.24x | 10.6 |
| 16411 | 3 | no | 136.5 / 239.1 | 0.571x | 65302.5 / 2390.9 | 27.31x | 478.4 |
| 16411 | 6 | yes | 61.1 / 239.1 | 0.256x | 26883.7 / 2390.9 | 11.24x | 439.8 |
| 16411 | 12 | yes | 54.5 / 239.1 | 0.228x | 51228.4 / 2390.9 | 21.43x | 940.0 |
| 16411 | 24 | yes | 37.5 / 239.1 | 0.157x | 81748.4 / 2390.9 | 34.19x | 2180.0 |
| 16411 | 48 | yes | 42.9 / 239.1 | 0.179x | 198046.0 / 2390.9 | 82.83x | 4615.8 |
| 65537 | 2 | yes | 41.5 / 517.7 | 0.080x | 442.0 / 5177.2 | 0.09x | 10.7 |
| 65537 | 3 | no | 274.8 / 517.7 | 0.531x | 145359.7 / 5177.2 | 28.08x | 528.9 |
| 65537 | 6 | yes | 110.6 / 517.7 | 0.214x | 48526.1 / 5177.2 | 9.37x | 438.8 |
| 65537 | 12 | yes | 89.2 / 517.7 | 0.172x | 106917.5 / 5177.2 | 20.65x | 1198.4 |
| 65537 | 24 | yes | 92.3 / 517.7 | 0.178x | 255990.6 / 5177.2 | 49.45x | 2772.1 |
| 65537 | 40 | yes | 88.5 / 517.7 | 0.171x | 411186.4 / 5177.2 | 79.42x | 4644.5 |
| 65537 | 48 | yes | 69.6 / 517.7 | 0.134x | 386162.3 / 5177.2 | 74.59x | 5546.3 |

*Note on `h = 2`:* On `h = 2` (negation `{-1, +1}`), Brent cycle detection on
the unmitigated `x`-only r-adding walk enters short fruitless negation cycles
at high primes (`0.080x` steps at `p = 65537`), which is a known artifact of
negation-map walks rather than an extra DLP speedup `[pcc:unverified]`.

*Note on `p = 1009`:* The curve `(a=1, b=79)` has prime order `N = p = 1009`
(anomalous), the only prime order in the Hasse interval with `48 | (N - 1)`.
All `p >= 4099` curves are ordinary and non-anomalous `[pcc:unverified]`.

### Automorphism Positive Controls

| `p` | `j` | Subgroup `r` | `|Aut(E)|` | Step ratio | Ops ratio | Exact invariant VR | Nullspace dims `(d=1,2,3,4,8)` | Null perm VR |
|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 1009 | 0 | 967 | 6 | 0.395x | 0.500x | 0.0000 | `0, 0, 1, 1, 2` | 1.0144 |
| 4099 | 0 | 577 | 6 | 0.439x | 0.554x | 0.0000 | `0, 0, 1, 1, 2` | 0.9995 |
| 16411 | 0 | 271 | 6 | 0.388x | 0.487x | 0.0000 | `0, 0, 1, 1, 2` | 1.0079 |
| 65537 | 1728 | 1321 | 4 | 0.919x | 1.075x | 0.0000 | `0, 1, 1, 2, 4` | 1.0337 |

## 3. Part B: Low-Degree `H`-Invariant Coordinate Function Search

Across all `23` non-automorphism cells with `h >= 3` (`4` primes)
`[pcc:unverified]`:

- Exact `F_p` linear invariance nullspace dimension is `0` for every degree
  `d in {1, 2, 3, 4, 8}` in `23 / 23` cells `[pcc:unverified]`.
- Monomial `x^k` (`k in {1, 2, 3, 4, 8}`) minimum variance ratio ranges over
  `0.923–1.003` `[pcc:unverified]`.
- Random degree-`d` polynomial minimum variance ratio ranges over
  `0.806–0.992` (`>= 0.892` for all `p >= 4099`) `[pcc:unverified]`.
- Shifted Legendre bit minimum variance ratio ranges over `0.912–0.999`
  `[pcc:unverified]`.
- Uniform random permutation null ranges over `0.938–1.123` `[pcc:unverified]`.

Note: At `h = 2` (negation), `x([-1] P) = x(P)` makes every polynomial in `x`
trivially invariant (`orbit size = 1` in `x`-coordinate).

## 4. Falsifier Verdict

Pre-registered falsifier: either any non-automorphism `H` (`|H| > 6`) beats
`cyclefree_pollard_rho` in mean total charged `F_p` ops on `>= 2` primes
`p >= 4099`, OR any tested function has `H`-orbit variance ratio `< 0.50` on
`>= 2` primes `p >= 4099`.

- Part A count (`p >= 4099`, `|H| > 6`, `ops_ratio < 1.0`): `0`
  `[pcc:unverified]`.
- Part B count (`p >= 4099`, `|H| > 6`, `min_overall_vr < 0.50`): `0`
  `[pcc:unverified]`.
- **Verdict:** **Obstruction confirmed** `[pcc:unverified]` (falsifier NOT triggered)
  `[pcc:unverified]`.

## 5. Artifacts & Verification

- Raw measurements: `results.json` (benchrec record
  `benchmarks/records/20261222T0701Z-ewalk-nonaut-equiv.json`,
  `commit_dirty: false`)
- Zero-dep Rust harness: `native/src/main.rs` (`#![forbid(unsafe_code)]`,
  `4 / 4` release unit tests pass, `clippy -D warnings` clean)
- Zero-dep Lean 4 proof: `lean/NonAutQuotient.lean` (`leanprover/lean4:v4.34.1`,
  `0 sorry`, axioms recorded in `lean/axioms.txt`)
- Otto lab audit: `otto_lab/` (`otto audit --reverify` exit `0`)
