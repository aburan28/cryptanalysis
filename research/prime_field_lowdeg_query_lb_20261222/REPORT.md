# Report: LOWDEG-QUERY-LOWER-BOUND-20261222

**Experiment ID:** `LOWDEG-QUERY-LOWER-BOUND-20261222`
**Branch:** `research/prime-lowdeg-query-lb-20261222`
**Verdict:** **NOT FALSIFIED** — both pre-registered falsifiers (`F1`, `F2`) remain false across all four ordinary prime-order curves `[pcc:unverified]`.

## 1. Summary

We extend the generic group model (GGM) to allow degree-`D` polynomial coordinate tests over `F_p` and small-height integer/lattice queries on four ordinary prime-order short Weierstrass curves (`p in {101, 257, 509, 1009}`, `r != p`) plus one anomalous control (`r = p = 257`), compared against a generic `Z/rZ` permutation null and planted low-degree/linear controls `[pcc:unverified]`.

Every measured curve reaches exact algebraic saturation `[pcc:unverified]`:
- **Bivariate Weierstrass interpolation (`d_RR`):** exact saturation `d_RR = r` for `k`, `k mod 2`, `k mod 3`, `1_{k < r/2}`, and the permutation null across all 5 curves (`F1 = false`) `[pcc:unverified]`.
- **Univariate `x`-only interpolation & annihilators:** exact saturation `deg = m - 1` on the `m = (r - 1) / 2` distinct `x`-coordinates and `0` nonzero annihilators of Weierstrass degree `D = 1..16` across all 5 curves `[pcc:unverified]`.
- **Random `k`-query monomial trace rank (`D in {1, 2, 4, 8}`, `30` trials):** exact `0.00` rank deficiency on all 5 curves, permutation nulls, and curve-only bases (`F2 = false`, `0/4` primes), while the planted low-degree control triggers with exact rank deficiency `1, 1, 9, 49` `[pcc:unverified]`.
- **Lattice short-vector leakage (`100` samples, 2D Gauss & 3D LLL):** curve normalized norms are indistinguishable from the permutation null (`|z_2D| <= 2.82`, `|z_3D| <= 2.12`), while the planted `x = k` control yields `z_2D` in `[-27.31, -21.98]` and `z_3D` in `[-25.37, -21.66]` `[pcc:unverified]`.

## 2. Bivariate and Univariate Interpolation Degrees

All results verified by exact round-trip evaluation on every affine point `P_k = kG` (`k = 1..r-1`) `[pcc:unverified]`.

| Curve | `p` | `r` | Type | `G` | `d_RR(k)` | `d_RR(k mod 2)` | `d_RR(k mod 3)` | `d_RR(half)` | `d_RR(null)` | `deg_A(k)` | `deg_uni / (m-1)` | `max annih (D=1..16)` |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| `ord-101` | 101 | 109 | ordinary | `(2, 37)` | 109 | 109 | 109 | 109 | 109 | 0 | 53/54 | 0 |
| `ord-257` | 257 | 281 | ordinary | `(1, 3)` | 281 | 281 | 281 | 281 | 281 | 0 | 139/140 | 0 |
| `ord-509` | 509 | 503 | ordinary | `(0, 148)` | 503 | 503 | 503 | 503 | 503 | 0 | 250/251 | 0 |
| `ord-1009` | 1009 | 1013 | ordinary | `(0, 425)` | 1013 | 1013 | 1013 | 1013 | 1013 | 0 | 505/506 | 0 |
| `anom-257` | 257 | 257 | anomalous | `(0, 108)` | 257 | 257 | 257 | 257 | 257 | -1 | 127/128 | 0 |

Two exact structural symmetries predicted in `PREDICTIONS.md` appear directly `[pcc:unverified]`:
- For `k mod p` on all ordinary curves (`r != p`), `k + (r - k) = r mod p` is constant, so the even part `A(x)` has degree `0` while `B(x)` saturates at `deg_B = (r - 3) / 2`, giving `d_RR = 2 * deg_B + 3 = r` `[pcc:unverified]`.
- On the anomalous control (`r = p = 257`), `r = 0 mod p` forces `A(x) = 0` identically (`deg_A = -1`), yet `d_RR = 257` over `F_p`, confirming Smart's linear attack relies on the `p`-adic lift rather than a low-degree `F_p` polynomial `[pcc:unverified]`.

For `k mod 3`, `ord-101` (`109 = 1 mod 3`) has `deg_A = 53` and `nnz = 107`, whereas the four curves with `r = 2 mod 3` (`281, 503, 1013, 257`) have `deg_A = 0` because `k mod 3 + (r - k) mod 3 = 2` identically `[pcc:unverified]`.

## 3. Monomial Linear-Independence Rank Along Random `k`-Query Traces

Joint curve-reduced monomials `x^i y^j k^l` (`j in {0, 1}`, `i + j + l <= D`) were evaluated along `30` random scalar traces of length `T = min(r - 1, max(64, 2 * ncols))` `[pcc:unverified]`.

On all five curves, every degree `D in {1, 2, 4, 8}` yielded exact `0.00` rank deficiency on the curve trace, the `Z/rZ` permutation null, and the curve-only basis (`z = 0.00`) `[pcc:unverified]`. The planted control (`k = x` for `D = 1`, `k = x^2 + 3x + 1` for `D >= 2`) fired on every curve with exact rank deficiency:

| `D` | `ncols` | `rows` (`ord-101` / others) | `curve_def` | `null_def` | `z` | `curve_only_def` | `planted_def` |
|---:|---:|---|---:|---:|---:|---:|---:|
| 1 | 4 | 64 / 64 | 0.00 | 0.00 | 0.00 | 0.00 | 1 |
| 2 | 9 | 64 / 64 | 0.00 | 0.00 | 0.00 | 0.00 | 1 |
| 4 | 25 | 64 / 64 | 0.00 | 0.00 | 0.00 | 0.00 | 9 |
| 8 | 81 | 108 / 162 | 0.00 | 0.00 | 0.00 | 0.00 | 49 |

## 4. Coordinate-Lattice Short-Vector Leakage (100 Samples)

Exact 2D Gauss reduction on `L_2(x, k) = {(u, v) : u*x + v*k = 0 (mod p)}` (normalized by `sqrt(p)`) and exact 3D LLL reduction (`delta = 0.99`, small-box enumeration in `[-2, 2]^3`) on `L_3(x, y, k) = {(u, v, w) : u*x + v*y + w*k = 0 (mod p)}` (normalized by `p^(1/3)`) `[pcc:unverified]`:

| Curve | 2D curve | 2D null | 2D `z` | 2D planted | 2D `z_planted` | 3D curve | 3D null | 3D `z` | 3D planted | 3D `z_planted` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ord-101` | 0.6868 | 0.7089 | -0.93 | 0.1407 | -23.70 | 0.7043 | 0.6867 | +0.99 | 0.3037 | -21.66 |
| `ord-257` | 0.6528 | 0.7178 | -2.82 | 0.0882 | -27.31 | 0.6608 | 0.6863 | -1.28 | 0.2224 | -23.25 |
| `ord-509` | 0.6804 | 0.6928 | -0.50 | 0.0627 | -25.15 | 0.6532 | 0.6798 | -1.28 | 0.1771 | -24.20 |
| `ord-1009` | 0.6767 | 0.6720 | +0.19 | 0.0444 | -25.75 | 0.6603 | 0.6810 | -0.97 | 0.1406 | -25.37 |
| `anom-257` | 0.6884 | 0.6652 | +0.88 | 0.0877 | -21.98 | 0.6508 | 0.6957 | -2.12 | 0.2211 | -22.40 |

All ordinary and anomalous curves sit inside `|z| < 3.0` of the permutation null, confirming zero detectable short-vector leakage in `(x, y, k)` over `F_p` `[pcc:unverified]`.

## 5. Formal Verification & Engineering Discipline

- **Lean 4 (`lean/LowDegQueryLB.lean`, `leanprover/lean4:v4.34.1`, zero Mathlib):** proves `poly_zero_of_many_roots`, `poly_eq_const_of_many_eq`, and `lagrange_uniqueness` over any `SimpleField` with `0 sorry` and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
- **Rust (`native/src/main.rs`, zero deps, `#![forbid(unsafe_code)]`):** `5/5` unit tests pass under `cargo test --release`; `cargo clippy --all-targets -- -D warnings` exits `0`.
- **Benchrec & Otto:** measured cleanly on commit `9efe972905` (`commit_dirty: false`) and audited via `otto audit --reverify`.
- **Limitations:** toy curve primes (`p <= 1009`) only; this establishes finite-field algebraic/lattice obstruction matching Lange–Winterhof saturation and does not rule out sub-generic attacks that exploit non-`F_p` structure (such as `p`-adic lifts on anomalous curves or Weil/Tate pairings on low-embedding-degree curves) `[pcc:unverified]`.

![Summary chart](REPORT.svg)
