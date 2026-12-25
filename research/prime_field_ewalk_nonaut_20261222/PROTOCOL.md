# Protocol: EWALK-NONAUT-EQUIV-20261222

**Lead:** `LEAD-RHO-non-automorphism-equivalence` / `H-EWALK-29cb90`
**Branch:** `research/prime-ewalk-nonaut-20261222`
**Directory:** `research/prime_field_ewalk_nonaut_20261222/`

## 1. Scientific Question

Pollard rho on a prime-order elliptic curve `E(F_p)` of order `N` gains a
`sqrt(2)` speedup from negation `{-1, +1}` and a `sqrt(6)` speedup on `j = 0`
curves from the automorphism group `Aut(E) = mu_6` (and `sqrt(4)` on `j = 1728`
from `Aut(E) = mu_4`).

This experiment tests whether walking on equivalence classes
`{[h] P : h in H}` for a larger subgroup `H subset (Z/N)^*` (`|H| > 6`, up to
`h ~ N^{1/3}`) yields a `sqrt(|H|)` speedup, OR whether:

1. **Part A (Charged Per-Step Canonicalisation Walk):** Every naive
   canonicaliser computing `min_{h in H} x([h] P)` costs `Omega(|H|)` scalar
   multiplications per step, leaving total charged cost
   `Omega(sqrt(|H| * N)) >> sqrt(N)`, in contrast to `Aut(E)` where each
   orbit element is reached by a single `F_p` multiplication (`x -> beta * x`
   for `j = 0`, `x -> -x` for `j = 1728`).
2. **Part B (Low-Degree `H`-Invariant Coordinate Function Search):** Searching
   low-degree polynomial/rational coordinate functions `f(x)` of degree
   `d in {1, 2, 3, 4, 8}` and Legendre-bit signatures over `F_p` finds no
   non-constant `H`-invariant function `f(x([h] P)) = f(x(P))` for
   non-automorphism subgroups `|H| > 6`, compared with variance ratio `0.0000`
   on the `j = 0` (`f(x) = x^3`) and `j = 1728` (`f(x) = x^2`) positive controls
   and `~1.0000` on a uniform random null.

## 2. Curve Panel (`4` Primes `N < 2^{20}`)

Generic prime-order curves `y^2 = x^3 + a x + b` over `F_p` with `48 | (N - 1)`:

| `p` | `a` | `b` | `N = #E(F_p)` | `N - 1` factorisation | `h` near `N^{1/3}` | Notes |
|---:|---:|---:|---:|---|---:|---|
| 1009 | 1 | 79 | 1009 | `2^4 * 3^2 * 7` | 9 | Anomalous (`N == p`), only prime `N` in Hasse interval with `48 | N-1` |
| 4099 | 1 | 76 | 4177 | `2^4 * 3^2 * 29` | 16 | Ordinary, non-anomalous |
| 16411 | 1 | 36 | 16657 | `2^4 * 3 * 347` | 24 | Ordinary, non-anomalous |
| 65537 | 1 | 295 | 65521 | `2^4 * 3^2 * 5 * 7 * 13` | 40 | Ordinary, non-anomalous |

Positive-control automorphism curves:

| `p` | `j` | `a` | `b` | `#E(F_p)` | Prime subgroup `r` | `Aut(E)` | Exact invariant |
|---:|---:|---:|---:|---:|---:|---|---|
| 1009 | 0 | 0 | 11 | 967 | 967 | `mu_6` (`h = 6`) | `x -> beta x`, `f(x) = x^3` |
| 4099 | 0 | 0 | 32 | 4039 | 577 | `mu_6` (`h = 6`) | `x -> beta x`, `f(x) = x^3` |
| 16411 | 0 | 0 | 243 | 16531 | 271 | `mu_6` (`h = 6`) | `x -> beta x`, `f(x) = x^3` |
| 65537 | 1728 | 3 | 0 | 66050 | 1321 | `mu_4` (`h = 4`) | `x -> -x`, `f(x) = x^2` |

Note: `65537 ≡ 2 (mod 3)` has no ordinary `j = 0` curve with `mu_6` over
`F_65537`, so `j = 1728` (`mu_4`) serves as its automorphism positive control.

## 3. Experimental Arms

### Part A: Charged `H`-Orbit Canonicalisation Walk vs `cyclefree_pollard_rho`
For each generic curve (`p in {1009, 4099, 16411, 65537}`) and subgroup sizes
`h in {2, 3, 6, 12, 24, 48}` (plus `h_near_n13`), run paired deterministic
trials (32 seeds per cell, seed list frozen in `SEEDS.json`):
- **Baseline:** `cyclefree_pollard_rho` (negation-free standard 16-branch
  r-adding walk with Brent cycle detection, charging every exact `F_p` add,
  mul, sqr, and inv).
- **Candidate (`H`-orbit canonicalised rho):** Same 16-branch r-adding walk,
  followed by explicit canonicalisation `min_{h in H} x([h] P)` using the
  minimal double-and-add scalar multiplication schedule for each non-trivial
  `h in H \ {1}` (exploiting `x([-h] P) = x([h] P)` so `h/2 - 1` scalar muls
  when `-1 in H`), charging every exact `F_p` operation.
- **Positive control (`Aut(E)`):** On `j = 0` (`p in {1009, 4099, 16411}`),
  canonicalise `min(x, beta x, beta^2 x)` using only `2` `F_p` multiplications
  per step; on `j = 1728` (`p = 65537`), canonicalise `min(x, -x)` using `0`
  multiplications (one negation).

### Part B: Low-Degree `H`-Invariant Coordinate Function Search
For each generic curve, subgroup `H` of size `h in {2, 3, 6, 12, 24, 48}` and
`h_near_n13`, and function family:
- Polynomials `f(x) = sum_{k=0}^d c_k x^k` for degrees `d in {1, 2, 3, 4, 8}`:
  construct the exact linear invariance system
  `f(x([h] P)) - f(x(P)) = 0` over `F_p` for sampled non-identity `h in H`
  and compute the minimum achievable `H`-orbit variance ratio
  `Var(f | H-orbit) / Var(f)` across the monomial basis `{x, x^2, ..., x^8}`
  and deterministic random non-constant polynomials of degree `d`.
  Also compute the exact nullspace dimension of the invariance matrix over
  `F_p` on all non-zero points of `E(F_p)` (checking whether ANY non-constant
  polynomial of degree `<= d` is identically `H`-invariant!).
- Legendre-bit signature `chi(x) = legendre(x^3 + a x + b, p)` (always `1` on
  curve) and shifted Legendre bits `legendre(x + c, p)` for `c in {0, 1, 2, 3, 5, 7}`
  and `legendre(x^2 + 1, p)`: measure `H`-orbit variance ratio.
- **Positive control:** On `j = 0` (`p = 1009, 4099, 16411`), verify
  `Var(x^3 | mu_6-orbit) / Var(x^3) = 0.0000` and exact nullspace dim `>= 1` at
  `d = 3`. On `j = 1728` (`p = 65537`), verify `Var(x^2 | mu_4-orbit) / Var(x^2) = 0.0000`
  and exact nullspace dim `>= 1` at `d = 2`.
- **Uniform random null:** Permute orbit assignments uniformly at random to
  measure baseline variance ratio (`~1.0000`).

## 4. Pre-registered Falsifier

The obstruction hypothesis is **falsified** if EITHER:
1. Any non-automorphism subgroup `H` (`|H| > 6`) beats
   `cyclefree_pollard_rho` in mean total charged `F_p` ops across `>= 2` primes
   `p >= 4099`, OR
2. Any non-constant polynomial (`d in {1, 2, 3, 4, 8}`) or Legendre-bit
   coordinate function exhibits `H`-orbit variance ratio `< 0.50` across
   `>= 2` primes `p >= 4099` for a non-automorphism subgroup `H` (`|H| > 6`).

## 5. Formalisation & Evidence Rules

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, passing
  `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) in
  `lean/NonAutQuotient.lean`, `0 sorry`, standard axioms only, proving:
  1. **Charged work lower bound:** if an `H`-quotient step charges `c_h >= h`
     field ops, then `c_h * sqrt(N / h) >= sqrt(h * N) >= sqrt(N)` (strictly
     worse than `sqrt(N)` for all `h > 1`).
  2. **Invariant polynomial degree lower bound:** any non-constant polynomial
     `f(x)` invariant under `[h]` for a subgroup `H` whose action on `x`
     produces orbits of size `>= |H| / 2` satisfies `deg(f) >= |H| / 2`.
- Every empirical number/claim in `.md` files and PR body carries
  `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- Closed `benchrec.py` record (`measured`, `commit_dirty: false`) and
  `otto audit --reverify` exit `0`.
