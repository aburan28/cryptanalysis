# MOON-8: Unsupervised `U^2`-Energy Spectral Maximisation in Learned Coordinate Feature Spans

- **Study ID:** `MOON-8-20261220`
- **Branch:** `research/prime-moon8-u2-learning-20261220`
- **Bench record:** `benchmarks/records/20261221T0550Z-moon8-u2-learning.json`
- **Standing:** Public synthetic toy curves (`p in {65537, 262147}`). Every empirical number and claim carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted (no coordinate-input ECDLP solver is built).

## 1. Executive Summary

We tested whether label-free spectral maximisation of the sumset feature moment operator `M(V)` and the `U^2` additive-energy Gram operator `E_2(V)` over four coordinate feature spans (`bits`, `grid`, `legendre`, `combined`) separates the negation-closed `x`-interval factor base `V` (`|V| ~ r^beta`, `beta in {0.3, 0.5}`) from `40` size-matched random negation-closed subsets on ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` (`p in {65537, 262147}`, `j != 0, 1728`, `r = #E(F_p)` prime, `r != p`) `[pcc:unverified]`.

- **Falsifier (`|z| >= 3` on both primes for any span): DID NOT FIRE (`falsifier_fired: false`)** `[pcc:unverified]`.
- **Closure verdict:** No excess `U^2` spectral signal is detected on the `x`-interval factor base `V` in any feature span, consistent with the flat `U^2` result of `#2796` `[pcc:unverified]`.
- **P1 (`|z| < 3` in all `16` cells):** Holds in **`16/16`** cells for `M` (`max |z_M| = 2.4036`) and **`15/16`** cells for `E_2` (`max |z_E2| = 3.1798`). The single boundary excursion occurs in `(p = 262147, beta = 0.5, span = combined)` at `z_E2 = -3.1798` (`p_emp = 0.0488`, `2/41` two-sided) in the **negative** (slightly lower additive-energy) direction (`lambda_e2_v = 6.0854` vs null mean `6.1890`); the matched `p = 65537` cell sits at `z_E2 = -2.0622` (`p_emp = 0.0732`) and all `beta = 0.3` cells sit within `|z_E2| <= 2.0194` `[pcc:unverified]`.
- **P2 (planted positive control `z_E2 >= 5` in `16/16` cells): PASSES (`16/16`)** with **`min z_E2 = +130.35`** (range `+130.35` to `+26,216.64`), confirming overwhelming spectral power when genuine additive structure exists in `log_G(V)` `[pcc:unverified]`.
- **P3 (A/A negative control `|z_E2| < 3` in `>= 15/16` cells): PASSES (`16/16`)** with `0` excursions (`max |z_E2(R_aa)| = 1.7011`, `max |z_M(R_aa)| = 1.7812`) `[pcc:unverified]`.
- **Otto Harness Audit:** `otto_lab/` (`85` ledger entries, two preregistered hypotheses at `beta = 0.5, combined` on `p = 65537` and `p = 262147`, `40/40` runs each, both controls passing, both judged `refuted` with `-2.4%` and `-1.8%` median `lambda_e2_ppm` effects vs null); `otto audit` passes with chain intact and every decision re-derived `[pcc:unverified]`.
- **Core Lean 4 (`lean/U2Energy.lean`):** Compiles cleanly on `leanprover/lean4:v4.34.1` with zero external dependencies, `0 sorry`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## 2. Curves, Operators, and Cost Accounting

Deterministic curve selection (`PROTOCOL.md`, frozen in commit `d931d976cc` before coding) chose:

| Prime `p` | Curve `y^2 = x^3 + 3x + b` | Prime order `r` | `j`-invariant | `bits` dim | `combined` dim |
|---:|---|---:|---:|---:|---:|
| `65537` | `y^2 = x^3 + 3x + 73` | `65983` | `23252` | `16` | `48` |
| `262147` | `y^2 = x^3 + 3x + 16` | `262027` | `185546` | `18` | `50` |

All feature coordinates (`bits`, `4x4` `grid`, `16` `legendre` shifts `chi(x + c)`, and `combined`) are centered and standardized by their exact whole-curve mean and standard deviation over `E(F_p) \ {O}` (strictly label-free). Operators `M(U) = (1 / N_aff) sum c_S tilde_phi(S) tilde_phi(S)^T` and `E_2(U) = (1 / N_aff) sum c_S^2 tilde_phi(S) tilde_phi(S)^T` are accumulated over all `N_aff = m(m - 1)` affine pairwise sums `S = P + Q` (`P, Q in U`, `S != O`).

Total single-threaded Rust cost across the full 16-cell suite (`42` subsets per `(p, beta)`, `336` spectral extractions): **`7,118,338`** group operations, **`21,373,027`** field multiplications, **`7,100,317`** field inversions, wall time **`2.57 s`** `[pcc:unverified]`.

## 3. Full 16-Cell Spectral Results (`[pcc:unverified]`)

| `p` | `beta` | `m` | Span | `lambda_E2(V)` | Null `E_2` (`mean +- sd`) | `z_E2` | `p_emp` | `z_M` | Planted `z_E2` | A/A `z_E2` |
|---:|---:|---:|---|---:|---|---:|---:|---:|---:|---:|
| `65537` | `0.3` | `28` | `bits` | `3.0577` | `3.0462 +- 0.2137` | `+0.05` | `0.976` | `+0.44` | `+249.14` | `-0.38` |
| `65537` | `0.3` | `28` | `grid` | `2.4083` | `2.7121 +- 0.2339` | `-1.30` | `0.195` | `-1.42` | `+130.35` | `+0.19` |
| `65537` | `0.3` | `28` | `legendre` | `2.7636` | `3.0447 +- 0.1392` | `-2.02` | `0.073` | `-2.40` | `+383.27` | `+0.39` |
| `65537` | `0.3` | `28` | `combined` | `4.8106` | `5.0305 +- 0.2667` | `-0.82` | `0.220` | `-0.98` | `+367.40` | `-0.76` |
| `65537` | `0.5` | `256` | `bits` | `3.1787` | `3.2168 +- 0.0468` | `-0.81` | `0.488` | `-0.44` | `+5982.98` | `-1.70` |
| `65537` | `0.5` | `256` | `grid` | `3.2123` | `3.3001 +- 0.0657` | `-1.34` | `0.146` | `+1.22` | `+3211.48` | `-0.53` |
| `65537` | `0.5` | `256` | `legendre` | `3.2004` | `3.2052 +- 0.0425` | `-0.11` | `0.927` | `+1.02` | `+6567.14` | `-1.42` |
| `65537` | `0.5` | `256` | `combined` | `6.0660` | `6.2157 +- 0.0726` | `-2.06` | `0.073` | `+0.72` | `+6141.20` | `-0.80` |
| `262147` | `0.3` | `42` | `bits` | `2.8239` | `2.7547 +- 0.1070` | `+0.65` | `0.512` | `+0.70` | `+716.70` | `+0.14` |
| `262147` | `0.3` | `42` | `grid` | `2.5870` | `2.4858 +- 0.1363` | `+0.74` | `0.463` | `+0.47` | `+242.61` | `+0.36` |
| `262147` | `0.3` | `42` | `legendre` | `2.7038` | `2.6853 +- 0.0764` | `+0.24` | `0.756` | `-0.38` | `+890.69` | `-0.06` |
| `262147` | `0.3` | `42` | `combined` | `4.6921` | `4.6072 +- 0.1310` | `+0.65` | `0.463` | `-0.22` | `+897.07` | `-0.50` |
| `262147` | `0.5` | `512` | `bits` | `3.0812` | `3.1164 +- 0.0208` | `-1.69` | `0.122` | `-0.45` | `+24124.16` | `+0.60` |
| `262147` | `0.5` | `512` | `grid` | `3.2490` | `3.2494 +- 0.0269` | `-0.01` | `1.000` | `+0.41` | `+16878.85` | `-0.98` |
| `262147` | `0.5` | `512` | `legendre` | `3.0891` | `3.1105 +- 0.0228` | `-0.94` | `0.268` | `+0.02` | `+19850.33` | `-0.00` |
| `262147` | `0.5` | `512` | `combined` | `6.0854` | `6.1890 +- 0.0326` | `-3.18` | `0.049` | `-1.07` | `+26216.64` | `-0.87` |

Raw additive energy `E_+(V) = sum_{S != O} c_S^2` is likewise indistinguishable from random negation-closed subsets: `z = -0.55` (`p = 65537, beta = 0.3`), `-1.82` (`p = 65537, beta = 0.5`), `+1.46` (`p = 262147, beta = 0.3`), and `-1.49` (`p = 262147, beta = 0.5`), whereas the planted arithmetic progression reaches `+504.8` to `+25,148.0` sigma `[pcc:unverified]`.

## 4. Formal Verification (`lean/U2Energy.lean`)

`lean/U2Energy.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`) formally establishes the exact finite-dimensional spectral quadratic-form identities underlying `M` and `E_2`:
- `quadForm_eq_normSq_matVec`: `v^T (A^T A) v = ||A v||^2`.
- `quadForm_nonneg`: `0 <= v^T (A^T A) v`.
- `quadForm_smul` and `quadForm_smul_mono`: `(c v)^T (A^T A) (c v) = c^2 * (v^T (A^T A) v)` and monotonicity `c1^2 <= c2^2 -> Q(c1 v) <= Q(c2 v)`.
- `rayleigh_scale_invariant`: `Q(c v) * ||v||^2 = Q(v) * ||c v||^2`.

Axiom check confirms only `[propext, Quot.sound]` `[pcc:unverified]`.

## 5. Limits and Scope

- Tested on two ordinary prime-order toy curves (`17` and `19` bits) at `beta in {0.3, 0.5}` with `40` nulls per cell; no claim is made about cryptographic-size curves or higher-order Gowers norms `U^k` (`k >= 3`) `[pcc:unverified]`.
- The single negative-direction excursion `z_E2 = -3.18` (`p_emp = 0.049`) at `(262147, 0.5, combined)` tracks a `-1.49 sigma` fluctuation in raw additive energy `E_+(V)` and does not replicate at `|z| >= 3` on `p = 65537` (`z_E2 = -2.06`, `p_emp = 0.073`) or in `M` (`z_M = -1.07`) `[pcc:unverified]`.
