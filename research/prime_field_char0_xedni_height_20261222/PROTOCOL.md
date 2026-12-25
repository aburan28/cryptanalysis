# Protocol: CHAR0-XEDNI-HEIGHT-20261222

**Experiment ID:** `CHAR0-XEDNI-HEIGHT-20261222`
**Branch:** `research/prime-char0-xedni-height-20261222`
**Leads tested:** `LEAD-EXO-global-lift-height`, `LEAD-ICP-char0-lifting-xedni-smoothness`

## 1. Scientific Question

Does lifting a prime-field elliptic curve `E/F_p` and a factor base `{P_i}` to a small-coefficient characteristic-0 curve `E_tilde/Q` (either via LLL/short-vector congruence lifts or via prescribed small-height `Q`-models carrying small-height rational points) compress logarithmic naive/canonical height or yield excess mod-`p` relation smoothness over random `E(F_p)` points?

Or does the determinant/Minkowski height barrier force generic lift coefficients and lifted relation heights to grow with `p`, collapsing accidental smoothness to the random `O(p^{-1})` baseline?

## 2. Experimental Design

### 2.1 Prime Ladder
- `p in {1009, 4099, 16411, 65537}`
- `20` instances per prime per stratum (`80` instances per stratum, `240` stratum instances total plus controls).

### 2.2 Curve-Lift Strata
1. `small_coeff_q_lift`:
   - Curves `y^2 = x^3 + A x + B` over `Q` with `|A|, |B| <= 20` and discriminant `Delta = -16(4A^3 + 27B^2) != 0 (mod p)`.
   - Factor base `FB` of `M` distinct affine `Q`-rational points `(u/d^2, v/d^3)` with `|u| <= 40, 1 <= d <= 3`, filtered for good reduction at `p` (all denominators coprime to `p`).
   - Exact `Q`-rational collinearity is tested over `Q` (cross-multiplied exact integer arithmetic) for every `m = 3` mod-`p` relation.
2. `random_lll_lift`:
   - Generic prime-order curves `E/F_p : y^2 = x^3 + a x + b` generated deterministically from `SEEDS.json`.
   - Lifted via `3D` LLL lattice reduction on the congruence lattice `{(k_1 p, k_2 p, 0), (a, b, 1)}` (minimizing `max(|A|, |B|, |u|)` subject to `A == u*a (mod p)`, `B == u*b (mod p)` with determinant `p^2`, Minkowski scale `p^{2/3}`), alongside recording the direct `2D` centered lift `|A_0|, |B_0| <= p/2` (determinant `p^2`).
   - Factor base `FB` of `M` random points in `E(F_p)` lifted to centered integer representatives.
3. `generic_mod_p_null`:
   - Matched prime-order curves `E/F_p` with random factor-base points of the exact same cardinality `M`, with no characteristic-0 lift.

### 2.3 Measured Quantities
1. **Height metrics:**
   - Mean logarithmic coefficient height `log(max(|A|, |B|, 1))` for each lift stratum and fitted slope vs `log p`.
   - Mean logarithmic naive x-coordinate height `h(x(P)) = log(max(|num(x)|, |den(x)|))` of factor-base points and of `m = 2` sum points `P_i + P_j` (when computed in `E(Q)` for `small_coeff_q_lift`, or as integer representatives mod `p` for generic strata).
2. **Relation smoothness rates & excess ratio `kappa`:**
   - Exact `m = 2` hit rate: fraction of ordered pairs `(i, j)` (`i < j`) with `x(P_i + P_j)` or `x(P_i - P_j)` belonging to `{x(P_k) : P_k in FB}`.
   - Exact `m = 3` hit rate: fraction of unordered triples `(i, j, k)` (`i < j < k`) with `P_i + P_j + P_k = O` in `E(F_p)`.
   - Excess smoothness ratio `kappa = rate_lift / rate_null` computed separately for `m = 2` and `m = 3` at each prime.
3. **Global `Q`-integral relation fraction:**
   - Among `m = 3` mod-`p` collinear triples in `small_coeff_q_lift`, the fraction that are genuinely collinear in `E(Q)` (exact rational cross-multiplication test).
4. **Charged cost vs `cyclefree_pollard_rho`:**
   - Total charged `F_p` operations (LLL reduction + factor-base generation + `m = 2`/`m = 3` relation search + evaluation) vs theoretical expected `cyclefree_pollard_rho` cost `sqrt(pi * n / 2) * c_add` (`c_add = 12` `F_p` mul-equivalents per Jacobian/affine step proxy).

### 2.4 Controls
1. **Planted positive control:** `3` known collinear `Q`-rational points on a fixed small-height curve `y^2 = x^3 + A x + B` with denominators coprime to all `4` primes. Must reduce to exact mod-`p` collinearity on `4/4` (`100%`) primes.
2. **A/A replicate control:** Two independent seeded realizations of `generic_mod_p_null` at each prime, verifying `kappa_AA` stays near `1.0`.

## 3. Pre-Registered Falsifier

The null/obstruction hypothesis is **falsified** (indicating a viable char-0 lifting advantage) if **either**:
1. `random_lll_lift` achieves `kappa >= 2.0` excess relation smoothness over `generic_mod_p_null` (for `m = 2` or `m = 3`) across `>= 2` primes with `p >= 4099`; **OR**
2. `small_coeff_q_lift` achieves blind DLP total charged cost strictly below `cyclefree_pollard_rho` at `p >= 16411`.

## 4. Formal Verification & Provenance Rules
- All empirical numbers reported in `.md` files and PR text carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
- Zero-dependency Rust crate (`#![forbid(unsafe_code)]`, `cargo test --release`, `cargo clippy --all-targets -- -D warnings`).
- Zero-dependency Lean 4 package (`leanprover/lean4:v4.34.1`, no Mathlib, `0 sorry`, standard axioms only) proving:
  1. Determinant scaling for 2-parameter congruence lift lattices (`det = p^2`, Minkowski volume lower-bound consequence).
  2. Mod-`p` collinearity preservation for any `Q`-rational collinear triple with denominators coprime to `p`.
- Benchrec run recorded on clean git tree (`"commit_dirty": false`).
- Otto lab audited with `otto audit --reverify`.
