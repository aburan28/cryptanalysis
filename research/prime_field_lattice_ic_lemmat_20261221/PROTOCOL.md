# Protocol: LATTICE-IC-LEMMA-T-20261221

## Study Identifier
- **Study ID:** `LATTICE-IC-LEMMA-T-20261221`
- **Lead:** `LEAD-ICP-lattice-ic-relation-construction`
- **Directory:** `research/prime_field_lattice_ic_lemmat_20261221/`
- **Status:** Frozen before implementation (Commit 1)

## Scientific Question
On prime cyclic subgroups of elliptic curves over `F_p` for `p in {43, 97, 101}` (plus scaling rungs `p in {1009, 4099, 16411, 65537}` and a rank-2 non-cyclic negative control `E(F_{25}) ~= Z/d_1 x Z/d_2` with `d_1 > 1`):

1. **Lemma T (Target-Free Relation-Source Cost Floor):** Does every target-free relation source over a factor base `F` of size `B` obey the formal connection floors `4 * r <= (B + T)^2` (for `r <= B * T`) and `C^3 >= r^2` (for `C = B^2 + T`, `r <= B * T`) when connecting an independent target `Q` via `Q + [a]G in <F>_m`?
2. **Concrete Relation Constructors (`F_{43}, F_{97}, F_{101}`):** Does a certified `2D`/`3D` Gauss/LLL short-vector relation constructor (`gauss_lll_sv`) or a Newton-shift perturbation constructor (`newton_shift`) produce higher independent-relation density per charged `F_p` op than matched factor-base decomposition (`native_s3_pure_ic`)?
3. **Full Cold DLP Scaling (`p in {1009, 4099, 16411, 65537}`):** Does either `gauss_lll_sv` or `newton_shift` beat `cyclefree_pollard_rho` in full cold DLP ops (setup + relation collection + LLL/Newton work + LA + target descent)?
4. **Rank-2 Negative Control (`E(F_{25})`):** When `E(F_{25})` is non-cyclic (`Z/d_1 x Z/d_2`, `d_1 > 1`), does scalar-log projection fail and does the pipeline's cycle-order / rank-2 gate reject every non-cyclic instance with `0` false solves?

## Fixed Curve & Subgroup Selection Rules
- **Core prime fields:** `p in {43, 97, 101}`. Deterministic scan over Weierstrass curves `y^2 = x^3 + ax + b` with `a, b in F_p`, `4a^3 + 27b^2 != 0 (mod p)`, selecting the first curve per prime with prime order `r = |E(F_p)|` and deterministic generator `G`.
- **Scaling prime fields:** `p in {1009, 4099, 16411, 65537}`. Same deterministic scan selecting the first non-singular curve with prime order `r = |E(F_p)|` (or large prime-order subgroup `r > p/2` with cofactor verified explicitly) and deterministic generator `G`.
- **Rank-2 negative control (`F_{25}`):** Quadratic extension `F_{25} = F_5[t] / (t^2 - 2)`. Deterministic scan over `E: y^2 = x^3 + ax + b` with `a, b in F_{25}` selecting the first non-singular curve whose full group `E(F_{25})` is non-cyclic (`max_order(P) < |E(F_{25})|`, explicitly witnessing `E(F_{25}) ~= Z/d_1 x Z/d_2` with `d_1 = gcd(d_1, d_2) > 1`).

## Cost Accounting (Charged Ops)
All algorithms report deterministic integer operation counts (no wall-clock claims for the primary decision):
- `fp_mul`, `fp_inv`, `fp_add` (charged `F_p` ops: `total_fp_ops = fp_mul + fp_inv + fp_add`).
- `lll_ops`: every integer multiply/add/div/swap performed during `2D` Gauss and `3D` LLL reduction is charged explicitly and added to `total_charged_ops = total_fp_ops + lll_ops`.
- `group_ops`: elliptic curve point additions and doublings.
- `indep_rels`: exact rank over `F_r` (via exact modular Gaussian elimination over prime `r`) of the collected factor-base relation matrix.
- `density_ppm`: integer floor `(indep_rels * 1_000_000) / max(total_charged_ops, 1)`.

## Arms & Controls
1. **`native_s3_pure_ic` (baseline IC):** Small-`x` factor base `F` of size `B` (smallest `B` valid `x`-coordinates on `E(F_p)`). Samples `[k]G = (x, y)` sequentially/deterministically from the seeded stream; records a relation when `x in F` (or 2-point sum decomposition `x_1, x_2 in F`). Solves mod `r` and connects target `Q` by finding `a` such that `Q + [a]G` lands in `F`.
2. **`gauss_lll_sv` (treatment 1):** Runs `2D` Gauss reduction on `(k_i, r)` and `3D` LLL reduction on `(k_i, x_i, r)` triples to obtain short-vector integer combinations `u`, testing `[u]G` for factor-base membership and recording certified relations with exact mod-`r` rank tracking.
3. **`newton_shift` (treatment 2):** Applies Newton-shift / tangent-chord perturbations `k_i -> k_i + delta` and pairwise linear shifts `k_i + s*k_j` around small-window factor-base hits, checking certified curve points and mod-`r` rank.
4. **`cyclefree_pollard_rho` (cold DLP baseline):** Deterministic cycle-free Pollard rho (Floyd/Brent collision search with affine/projective ops charged identically) solving `[x_secret]G = Q` directly without factor-base precomputation.
5. **Planted positive control:** Verifies a known relation and a known target `Q = [x_planted]G` recover the exact scalar `x_planted` on every prime rung.
6. **A/A replicate control:** Runs `native_s3_pure_ic` on disjoint seed streams (`seed_a` vs `seed_b`) to bound variance.
7. **Rank-2 negative control:** Runs the cycle-order / rank-2 gate on `E(F_{25})` and checks that non-cyclic groups are rejected with `0` false solves.

## Formal Proof Scope (Lean 4)
Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib) in `lean/LemmaTFloor.lean`:
1. `lemma_t_am_gm_nat`: For all `r B T : Nat`, `r <= B * T -> 4 * r <= (B + T) ^ 2`.
2. `lemma_t_quadratic_la_nat`: For all `r B T : Nat`, `r <= B * T -> r ^ 2 <= (B ^ 2 + T) ^ 3`.

## Pre-registered Falsifier
The null hypothesis (that Lemma T's floor holds and neither lattice/short-vector nor Newton-shift beats matched baselines) is **falsified** if and only if:
- Either `gauss_lll_sv` or `newton_shift` achieves strictly higher independent-relation density per charged op (`density_ppm`) than matched `native_s3_pure_ic` across the core primes `F_{43}, F_{97}, F_{101}`, **OR**
- Either `gauss_lll_sv` or `newton_shift` beats `cyclefree_pollard_rho` in full cold DLP total charged ops at `p in {1009, 4099, 16411, 65537}`.
