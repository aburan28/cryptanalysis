# Protocol: Equivariant Boolean Macaulay Orbit Propagator for Prime-Field `m = 3` Semaev Systems (`L6-ORBIT-PROPAGATOR-20261221`)

- **Study ID:** `L6-ORBIT-PROPAGATOR-20261221`
- **Lead Reference:** `crossmath-leadmix-20261220/L6-orbit-propagator` (testing equivariant `G`-orbit clause learning over `C5 / MOON-2` Boolean Macaulay-span CDCL propagation)
- **Branch:** `research/prime-l6-orbit-propagator-20261221`
- **Standing:** Public synthetic prime-order short Weierstrass curves only (`p in {65537, 131101, 262147}`) `[pcc:unverified]`. Every empirical measurement, ratio, exponent, and count is tagged `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Scientific Question & Claim Under Test

In index-calculus point decomposition (`m = 3` PDP) over an elliptic curve `E / F_p : y^2 = x^3 + a x + b` of odd prime order `r = #E(F_p)`, decomposing a target `R = (x_R, y_R) in E(F_p) \ {O}` over a factor base `V = {P_0, ..., P_{B-1}} subset E(F_p) \ {O}` with pairwise distinct abscissae `x_j = x(P_j)` asks whether there exist indices `(i_1, i_2, i_3) in {0, ..., B-1}^3` satisfying Semaev's `4`-argument summation polynomial (for `m = 3` factor-base slots plus target `x_R`):

```
S_3^(4)(x(P_{i_1}), x(P_{i_2}), x(P_{i_3}), x_R) := Res_Z(f_3(x(P_{i_1}), x(P_{i_2}), Z), f_3(x(P_{i_3}), x_R, Z)) = 0  (mod p),
```

where `f_3(X_1, X_2, Z) = (X_1 - X_2)^2 Z^2 - 2((X_1 + X_2)(X_1 X_2 + a) + 2 b) Z + (X_1 X_2 - a)^2 - 4 b (X_1 + X_2)`. Because all `P_j` and `R` are `F_p`-rational points on an odd prime-order curve, `S_3^(4)(x_{i_1}, x_{i_2}, x_{i_3}, x_R) = 0` holds if and only if `eps_1 P_{i_1} + eps_2 P_{i_2} + eps_3 P_{i_3} = +- R` for some signs `eps_1, eps_2, eps_3 in {+1, -1}`.

Under the Boolean indicator encoding `z_{s, j} in {0, 1}` (`s in {0, 1, 2}`, `j in {0, ..., B-1}`, `3 B` variables; cross-checked with binary-index slot encoding `b_{s, t}`), the system carries:
1. An exact slot-permutation action of `S_3` (`|S_3| = 6`): `sigma . z_{s, j} = z_{sigma(s), j}`.
2. On stride/progression factor bases `P_j = [s_0 + j d] G`, a cyclic index-shift action of `Z/B Z` (`|S_3 x Z/B Z| = 6 B`): `(sigma, delta) . z_{s, j} = z_{sigma(s), (j + delta) mod B}`.

**Claim under test (`L6` vs `C5`):** `C5 / MOON-2` extracts degree-`D` (`D in {2, 3}`) Boolean Macaulay nullspace/RREF implication clauses from `N_train = 16` training targets (`K in {16, 32, 64}` clause budget). `L6` claims that an **equivariant Orbit Propagator** — separating universal `x_R`-independent structural syzygies from `x_R`-dependent target clauses, canonizing clauses under `G in {S_3, S_3 x Z/B Z}` into `K` orbit representatives with stabilizer-quotient expansion (plus `S_3`-equivariant online conflict-orbit propagation for fixed `x_R`, and testing full orbit expansion) — fires `>= 1.5x` more valid target-transferable Macaulay clauses per conflict than `c5_plain_macaulay` at matched budget `K` `[pcc:unverified]` AND survives the `C5` kill gate: conflict-scaling exponent `e` 95% confidence interval `< 0.70` `[pcc:unverified]` and `< 100x` direct enumeration `F_p` operations per decomposing triple `[pcc:unverified]`.

## 2. Pre-Derived Structural Mechanism

Before any run is executed, we record three algebraic facts governing the experiment:
1. **Non-transferability of `x_R`-dependent Semaev clauses across targets:** For every triple `(i_1, i_2, i_3) in {0, ..., B-1}^3`, at least one signed sum `Q = eps_1 P_{i_1} + eps_2 P_{i_2} + eps_3 P_{i_3}` is non-identity (`r > 3` odd prime), so `(i_1, i_2, i_3)` is a valid SAT witness for target `x_R = x(Q)`. Equivalently, `S_3^(4)(x_1, x_2, x_3, X_R)` is a non-zero polynomial of degree `>= 2` in `X_R` for every `(x_1, x_2, x_3) in F_p^3`. Hence `0%` `[pcc:unverified]` of cross-slot `x_R`-dependent Semaev nogoods transfer soundly across arbitrary targets `x_R`; only universal `x_R`-independent structural syzygies (`3 * C(B, 2)` intra-slot At-Most-One clauses `~z_{s, j} v ~z_{s, k}`) transfer soundly across all targets.
2. **Obstruction to `Z/B Z` index shifts on fixed-target Semaev nogoods:** Even on a stride factor base `P_j = [s_0 + j d] G`, shifting `(i_1, i_2, i_3) -> (i_1 + delta, i_2 + delta, i_3 + delta) mod B` changes the elliptic-curve sum by `[+- d +- d +- d] G` (and wrap jumps modulo `B`), which does not preserve `x(+- P_{i_1} +- P_{i_2} +- P_{i_3}) = x_R` because `j |-> x(P_j)` is non-constant on `Z/B Z` orbits. Thus `S_3 x Z/B Z` compresses universal `x_R`-independent AMO clauses (`3 * C(B, 2)` clauses into `floor(B / 2)` orbits `[pcc:unverified]`), whereas only `S_3` (`|S_3| = 6`) is sound on fixed-target Semaev nogoods.
3. **Asymptotic ceiling (`|S_3| = 6`):** Because `|S_3| = 6` is independent of `B`, `S_3` orbit propagation can reduce UNSAT search from `B^3` ordered triples to at best `C(B + 2, 3) = B(B + 1)(B + 2) / 6 = Theta(B^3)` unordered orbits (`e_norm = 1.00 >= 0.70`, `e_B approx 2.78 >= 0.70` `[pcc:unverified]`).

## 3. Frozen Curve Panel, Grid & Factor-Base Regimes

Deterministic curve rule (`a = 1`, least `b >= 1` with `4 a^3 + 27 b^2 != 0 mod p` and `#E(F_p) = r` prime, `r != p`; generator `G` = least `x >= 1` on `E(F_p)` with `y = min(y_0, p - y_0)`):
- `p = 65537`: `y^2 = x^3 + x + 154`, prime order `r = 65167`, `G = (5, 15572)` `[pcc:unverified]`.
- `p = 131101`: `y^2 = x^3 + x + 27`, prime order `r = 131113`, `G = (2, 18908)` `[pcc:unverified]`.
- `p = 262147`: `y^2 = x^3 + x + 6`, prime order `r = 262111`, `G = (2, 4)` `[pcc:unverified]`.

Grid parameters:
- Factor-base sizes: `B in {8, 12, 16, 20}` `[pcc:unverified]`.
- Boolean Macaulay multilinear degrees: `D in {2, 3}` `[pcc:unverified]`.
- Offline learned clause / orbit-representative budgets: `K in {16, 32, 64}` (plus `full_orbit` unrestricted diagnostic) `[pcc:unverified]`.
- Factor-base regimes (`24` `(p, B, fb_mode)` cells total):
  1. `general_fb` (`G = S_3`, `|G| = 6`): `B` pseudo-random scalars `s_j in [1, (r - 1)/2]` with distinct `x([s_j] G)`.
  2. `stride_fb` (`G = S_3 x Z/B Z`, `|G| = 6 B`): arithmetic progression `P_j = [s_0 + j d] G` (`j = 0, ..., B - 1`) with distinct `x(P_j)`.
- Targets per `(p, B, fb_mode)` cell:
  - Training set: `N_train = 16` planted SAT targets from stream `train_sat` `[pcc:unverified]`.
  - Held-out evaluation set: `N_eval = 40` disjoint targets (`20` planted SAT from `eval_sat` + `20` exact-verified non-decomposable random points from `eval_unsat`) `[pcc:unverified]`.

## 4. Arms & Controls

1. **`plain_cdcl` (Arm a):** Deterministic watched-literal 1-UIP CDCL solver on `3 B` indicator variables `z_{s, j}`, seeded only with the `3` slot At-Least-One clauses `(v_{j=0}^{B-1} z_{s, j})` and lazy theory checking of intra-slot exclusivity (`sum_j z_{s, j} <= 1`) plus exact `F_p` Semaev leaf evaluation `S_3^(4)(x_{i_1}, x_{i_2}, x_{i_3}, x_R) = 0`. Zero Macaulay propagator clauses.
2. **`c5_plain_macaulay` (Arm b):** Builds the Boolean quotient Macaulay matrix `M_D(R^(t))` in `F_p[z] / (z^2 - z)` up to multilinear degree `D in {2, 3}` on each of the `N_train = 16` training targets, computes exact sparse `F_p` RREF, intersects extracted Boolean nogood/implication clauses across the `16` training targets, filters against the universal symbolic-target Macaulay span `M_D^(univ)` for cross-target soundness, and installs the top `K in {16, 32, 64}` plain clauses (ordered deterministically by width then lexicographic literal tuple) in the custom Macaulay propagator hook.
3. **`l6_orbit_equivariant` (Arm c):** Performs the identical `N_train = 16` degree-`D` Macaulay RREF and universal vs `x_R`-dependent separation, canonizes universal clauses under `G` (`S_3` on `general_fb`; `S_3 x Z/B Z` on `stride_fb`) storing at most `K in {16, 32, 64}` canonical `G`-orbit representatives (expanded without duplicates via stabilizer quotient in the Orbit Propagator; also measured at `full_orbit`), and applies sound `S_3` slot-orbit propagation to online fixed-target Semaev conflict nogoods. Sub-diagnostics also isolate:
   - `l6_transfer_only` (`K` offline `G`-orbit universal representatives without online `S_3` target-nogood expansion),
   - `unseparated_d3_probe` (empirical `16`-target intersection at `D = 3` without `X_R`-universal filtering, measuring false-UNSAT rate on held-out SAT targets),
   - `zb_target_shift_probe` (applying `Z/B Z` shifts to `x_R`-dependent nogoods on `stride_fb`, testing the Lean obstruction theorem empirically),
   - `binary_index_diag` (channelled binary-index slot encoding `b_{s, 0..L-1}` at `B in {8, 16}` verifying `S_3` bit-tuple symmetry and `0%` cross-target Semaev clause transfer).
4. **`planted_symmetric_control` (Arm d — Positive Control):** Synthetic `G = S_3 x Z/B Z`-invariant circular-pigeonhole / modular-difference constraint on the identical `3 B` variable space (`dist_B(i_a, i_b) >= tau_mode`, where UNSAT uses `tau = floor(B/3) + 1` and planted SAT uses `tau = floor(B/3)` across `20` SAT + `20` UNSAT instances per `B in {8, 12, 16, 20}`), testing `>= 5x` conflict collapse under `l6_orbit_equivariant`.
5. **`direct_semaev_enum` (Arm e — Algebraic Reference):** Exact `C(B + 2, 3)` evaluation of `S_3^(4)(x_{i_1}, x_{i_2}, x_{i_3}, x_R)` over `0 <= i_1 <= i_2 <= i_3 < B` with instrumented `F_p` field-operation counting (`18` multiplications + `18` additions/subtractions = `36` `F_p` ops per uncached triple evaluation; both first-hit and full `C(B + 2, 3)` counts logged).
6. **External `/usr/bin/cadical` Cross-Check & `A/A` Replicate Control:** Exports full DIMACS CNFs on `8` held-out targets (`4` SAT + `4` UNSAT) per `(p, B, fb_mode)` cell (`192` instances total) to `/usr/bin/cadical` requiring `0` SAT/UNSAT disagreements; runs an independent seed stream `aa_replicate` on `plain_cdcl` and `l6_orbit_equivariant` to bound seed-sampling noise.

## 5. Metrics, Charged Operation Accounting & Decision Rule

- **Charged operations:**
  - `direct_enum_ops`: exact `F_p` field operations executed by `direct_semaev_enum` (`36` `F_p` ops per triple tested; `ops_per_decomposing_triple` aggregates total `F_p` ops over all `40` held-out targets divided by the number of decomposing targets `20`).
  - `online_charged_ops`: `36 * semaev_leaf_evals + cdcl_watch_inspections + propagator_clause_checks`.
  - `amortized_charged_ops`: `online_charged_ops + (macaulay_rref_fp_ops / N_eval)`.
- **Conflict scaling exponent `e`:**
  - Primary normalized search-space exponent `e_norm`: OLS slope of `log(mean_conflicts)` vs `log(C(B + 2, 3))` across `B in {8, 12, 16, 20}` (`e_norm = 1.00` corresponds to enumerative scaling; `e_norm < 0.70` indicates sub-enumerative tree collapse), with `2,000`-resample target-level bootstrap 95% CI `[e_norm_lo, e_norm_hi]`.
  - Secondary factor-base exponent `e_B`: OLS slope of `log(mean_conflicts)` vs `log(B)` (`e_B = 3.00` is cubic in `B`), with `2,000`-resample bootstrap 95% CI `[e_B_lo, e_B_hi]`.
- **Pre-registered Falsifier & `C5` Kill Gate:**
  - `L6` passes if and only if all controls pass (`100%` soundness vs `direct_semaev_enum` and `/usr/bin/cadical`, `planted_symmetric_control` conflict reduction `>= 5.0x`), `l6_orbit_equivariant` fires `>= 1.5x` more valid target-transferable Macaulay clauses per conflict than `c5_plain_macaulay` at equal budget `K`, AND `l6_orbit_equivariant` achieves both `e_norm` upper/lower 95% CI `< 0.70` and `< 100x` direct enumeration ops per decomposing triple across `D in {2, 3}` `[pcc:unverified]`.
  - `C5` kill gate: `e_norm` lower 95% CI `>= 0.70` (or `e_B` lower 95% CI `>= 0.70`) or `>= 100x` direct enumeration ops kills both `c5_plain_macaulay` and `l6_orbit_equivariant` `[pcc:unverified]`.

## 6. Lean 4 Formalization Obligation

`lean/EquivariantPropagator.lean` (`leanprover/lean4:v4.34.1`, core Lean 4 only, zero Mathlib, `0 sorry`, standard axioms only):
1. **Equivariance of Boolean clause satisfaction:** Under any variable-permutation action of a group (or permutation bijection with inverse `g_inv`), `evalClause (actClause g C) v = evalClause C (actAssign g_inv v)`.
2. **Soundness of `G`-orbit propagation for `G`-invariant constraints:** If `Phi : Assign -> Bool` is invariant under `G` (`Phi (actAssign g_inv v) = Phi v`) and clause `C` is valid for `Phi` (`Phi v = true -> evalClause C v = true`), then every clause `actClause g C` in the `G`-orbit of `C` is sound for `Phi`; instantiated specifically to `S_3` slot-permutation invariance of symmetric Semaev equations `S_3(x_1, x_2, x_3, x_R) = 0`.
3. **`Z/B Z` index-shift obstruction theorem:** For cyclic index shifts `i -> (i + 1) mod B` (`B >= 1`), soundness of the full cyclic shift orbit of unary/diagonal exclusion clauses for a fixed target predicate `P(x(i))` holds for every valid clause if and only if the truth value `P(x(i))` is constant across all `i in Z/B Z` — proving why non-constant `x(P_i)` over `F_p` obstructs `Z/B Z` orbit propagation on fixed-target Semaev clauses.
