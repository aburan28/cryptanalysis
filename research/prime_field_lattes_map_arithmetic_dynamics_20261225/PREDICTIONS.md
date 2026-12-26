# Preregistered Predictions: `PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Exact `f_2` & `f_3` Lattès Maps vs Even-Order Preperiodic Trees & Random Degree-`4` Maps

- **P1.1 (100% exact Lattès algebraic parity):** Across `20` prime-order curves (`10b..14b`) and `24,000` random non-identity points (`1,200` per curve), `f_2(x(P)) == x([2]P)` and `f_3(x(P)) == x([3]P)` hold with `0` mismatches (`100.0%` exact) [pcc:unverified].
- **P1.2 (Prime-order pure bijection & uniform cycle length):** On all `20/20` prime-order curves `E(F_p)` (`10b..14b`), `f_2` is a `100.0%` pure bijection (`0` tail nodes, `0` merges, `max_tail == 0`) on `X(E)`, on its odd-order quadratic twist `X(E')`, and on all of `P^1(F_p)`, and `100.0%` of non-identity points on `X(E)` lie on cycles of uniform exact length `L_2 = ord_{(Z/NZ)^*/{+-1}}(2)` (and `L_3` under `f_3`) [pcc:unverified].
- **P1.3 (Even-order `e`-depth binary preperiodic trees):** On all `20/20` matched same-prime even-order curves `E_even(F_p)` (`2^e | #E_even`, cyclic `2`-Sylow subgroup, `e >= 2`) and their even-order quadratic twists `E'_even(F_p)` (`2^{e'} | #E'_even`, `e' >= 1`), `f_2` produces exact `e`-depth preperiodic trees (`max_tail == e` on `X(E_even)` and `max_tail == e'` on `X(E'_even)` when cyclic, or exact `2`-exponent `e_1` in general) with exact periodic-component tail fraction `(2^e - 1) / 2^e` [pcc:unverified].
- **P1.4 (Random degree-`4` rational map Flajolet–Odlyzko separation):** Across `80` matched random degree-`4` rational maps `g(x) = P_4(x) / Q_3(x)` (`4` per prime `p`), mean tail fraction exceeds `95%` (approaching `~99%` at `14b`) with `mean_tail / sqrt(pi * p / 8) in [0.65, 1.35]`, separating from prime-order Lattès `f_2` (`0%` tail) by `> 50 sigma` [pcc:unverified].

## Panel 2 — Planted On-Orbit & Small-`ord_N(2)` Controls vs Disjoint-Cycle Partition Trap

- **P2.1 (Planted on-orbit `O(L_2)` speedup):** Across all `8` small-`L_2` prime-order curves (`12b..20b`, `128` planted targets `Q = [+-2^t]G`) plus `2` showcase curves (`24b`, `31b`, `8` planted targets), `x`-only Lattès recovery verifies `100.0%` (`[k_rec]G == Q`), beating matched `W = 16` `<-1>`-Pollard rho by `>= 50x` at `19b` (`N = 524287, L_2 = 19`) and `>= 1,000x` at `31b` (`N = 2^31 - 1, L_2 = 31`) [pcc:unverified].
- **P2.2 (Exact disjoint-orbit partition & cold hit collapse):** On all `18` Panel 2 curves (`8` small-`L_2`, `2` showcase, `8` generic), `(N - 1) / 2 == num_orbits * L_2` holds identically; across `16,384` cold random targets on small-`L_2` curves, empirical on-orbit hit rate matches `2 * L_2 / (N - 1)` within `3 sigma` (`< 0.1%` at `17b..20b`) [pcc:unverified].
- **P2.3 (Zero cold-target orbital leakage):** Across `16,384` cold targets on small-`L_2` curves and `16,384` on generic curves, Lattès orbit observables (`x(f_2^t(Q))`, `f_2^t(x(Q)) & 1`, `Legendre(f_2^t(x(Q)))`) predicting `LSB(k_c)`, `MSB(k_c)`, `LSB(k)`, `MSB(k)`, and `k < N/2` yield `AUC in [0.49, 0.51]`, bias-corrected `MI_bc = 0.0000` bits (`< 0.0005`), and `max |Z| < 3.0` (pooled `< 2.0`), while the calibrated `F_p^*` Legendre positive control achieves `AUC = 1.0000`, `MI_bc = 1.0000` bits, and `Z > 100 sigma` [pcc:unverified].

## Panel 3 — Pure Lattès Non-Collision, `2`-Adic Arboreal Collapse, & Lattès-Mixed Pollard Walk

- **P3.1 (Pure Lattès zero collisions):** Across `14` prime-order curves (`12b..18b`) and `448` pure `f_2` trajectories, distinct-point collisions equal `0` and cold ECDLP solve rate equals `0.0%` (`0/448`) [pcc:unverified].
- **P3.2 (Exact `2`-adic arboreal preimage collapse):** Across `112` chains x `16` depths (`1,792` quartic preimage inversions) on prime-order `E(F_p)`, `N_2(u) - x * D_2(u) = 0` has `1` unique `F_p`-rational root at every depth (`1,792/1,792`, `0` branching, `100.0%` matching `x([2^{-t} mod N]Q)`), contrasted with `2`-way binary branching on matched even-order curves [pcc:unverified].
- **P3.3 (Lattès-mixed rho complexity & `fmul` overhead):** Across `14` prime-order curves (`12b..18b`, `448` targets per solver), `standard_rho_w16`, `lattes_mixed_rho_w16`, and `tangent_mixed_rho_w16` all verify `100.0%` (`448/448` each) `[k_rec]G == Q` in `O(1)` RAM with indistinguishable scaling exponent `alpha_gops in [0.46, 0.55]`, while `lattes_mixed_rho_w16` pays strictly higher `fmul` per solve (`> 1.5x` `fmul+fsqr` overhead vs `standard_rho_w16`, and `tangent_mixed_rho_w16` also pays `> 1.05x` `fmul+fsqr` overhead) [pcc:unverified].

## Panel 4 — Core Lean 4 Formalization

- **P4.1 (Zero-dep Lean 4 formalization):** `lean/LattesMapArithmeticDynamics.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 80` constructive `0-sorry` theorems, zero external dependencies, standard axioms only, and no `native_decide` [pcc:unverified].
