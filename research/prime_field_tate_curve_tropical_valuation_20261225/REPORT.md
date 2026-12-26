# Wave 78D Report: Singular Cubic Isomorphisms, `ell`-Adic Tate Uniformization, and Prime-Field `E(F_p)` Tropical Valuation Collapse

- **Study ID:** `PRIME-TATE-CURVE-TROPICAL-VALUATION-COLLAPSE-20261225`
- **Spec ID:** `EXP-PTCTV-001`
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`) `[pcc:unverified]`
- **Implementation Commit:** `2faa7bd8ef5cc62c478e81582eebc38f13c45685` (`commit_dirty: false`)
- **Benchrec Record:** `benchmarks/records/20261226T0747Z-prime-tate-curve-tropical-valuation.json` (`wall_s = 0.266 s`) `[pcc:unverified]`
- **Lean 4 Certification:** `96` constructive theorems (`0 sorry`, zero external deps, `leanprover/lean4:v4.34.1`, `lake build = 6.04 s`) `[pcc:unverified]`

![Wave 78D Summary](REPORT.svg)

## 1. Executive Summary

This study establishes a sharp structural trichotomy separating singular cubic reductions and `ell`-adic Tate curves from good-reduction prime-order elliptic curves `E(F_p)` `[pcc:unverified]`:

1. **Positive Control A — Singular Cubic Reductions Collapse ECDLP (`100.0%` verified) `[pcc:unverified]`:**
   - **Cuspidal cubic `E_cusp : y^2 = x^3` (`12b..24b`, `21` primes):** Exact chord-and-tangent arithmetic satisfies `phi(P + Q) == phi(P) + phi(Q) mod p` on `4,200 / 4,200` (`100.0%`) pairs for `phi(x, y) = x / y`, recovering `84 / 84` (`100.0%`) DLPs in `O(1)` (`1` field inversion, `33.0` `ops30`, OLS slope `0.0000`) and beating matched `E_cusp` `W = 16` Pollard rho (`84 / 84`, slope `0.5066 +- 0.0250`) by `1,273.2x` at `18b` and `11,816.4x` (`11,621.7x` wall) at `24b` `[pcc:unverified]`.
   - **Split nodal cubic `E_node : y^2 = x^2 (x + s^2)` (`16b..30b`, `16` primes, large prime subgroup `ell | p - 1`):** Exact chord-and-tangent arithmetic satisfies `psi(P + Q) == psi(P) * psi(Q) mod p` on `3,200 / 3,200` (`100.0%`) pairs for `psi(x, y) = (y + s x)/(y - s x)`. Live Waterloo rational-reconstruction `F_p^*` index calculus (`node_fpstar_ic_control`) verifies `48 / 48` (`100.0%`) solves with sub-rho OLS slope **`0.2853 +- 0.0338`** (`< 0.35 << 0.50`), beating matched `E_node` `W = 16` Pollard rho (`48 / 48`, slope `0.4745 +- 0.0298`) on **`16 / 16` (`100.0%`)** curves (`6 / 6` at `26b..30b`) in both `ops30` and wall time (`71.13x` ops, `60.44x` wall at `30b`) `[pcc:unverified]`.

2. **Positive Control B — Exact `ell`-Adic Tate Curve Uniformization & Tropical Homomorphism (`100.0%` verified) `[pcc:unverified]`:**
   - Across `16` Tate curves `E_q / Q_ell` (`ell in {5, 7, 11, 13}`, `n in {2, 3, 4, 5}`, `k = 2n + 4`), `16 / 16` satisfy `Delta(E_q) == q * prod_{m >= 1} (1 - q^m)^{24} mod ell^k` with `v_ell(Delta) = n`, `320 / 320` (`100.0%`) points satisfy `Y^2 + X Y == X^3 + a_4 X + a_6 mod ell^k`, `480 / 480` (`100.0%`) pairs satisfy `Phi(u_1 * u_2) == Phi(u_1) + Phi(u_2)` and `comp(P_1 + P_2) == comp(P_1) + comp(P_2) mod n`, and `320 / 320` (`100.0%`) scalar-multiplication targets recover `k mod n` in `O(1)` directly from `(v_ell(X), v_ell(Y), v_ell(X + Y))` `[pcc:unverified]`.

3. **Core Cold Prime-Field `E(F_p)` Obstruction (`32` Prime-Order Curves, `12b..20b`):**
   - **Good-reduction collapse:** `32 / 32` (`100.0%`) curves satisfy `v_p(Delta(E)) = 0` (Kodaira `I_0`, Néron component group `Phi_p = {0}`, tropical cycle length `n = 0`, `0` bits extracted) `[pcc:unverified]`.
   - **Bad-prime `ell | Delta(E_tilde)` CRT decoupling (`10,240` cold targets):** Lifting every cold curve to a certified split-multiplicative integer curve `E_tilde / Z` with `v_ell(Delta(E_tilde)) = n in {2, 3, 4}` and `v_ell(c_4) = 0` (`32 / 32`) leaks zero bits of `k mod n` or `LSB(k)`: canonical lift gives `MI_bc = 0.000000` bits (`|Z_CMH| = 0.3569`), `LSB MI_bc = 0.000000` bits (`AUC = 0.5058`, `|Z| = 0.6624`); exact CRT curve-point lift gives `MI_bc = 0.000000` bits (`|Z_CMH| = 0.5946`), `LSB MI_bc = 0.000000` bits (`AUC = 0.5019`, `|Z| = 0.6948`) `[pcc:unverified]`.
   - **Tropical Semaev `trop(S_3)` triviality & E2E DLP (`28` curves, `12b..18b`):** `12,800 / 12,800` (`100.0%`) integral triples sit trivially at `(0, 0, 0)` with all `13 / 13` monomials tied at valuation `0` (`0 / 12,800` pruned = `0.00%`; live pair-table check `69,254 / 69,254` `S_3 = 0` verified, `0 / 69,254` pruned). Cold `W = 16` `<-1>`-Pollard rho (`112 / 112` verified, OLS slope `0.5101 +- 0.0333`) beats `tropical_filtered_s3_fp_ic` (`56 / 56` verified, OLS slope `0.6929 +- 0.0201`) on **`28 / 28` (`100.0%`)** cold curves (`23.48x` ops and `14.57x` wall slower at `18b`) `[pcc:unverified]`.

## 2. Panel 1: Live Positive Control A (Singular Cubic Reductions)

### 2.1 Panel 1A: Cuspidal Cubic `E_cusp : y^2 = x^3` (`12b..24b`)

| Bits | Primes | `phi` Hom Exact | `O(1)` Ops30 | `E_cusp` Rho Ops30 | Ops Ratio (`rho/O(1)`) | Wall Ratio | Checked `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `3` | `600 / 600` | `33.0` | `5,938.0` | `179.9x` | `602.7x` | `12 / 12` |
| `14` | `3` | `600 / 600` | `33.0` | `12,793.8` | `387.7x` | `951.1x` | `12 / 12` |
| `16` | `3` | `600 / 600` | `33.0` | `14,155.0` | `428.9x` | `1,030.9x` | `12 / 12` |
| `18` | `3` | `600 / 600` | `33.0` | `42,015.2` | `1,273.2x` | `1,975.7x` | `12 / 12` |
| `20` | `3` | `600 / 600` | `33.0` | `85,905.2` | `2,603.2x` | `2,735.5x` | `12 / 12` |
| `22` | `3` | `600 / 600` | `33.0` | `181,786.8` | `5,508.7x` | `6,049.1x` | `12 / 12` |
| `24` | `3` | `600 / 600` | `33.0` | `389,942.5` | `11,816.4x` | `11,621.7x` | `12 / 12` |

All Panel 1A counts, ops, and speedups are `[pcc:unverified]`.

### 2.2 Panel 1B: Split Nodal Cubic `E_node : y^2 = x^2 (x + s^2)` (`16b..30b`)

| Bits | `|FB|` | `psi` Hom Exact | `F_p^*` IC Ops30 | `E_node` Rho Ops30 | Ops Ratio (`rho/IC`) | Wall Ratio | Checked `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `10` | `400 / 400` | `1,596.3` | `17,983.0` | `12.27x` | `9.33x` | `6 / 6` |
| `18` | `12` | `400 / 400` | `1,852.3` | `33,245.5` | `17.96x` | `12.42x` | `6 / 6` |
| `20` | `15` | `400 / 400` | `7,774.2` | `102,727.0` | `17.51x` | `12.60x` | `6 / 6` |
| `22` | `17` | `400 / 400` | `3,497.7` | `121,520.5` | `34.22x` | `21.08x` | `6 / 6` |
| `24` | `21` | `400 / 400` | `5,482.8` | `260,681.5` | `48.84x` | `29.19x` | `6 / 6` |
| `26` | `24` | `400 / 400` | `11,516.3` | `579,214.0` | `44.84x` | `33.53x` | `6 / 6` |
| `28` | `29` | `400 / 400` | `15,939.8` | `709,547.5` | `46.69x` | `36.75x` | `6 / 6` |
| `30` | `33` | `400 / 400` | `24,359.7` | `1,781,041.0` | `71.13x` | `60.44x` | `6 / 6` |

All Panel 1B counts, ops, and speedups are `[pcc:unverified]`.

## 3. Panel 2: Live Positive Control B (`ell`-Adic Tate Curve `E_q`)

For each `(ell, n) in {5, 7, 11, 13} x {2, 3, 4, 5}` (`16` curves, precision `k = 2n + 4`), we evaluate `s_1(q), s_3(q), s_5(q), a_4(q), a_6(q)` mod `ell^k`, uniformize `Phi(u) = (X(u, q), Y(u, q))`, and compute the Néron component `comp(X, Y) in Z / n Z` solely from coordinate valuations (`0` if `v_ell(X) <= 0`, `v_ell(X + Y)` if `v_ell(X + Y) <= v_ell(Y)`, else `n - v_ell(Y)`):

| Verification Gate | Exact / Checked | Rate | Status |
|---|---:|---:|---|
| Discriminant `Delta(E_q) == q prod(1-q^m)^24` & `v_ell(Delta)=n` | `16 / 16` | `100.0%` | Pass `[pcc:unverified]` |
| Curve equation `Y^2 + XY == X^3 + a_4 X + a_6 mod ell^k` | `320 / 320` | `100.0%` | Pass `[pcc:unverified]` |
| Tate uniformization `Phi(u_1 u_2) == Phi(u_1) + Phi(u_2)` | `480 / 480` | `100.0%` | Pass `[pcc:unverified]` |
| Tropical component hom `comp(P_1 + P_2) == comp(P_1) + comp(P_2) mod n` | `480 / 480` | `100.0%` | Pass `[pcc:unverified]` |
| `O(1)` scalar recovery `k mod n` from `(X, Y)` alone | `320 / 320` | `100.0%` | Pass `[pcc:unverified]` |

## 4. Panel 3: Cold Prime-Field `E(F_p)` Obstruction Audit

### 4.1 Good-Reduction Collapse & Bad-Prime CRT Decoupling (`32` Curves, `10,240` Targets)

| Audit Observable | Targets | `MI_raw` (bits) | `MI_bc` (bits) | `LSB(k)` AUC | Max `|Z|` | Verdict |
|---|---:|---:|---:|---:|---:|---|
| Good-reduction `v_p(Delta(E)) = 0` (`n = 0`) | `32 / 32` | `0.000000` | `0.000000` | `0.5000` | `0.00` | Collapsed (`Phi_p = {0}`) `[pcc:unverified]` |
| Canonical lift `x_Q mod ell` vs `k mod n` | `10,240` | `0.013346` | `0.000000` | — | `0.3569` | Null (CRT decoupled) `[pcc:unverified]` |
| Canonical lift `x_Q mod ell` vs `LSB(k)` | `10,240` | `0.000031` | `0.000000` | `0.5058` | `0.6624` | Null (CRT decoupled) `[pcc:unverified]` |
| CRT curve lift `E_tilde(Z/ell^{n+1}Z)` vs `k mod n` | `10,240` | `0.002636` | `0.000000` | — | `0.5946` | Null (CRT decoupled) `[pcc:unverified]` |
| CRT curve lift `E_tilde(Z/ell^{n+1}Z)` vs `LSB(k)` | `10,240` | `0.000034` | `0.000000` | `0.5019` | `0.6948` | Null (CRT decoupled) `[pcc:unverified]` |

### 4.2 Tropical Semaev `trop(S_3)` & Live E2E Cold `E(F_p)` Benchmarks (`28` Curves, `12b..18b`)

| Bits | Curves | Mean `|FB|` | Cold `<-1>`-Rho Ops30 | `trop(S_3)` IC Ops30 | IC / Rho Ops | IC / Rho Wall | `trop(S_3)` Pruned |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `8` | `14.1` | `1,845.0` | `16,392.6` | `9.54x` | `2.32x` | `0 / 3,210` |
| `14` | `8` | `22.9` | `4,511.8` | `42,209.2` | `9.42x` | `3.43x` | `0 / 8,426` |
| `16` | `6` | `35.5` | `10,460.4` | `102,977.2` | `10.59x` | `4.92x` | `0 / 15,246` |
| `18` | `6` | `59.3` | `15,839.4` | `347,093.5` | `23.48x` | `14.57x` | `0 / 42,372` |

Summary of OLS `log2(ops30)` vs `log2(order)` slopes across all `4` live DLP arms `[pcc:unverified]`:
- `cusp_o1_control`: **`0.0000 +- 0.0000`** (`84 / 84` verified, `11,816.4x` faster than `E_cusp` rho at `24b`) `[pcc:unverified]`
- `node_fpstar_ic_control`: **`0.2853 +- 0.0338`** (`R^2 = 0.8355`, `48 / 48` verified, `71.13x` faster than `E_node` rho at `30b`) `[pcc:unverified]`
- Cold `E(F_p)` `W = 16` `<-1>`-rho: **`0.5101 +- 0.0333`** (`R^2 = 0.9001`, `112 / 112` verified) `[pcc:unverified]`
- Cold `E(F_p)` `tropical_filtered_s3_fp_ic`: **`0.6929 +- 0.0201`** (`R^2 = 0.9786`, `56 / 56` verified, loses `28 / 28` to cold `<-1>`-rho) `[pcc:unverified]`

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization (`96` Theorems, `0 sorry`)

`lean/TateCurveTropicalValuation.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `6.04 s` with zero external packages, zero `sorry`, zero custom `axiom`, zero `native_decide`, and standard axioms only (`[propext, Classical.choice, Quot.sound]` / `[propext, Quot.sound]`):
- **Section 1 (`13` theorems):** Commutative ring and field cancellation/fraction infrastructure.
- **Section 2 (`14` theorems):** Exact cuspidal cubic `y^2 = x^3` chord-and-tangent additive homomorphism (`cusp_chord_homomorphism`, `cusp_double_homomorphism`, `cusp_neg_homomorphism`, `cusp_o1_dlp_recovery`) over any field `F`.
- **Section 3 (`17` theorems):** Exact split nodal cubic `y^2 = x^2 (x + s^2)` chord-and-tangent multiplicative homomorphism (`node_chord_homomorphism`, `node_double_homomorphism`, `node_neg_homomorphism`) over any field `F`.
- **Section 4 (`14` theorems):** Discrete valuation & Tate curve periodicity, `tate_negation_term_identity`, exact Néron component branch inequalities (`tate_neron_branch_low`, `tate_neron_branch_high`, `tate_neron_branch_mid`), and `O(1)` `k mod n` extraction (`tate_dlp_mod_n_o1`, `tate_dlp_mod_n_invertible`).
- **Section 5 (`11` theorems):** Good-reduction tropical cycle collapse (`v_p(Delta) = 0 -> n = 0`, `Z / 1 Z` subsingleton triviality, exclusion of cusp/node discriminants).
- **Section 6 (`15` theorems):** Constructive Euclidean Bézout (`euclid_bezout`), exact CRT existence & uniqueness (`crt_unique_lift`, `crt_bad_prime_power_decoupling`), and uniform fiber reachability (`crt_every_mod_ell_reachable`).
- **Section 7 (`12` theorems):** Tropical Semaev `trop(S_3)` multi-minimum triviality (`trop_s3_origin_at_least_6_tied`, `trop_s3_origin_always_on_hypersurface`, `trop_s3_zero_pruned_batch`) and `am_gm_sqrt_barrier` / `s3_ic_cube_root_barrier`.

All empirical measurements and derived quantities in this report are `[pcc:unverified]`.
