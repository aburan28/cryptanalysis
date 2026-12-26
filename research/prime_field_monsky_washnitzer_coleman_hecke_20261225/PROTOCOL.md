# Protocol: MONSKY-WASHNITZER-COLEMAN-HECKE-20261225

Date: 2026-12-25
Branch: `research/prime-monsky-washnitzer-coleman-hecke-20261225`
Directory: `research/prime_field_monsky_washnitzer_coleman_hecke_20261225/`
Atlas Leads: `LEAD-ICP-char0-lifting-xedni-smoothness`, `LEAD-EXO-ideas-corpus-algebraic-transforms`
Predecessors (strictly extended, never duplicated):
- `cryptanalysis#3392` (`prime_field_padic_canonical_cm_lift_20261222`: Serre–Tate modular-polynomial canonical/CM `j^can` lifts and formal-log eigenlifts)
- `cryptanalysis#3453` (`prime_field_padic_valuation_jet_ramification_20261223`: canonical prime-to-`p` torsion valuation profiles, Witt/infinitesimal deformation jets, and `[p]`/`[ell]`-division fiber invariance)
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.

## 1. Scientific Question

Extending PR `#3392` (Serre–Tate canonical/CM lifts) and PR `#3453` (ultrametric valuation flatness, Witt deformation jets, and division-fiber invariance) into two genuinely distinct characteristic-0 / `p`-adic cohomological and modular-curve mechanisms for prime-field `E(F_p)` ECDLP:

1. **Monsky–Washnitzer Overconvergent Cohomology `H^1_{MW}(E / Q_p)` & Kedlaya's Frobenius Matrix `M_F`:** Does Kedlaya's exact overconvergent Frobenius action `sigma(dx/2y), sigma(x dx/2y)` mod `p^2, p^3` recover the exact trace `tr(M_F) = t_E`, determinant `det(M_F) = p`, and slope-0 unit-root eigenvalue `alpha_unit` identically on both ordinary and anomalous curves without computing any discrete logarithm, AND does the unit-root eigenvalue factor `(1 - alpha_unit)` explain the sharp cohomological separation between anomalous (`t_E == 1 mod p`, `p | (1 - alpha_unit)`) and ordinary (`t_E != 1 mod p`, `1 - alpha_unit in Z_p^x`) curves?
2. **Coleman `p`-Adic Abelian Integration `I_Col(S) = int_O^S omega_0` on `E(Q_p)`:** Evaluating the exact formal-group Coleman integral `I_Col(S) = (1/N) * log_E(z([N] S))` (`z = -x/y`, `omega_0 = (1 + 2a z^4 + 3b z^6 + ...) dz`) mod `p^3`, does Coleman integration achieve `100.0%` exact `k mod p` scalar recovery on non-torsion global `E(Q)` rational-point positive controls AND `100.0%` `1`-query recovery on anomalous `#E(F_p) = p` controls (Smart–Satoh–Araki–Semaev), while vanishing identically (`I_Col(S_hat) == 0 mod p^3`) on `100.0%` of ordinary prime-to-`p` canonical torsion lifts `S_hat in E(Z/p^3 Z)[N]` and recovering purely lift-choice formal-group noise `log_E(z(S_tilde - S_hat))` with `~0.000` bits MI about `x` on arbitrary non-canonical lifts `S_tilde`?
3. **Modular Curve `X_0(ell)` (`Phi_ell(j, j') = 0`) & Hecke Correspondence `T_ell` Linearity (`ell in {2, 3, 5}`):** Constructing exact classical modular polynomials `Phi_2(X, Y)`, `Phi_3(X, Y)` and explicit Vélu `ell`-isogenies `phi_i : E -> E_i` (`i = 1..ell+1`) with duals `hat{phi}_i : E_i -> E` across `>= 40` ordinary prime-order curves (`12b..18b`), does every `X_0(ell)` correspondence satisfy `Phi_ell(j(E), j(E_i)) == 0`, `hat{phi}_i(phi_i(P)) == [ell] P`, and `T_ell(P) = sum_{i=1}^{ell+1} hat{phi}_i(phi_i(P)) == [(ell + 1) * ell] P` (strictly linear in `x` with `0` nonlinear relation speedup and `> 1.0x` overhead vs direct cold `W = 16` `cyclefree_pollard_rho`)?

## 2. Panel 1 — Exact Monsky–Washnitzer `H^1_{MW}(E / Q_p)` Frobenius Matrix `M_F` (`p in [17..251]`, `56` Curves)

- **Prime set (`24` primes spanning `[17, 251]`):** `[17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 79, 89, 101, 113, 131, 151, 173, 197, 223, 251]`.
- **Cohort (`56` curves total >= 48):**
  - `48` ordinary non-anomalous prime-order curves (`2` distinct curves per prime, `y^2 = Q(x) = x^3 + a x + b`, `a != 0, b != 0`, `4 a^3 + 27 b^2 != 0 mod p`, `t_E != 0`, `t_E != 1`, `#E(F_p) = N` prime).
  - `8` anomalous curves (`t_E = 1`, `#E(F_p) = p`, `a != 0, b != 0`) across `8` primes `[17, 29, 43, 61, 89, 131, 197, 251]`.
- **Exact Kedlaya overconvergent Frobenius algorithm (zero-dep Rust, `u128` arithmetic over `Z/p^9 Z` with `p^4` valuation shift and `K = 4` binomial terms `k = 0..3`):**
  - Lift `Q(x) = x^3 + a x + b` to `Z/p^9 Z`, form `U(x) = Q(x^p) - Q(x)^p in p (Z/p^9 Z)[x]`, expand `p * binom(-1/2, k) * x^{p i + p - 1} * U(x)^k / Q(x)^{p k + (p-1)/2}` in `Q(x)`-adic coordinates for `i in {0, 1}`, and apply exact vertical reduction via `R(x) Q(x) + S(x) Q'(x) = 1` followed by exact horizontal reduction down to `{omega_0 = dx/2y, omega_1 = x dx/2y}`.
- **Exactness checks (`56/56` required):**
  1. `tr(M_F) == t_E mod p^2` AND `tr(M_F) == t_E mod p^3` against direct point counting `#E(F_p)`.
  2. `det(M_F) == p mod p^2` AND `det(M_F) == p mod p^3`.
  3. Exact Cayley–Hamilton identity `M_F^2 - t_E * M_F + p * I == 0 mod p^3`.
  4. Unique Hensel-lifted unit-root eigenvalue `alpha_unit mod p^3` satisfying `alpha_unit == t_E mod p`, `alpha_unit^2 - t_E * alpha_unit + p == 0 mod p^3`, and nontrivial kernel vector `(M_F - alpha_unit * I) v_unit == 0 mod p^3`.
  5. Cohomological invertibility check of `1 - alpha_unit`: `v_p(1 - alpha_unit) == 0` on all `48/48` ordinary non-anomalous curves vs `v_p(1 - alpha_unit) == 1` on all `8/8` anomalous curves.

## 3. Panel 2 — Coleman `p`-Adic Integration `I_Col(S) = int_O^S omega_0` (`mod p^3`, `10b..18b`)

- **Formal-group Coleman integral:** Using exception-free Renes–Costello–Batina projective arithmetic over `Z/p^4 Z` (reduced `mod p^3`), for any point `R = (X:Y:Z) in E_1(Z/p^3 Z)` (`Z == 0 mod p`), set `z(R) = -X * Y^{-1} mod p^3` and evaluate `log_E(z) = z + (2a/5) z^5 + (3b/7) z^7 mod p^3`. For any `S in E(Z/p^3 Z)` on an ordinary curve (`gcd(N, p) = 1`), evaluate `I_Col(S) = N^{-1} * log_E(z([N] S)) mod p^3`.
- **Sub-experiment 2A — Ordinary prime-order canonical torsion & non-canonical lift audit (`50` curves >= 48 across `b in {10, 12, 14, 16, 18}`, `10` curves/rung):**
  - On each curve, sample `32` secret scalars `x in [1..N-1]` (`1,600` targets total) and construct:
    1. Canonical Hensel torsion lift `S_hat = S_0 - [N^{-1} mod p^2]([N] S_0) in E(Z/p^3 Z)[N]`: verify `I_Col(S_hat) == 0 mod p^3` (`0 / 50` curves nonzero, `0 / 1,600` evaluations nonzero).
    2. Random non-canonical lift `S_tilde_rand = S_hat + D` (`D in E_1(Z/p^3 Z)` random): verify `100.0%` (`1,600/1,600`) exact identity `I_Col(S_tilde_rand) == log_E(z(S_tilde_rand - S_hat)) mod p^3`, and measure empirical MI `(I_Col(S_tilde_rand)/p mod 2 ; x mod 2)` and parity `|Z|`.
    3. Deterministic minimal-integer lift `S_tilde_det` (`x(S_tilde_det) = x(Q) in {0, ..., p-1}`, `y` Hensel-lifted mod `p^3`): verify `100.0%` (`1,600/1,600`) exact identity `I_Col(S_tilde_det) == log_E(z(S_tilde_det - S_hat)) mod p^3`, and measure empirical MI and parity `|Z|` against `x`.
- **Sub-experiment 2B — Non-torsion global `E(Q)` rational-point positive control (`6` rank-1 curves × `8` good ordinary primes = `48` instances, `16` multiples `k` each = `768` recoveries):**
  - Six rank-1 `E / Q` curves with infinite-order rational generators `G_Q in E(Q)`: `y^2 = x^3 - x + 1` `(1, 1)`, `y^2 = x^3 + x + 1` `(0, 1)`, `y^2 = x^3 - 2x + 2` `(1, 1)`, `y^2 = x^3 + 2x + 1` `(0, 1)`, `y^2 = x^3 - 3x + 3` `(1, 1)`, `y^2 = x^3 - 4x + 4` `(0, 2)`.
  - For each curve, select `8` good ordinary primes `p in [1009, 65521]` (`p nmid Delta`, `p nmid t_E`, `gcd(N, p) = 1`, `[N] G_Q != O mod p^2`, and all `16` multiples `[k] G_Q` have `p`-integral projective coordinates), embed `G_Q` and `[k] G_Q` into `E(Z/p^3 Z)`, and verify `100.0%` (`48/48` nonzero `I_Col(G_Q) mod p^2`, `768/768` exact additivity `I_Col([k] G_Q) == k * I_Col(G_Q) mod p^3`, and `768/768` exact `k mod p` recovery!).
- **Sub-experiment 2C — Anomalous `#E(F_p) = p` positive control (`24` curves across `10b..18b`, `16` targets each = `384` recoveries):**
  - Verify `100.0%` (`384/384`) `1`-query recovery of `x mod p` via `(I_Col([p] Q_tilde)/p) * (I_Col([p] P_tilde)/p)^{-1} mod p`, plus `100.0%` lift-independence across distinct lifts of `Q`.

## 4. Panel 3 — Modular Curve `X_0(ell)` (`Phi_ell(j, j') = 0`) & Hecke Correspondence `T_ell` Linearity Audit (`ell in {2, 3, 5}`, `12b..18b`)

- **Cohort (`48` ordinary prime-order curves >= 40 across `b in {12, 14, 16, 18}`, `12` curves/rung):**
  - Ordinary prime-order curves `E / F_p` (`j != 0, 1728`, `N = #E(F_p)` prime, `p == 1 mod 15`, `t_E == 10 mod 15`, so `t_E == 0 mod 5` and `t_E == 1 mod 3`, `t_E^2 - 4p == 0 mod 3`, `N == 7 mod 15`) so that:
    - `ell = 2`: All `3` Vélu 2-isogenies `phi_1, phi_2, phi_3` and duals `hat{phi}_i` are constructed explicitly over `F_{p^3} = F_p[t]/(t^3 + a t + b)` (`144` isogenies);
    - `ell = 3`: All `4` Vélu 3-isogenies `phi_1..phi_4` and duals `hat{phi}_i` are constructed explicitly over `F_p` / `F_{p^3}` via factoring `psi_3(x)` (`192` isogenies, including at least `1` `F_p`-rational 3-isogeny per curve);
    - `ell = 5`: All `6` Vélu 5-isogenies `phi_1..phi_6` and duals `hat{phi}_i` are constructed explicitly over `F_{p^2}` via factoring `psi_5(x)` (`288` isogenies, including `2` `F_p`-rational 5-isogenies per curve).
- **Algebraic & Modular-Polynomial Checks (`624` explicit Vélu `ell`-isogenies across `48` curves):**
  1. `100.0%` exact `Phi_2(j(E), j(E_i)) == 0` (`144/144`) and `Phi_3(j(E), j(E_i)) == 0` (`192/192`).
  2. `100.0%` exact dual composition `hat{phi}_i(phi_i(P)) == [ell] P` (`624/624`).
  3. `100.0%` exact Hecke trace linearity `T_ell([x] P) == [((ell + 1) * ell) * x mod N] P` (`T_2 = [6]`, `T_3 = [12]`, `T_5 = [30]`) across `8` scalars per curve per `ell` (`1,152/1,152` checks), plus `100.0%` inter-curve homomorphism linearity `phi_i([x] P) == [x] phi_i(P)` (`0` nonlinear relation generation).
- **Matched End-to-End ECDLP Benchmark (`12b..18b`, `4` curves/rung × `8` targets/curve = `128` targets/arm, `640` total verified solves):**
  - `direct_rho_w16`: Cold batched `W = 16` `cyclefree_pollard_rho` on `E(F_p)[N]` (`128` solves) + A/A control `direct_rho_w16_aa` (`128` solves, `0` ops30 drift).
  - `hecke_iso_transfer_rho_l3`: Discover `F_p`-rational 3-isogeny `phi : E -> E'`, push `(P, Q) -> (phi(P), phi(Q))`, run matched `W = 16` `cyclefree_pollard_rho` on `E'` (`128` solves).
  - `hecke_correspondence_walk_l3`: Batched `W = 16` Pollard rho with `2/16` partition branches evaluating exact `F_p`-rational 3-isogeny round-trip `hat{phi}(phi(R)) = [3] R` (`128` solves).
  - `hecke_correspondence_walk_l5`: Batched `W = 16` Pollard rho with `2/16` partition branches evaluating exact `F_p`-rational 5-isogeny round-trip `hat{phi}(phi(R)) = [5] R` via quadratic kernel `h(x) = x^2 + s_1 x + s_2 in F_p[x]` (`128` solves).
  - Every `F_p` multiplication, squaring, and inversion (weighted `30` in `ops30`) is charged identically across all arms; every solve is independently verified `[x] P == Q`.

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-MW-COLEMAN-HECKE`)

The obstruction verdict (`CLOSED_OBSTRUCTED`) is **falsified** (`falsifier_triggered = true`) if **any** of the following occurs (with all positive controls passing `100.0%`):
1. **Panel 1 (Monsky–Washnitzer):** Any of the `56` curves fails `tr(M_F) == t_E mod p^3`, `det(M_F) == p mod p^3`, or `alpha_unit^2 - t_E alpha_unit + p == 0 mod p^3`, OR any non-anomalous ordinary curve has `p | (1 - alpha_unit)`.
2. **Panel 2 (Coleman integration):** Any ordinary prime-to-`p` canonical torsion lift `S_hat` yields `I_Col(S_hat) != 0 mod p^3`, OR any non-canonical lift fails `I_Col(S_tilde) == log_E(z(S_tilde - S_hat)) mod p^3`, OR non-canonical Coleman lifts leak secret scalar `x` with `|Z| >= 3.0` (or `MI >= 0.01` bits) on either random or deterministic minimal-integer lifts.
3. **Panel 3 (`X_0(ell)` & Hecke `T_ell`):** Any `ell`-isogeny fails `Phi_ell(j, j') == 0` (`ell in {2, 3}`), `hat{phi}_i(phi_i(P)) == [ell] P`, or `T_ell(P) == [((ell + 1) * ell)] P`, OR any Hecke-transfer / Hecke-correspondence-walk arm achieves median E2E `ops30` `< 1.0x` matched `direct_rho_w16` on any rung `b in {12, 14, 16, 18}`.

## 6. Lean 4 Formalization Scope (`lean/MonskyWashnitzerColemanHecke.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only) formally proving:
1. Coleman torsion-annihilation theorem (`Hom(ZMod N, ZMod (p^r)) = {0}` when `Nat.Coprime N p`), split-lift formal-group noise separation (`I(x, d) = I_fg(d)` independent of hidden `x`), Frobenius eigenspace annihilation (`(1 - alpha) v = 0 -> v = 0`), and non-torsion / anomalous (`N = p`) positive-control injectivity.
2. Exact `2 x 2` Monsky–Washnitzer Cayley–Hamilton identity `M^2 - (tr M) M + (det M) I = 0` over `Int` and `ZMod M`, trace/det multiplicativity, unit-root quadratic factorization `alpha + beta = t_E, alpha * beta = p`, and anomalous unit roots `1 - p (mod p^2)` and `1 - p - p^2 (mod p^3)`.
3. Hecke correspondence linearity (`sum_{i=1}^k [d_i] = [sum d_i mod N]`, `T_ell([x]P) = [(ell+1)*ell*x mod N]P`, concrete `T_2=[6], T_3=[12], T_5=[30]`, bijectivity / zero compression when `Nat.Coprime ((ell+1)*ell) N`, walk-overhead lower bound), and exact classical modular polynomial symmetry `Phi_2(X, Y) = Phi_2(Y, X)`, `Phi_3(X, Y) = Phi_3(Y, X)` with exact CM root verifications.
