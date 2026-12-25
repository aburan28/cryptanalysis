# Protocol: WEIL-TORELLI-DIHEDRAL-PRYM-20261225

- **Study ID:** `EXP-WEIL-TORELLI-DIHEDRAL-PRYM-001`
- **Branch:** `research/prime-weil-torelli-dihedral-prym-20261225`
- **Directory:** `research/prime_field_weil_torelli_dihedral_prym_20261225/`
- **Leads Resolved:** `LEAD-TRF-weil-restriction-jacobian-class` (`IDEA-20261024-a29e53`), `LEAD-TRF-same-field-genus-g-embedding`
- **Scope:** Public synthetic toy curves only (`q in {2, 3, 5, 7}` for Arm A; synthetic `12..18`-bit prime-order curves over `F_p` for Arm B). Zero real-world targets.
- **PCC Standing:** Every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Research Questions

### Arm A — Exhaustive `q = 2, 3` Weil-Restriction Torelli Census (`LEAD-TRF-weil-restriction-jacobian-class` / `IDEA-20261024-a29e53`)

1. **`n = 2` Control (`q in {2, 3, 5, 7}`):** Enumerate all smooth genus-2 hyperelliptic curves over `F_2` (`y^2 + h(x) y = f(x)`, `deg h <= 3`, `deg f <= 6`) and `F_3, F_5, F_7` (`y^2 = f(x)`, `deg f in {5, 6}`, square-free). Classify every ordinary `E / F_{q^2}` trace `t_E` into `irreducible` vs `reducible` (`P_E(T^2) = 1 - t_E T^2 + q^2 T^4`), record exact hits per `t_E` and per `{t_E, -t_E}` twist pair, and verify the exact Newton-identity obstruction `N_2 >= N_1 <=> t_E <= (q^2 - q)/2` and Howe–Nart–Ritzenthaler `(0, 1 - 2q)` obstruction.
2. **`n = 3` Exhaustive `q = 2` & `q = 3` Census + Fixed-Seed `q = 5, 7` Samples:**
   - Enumerate all ordinary non-subfield irreducible Weil-restriction classes `Res_{F_{q^3}/F_q}(E)` with `L_W(T) = P_E(T^3) = 1 - t_E T^3 + q^3 T^6` (`t_E != a^3 - 3 q a`, `p \nmid t_E`, `|t_E| < 2 q^{3/2}`), explicitly verifying realization of every target trace by a concrete smooth elliptic curve `E / F_{q^3}`, and partitioning by `{t_E, -t_E}` twist pair, `t_E` parity, and `#E(F_{q^3}) mod 4`.
   - **`q = 2` (100% Exhaustive + `PGL_3(F_2)`-Orbit Classification):**
     - Exhaustively enumerate all smooth genus-3 hyperelliptic curves `y^2 + h(x) y = f(x)` over `F_2` (`deg h <= 4`, `deg f <= 8`, exact smoothness over `F_2`-bar via `gcd(h, h'^2 f + f'^2) = 1` + infinity check).
     - Exhaustively enumerate all `2^{15} - 1 = 32,767` nonzero homogeneous ternary quartics `F(X,Y,Z) in F_2[X,Y,Z]_4`, testing exact smoothness over `F_2`-bar (checking `F = F_X = F_Y = F_Z = 0` over `F_2, F_4, F_8, F_{16}` — proven necessary and sufficient for plane quartics!), computing exact `(#C(F_2), #C(F_4), #C(F_8))` and exact `L_C(T)`, AND classifying all smooth quartics in the `(a_1, a_2) = (0, 0)` slice into exact `PGL_3(F_2)` isomorphism orbits.
     - Cross-check brute-force `32,767` counts against the `PGL_3(F_2)` canonical 3-point-set orbit decomposition (`7` collinear + `28` non-collinear = `35 = C(7, 3)`).
   - **`q = 3` (100% Exhaustive Hyperelliptic + 100% Exhaustive `(a_1, a_2) = (0, 0)` Plane Quartics via Canonical `PGL_3(F_3)` 4-Point Orbits):**
     - Exhaustively enumerate all smooth genus-3 hyperelliptic curves `y^2 = f(x)` over `F_3` (`deg f in {7, 8}`, square-free).
     - Exhaustively enumerate all smooth plane quartics over `F_3` with `#C(F_3) = 4` (`a_1 = 0`) using the exact 3-orbit `PGL_3(F_3)` partition of 4-element subsets of `P^2(F_3)` (`13` collinear + `468` three-collinear-plus-one + `234` general-position = `715 = C(13, 4)`), checking exact smoothness over `F_3, F_9, F_{27}, F_{81}` (exact over `F_3`-bar!), and weighting each canonical orbit by its exact orbit size (`13`, `468`, `234`) to recover exact total counts over all `7,174,453` projective ternary quartics.
     - Also sweep the full Ciani/bielliptic diagonal-quartic stratum (`a X^4 + b Y^4 + c Z^4 + d X^2 Y^2 + e X^2 Z^2 + f Y^2 Z^2 = 0`) and report per-class involution / Ciani membership and explicit `F_q`-isogeny degree floor (`deg = 8` for `(2,2,2)` Ciani when `4 | #E(F_{q^3})` vs `deg >= ell^3 >= 27` for odd `#E(F_{q^3})` where `E[2](F_{q^3}) = {0}`).
   - **`q = 5, 7` Fixed-Seed Stratified & Random Samples:**
     - Deterministic fixed-seed samples (`SEEDS.json`) of smooth genus-3 hyperelliptic curves (`q = 5` exhaustive / `q = 7` sampled `100,000`), smooth plane quartics (`100,000` at `q = 5`, `40,000` at `q = 7`), and Ciani stratum sweeps, plus A/A deterministic replay check and log-log curve-per-class slope check against the `IDEA-20261024-a29e53` density heuristic `e(3) = 3`.

### Arm B — Same-Field `F_p` Bielliptic & Non-Cyclic Dihedral (`S_3`, `D_6`, `D_4`) Prym Correspondences (`12..18b` Prime-Order `E(F_p)`)

1. **Cohort (`48` Prime-Order Ordinary Curves `E / F_p`):**
   - For each bit-size rung `b in {12, 14, 16, 18}`, deterministically generate `12` distinct prime-order ordinary elliptic curves `E : Y^2 = X^3 + A X + B` over `F_p` (`p = 3 mod 4`, `N = #E(F_p)` prime, `j(E) != 0, 1728`, `A != 0`, `B != 0`), `48` curves total.
2. **Four Explicit Same-Field `F_p` Correspondences (Verified on 100% of Cohort):**
   - **B1 — Bielliptic Genus-2 (`deg = 2`, `C_2` involution):** Choose `s in F_p` with `-(s^3 + A s + B)` a nonzero square in `F_p`; shift `E_s : Y^2 = f_3(X) = (X+s)^3 + A(X+s) + B`; construct smooth genus-2 bielliptic curve `C_2 : y^2 = f_3(x^2)` with `Jac(C_2) ~ E_s x E'` over `F_p`, exact balanced Mumford pullback `phi_1^* : E_s(F_p) -> Jac(C_2)(F_p)` and exact root-free pushforward `phi_{1,*} : Jac(C_2)(F_p) -> E_s(F_p)`. Verify `phi_1^*(P+Q) = phi_1^*(P) + phi_1^*(Q)` and `phi_{1,*}(phi_1^*(P)) = [2] P` on 100% of curves.
   - **B2a — Non-Cyclic `S_3` Trigonal Genus-2 (`deg = 3`, `S_3` monodromy):** Construct smooth odd-degree quintic `C_{S_3} : v^2 = -4(3 u^2 + 4 A)(u^3 + A u + B)` covering `E` via `z = v/(3 u^2 + 4 A)`, `X = u + z^2`, `Y = z(3 u + 2 z^2)/2` (cubic `z^3 - 3 X z + 2 Y = 0`, discriminant `-108(A X + B)`, exact `S_3` monodromy over `F_p(E)`!). Verify exact Cantor Mumford pullback `phi_{S_3}^*` and pushforward `phi_{S_3,*}` with `phi_{S_3,*}(phi_{S_3}^*(P)) = [3] P` on 100% of curves.
   - **B2b — Non-Cyclic Dihedral `D_6 = S_3 x C_2` Genus-3 (`deg = 6`):** Parametrize the smooth conic `z_1^2 - 3 u^2 = 4 A` over `F_p` to obtain the unramified double cover `C_{D_6} : W^2 = -4 Q(t)(P(t)^3 + A P(t) Q(t)^2 + B Q(t)^3)` (`deg 8`, smooth genus 3) of `C_{S_3}`. Verify exact degree-6 fiber pullback `phi_{D_6}^*(P)` and `phi_{D_6,*}(phi_{D_6}^*(P)) = [6] P` on 100% of curves.
   - **B2c — Non-Cyclic Dihedral `D_4` Degree-4 (`deg = 4`, `g = 4`):** Using the `-(s^3 + A s + B) = c_0^2` factorization `f_3(x^2) = g_3(x) (-g_3(-x))` over `F_p`, construct the non-Galois `D_4` degree-4 cover `C_{D_4} : u^2 = g_3(x), v^2 = -g_3(-x)` over `E_s` (whose Galois closure over `E_s` is `D_4`). Verify exact degree-4 fiber pullback `phi_{D_4}^*(P)` and `phi_{D_4,*}(phi_{D_4}^*(P)) = [4] P` on 100% of curves.
3. **Smooth-Divisor Splitting Anomaly Audit:**
   - Measure complete `F_p`-rational splitting rates into a factor base of size `B` (both full `B = p/2` and sub-linear `B = floor(2 p^{1/2})` x-coordinates) for `phi_{S_3}^*(E(F_p))` vs random `Jac(C_{S_3})(F_p)` divisors, `phi_1^*(E(F_p))` vs random `Jac(C_2)(F_p)` divisors, and `phi_{D_6}^*(E(F_p))` / `phi_{D_4}^*(E(F_p))` fibers against exact Weil/Chebotarev expectations (`(B/p)^g / g!` for reduced degree-`g` divisors, `1/6` / `1/8` for `S_3` / `D_4` complete fiber splitting).
4. **Matched Cold E2E Synthetic Solves (`48` Prime-Order Curves, `12b..18b`) + Positive Control:**
   - On every curve `(E, G, Q = [x]G)` (`48` curves, deterministic `SEEDS.json`), run four matched cold E2E solvers with identical `ops30 = muls + sqrs + 30 * invs` accounting and exact `[x_rec]G == Q` verification:
     1. `cyclefree_pollard_rho` (`W = 16` cycle-free walk on `E(F_p)`),
     2. `cyclefree_pollard_rho_aa` (matched A/A independent-seed control),
     3. `bielliptic_g2_jac_ic` (same-field optimal 2-LP signed-graph Gaudry index calculus on `Jac(C_2)(F_p)` via `phi_1^*` + auxiliary `E'` shift),
     4. `s3_trigonal_g2_jac_ic` (same-field optimal 2-LP signed-graph Gaudry index calculus directly inside `phi_{S_3}^*(E(F_p)) subset Jac(C_{S_3})(F_p)` with zero cofactor shift).
   - Also run `planted_smooth_jac_g2_control` (12 planted smooth-divisor instances in `Jac(C_{S_3})(F_p)` verifying `100%` exact Cantor + Gauss-mod-`N` DLP recovery) and fit OLS log-log scaling exponents with 95% bootstrap/analytic confidence intervals across `12b..18b`.

### Lean 4 Formalization (`lean/WeilTorelliDihedralPrym.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only), proving `>= 32` theorems covering:
1. Weil-restriction characteristic polynomial `P_E(T^n) = 1 - t_E T^n + q^n T^{2n}` Newton-identity point-count identities (`N_1 = q + 1`, `N_2 = q^2 + 1`, `N_3 = q^3 + 1 - 3 t_E`), subfield factorization identity `(1 - a T + q T^2) | (1 - (a^3 - 3 q a) T^3 + q^3 T^6)`, and exact group-order equality `#Jac(C)(F_q) = #E(F_{q^n}) = q^n + 1 - t_E`.
2. Exact Torelli Hasse–Weil defect and non-negativity obstructions: `N_2 >= N_1 => 2 t_E <= q^2 - q` (`n = 2`, ruling out `t_E = 3` at `q = 2` and `t_E in {4, 5}` at `q = 3`), `N_3 >= N_1 => 3 t_E <= q^3 - q` (`n = 3`, ruling out `t_E = 3` at `q = 2`), odd-`t_E` vs `#E(F_{q^3})` parity theorem for odd `q`, and Ciani `(2,2,2)` `4 | #E(F_{q^3})` / `2`-torsion obstruction for odd `#E(F_{q^3})`.
3. Exact same-field `F_p` ambient-inflation obstruction theorem: for every genus `g >= 2`, the Gaudry/Diem/Enge–Gaudry index-calculus complexity exponent `2 - 2/g` satisfies `2 - 2/g >= 1 > 1/2` (strict gap `>= 1/2` above Pollard rho `1/2`, strictly increasing with `g`: `1 < 4/3 < 3/2 < 8/5`), ambient Jacobian inflation `|Jac(C)| ~ p^g` vs `|E| ~ p`, and exact DLP equivalence `phi_*(phi^*(P)) = [deg phi] P` whenever `gcd(deg phi, N) = 1`.

## 2. Invalidation & Stop Rules

- **Invalidation:** Any elliptic-curve target trace failing realization; any canonical-orbit vs brute-force mismatch on `F_2`; any `phi^*` / `phi_*` homomorphism or `[deg phi] P` identity failure; any E2E solve failing `[x_rec]G == Q`; any `sorry` or non-standard axiom in Lean 4; or any `benchrec` wall time `>= 45 s`.
- **Bounded Loops:** Every search, enumeration, Pollard walk, and Gaudry relation loop has a strict deterministic upper cap.
- **Immutability:** `PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` are frozen in Commit 1 and will not be edited afterward.
