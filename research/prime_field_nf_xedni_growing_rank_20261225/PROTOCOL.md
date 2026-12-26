# Protocol: NF-XEDNI-GROWING-RANK-20261225

Date: 2026-12-25
Branch: `research/prime-nf-xedni-growing-rank-20261225`
Directory: `research/prime_field_nf_xedni_growing_rank_20261225/`
Atlas Leads: `LEAD-TRF-global-lift-small-height`, `LEAD-ICP-char0-lifting-xedni-smoothness`
Predecessors (strictly extended, never duplicated):
- `cryptanalysis#3272` (`prime_field_char0_xedni_height_20261222`: over-`Q` 3D LLL slope and `m = 3` collinear triples)
- `cryptanalysis#3392` (`prime_field_padic_canonical_cm_lift_20261222`: Serre–Tate `p`-adic canonical lifts and CM lifts over `Z/p^3Z`)
- Closure Note (`crypto/research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md`, `bounds.md`) Prop 3 (number fields), Prop 4 (Silverman–Suzuki growing rank), and Round 7–8 (`followup_20261118_lift_height`, `followup_20261201_proof`) `r = 7..9` height-ratio and coefficient-bound audits
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

After PR `#3272` (over-`Q` 3D LLL slopes and `m = 3` triples) and PR `#3392` (`p`-adic canonical/CM lifts), three specific open crevices remain on `LEAD-TRF-global-lift-small-height` and `LEAD-ICP-char0-lifting-xedni-smoothness`:

1. **Closure Note Prop 3 (Number-Field Relative-vs-Absolute Height Normalization & Residue Degree `f > 1`):** Replacing `Q` by a degree-`d` number field `K = Q(omega)` with prime ideal `mathfrak{p} | p` of inertia degree `f` (`N(mathfrak{p}) = p^f`) shrinks the **absolute** logarithmic Weil height `h_abs(P_tilde)` by `f/d` on split primes (`f = 1`), raising the question of whether number-field lifting compresses the Mordell–Weil height ball or whether multiplication by `d` coordinates leaves the **relative** height `h_K = d * h_abs` and Minkowski bit-volume strictly invariant (and worsens for inert `f > 1`).
2. **Closure Note Prop 4 & Round 7–8 (`r = 6..12` High-Rank Curve Fitting, Preregistered T3 Basis, & Reused-Mask Escape):** Round 7 left `r = 9` near-inconclusive (`rho_raw ~ 4.28` vs threshold `4.94`, with the unimodular `T3` basis exploratory rather than preregistered), did not test `r = 10, 12` overdetermination/curve-first regimes, and Theorem 2's fresh-mask proof did not cover **reused-mask** trial pools (`C(M, r)` subsets drawn from `M` pre-lifted points).
3. **Concrete 256-Bit Silverman–Suzuki Rank-Growth Margin (`r = 2..32` & `r ~ log p / log log p`):** Concrete Theorem 1 margins with Mazur `T = 16` turn negative for `r >= 7` (`-27.8, -83.5, -149.5` bits at `r = 7, 8, 9`), and Prop 4 leaves open whether growing rank `s ~ 256 / log2(256) = 32` can push packing below `2^{128}` without violating Weierstrass/cubic linear-fit ceilings.

This study resolves all three crevices via three coupled empirical/exact panels in zero-dependency `#![forbid(unsafe_code)]` Rust and a zero-dependency core Lean 4 formalization (`>= 26` theorems, `0 sorry`).

## 2. Panel 1 — Prop 3 Number-Field Lifts (`10b..18b`, `f = 1` Split vs `f = 2` Inert)

- **Four monogenic PID number fields (`O_K = Z[omega]`):**
  1. `q_sqrt_neg1`: `K = Q(sqrt(-1))`, `m(T) = T^2 + 1`, `d = 2`, `D_K = -4` (`f = 1`: `p == 1 mod 4`; `f = 2`: `p == 3 mod 4`).
  2. `q_sqrt_neg3`: `K = Q(sqrt(-3))`, `m(T) = T^2 + T + 1`, `d = 2`, `D_K = -3` (`f = 1`: `p == 1 mod 3`; `f = 2`: `p == 2 mod 3`).
  3. `q_sqrt_2`: `K = Q(sqrt(2))`, `m(T) = T^2 - 2`, `d = 2`, `D_K = 8` (`f = 1`: `p == 1, 7 mod 8`; `f = 2`: `p == 3, 5 mod 8`).
  4. `q_cbrt_2`: `K = Q(2^{1/3})`, `m(T) = T^3 - 2`, `d = 3`, `D_K = -108` (`p == 2 mod 3` splits as `(p) = mathfrak{p}_1 * mathfrak{p}_2` with `mathfrak{p}_1 = (p, omega - r)` of inertia `f = 1` and `mathfrak{p}_2 = (p, omega^2 + r*omega + r^2)` of inertia `f = 2`, where `r^3 == 2 mod p`).
- **Prime bit rungs (`5`):** `b in {10, 12, 14, 16, 18}`. Across all `4 * 2 * 5 = 40` `(K, f, b)` cells, deterministically construct `2` ordinary elliptic curves per cell (`80` curves total; prime order `N = #E(F_p)` for `f = 1`, and `E(F_{p^2})` with non-`F_p` subgroup points for `f = 2`).
- **Exact `i128` LLL congruence lifting:** For each residue `bar{x} in O_K / mathfrak{p}`, construct the rank-`d` `Z`-lattice of `mathfrak{p}` (covolume `N(mathfrak{p}) = p^f`), reduce with exact `i128` LLL, and obtain the exact shortest coset lift `x_tilde in bar{x} + mathfrak{p}` via Babai nearest-plane + exact `[-2, 2]^d` enumeration (`40` points/curve = `80` points/cell = `3,200` lifts). Lift `y_tilde` identically and form `E_tilde(O_K)` reducing to `E mod mathfrak{p}`.
- **Height metrics and OLS slope fits (`10b..18b`):** Measure both the **absolute logarithmic Weil height** `h_abs(alpha) = (1/d) * sum_{sigma: K -> C} log max(1, |sigma(alpha)|)` and the **relative logarithmic Weil height** `h_K(alpha) = d * h_abs(alpha)`, plus total `O_K`-coordinate bit-size `sum_{j=0}^{d-1} log2(max(1, |c_j|))`. Fit OLS slopes vs `log p` against Minkowski's prediction:
  - `slope(h_abs vs log p) = f / d` (`0.500` for `d=2,f=1`; `1.000` for `d=2,f=2`; `0.333` for `d=3,f=1`; `0.667` for `d=3,f=2`),
  - `slope(h_K vs log p) = f` (`1.000` for all `f = 1`; `2.000` for all `f = 2`), demonstrating strict degree-`d` invariance of `Vol(B_K(H)) ~ exp(h_K * r / 2)` and strict worsening for `f > 1`.
- **Exact `m = 3, 4` Mordell–Weil dependency audit (`max |n_i| <= 2`):**
  - **Planted dependent `E(K)` positive controls (`80` trials: `4` fields × `2` arities `m in {3, 4}` × `10` trials across `f = 1, 2`):** Plant an exact `E_tilde(K)` dependency (`max |n_i| <= 2`) on small-height `O_K` points, reduce mod `mathfrak{p}`, lift via LLL, and verify `100.0%` (`80/80`) exact recovery in `E_tilde(K)`.
  - **Blind prime-order `E(F_p)` / `E(F_{p^2})` lifts (`1,280` trials: `4` fields × `2` inertia `f in {1, 2}` × `2` arities `m in {3, 4}` × `5` rungs × `16` trials):** Fit exact Long Weierstrass `E_tilde / K` through `m` LLL-lifted points (`(a_2, a_4, a_6)` for `m = 3`; `(a_2, a_3, a_4, a_6)` for `m = 4`), confirm `E_tilde == E (mod mathfrak{p})`, and search all primitive `n in [-2, 2]^m \ {0}` via two auxiliary good-reduction primes + exact `BigRat` `E_tilde(K)` certification, recording global `E_tilde(K)` relations and non-trivial mod-`mathfrak{p}` relations (subtracting global collisions).

## 3. Panel 2 — Prop 4 & Round 7–8 High-Rank `r in {6, 7, 8, 9, 10, 12}` & Reused-Mask Audit (`8b..14b`)

- **Cohort:** `4` rungs `b in {8, 10, 12, 14}` × `2` fresh ordinary prime-order curves `E(F_p)` per rung = `8` curves (disjoint from Panel 1).
- **Six ranks × two mask models (`16` trials per cell = `768` honest Xedni trials):**
  - `r in {6, 7, 8, 9, 10, 12}`.
  - `fresh_mask`: Fresh uniform masks `(u_i, v_i)` drawn independently per trial.
  - `reused_mask`: Pre-pool `M = 20` masked points `{R_1, ..., R_{20}}` lifted once per curve, drawing distinct `r`-subsets from the pool (`C(20, r)` combinations reusing the same lifted points).
- **Exact rational curve lifting & height proxies:**
  - `r = 6`: Exact 7-coefficient Weierstrass cubic (`6 x 7` `BigInt` Bareiss nullspace) -> exact Long Weierstrass `E' / Q`.
  - `r = 7, 8`: Exact 9-coefficient O-origin plane cubic (`(0:1:0)` on `C`) -> exact Nagell/Connell birational map to `E' / Q`.
  - `r = 9`: Exact 10-coefficient tangent-origin plane cubic (base point `P_1` shifted via tangent line) -> exact Nagell/Connell birational map to `E' / Q`. Both raw tangent-origin height ratio `rho_raw` and the **preregistered unimodular `T3` basis** (`{w_2 + w_3 - w_1, w_2 - w_1, ..., w_9 - w_1}`) height ratio `rho_T3` are recorded.
  - `r = 10, 12`: (i) Exact `r x 10` plane-cubic overdetermination rank test (measuring blind cubic solvability `0%` vs planted `E'(Q)` `100%`), AND (ii) Curve-first minimal-height `E' / Q` lift through `2` lifted points + bounded-height `E'(Q)` rational-point pool (`r` rational points on `E'(Q)` reducing mod `p`, SA-05b regime), measuring `log |Delta(E')|`, `h / log |Delta|`, and exact small-coefficient relations.
- **Exact small-coefficient relation search (Meet-in-the-Middle) & SA-05b global subtraction:**
  - Exhaustive `max |n_i| <= 3` (`7^r` box) via MITM for `r in {6, 7, 8, 9, 10}`; exhaustive `max |n_i| <= 2` (`5^{12}` box) + sparse `max |n_i| <= 3, L1 <= 12` via MITM for `r = 12`.
  - Every candidate passing auxiliary-prime screening is checked in exact `E'(Q)` (`BigRat`) to separate global characteristic-0 `E'(Q)` collisions from non-trivial mod-`p` relations (SA-05b subtraction).
- **Planted rank-deficient positive controls (`r in {9, 10, 12}`, `10` trials each = `30` planted trials):** Plant exact `E'(Q)` dependencies with `max |n_i| <= 2` on `r`-point tuples reducing to `E(F_p)`, verifying `100.0%` (`30/30`) cubic/rank-drop detection and exact `|n_i| <= 2` dependency recovery.
- **Matched `W = 16` `cyclefree_pollard_rho` baseline & A/A control:** On all `8` Panel 2 curves × `16` public targets (`128` targets, `256` total rho + rho_aa solves), verify `100.0%` `[x]P == Q` and `0` A/A work drift, comparing total charged E2E `ops30` (lift + fit + relation search + honest rho fallback on misses) of both `fresh_mask` and `reused_mask` Xedni against cold `W = 16` Pollard rho across every `(b, r)` cell.

## 4. Panel 3 — Concrete 256-Bit Silverman–Suzuki Rank-Growth Margin Audit (`r = 2..32`)

- Evaluates exact 256-bit security margins across `r = 2..32` (with Mazur `T = 16`):
  1. Theorem 1 `C_sharp` and `C_lean` margins (reproducing Closure Note `r = 2..9` margins `+114.8` to `-149.5` bits and extending to `r = 32`), plus Round 7–8 `r = 7, 8, 9` Lemma 3H thresholds (`rho_0 = 32.6, 10.8, 4.94`) compared against Panel 2's measured `rho_raw` and preregistered `rho_T3`.
  2. Theorem 2 unconditional Petsche 2006 Thm 2 constant vs required Lang constant `c_req(r) = lambda_req(r) / log |Delta(E')|` (`r = 2..32`).
  3. Exact Silverman–Suzuki Prop 4 packing threshold `R_min(s) = ((2^{124/s} - 1)/2)^2` required to reach `16 * (1 + 2 * sqrt(R_min))^s >= 2^{128}` at `b = 256`, paired with the Weierstrass 5-coefficient overdetermination `max(0, s - 5)` (`27` at `s = 32`) and plane-cubic 9-parameter overdetermination `max(0, s - 9)` (`23` at `s = 32`).

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-NF-XEDNI-GROWING-RANK`)

The obstruction conclusion for the remaining open crevices of `LEAD-TRF-global-lift-small-height` and `LEAD-ICP-char0-lifting-xedni-smoothness` is **falsified** (`falsifier_triggered = true`) if **any** of the following holds (with all positive controls passing `100.0%`):
1. **Panel 1 (Prop 3 number-field compression):** Any `(K, f)` stratum has relative-height slope `slope(h_K vs log p) < 0.85 * f` (contradicting Minkowski `f * log p` invariance), OR blind `E(K)` lifts yield any non-trivial global `E_tilde(K)` dependency or non-trivial mod-`mathfrak{p}` relation rate exceeding generic `N_rel / p^f` with `z >= 3.0`.
2. **Panel 2 (Prop 4 / Round 7–8 high-rank & reused-mask):** Either `fresh_mask` or `reused_mask` Xedni achieves non-trivial (post-SA-05b global subtraction) mod-`p` relation yield exceeding generic with `z >= 3.0` on `b >= 10`, OR achieves total charged E2E `ops30` `< 1.0x` matched cold `W = 16` `cyclefree_pollard_rho` in any `(b, r)` cell, OR any blind `r in {10, 12}` tuple admits a linear plane-cubic fit (`rank < 10`).
3. **Panel 3 (256-bit Silverman–Suzuki):** Any rank `s <= 9` achieves `16 * (1 + 2 * sqrt(R))^s >= 2^{128}` with `R <= 10^4` (polynomial height ratio), OR `s = 32` avoids overdetermination (`s <= 9`).

## 6. Lean 4 Formalization Scope (`lean/NfXedniGrowingRank.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only) formally proving:
1. Prop 3 number-field height normalization invariance (`[K:Q] * h_abs = h_K`, `p^f >= p`, strict inert blowup `p^f > p` for `p >= 2, f >= 2`, lattice-dimension cancellation `d * (f / d) = f >= 1`, Minkowski volume invariance).
2. Weierstrass 5-coefficient (`r >= 6`, gap `r - 5`) and general plane-cubic 9-parameter (`r >= 10`, gap `r - 9`) linear-fit overdetermination ceilings, plus Silverman–Suzuki `s = 256 / 8 = 32` exceedance and Round 7–8 `T3` unimodular bijection over `Z^r`.
3. Reused-mask combinatorial budget floor (`M` distinct lifts, `C(M, r)` union bound, E2E cost lower bound, SA-05b global-subtraction monotonicity), Mazur `T <= 16` scaling margins, and exact integer 256-bit Silverman–Suzuki packing thresholds (`s = 2, 6, 9, 32`).
