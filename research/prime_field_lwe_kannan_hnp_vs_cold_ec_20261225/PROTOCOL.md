# Protocol: Wave 93C — Kannan-Embedding `LLL` / Babai `CVP` on Small-Error `LWE` & Biased-Nonce ECDSA `HNP` vs Cold Prime-Order `E(F_p)` Coordinate Lattices (`PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225`)

- **Study ID:** `PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225`
- **Experiment ID:** `EXP-PLWE-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_lwe_kannan_hnp_vs_cold_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Research Question

Kannan's `SVP` embedding paired with `LLL` and Babai's nearest-plane `CVP` breaks both small-error `LWE` (`b = A s + e mod q`, `|e_i| <= B << q`) and biased-nonce ECDSA / Boneh–Venkatesan Hidden Number Problem (`HNP`: `s_i k_i = h_i + r_i d mod N`) in polynomial time because the secret enters **linear modular equations with a bounded small error vector** well below the lattice Gaussian heuristic `GH(L)`. Does embedding coordinate-only prime-order `E(F_p)` points `(G, Q, Q + G, ..., Q + [m]G)` into a Kannan / Babai `LWE`/`HNP` lattice yield any short target vector below the Minkowski / Gaussian-heuristic floor — or does the nonlinear `F_p`-coordinate / `F_N`-scalar mismatch destroy the Kannan unique-SVP gap completely [pcc:unverified]?

## 2. Five-Panel Experimental Architecture

### 2.1 Panel 1 — Live `LWE` Kannan-Embedding `LLL` + Babai `CVP` Positive Control A (`24` Primes `q`, `12b..22b`, `n = 4`, `m = 8`)
- **Prime Schedule:** `24` primes `q` across `b in {12, 14, 16, 18, 20, 22}` (`4` primes per bit size, deterministically drawn from `SEEDS.json`).
- **Instance Generation:** Full-rank `A in F_q^{8 x 4}` (top `4 x 4` block `A_1` verified invertible mod `q`), secret `s in F_q^4`, centered error `e_i in [-B, B]`, `b = A s + e mod q`.
- **Exact `q`-ary & Kannan Lattice Construction:**
  - Exact `8 x 8` integer basis of `L_q(A) = { (u_1, u_2) in Z^8 : u_2 = C u_1 mod q }` with `C = A_2 A_1^{-1} mod q`, exact determinant `det(L_q(A)) = q^{m-n} = q^4`, and Gaussian heuristic `GH(L_q(A)) = sqrt(m / (2 * pi * e)) * q^{(m-n)/m}`.
  - Exact `9 x 9` Kannan embedding basis appending `(b_0, ..., b_7, M_K)` with `M_K = max(1, B)`, containing the planted short vector `(e_0, ..., e_7, M_K)`.
  - Exact zero-dependency integer-unimodular `LLL` (`delta = 0.99`) + Babai nearest-plane `CVP` solver in Rust (`#![forbid(unsafe_code)]`).
- **Regimes Measured:**
  1. **Low-noise regime (`B = floor(q^{0.20})`):** Verify `24/24` (`100.0%`) exact recovery `s_rec == s` and `b == A s_rec + e_rec (mod q)` with `O(1)` operation scaling vs `log2(q)` (`OLS ~ 0.00 << 0.50`) [pcc:unverified].
  2. **Phase-transition cliff sweep (`24` primes x `10` noise ratios = `240` instances):** Sweep `B_ratio in {0.10, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.25, 1.60, 2.20}` where `B = max(1, round(B_ratio * GH(L_q(A)) / sqrt(m / 3)))`, mapping the exact `100% -> 0%` collapse as `||e||_2 / GH(L_q(A))` crosses `1.0` [pcc:unverified].

### 2.2 Panel 2 — Live Biased-Nonce ECDSA / `HNP` Kannan-`LLL` Positive Control B (`24` Prime-Order `E(F_p)` Curves, `14b..22b`)
- **Curve Schedule:** `24` prime-order short-Weierstrass curves `E(F_p)` across `b in {14, 16, 18, 20, 22}` (`4, 5, 5, 5, 5` curves per bit size), prime order `N = #E(F_p)`, generator `G`, secret key `d in [1, N-1]`, public key `Q = [d]G`.
- **Biased-Nonce Arm (`24` curves, `m = 6` genuine ECDSA signatures):**
  - Generate `m = 6` verified ECDSA signatures `(r_i, s_i)` on known hashes `h_i` with biased nonces `1 <= k_i <= B_k = min(N / 16, floor(N^{0.60}))` (`>= 4` zero MSBs), checking genuine ECDSA verification `x([h_i s_i^{-1}]G + [r_i s_i^{-1}]Q) mod N == r_i` on every signature.
  - Form exact Boneh–Venkatesan / Nguyen–Shparlinski `(m + 2) x (m + 2)` (`8 x 8`) centered Kannan-HNP lattice from `t_i = r_i s_i^{-1} mod N`, `u'_i = (-h_i s_i^{-1} + B_k / 2) mod N`, `scale = max(1, (2 * N) / B_k)`.
  - Run exact `LLL` (`delta = 0.99`) + Babai nearest-plane `CVP`; verify `24/24` (`100.0%`) exact `[d_rec]G == Q` recovery in `O(1)` (`OLS ~ 0.00 << 0.50`), beating matched `W = 16` cycle-free Pollard rho by `> 50x` at `22b` [pcc:unverified].
- **Unbiased-Nonce Negative Control (`24` curves, `m = 6` uniform nonces `k_i in [1, N-1]`):**
  - Run the exact same Kannan-`LLL` + Babai `CVP` solver on unbiased ECDSA signatures and verify sharp collapse to `0/24` (`0.0%`) recoveries [pcc:unverified].
- **Matched `W = 16` Pollard Rho Reference (`24` curves `14b..22b`, `48` targets):**
  - Run matched `W = 16` cycle-free Pollard rho (`2` targets per curve, `100%` `[d_rec]G == Q` verified) to directly measure the `22b` speedup ratio of biased-nonce HNP over Pollard rho [pcc:unverified].

### 2.3 Panel 3 — Core Prime-Field Cold `E(F_p)` Coordinate-`LWE`/`HNP` Non-Linearity & Minkowski Wall (`28` Cold Prime-Order Curves `12b..18b`)
- **Curve Ensemble:** `28` cold prime-order `E(F_p)` curves across `b in {12, 14, 16, 18}` (`7` curves per bit size: `2` `j = 0`, `2` `j = 1728` cofactor-2 with prime subgroup order `N`, and `3` generic prime-order short-Weierstrass curves per bit size).
- **Panel 3A (Absence of Linear Error Relation in Cold `(G, Q, Q + [i]G)` Coordinates — `28,000` Targets):**
  - Across `28` curves x `1,000` targets `k in [1, N-1]` (`28,000` targets) with `m = 6`, evaluate `3` coordinate-to-`LWE`/`HNP` encodings:
    1. `enc1_linear_x`: `e_i = center_mod(x([k+i]G) - x([i]G) * k, N)` for `i = 1..6` (`M = N`).
    2. `enc2_mult_lwe`: `e_i = center_mod(x([i+1]Q) - (i+1) * x(Q), p)` for `i = 1..6` (nontrivial multiples `[2]Q..[7]Q`, `M = p`).
    3. `enc3_add_defect`: `e_i = center_mod(x([k]G) + x([i]G) - x([k+i]G), p)` for `i = 1..6` (`M = p`).
  - Measure:
    - Uniform noise floor ratio `R_unif = ||e||_2 / (sqrt(m) * M / sqrt(12))` (uniform `[-M/2, M/2]^m` expectation `~ 1.000`).
    - Gaussian-heuristic ratio `||e||_2 / GH(L)` against `GH(L) = sqrt(m / (2 * pi * e)) * M^{(m-1)/m}`.
    - Discriminative `AUC` (predicting `k >= N/2` from `||e||_2`) and Miller–Madow bias-corrected mutual information `MI_bc` (bits) between `e_1` and `k`.
- **Panel 3B (Live Kannan-`LLL` & Babai `CVP` Cold-Lattice Audit — `280` Cold Trials):**
  - Across `28` curves x `10` targets (`280` trials), construct the exact `(m + 2) x (m + 2)` (`8 x 8`) Kannan-`LLL` lattice from `(t_i, u_i) = (x([i]G) mod N, x(Q + [i]G) mod N)` (`i = 1..6`), run exact `LLL` + Babai `CVP`, measure `||v_1|| / GH(L)` and unique-SVP gap `||b_2^*|| / ||v_1||`, and count exact `[k_cand]G == Q` recoveries (expected `0/280`, `0/28` curves) [pcc:unverified].
- **Panel 3C (Exact Unique-SVP Gap Collapse Calibration):**
  - Contrast empirical unique-SVP gap `GH / ||e||` and `||b_2^*|| / ||v_1||` directly across Panel 1 low-noise `LWE` (`>> 2.0`), Panel 2 biased `HNP` (`>> 2.0`), Panel 2 unbiased `HNP` (`~ 1.0`), and Panel 3B cold `E(F_p)` coordinate lattices (`~ 1.0`, zero gap) [pcc:unverified].

### 2.4 Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order Curves `12b..18b` + `LWE`/`HNP` Controls)
Compare five live implementations under uniform operation counting, exact wall time, peak memory, verification rate, and OLS log-log scaling slope:
1. `lwe_kannan_lll_o1_control` (`24/24` verified across `12b..22b`)
2. `ecdsa_biased_hnp_lll_o1_control` (`24/24` verified across `14b..22b`)
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` cold `12b..18b` curves, `4` targets/curve, `O(sqrt(N))`, `O(1)` RAM)
4. `cold_ec_coord_lwe_kannan_probe` (`280` cold trials across `28` curves, `0/28` cold solves)
5. `cold_ec_unbiased_hnp_probe` (`280` cold unbiased-ECDSA trials across `28` curves, `0/28` cold solves)

### 2.5 Panel 5 — Zero-Dependency Core Lean 4 Formalization (`lean/LweKannanHnpVsColdEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.
- Certifies: exact `LWE` linear relation & Kannan embedding membership `(e, M_K) in L_K` with exact norm `||e||^2 + M_K^2`; exact ECDSA `HNP` congruence `t_i d - u_i + k_i = 0 (mod N)` & biased-nonce short-vector norm; exact unbiased-nonce `HNP` / uniform-error Minkowski volume wall (`Vol([-N/2, N/2]^m) = N^m >= det(L)`); pure-`(G, Q)` coordinate-shift simulator equivalence (`Q + [i]G` deterministic from `(G, Q)` alone) & `F_p`-coordinate/`F_N`-scalar non-linearity; LLL Lovász factor, generic `Omega(sqrt(N))` square-root wall, and exact `2^256` `secp256k1` arithmetic certification [pcc:unverified].

## 3. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any failed `s_rec == s` in Panel 1 low-noise `LWE`, any failed ECDSA signature verification or failed `[d_rec]G == Q` in Panel 2 biased `HNP`, any failed `[k_rec]G == Q` in Pollard rho, or any nonzero `sorry` / non-standard axiom in Lean invalidates the study.
- Every empirical metric, ratio, exponent, or finding in `.md`, `.yaml`, and PR prose carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
