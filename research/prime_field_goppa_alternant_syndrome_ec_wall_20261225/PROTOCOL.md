# Protocol: `PRIME-POST-QUANTUM-GOPPA-ALTERNANT-SYNDROME-EC-WALL-20261225` (`EXP-PGOP-001`)

**Wave:** 100B — Prime-Field `E(F_p)` ECDLP Research Campaign
**Date:** 2026-12-26
**Branch:** `research/prime-goppa-alternant-syndrome-ec-20261225`
**Seed Manifest:** `research/prime_field_goppa_alternant_syndrome_ec_wall_20261225/SEEDS.json`

All empirical expectations, parameter counts, and target bounds in this protocol carry `[pcc:unverified]`.

---

## 1. Scientific Objective

Algebraic-geometry (AG), Goppa, Alternant, and Generalized Reed–Solomon (GRS) codes (the algebraic foundation of Classic McEliece) admit polynomial-time `O(t^2)` bounded-distance syndrome decoding via the Sugiyama Extended Euclidean Algorithm (`omega(z) = sigma(z) * S(z) mod z^{2t}`), Chien error-locator root search, and Forney error-magnitude evaluation — exponentially outperforming generic Information Set Decoding (`C(n, t)` combinatorial search) on structured codes.

This study methodically tests whether **Reed–Solomon / Alternant Sugiyama-EEA key-equation decoding, genus-`1` elliptic-curve AG-code parity-check syndrome decoding, or Goppa locator-polynomial inversion** yields **any** sub-rho (`< O(sqrt(N))`) shortcut on cold prime-order `E(F_p)` ECDLP, and formally certifies the exact structural obstructions in zero-dependency Core Lean 4 (`v4.34.1`).

---

## 2. Experimental Design (Five Rigorous Panels)

All random instances are deterministically generated from `SEEDS.json` (`splitmix64-v1`) using a zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`). Every curve is verified to be non-singular (`4a^3 + 27b^2 != 0 mod p`) with exact prime group order `N = #E(F_p)` satisfying `gcd(N, p) = 1` (ordinary non-anomalous) and verified generator `G` of exact order `N` (`[N]G = O`, `G != O`).

### Panel 1 — Positive Control A: Live `O(t^2)` Reed–Solomon / Alternant Sugiyama-EEA + Chien + Forney Decoding over `F_p`

- **Instances:** `24` primes spanning `12..20b` (`bit_schedule` in `SEEDS.json`) × `4` error weights `t in {2, 4, 6, 8}` = `96` exact GRS/Alternant decoding instances (`n = 48`) [pcc:unverified].
- **Code & Syndrome:** Distinct evaluation points `alpha_0, ..., alpha_{n-1} in F_p^*` and non-zero column multipliers `v_0, ..., v_{n-1} in F_p^*`, parity-check matrix `H_{j, i} = v_i * alpha_i^j` (`0 <= j < 2t`). For each planted error vector `e in F_p^n` of Hamming weight `t`, compute `S(z) = sum_{j=0}^{2t-1} S_j z^j`.
- **Algorithm:**
  1. Run exact `F_p[z]` Sugiyama Extended Euclidean Algorithm starting from `(r_{-1}, r_0) = (z^{2t}, S(z))`, `(t_{-1}, t_0) = (0, 1)`, halting at the first remainder with `deg(r_k) < t`. Normalize by `t_k(0)^{-1}` to obtain `(sigma(z), omega(z))`. Verify `(sigma * S - omega) mod z^{2t} == 0`.
  2. Run Chien search over `alpha_i^{-1}` (`0 <= i < n`) to locate error support `I_rec = { i : sigma(alpha_i^{-1}) == 0 }`.
  3. Apply the Forney formula `e_i = -alpha_i * omega(alpha_i^{-1}) / (v_i * sigma'(alpha_i^{-1})) mod p` for each `i in I_rec`.
- **Measurements:** Exact recovery count (`e_rec == e_true`, target `96/96` = `100.0%`), exact key-equation residual (`0`), exact field-op count (`mul + add + inv`), `OLS` slope of `log2(ops)` vs `log2(p)` (expected `~ 0.00 << 0.50`), `OLS` slope of `log2(eea_ops)` vs `log2(t)` (confirming `O(t^2)`), and speedup ratio vs `C(n, t)` brute-force syndrome search [pcc:unverified].

### Panel 2 — Positive Control B: Live Elliptic-Curve Genus-`1` AG-Code Construction & Exact Hamming-Error Syndrome Decoding on `E(F_p)` Points

- **Instances:** `24` prime-order `E(F_p)` curves spanning `12..18b` × `2` planted Hamming-error weights `t in {2, 4}` = `48` instances [pcc:unverified].
- **Construction:** On each curve `E: y^2 = x^3 + a x + b`, select `n = 28` distinct affine points `P_1, ..., P_n in E(F_p) \ {O}` and pole order `m = 12` (Goppa designed distance `d^* = m = 12`, decoding threshold `floor((d^* - 2)/2) = 5 >= max(t) = 4`). Form the `m x n` parity-check matrix `H_{AG}` by evaluating the Riemann–Roch basis `L(m(O)) = span{1, x, y, x^2, xy, x^3, x^2 y, ...}` at `P_1, ..., P_n`. Verify exact full rank `rank(H_{AG}) = m = 12` (code dimension `k_AG = n - m = 16`).
- **Algorithm (Skorobogatov–Vlăduţ Genus-`1` Basic AG Syndrome Decoder):**
  1. Given syndrome `s = H_{AG} y = H_{AG} e` (using ONLY `s`, no knowledge of `e`), compute the syndrome multiplication matrix `S_{a,b} = sum_{u=0}^{m-1} M_{a,b,u} s_u` for `f_a in L((t+1)(O))` and `f_b in L((m-t-1)(O))` by exact coordinate-ring reduction `y^2 = x^3 + a x + b`.
  2. Solve the homogeneous `F_p`-linear system `sum_{a=0}^t S_{a,b} c_a = 0` for a nonzero error-locating function `h = sum c_a f_a in L((t+1)(O))`.
  3. Find the zero set `Z = { i : h(P_i) == 0 }` (`|Z| <= t + 1 < m`).
  4. Solve `H_{AG}|_Z * e_Z = s` via exact `F_p` Gaussian elimination to recover `e_rec`.
- **Measurements:** Exact full-rank verification (`24/24`), exact recovery rate `e_rec == e_true` (`48/48` = `100.0%`), `OLS` slope of `log2(ops)` vs `log2(p)` (`~ 0.00`), confirming elliptic AG codes decode Hamming errors cleanly on `E(F_p)` without exposing `dlog_G` [pcc:unverified].

### Panel 3A — Exact Group-vs-Code Zero-Redundancy & Non-Linearity Wall on Cold `E(F_p)`

- **Instances:** `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` per bit-size) × `1,000` cold random targets `Q = [k]G` (`k in [1, N-1]`) = `28,000` cold targets [pcc:unverified].
- **Obstruction 1 (Non-linearity `Hom(E(F_p), F_p^r) = {0}`):**
  - Verify `gcd(N, p) == 1` on `28/28` curves.
  - Across `1,000` random pairs `(P, Q)` per curve (`28,000` pairs total), measure the exact rate of `x(P + Q) != x(P) + x(Q) mod p` (expected `> 99.99%`).
  - Solve the homogeneous affine-homomorphism system `(x(P+Q)-x(P)-x(Q)) c_1 + (y(P+Q)-y(P)-y(Q)) c_2 - c_0 = 0 mod p` on `32` pairs per curve: verify full rank `3` (`kernel = {0}`) on `28/28` curves.
  - Attempt an `F_p`-linear parity-check regression `x([k]G) = sum_{j=0}^{b-1} w_j k_j mod p` from `b + 8` training pairs per curve and test on held-out targets: verify `0/28` curves admit an `F_p`-linear parity-check syndrome representation [pcc:unverified].
- **Obstruction 2 (Zero-redundancy & full-weight scalar wall):**
  - Representing `k in [1, N-1]` over the `b` binary generators `[2^j]G` (`0 <= j < b`) yields `n = b`, `k_code = b`, redundancy `n - k_code = 0`, Singleton bound `d <= 1`, and unique bounded-distance decoding radius `t_unique = floor((d - 1)/2) = 0`.
  - Measure empirical normalized scalar Hamming weight `wt(k) / b` across all `28,000` cold targets (expected mean `~ 0.50`, min `> 0`, `100%` of targets strictly above `t_unique = 0`) [pcc:unverified].

### Panel 3B — Cold `E(F_p)` Sugiyama-EEA Synthetic-Syndrome & Locator-Root Independence Wall

- **Instances:** Same `28` cold prime-order `E(F_p)` curves (`12..18b`) × `1,000` cold targets `Q = [k]G` per curve (`28,000` targets) × `t in {4, 8, 12}` (`84,000` cold Sugiyama-EEA invocations) plus matched uniform-random syndromes `S_null(z) in F_p[z]_{<2t}` [pcc:unverified].
- **Method:** Form the synthetic coordinate syndrome `S(z) = sum_{j=0}^{2t-1} x(Q + [j]G) z^j mod p`, execute exact Sugiyama-EEA (`deg(r) < t`) + Chien search over `n_eval = 48` evaluation points, and test:
  1. **Degree saturation:** Fraction of targets achieving `deg(sigma) == t` vs uniform-random syndrome null, and count of low-weight collapses `deg(sigma) <= t/2` (expected `0` across all `84,000` runs; `28/28` curves saturate full degree).
  2. **Statistical independence from `k`:** On each curve (`1,000` cold targets), compute ROC AUC and `Z`-score of `sigma_1 = [z^1]sigma(z)` and Chien root count `r_cnt` predicting `msb(k)` (`k >= N/2`) and `lsb(k)` (`k & 1`), plus bias-corrected Miller–Madow mutual information `MI_bc(sigma_1; k)` on an `8 x 8` histogram (expected `mean AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`).
  3. **Candidate probing:** Test whether Chien roots, `sigma_1 mod N`, or `omega(0) mod N` recover `k` (`[k_cand]G == Q`): expected `0/28` curves (`0/28,000` targets) solved [pcc:unverified].

### Panel 4 — E2E Head-to-Head Benchmarks

- Execute `W = 16` negation-map Pollard rho on `4` cold targets per curve across all `28` cold curves (`12..18b`) = `112` targets (`112/112` verified `[k_rec]G == Q`, `O(1)` memory, `OLS` slope of `log2(steps)` vs `log2(N)` `~ 0.50`), compared directly against:
  - Panel 1 `O(t^2)` RS/Alternant Sugiyama-EEA (`96/96` on control, `0/28` on cold `E(F_p)`),
  - Panel 2 elliptic AG-code syndrome decoder (`48/48` on planted Hamming errors, `0/28` on cold `E(F_p)`),
  - Panel 3B cold Sugiyama-EEA synthetic-syndrome probe (`0/28` curves solved) [pcc:unverified].

### Panel 5 — Core Lean 4 Formalization

- File: `research/prime_field_goppa_alternant_syndrome_ec_wall_20261225/lean/GoppaAlternantSyndromeEcWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero Mathlib dependencies, `>= 150` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, `timeout 120 lake build < 15 s` [pcc:unverified].
- Formalized theorems cover:
  1. Exact Reed–Solomon / Alternant syndrome key-equation identity, Singleton bound `d <= n - k + 1`, bounded-distance unique-decoding radius `2*t < d`;
  2. Genus-`1` elliptic AG-code Goppa bound (`k + d >= n`) and Skorobogatov–Vlăduţ decoding threshold `2*t <= m - 2`;
  3. Exact zero-redundancy obstruction for binary `[2^j]G` representation (`n = k_code = b -> d <= 1 -> t_unique = 0`);
  4. Exact `F_p`-linear homomorphism vanishing (`gcd(N, p) = 1 -> Hom(Z/NZ, F_p^r) = {0}`);
  5. Concrete `secp256k1` certification (`n = 256`, `t_unique = 0`, `gcd(secp256k1_N, secp256k1_P) = 1`, `Hom(E(F_p), F_p^r) = {0}`, `2^{128}` Pollard rho barrier).

---

## 3. Invalidation & Censoring Rules

- Any Panel 1 RS/Alternant instance with nonzero key-equation residual or `e_rec != e_true` invalidates Positive Control A.
- Any Panel 2 elliptic AG curve failing `rank(H_{AG}) == m` or any planted Hamming-error recovery failing `e_rec == e_true` invalidates Positive Control B.
- Any Panel 4 Pollard rho recovery failing `[k_rec]G == Q` invalidates the baseline benchmark.
- Any Lean 4 file containing `sorry`, custom `axiom`, or `native_decide`, or failing `lake build`, invalidates Panel 5.
- Any command exceeding its wall timeout is recorded censored and never silently dropped.
