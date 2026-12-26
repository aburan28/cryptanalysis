# Protocol: Prime-Field `E(F_p)` Rabin/BBS Point Halving vs Hardcore-Bit `LSB(k)`-Oracle Reduction Wall

- **Study ID:** `PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225`
- **Experiment ID:** `EXP-PRAB-001`
- **Wave:** Wave 97D
- **Date:** 2026-12-26
- **Branch:** `research/prime-rabin-bbs-halving-hardcore-lsb-20261225`

## 1. Scientific Question

In unknown-order RSA/Blum multiplicative groups `(Z/MZ)^*` (`M = p q`, `p ≡ q ≡ 3 mod 4`), halving in the exponent — extracting square roots `sqrt(y) mod M` — is polynomial-time equivalent to factoring `M` (Rabin 1979) and breaks backwards pseudorandomness of the Blum–Blum–Shub generator `x_{t+1} = x_t^2 mod M` (Blum–Blum–Shub 1986) [pcc:unverified]. By contrast, on prime-order prime-field elliptic curves `E(F_p)` with known odd order `N`, point halving `Q |-> [(N+1)/2]Q` is trivial in `O(log N)` group operations — and even without knowing `N`, solving the degree-4 duplication equation `phi_2(x) - x(Q) psi_2(x)^2 = 0 (mod p)` recovers the unique `F_p`-rational half-point `x([(N+1)/2]Q)` [pcc:unverified]. Because point halving is cheap, it powers an exact `O(log^2 N)` **hardcore-bit `LSB(k)`-oracle to full ECDLP reduction** (`b_j = O_LSB(Q_j)`, `Q_{j+1} = [(N+1)/2](Q_j - [b_j]G)`), which also amplifies noisy `80%`-accurate `LSB` oracles via randomized even shifts `Q_j + [2r]G` [pcc:unverified]. This study tests live Rabin factoring, BBS trapdoor reversal, `N`-free quartic algebraic halving, and exact + noisy `LSB(k)`-oracle halving reductions against the cold prime-order `E(F_p)` hardcore-bit wall [pcc:unverified].

## 2. Frozen Five-Panel Design

All PRNG streams and curve/modulus schedules are frozen in `SEEDS.json` (`splitmix64-v1`, master seed `202612259704`) before any native code is compiled [pcc:unverified].

### Panel 1 — Live Rabin `sqrt(y) mod M -> Factor M` & BBS Trapdoor Reversal Positive Control A
- **Moduli:** `24` balanced Blum semiprimes `M = p * q` spanning `24b..56b` (`3` moduli at each of `24, 28, 32, 36, 40, 44, 48, 56` bits), with distinct primes `p ≡ q ≡ 3 (mod 4)` verified by deterministic Miller–Rabin [pcc:unverified].
- **Live Rabin factoring:** For each modulus, run `16` independent factoring trials (`384` total) where the reducer sends `y = x^2 mod M` (`gcd(x, M) = 1`) to a blind square-root oracle returning one of the `4` square roots of `y mod M` uniformly at random, and tests `g = gcd(|x - r|, M)` until `1 < g < M` [pcc:unverified]. Verify `24/24` (`100.0%`) moduli factored and exact `p * q == M`, record mean query count (`~2.0` theoretical) and OLS slope of `log2(queries)` vs `log2(M)` [pcc:unverified].
- **Live BBS reversal:** For each modulus, advance `x_{t+1} = x_t^2 mod M` for `10` steps from a random `x_0 ∈ QR_M`, then invert backwards `10` steps from `x_10` alone using the unique principal square root `(r_p = y^{(p+1)/4} mod p, r_q = y^{(q+1)/4} mod q)` via CRT [pcc:unverified]. Verify `24/24` (`100.0%`) full reversals and `240/240` (`100.0%`) exact backwards state matches [pcc:unverified].

### Panel 2 — Live Prime-Order `E(F_p)` Point Halving, `N`-Free Quartic Algebraic Halving, & `O(log^2 N)` `LSB(k)`-Oracle -> Full ECDLP Positive Control B
- **Curves:** `24` prime-order non-anomalous curves `E: y^2 = x^3 + a x + b` over `F_p` (`4` curves at each of `12, 14, 16, 18, 20, 22` bits) with exact prime order `N = #E(F_p)` verified by Hasse-interval BSGS and deterministic Miller–Rabin, plus `8` full-`2`-torsion control curves (`4 | #E(F_p)`, `x^3 + a x + b` splits completely over `F_p`) [pcc:unverified].
- **Panel 2A (Exact & `N`-Free Quartic Algebraic Halving):**
  - Exact scalar halving on `24 * 1,000 = 24,000` random nonzero points: verify `[2]([(N+1)/2]Q) == Q` on `24,000/24,000` (`100.0%`) [pcc:unverified].
  - `N`-free quartic halving on `24 * 100 = 2,400` points: form `f_Q(x) = phi_2(x) - x(Q) psi_2(x)^2 = x^4 - 4 x_Q x^3 - 2 a x^2 - (8 b + 4 a x_Q) x + (a^2 - 4 b x_Q) mod p`, extract all `F_p`-rational roots via `gcd(f_Q, x^p - x)` and Cantor–Zassenhaus splitting without using `N`, and verify unique root `deg == 1` matching `x([(N+1)/2]Q)` on `2,400/2,400` (`100.0%`) [pcc:unverified].
  - Full-`2`-torsion contrast: on `8 * 50 = 400` doubled points `Q = [2]P` on the `8` full-`2`-torsion curves, verify `deg(gcd(f_Q, x^p - x)) == 4` (four rational roots) [pcc:unverified].
- **Panel 2B (Exact & Noisy `LSB(k)`-Oracle Halving Reduction):**
  - Across all `24` prime-order curves (`4` targets/curve = `96` targets):
    - **Exact `100%` `LSB` oracle:** Run `m = ceil(log2 N)` steps of `b_j = O_LSB(Q_j)`, `Q_{j+1} = [(N+1)/2](Q_j - [b_j]G)`. Verify `96/96` (`100.0%`) exact `[k_rec]G == Q` and `k_rec == k_true`, recording halvings, EC group operations, and OLS scaling vs `log2(N)` against matched `W = 16` `O(1)`-RAM Pollard rho [pcc:unverified].
    - **Noisy `80%` `LSB` oracle:** Use a stateless `80%`-accurate point oracle amplified by majority voting over `T = 75` distinct randomized even shifts `Q_j + [2 r_i]G` (which preserve `LSB(k_j)` identically whenever `k_j + 2 r_i < N`, guaranteed unconditionally for `j >= 1` since `k_j < N / 2`, with single `b_0`-flip fallback if `k_0` sits in the wraparound margin) [pcc:unverified]. Verify `96/96` (`100.0%`) exact recovery [pcc:unverified].

### Panel 3 — Core Prime-Field Cold `E(F_p)` Hardcore-Bit & Halving-Orbit Wall
- **Curves & Targets:** `28` fresh cold prime-order curves (`4` curves at each of `12, 13, 14, 15, 16, 17, 18` bits), `1,000` random targets per curve = `28,000` cold targets [pcc:unverified].
- **Panel 3A (Halving-Orbit Bijection & Hardcore-Bit Leakage):** Iterate `Q_j = [(N+1)/2]^j Q` for `j = 0..7` (`224,000` orbit points), verifying `100.0%` exact `[2^j]Q_j == Q` [pcc:unverified]. Evaluate `4` coordinate predictors for `LSB(k)` (`x(Q) mod 2`, `y(Q) mod 2`, Legendre `(x(Q)/p)`, `x([(N+1)/2]Q) mod 2`), reporting accuracy, ROC AUC, Miller–Madow bias-corrected mutual information `MI_bc` (bits), and two-sided `Z`-score [pcc:unverified].
- **Panel 3B (Quartic Unique-Root Rigidity & Cubic Cofactor Discriminant):** On all `28,000` cold points, verify `deg(gcd(f_Q, x^p - x)) == 1`, exact root match to `x([(N+1)/2]Q)`, cubic cofactor discriminant quadratic-residue Galois invariant `(Delta(c_Q)/p) == +1`, and zero `LSB(k)` leakage from `Delta(c_Q) mod 2` (`AUC`, `MI_bc`, `Z`) [pcc:unverified].
- **Panel 3C (Cold Plug-In Halving Reduction Failure):** Plug all coordinate predictors and `Delta(c_Q) mod 2` (both single-shot and `15`-vote even-shift majority) into the Panel 2B halving reduction across `28 * 4 = 112` cold targets; record recovered count (`[k_rec]G == Q`) [pcc:unverified].

### Panel 4 — End-to-End Live Benchmarks
Compare five live solvers/probes on exact measured metrics and OLS log-log scaling exponents:
1. `rabin_sqrt_oracle_factoring_o1` (`24` Blum moduli `24b..56b`) [pcc:unverified]
2. `ec_lsb_oracle_halving_ologn2` (`24` curves `12b..22b`, exact + noisy `80%`) [pcc:unverified]
3. `cold_ec_pollard_rho_w16_neg` (`28` cold curves `12b..18b`, `112` targets, `O(1)` RAM; plus matched `24` curves `12b..22b` for Panel 2B crossover) [pcc:unverified]
4. `cold_ec_coord_lsb_halving_probe` (`28` cold curves `12b..18b`, `112` targets) [pcc:unverified]
5. `cold_ec_quartic_halving_disc_probe` (`28` cold curves `12b..18b`, `112` targets) [pcc:unverified]

### Panel 5 — Zero-Dependency Core Lean 4 Formalization
Formalize in `lean/RabinBbsHalvingHardcoreLsbEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only):
- Rabin factoring soundness (`gcd(x - r, p*q)` splits `p*q`) and Blum modulus invariants [pcc:unverified]
- Odd-order halving/doubling bijection on `Z/NZ` and iterated orbit reversibility [pcc:unverified]
- Constructive inductive `LSB(k)`-oracle halving recovery theorem for all `m : Nat` and `k < 2^m`, plus randomized even-shift `LSB` preservation [pcc:unverified]
- Quartic halving algebra, odd-order unique `2`-torsion vs even-order splitting, `Omega(sqrt(N))` generic wall, and `secp256k1` `2^{256}` certification [pcc:unverified]

## 3. Integrity & Invalidation Criteria
- Any Rabin factor failing `1 < g < M` or `g * (M/g) != M` invalidates Panel 1 [pcc:unverified].
- Any BBS backwards step mismatch invalidates Panel 1 [pcc:unverified].
- Any exact or quartic halving failing `[2]H == Q` or `deg != 1` on prime-order curves invalidates Panel 2A/3B [pcc:unverified].
- Any reported ECDLP recovery failing `[k_rec]G == Q` invalidates Panel 2B/4 [pcc:unverified].
- Any `sorry`, `axiom`, or `native_decide` in Lean 4 or `clippy` warning in Rust invalidates the build [pcc:unverified].
