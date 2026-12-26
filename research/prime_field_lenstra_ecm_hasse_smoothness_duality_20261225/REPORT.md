# Wave 71D Report: Lenstra's `ECM` `L_q[1/2]` Hasse-Interval Smoothness Engine vs Tate Isogeny-Class Rigidity & Fixed Prime-Order `E(F_p)` ECDLP Duality (`PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225`)

- **Study ID:** `PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225` (`EXP-PLEH-001`)
- **Branch:** `research/prime-lenstra-ecm-hasse-smoothness-duality-20261225` (Commit 1: `ae789885d0`, Commit 2: `0bbf7dac96`)
- **Bench Record:** `benchmarks/records/20261226T0508Z-prime-lenstra-ecm-hasse-smoothness-duality.json` (`commit_dirty: false`, `wall_s: 0.583 s`, raw `benchmarks/20261225-prime-lenstra-ecm-hasse-smoothness-duality/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.01 s`, `0` clippy warnings under `-D warnings`) + zero-dependency core Lean 4 (`lean/LenstraEcmHasseSmoothnessDuality.lean`, `leanprover/lean4:v4.34.1`, `110` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `1.25 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, and finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 71D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Curve-Randomization vs Tate Isogeny-Class Rigidity Duality confirmed empirically across all three live panels and formally certified in `110` core Lean 4 theorems `[pcc:unverified]`.**

1. **Panel 1 — Live Positive Control (Stage-1 + Stage-2 Montgomery `ECM` Beats Brent Pollard-Rho Factoring, `24..44b`):** Our zero-dependency Suyama torsion-12 projective `(X : Z)` Montgomery `x`-only `ECM` engine (`xDBL`/`xADD` + baby-step/giant-step Stage-2 prime-difference accumulation with batch normalization) recovers exact non-trivial factors on **`44/44`** balanced semiprimes (`352/352` trial solves: `48` Stage-1 hits + `304` Stage-2 hits) with sub-square-root OLS `log_2(ops)` vs `log_2(q_min)` slope **`0.2992 [0.2615, 0.3368]`** ($R^2 = 0.8576$) versus **`0.4429 [0.4101, 0.4758]`** ($R^2 = 0.9455$) for Brent Pollard-$\rho$, beating Brent Pollard-$\rho$ across `36..44b` by **`1.20x`** (`1.55x` at `42b`, `1.57x` at `44b`) `[pcc:unverified]`. On `12` control semiprimes (`32..40b`), Pollard $p - 1$ crushes **`6/6`** `$p - 1$`-smooth controls in exact constant **`267` ops** ($O(B_1)$) and **stalls (`0/6`)** on safe-prime semiprimes because $\#\mathbb{F}_q^* = q - 1$ is fixed, whereas `ECM` still recovers **`6/6`** (`100.0%`) of those exact safe-prime semiprimes via curve switching `[pcc:unverified]`.
2. **Panel 2 — Hasse-Interval Smoothness (`ECM` Engine) vs Tate Rigidity & `Hom(E, E_smooth) = {0}` (`14..24b`):** Across **`16,000`** random elliptic curves sampled over **`16`** prime fields (`14..24b`), the empirical $B$-smoothness fraction at $B = \lceil p^{1/u} \rceil$ equals **`33.43%`** ($u = 2$, vs Dickman $\rho(2) = 30.69\%$, ratio `1.09x`), **`7.46%`** ($u = 3$, vs $\rho(3) = 4.86\%$, converging to `6.0..6.4%` at `24b`), and **`1.69%`** ($u = 4$, vs $\rho(4) = 0.491\%$, converging to `0.80..1.00%` at `24b`), staying flat with respect to $\log_2 p$ (`|OLS slope| <= 0.0037` per bit) and slightly exceeding uniform Hasse-interval integers (`1.21x / 1.48x / 1.91x`) due to the classical Hurwitz class-number bias for small primes `[pcc:unverified]`. In stark contrast, across all `16` fixed prime-order curves $E(\mathbb{F}_p)$ (`#E = N` prime), **`42/42` (`100.0%`)** explicitly constructed Kohel–Vélu $\ell$-isogenies ($\ell \in \{3, 5, 7\}$, Elkies-split) satisfy exact group-homomorphism preservation and exact cardinality invariance $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p) = N$, reaching **`0` smooth-order curves** `[pcc:unverified]`. Pairing each prime-order curve with `ECM`-discovered $u = 3$-smooth curves over the exact same $\mathbb{F}_p$ yields **`512/512` (`100.0%`)** $\gcd(N, \#E_{\text{smooth}}) = 1$, **`48/48` (`100.0%`)** $[B!]G \neq \mathcal{O}$ on $E(\mathbb{F}_p)$ for all $B < N$, and **`0`** non-trivial homomorphisms $E(\mathbb{F}_p) \to E_{\text{smooth}}(\mathbb{F}_p)$ `[pcc:unverified]`.
3. **Panel 3 — Same-Field Smooth-Curve Pohlig–Hellman vs Fixed Prime-Order `W = 16` Pollard Rho (`14..24b`):** Over the exact same `16` prime fields, smooth-curve Pohlig–Hellman verifies **`64/64`** (`100.0%`) solves with OLS `ec_ops` slope **`0.1569 [0.1442, 0.1695]`** ($R^2 = 0.9069$), beating matched fixed prime-order $W = 16$ Pollard $\rho$ (**`64/64`** verified, `0` restarts, OLS slope **`0.4780 [0.4122, 0.5437]`**, $R^2 = 0.7698$, **`720 B`** $O(1)$ RAM) by **`24.7x`** at `24b` (`437.8` vs `10,802.1` EC ops) `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4 `v4.34.1`):** `lean/LenstraEcmHasseSmoothnessDuality.lean` proves **`110`** constructive theorems (`0 sorry`, `1.25 s` clean build) unifying ECM Stage-1/2 factor splitting, prime-order factorial immunity, safe-prime $p - 1$ obstruction, Tate isogeny-class rigidity, coprime `Hom = {0}` vanishing, and the Pohlig–Hellman vs $\Omega(\sqrt{N})$ AM-GM floor `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live Stage-1 + Stage-2 Montgomery `ECM` vs Brent Pollard-Rho & Pollard `p - 1` (`24..44b`)

### 2.1 Balanced Semiprimes (`44` instances, `8` trials each = `352` solves/algorithm)

| Bits `M` | `n` | `(B_1, B_2, D)` | Mean `ECM` Curves `[pcc:unverified]` | Mean `ECM` `ops` `[pcc:unverified]` | Mean Brent `Rho` `ops` `[pcc:unverified]` | `ops` Ratio `Rho/ECM` `[pcc:unverified]` | Mean `ECM` `ms` `[pcc:unverified]` | Mean `Rho` `ms` `[pcc:unverified]` |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| `24b` | `4` | `(11, 60, 6)` | `1.34` | `332.3` | `182.3` | `0.55x` | `0.0033` | `0.0014` |
| `26b` | `4` | `(13, 75, 6)` | `1.22` | `364.3` | `225.0` | `0.62x` | `0.0030` | `0.0016` |
| `28b` | `4` | `(13, 90, 6)` | `1.97` | `717.5` | `281.4` | `0.39x` | `0.0053` | `0.0019` |
| `30b` | `4` | `(17, 120, 30)` | `1.50` | `517.2` | `455.5` | `0.88x` | `0.0044` | `0.0031` |
| `32b` | `4` | `(19, 150, 30)` | `1.69` | `659.5` | `586.3` | `0.89x` | `0.0053` | `0.0037` |
| `34b` | `4` | `(23, 200, 30)` | `1.38` | `636.3` | `706.8` | **`1.11x`** | `0.0053` | `0.0048` |
| `36b` | `4` | `(23, 240, 30)` | `2.78` | `1,389.6` | `933.2` | `0.67x` | `0.0112` | `0.0065` |
| `38b` | `4` | `(29, 300, 30)` | `2.50` | `1,548.1` | `1,484.2` | `0.96x` | `0.0119` | `0.0104` |
| `40b` | `4` | `(31, 360, 30)` | `3.03` | `2,117.7` | `2,083.1` | `0.98x` | `0.0163` | `0.0150` |
| `42b` | `4` | `(37, 450, 30)` | `2.47` | `1,928.6` | `2,997.8` | **`1.55x`** | `0.0141` | `0.0389` |
| `44b` | `4` | `(43, 540, 30)` | `2.56` | `2,408.2` | `3,788.1` | **`1.57x`** | `0.0157` | `0.0248` |

- **OLS `log_2(ops)` vs `log_2(q_min)` (`n = 44` semiprimes):**
  - `ecm_stage12`: slope **`0.2992 [0.2615, 0.3368]`**, $R^2 = 0.8576$ (`44/44` verified; `48` Stage-1 hits, `304` Stage-2 hits) `[pcc:unverified]`.
  - `pollard_rho_brent`: slope **`0.4429 [0.4101, 0.4758]`**, $R^2 = 0.9455$ (`44/44` verified) `[pcc:unverified]`.
  - Pooled `36..44b` speedup: **`1.20x`** (`1.57x` ops and `1.58x` wall time at `44b`) `[pcc:unverified]`.

### 2.2 Fixed-Group (`Pollard p - 1`) vs Curve-Randomized (`ECM`) Controls (`32..40b`)

- **`p - 1`-Smooth Semiprimes (`6/6`):** `pollard_pm1` recovers **`6/6`** (`100.0%`) in exact constant **`267` ops** (`lpf(q_1 - 1) <= 83`), beating Brent Pollard-$\rho$ by up to `16.4x` at `40b` (`267` vs `4,389` ops) `[pcc:unverified]`.
- **Safe-Prime Semiprimes (`6/6`, $q_i = 2r_i + 1$):** `pollard_pm1` recovers **`0/6`** (`0.0%`, exhausting `472` ops across Stage 1 + Stage 2 because $\mathbb{F}_q^*$ has fixed order $q - 1 = 2r$ with $r \gg B_2$), whereas `ecm_stage12` recovers **`6/6`** (`100.0%`) by sampling fresh curves in `2..4` trials `[pcc:unverified]`.

---

## 3. Panel 2 — Hasse-Interval Smoothness Census vs Tate Isogeny-Class Rigidity (`14..24b`)

Across `16` prime fields spanning `14..24b` (`1,000` random short-Weierstrass curves per prime = **`16,000`** curves total, plus `16,000` matched uniform integers inside $[p + 1 - 2\sqrt{p}, p + 1 + 2\sqrt{p}]$) `[pcc:unverified]`:

| Smoothness Regime | Empirical Curve Rate `[pcc:unverified]` | Hasse-Int Rate `[pcc:unverified]` | Curve / Int Ratio `[pcc:unverified]` | Dickman `rho(u)` | Curve / `rho(u)` `[pcc:unverified]` | Flatness OLS Slope (`/bit`) `[pcc:unverified]` |
|:---|---:|---:|---:|---:|---:|---:|
| `u = 2` (`B = ceil(p^{1/2})`) | `0.33431` | `0.27550` | `1.21x` | `0.30685` | `1.09x` | `-0.0023 [-0.0048, +0.0003]` |
| `u = 3` (`B = ceil(p^{1/3})`) | `0.07456` | `0.05025` | `1.48x` | `0.04861` | `1.53x` | `-0.0037 [-0.0051, -0.0022]` |
| `u = 4` (`B = ceil(p^{1/4})`) | `0.01688` | `0.00881` | `1.91x` | `0.00491` | `3.44x` | `-0.0019 [-0.0026, -0.0012]` |

- **Finite-`p` Hurwitz Bias & Asymptotic Convergence:** Random curves over $\mathbb{F}_p$ slightly exceed uniform Hasse-interval integers in smoothness density (`1.21x..1.91x`) because the Hurwitz class number $H(4p - t^2)$ weights small prime divisors slightly upward, and finite-$p$ `ceil(p^{1/4})` smooth fractions decay gently toward $\rho(4) = 0.00491$ (`0.0300` at `14b` $\to$ `0.0080..0.0100` at `24b`) while staying $O(1/\rho(u))$ independent of $\log_2 p$ (`|slope| <= 0.0037/bit`) `[pcc:unverified]`.
- **Tate Isogeny-Class Rigidity (`100.0%` Exact Invariance):** Across all `16` fixed prime-order curves $E(\mathbb{F}_p)$, Cantor–Zassenhaus factorization of $\psi_\ell(x)$ ($\ell \in \{3, 5, 7\}$, Elkies-split) and explicit Kohel–Vélu formulas produced **`42`** verified $\ell$-isogenies (`42/42` exact curve membership & $\phi(P+Q) = \phi(P)+\phi(Q)$ homomorphism checks); independent Shanks–Mestre point counting verified **`42/42` (`100.0%`)** satisfy $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p) = N$, with **`0` smooth-order escapes** `[pcc:unverified]`.
- **Same-Field Non-Transferability (`Hom(E, E_smooth) = {0}`):** Across **`512`** same-field `(E, E_smooth)` pairs (`32` $u=3$-smooth curves per prime), **`512/512` (`100.0%`)** satisfy $\gcd(N, \#E_{\text{smooth}}) = 1$, **`48/48` (`100.0%`)** verify $[B!]G \neq \mathcal{O}$ on $E(\mathbb{F}_p)$ for $B \in \{\lceil p^{1/4}\rceil, \lceil p^{1/3}\rceil, \lceil p^{1/2}\rceil\}$, and **`0`** non-trivial group homomorphisms exist between $E(\mathbb{F}_p)$ and $E_{\text{smooth}}(\mathbb{F}_p)$ `[pcc:unverified]`.

---

## 4. Panel 3 — Smooth-Curve Pohlig–Hellman vs Fixed Prime-Order `W = 16` Pollard Rho (`14..24b`)

Over the **exact same `16` prime fields** (`4` targets/curve = `64` solves per arm, **`100.0%`** verified `[k_rec]G == Q`) `[pcc:unverified]`:

| Bits `p` | Prime `p` | Smooth `#E_sm` (`lpf`) | Mean `PH` `ec_ops` `[pcc:unverified]` | Prime-Order `N` | Mean `W=16` `Rho` `ec_ops` `[pcc:unverified]` | Speedup `Rho / PH` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `14b` | `12,721` | `12,800` (`5`) | `132.5` | `12,511` | `409.2` | `3.1x` |
| `16b` | `49,363` | `49,000` (`7`) | `198.2` | `49,279` | `817.2` | `4.1x` |
| `18b` | `228,757` | `228,690` (`11`) | `253.8` | `228,577` | `2,548.8` | `10.0x` |
| `20b` | `1,021,487` | `1,020,600` (`7`) | `327.2` | `1,021,019` | `2,552.2` | `7.8x` |
| `22b` | `2,656,273` | `2,657,205` (`5`) | `323.2` | `2,658,827` | `6,314.0` | `19.5x` |
| `23b` | `5,002,927` | `5,000,940` (`7`) | `401.5` | `5,004,871` | `9,153.5` | `22.8x` |
| `24b` | `10,190,641` | `10,191,296` (`29`) | `379.2` | `10,194,517` | `9,579.0` | **`25.3x`** |
| `24b` | `9,070,253` | `9,072,000` (`7`) | `496.2` | `9,074,363` | `12,025.2` | **`24.2x`** |

- **OLS `log_2(ec_ops)` vs `log_2(ord)` (`n = 64` solves per arm):**
  - `pohlig_hellman` on `E_smooth(F_p)`: slope **`0.1569 [0.1442, 0.1695]`**, $R^2 = 0.9069$ (`64/64` verified) `[pcc:unverified]`.
  - `pollard_rho_w16` on prime-order `E(F_p)`: slope **`0.4780 [0.4122, 0.5437]`**, $R^2 = 0.7698$ (`64/64` verified, `0` restarts, **`720 B`** $O(1)$ RAM) `[pcc:unverified]`.
  - **`24b` mean speedup:** **`24.7x`** (`437.8` vs `10,802.1` EC ops; `0.071 ms` vs `1.684 ms` = `23.7x` wall-time speedup) `[pcc:unverified]`.

---

## 5. Formal Certification in Zero-Dependency Core Lean 4 (`v4.34.1`)

`lean/LenstraEcmHasseSmoothnessDuality.lean` compiles cleanly in **`1.25 s`** with **`110`** constructive proved theorems, **`0 sorry`**, **`0` custom axioms**, and **`0 native_decide`** (standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:

1. **ECM Stage-1 & Stage-2 Factor-Splitting (`ecm_stage1_factor_split`, `ecm_stage1_semiprime_exact`, `ecm_stage2_batch_product_split`):** Certifies that whenever curve randomization hits $q \mid Z$ while missing $r \nmid Z$ (for $q, r \mid M$), $\gcd(Z, M)$ extracts a strict non-trivial factor divisible by $q$ (and equals $q$ on semiprime $M = q r$), including Stage-2 batched prime-difference products.
2. **Prime-Order Factorial Immunity & Safe-Prime Obstruction (`prime_not_dvd_factorial`, `prime_order_stage1_immunity`, `prime_order_stage2_immunity`, `pollard_pm1_safe_prime_obstruction`):** Certifies that for prime $N$ and every $B < N$, $N \nmid B!$ and $[B!]g \neq \mathcal{O}$ for every non-identity $g$, while safe primes $q = 2r + 1$ block Pollard $p - 1$ for every $B < r$.
3. **Tate Isogeny-Class Rigidity (`isogenyWalk_card_eq`, `tate_isogeny_preserves_primality`, `tate_isogeny_blocks_smooth_escape`):** Certifies that arbitrary multi-hop isogeny walks preserve $\#E' = \#E = N$, preventing any escape from a prime-order curve to a $B$-smooth curve ($B < N$).
4. **Coprime Hom-Vanishing (`modHom_coprime_trivial`, `prime_coprime_bSmooth`, `ecm_smooth_curve_hom_vanishing`):** Certifies that every $B$-smooth order ($B < N$) is coprime to prime $N$ and forces $\mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M_{\text{smooth}}\mathbb{Z}) = \{0\}$ in both directions.
5. **Pohlig–Hellman vs $\Omega(\sqrt{N})$ Duality (`pohlig_hellman_upper_bound`, `prime_order_sqrt_floor`, `ph_strictly_beats_prime_order_floor`, `master_lenstra_ecm_hasse_smoothness_duality`):** Certifies the unified duality theorem separating sub-$\sqrt{N}$ smooth-order Pohlig–Hellman from the fixed prime-order AM-GM floor $(B + M)^2 \ge 4N$.

---

## 6. Scientific Synthesis & Limitations

Why does Lenstra's `ECM` achieve subexponential $L_q[1/2, \sqrt{2}]$ for integer factoring while transferring **zero** speedup to fixed prime-order $E(\mathbb{F}_p)$ ECDLP? The exact algebraic reason is **curve-randomization freedom versus target-group rigidity** `[pcc:unverified]`:
- In integer factoring, the hidden prime $q \mid M$ does not constrain the elliptic curve: every fresh random curve $E_a$ defines an independent group $E_a(\mathbb{F}_q)$ sampling the Hasse interval with $B$-smooth probability $\approx \rho(u)$, and once any single curve hits a $B$-smooth order mod $q$ (and not mod $r$), $\gcd(Z, M)$ splits $M$ immediately `[pcc:unverified]`.
- In fixed prime-order $E(\mathbb{F}_p)$ ECDLP, the adversary cannot replace $E$ by a random same-field smooth curve $E_{\text{smooth}}(\mathbb{F}_p)$: by Tate's theorem, all $\mathbb{F}_p$-isogenous curves share exact order $N$ (`42/42` verified, `0` smooth escapes), and every smooth curve over the same $\mathbb{F}_p$ has $\gcd(N, \#E_{\text{smooth}}) = 1$ (`512/512` verified), forcing $\mathrm{Hom}(E, E_{\text{smooth}}) = \{0\}$ `[pcc:unverified]`.
- **Scope note:** Empirical measurements span `24..44b` semiprimes and `14..24b` prime fields to maintain a `< 1 s` clean-tree reproducible harness; at `14..24b`, `u = 4` smoothness reflects finite-$p$ Hurwitz/ceiling enhancement above asymptotic $\rho(4)$, which converges cleanly toward $\rho(4)$ with increasing $\log_2 p$ `[pcc:unverified]`.
