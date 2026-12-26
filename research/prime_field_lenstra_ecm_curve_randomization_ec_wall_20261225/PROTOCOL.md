# Protocol: Lenstra's `ECM` Curve Randomization & Zero-Divisor Trapdoor vs Prime-Order `E(F_p)` ECDLP Wall (`PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225`)

- **Study ID:** `PRIME-LENSTRA-ECM-CURVE-RANDOMIZATION-ZERO-DIVISOR-EC-WALL-20261225`
- **Expspec ID:** `EXP-PECM-001`
- **Wave:** Wave 104A
- **Branch:** `research/prime-lenstra-ecm-curve-randomization-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, statistic, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only).

## 1. Research Objective & Structural Decomposition

Lenstra's Elliptic Curve Method (`ECM`) achieves subexponential $L_p[1/2, \sqrt{2}]$ integer factorization on composite moduli $M = p \cdot q$ by combining **two** structural levers that both vanish identically on fixed prime-order $E(\mathbb{F}_p)$ ECDLP:

1. **Curve Randomization Across the Hasse Interval:** Factoring $M = p \cdot q$ imposes no fixed curve; sampling random curves $E_a$ over $\mathbb{Z}/M\mathbb{Z}$ draws independent group orders $\#E_a(\mathbb{F}_p) \in [p + 1 - 2\sqrt{p},\, p + 1 + 2\sqrt{p}]$ until hitting a $B$-smooth order.
2. **Non-Trivial Zero Divisors in $\mathbb{Z}/M\mathbb{Z}$:** When $[\operatorname{lcm}(1..B)]P \equiv \mathcal{O} \pmod p$ while $\not\equiv \mathcal{O} \pmod q$, a projective denominator $Z$ (or affine slope denominator) satisfies $p \mid Z$ and $q \nmid Z$, so $1 < \gcd(Z, M) = p < M$ extracts the secret factor immediately.

We separate and certify both levers across **five rigorous panels**:

- **Q1 (Panel 1 — Positive Control A, Live Stage-1 + Stage-2 Lenstra `ECM` Factoring):** Does our zero-dependency Rust Stage-1 + Stage-2 Montgomery `XZ` Lenstra `ECM` engine factor `24/24` balanced synthetic semiprimes $M = p \cdot q$ (`28..48b`, $p, q \in 14..24\text{b}$) with strictly sub-trial-division OLS scaling slope in $\log_2(p)$ (`<< 0.50`) and beat trial division by orders of magnitude at `48b` `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B, Live Smooth-Order Resampling & Instant Pohlig–Hellman):** Across `24` primes (`12..20b`), does random curve resampling over $\mathbb{F}_p$ rapidly find `24/24` $B$-smooth curves ($B = 29$) matching Hasse-interval smoothness density, and does Pohlig–Hellman solve ECDLP on `24/24` resampled smooth curves with OLS `ops30` slope `< 0.15 << 0.50` `[pcc:unverified]`?
- **Q3 (Panel 3A — Zero-Divisor Non-Existence & Smooth-Neighbor Homomorphism Vanishing):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold targets $Q = [k]G$), do `100.0%` of nonzero affine inversion denominators satisfy $\gcd(d, p) = 1$ (`0` non-trivial `gcd` trapdoors), and do `28/28` $B$-smooth neighbor curves $E_s(\mathbb{F}_p)$ over the exact same primes $p$ satisfy $\gcd(N, \#E_s(\mathbb{F}_p)) = 1$, forcing $\operatorname{Hom}(E(\mathbb{F}_p), E_s(\mathbb{F}_p)) = \{0\}$ `[pcc:unverified]`?
- **Q4 (Panel 3B — Cold `E(F_p)` Stage-1 `lcm(1..B)` Bijection & Coordinate Independence):** On the same `28` cold curves (`28,000` targets) and $B \in \{11, 19, 31\}$, does Lenstra Stage-1 scalar multiplication $Q_B = [M_B]Q$ ($M_B = \operatorname{lcm}(1..B)$) produce `0` collapses to $\mathcal{O}$ (`28,000/28,000` non-infinity per $B$, `100.0%` invertible), `0/28` curves leaking $k$ (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`), and `0/28` cold solves `[pcc:unverified]`?
- **Q5 (Panels 4 & 5 — E2E Head-to-Head & Core Lean 4 Formalization):** How does $W = 16$ negation-map Pollard $\rho$ (`112/112` exact cold solves on `28` curves `12..18b`, OLS `~0.50`, $O(1)$ RAM) compare against live `ECM` factoring, smooth-curve resampling PH, and cold Stage-1/smooth-neighbor probes, and can all core obstructions plus `secp256k1` certification be proved in `>= 150` zero-`sorry` Core Lean 4 theorems (`v4.34.1`, `[propext, Quot.sound]` only) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Live Stage-1 + Stage-2 Lenstra `ECM` (`28..48b`)

- **Corpus (`24` Balanced Semiprimes):** Deterministic sampling from `SEEDS.json` (`panel1_semiprime_gen`) across bit-lengths `[28, 28, 30, 30, 32, 32, 34, 34, 36, 36, 38, 38, 40, 40, 42, 42, 44, 44, 46, 46, 47, 47, 48, 48]`, with distinct primes $p < q$ satisfying $2^{b-1} \le M = p q < 2^b$ and $p / \sqrt{M} \in [0.75, 0.96]$ ($p, q \in 14..24\text{b}$).
- **Engine:** Exact `u128`-arithmetic Montgomery `XZ` differential ladder Stage-1 (`B1` scaled subexponentially with $\log_2 p$) + baby-step/giant-step Stage-2 (`D = 30`, `B2` scaled subexponentially with $\log_2 p$) with periodic `gcd(Z, M)` and Stage-2 accumulated `gcd(prod(X_i Z_j - X_j Z_i), M)` checks. Each semiprime is factored across `3` independent deterministic curve-seed repeats to obtain stable mean `ecm_ops` (modular multiplications + gcd calls) and `curves_tried`.
- **Baseline:** Exact odd `trial_division` up to $\lfloor \sqrt{M} \rfloor$, counting exact trial divisions `td_ops` and verifying `p * q == M`.
- **Metrics:** Exact factor recovery rate (`24/24`), OLS log-log slope of `ecm_ops` vs $\log_2(p)$ (and vs $\log_2(M)$) with `95%` CIs, OLS slope of `td_ops` vs $\log_2(p)$, and `48b` mean `td_ops / ecm_ops` speedup ratio.

## 3. Panel 2 — Positive Control B: Live Smooth-Order Resampling & Pohlig–Hellman (`12..20b`)

- **Corpus (`24` Primes):** Deterministic primes from `SEEDS.json` (`panel2_prime_gen`) across bit-lengths `[12, 12, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20]`.
- **Procedure:** For each prime $p$, resample random nonsingular short-Weierstrass curves $E_{a,b}: y^2 = x^3 + ax + b$ over $\mathbb{F}_p$, compute exact $\#E_{a,b}(\mathbb{F}_p)$ via Shanks–Mestre BSGS + multi-point order verification, and stop at the first $B$-smooth curve ($B = 29$) carrying a cyclic subgroup of order $\ge \#E_{a,b}(\mathbb{F}_p)/4$. Compare trials-to-smooth against exact Hasse-interval smooth density $\rho_{\text{Hasse}}(p, B)$.
- **Instant PH Break:** Pick a generator $G_s$ of that smooth subgroup, sample secret $k_s \in [2, \operatorname{ord}(G_s) - 2]$, set $Q_s = [k_s]G_s$, solve via exact Pohlig–Hellman (prime-power lifting + per-prime BSGS + CRT), verify `[k_rec]G_s == Q_s`, and fit OLS slope of `ph_ops30` vs $\log_2(p)$.

## 4. Panel 3A & Panel 3B — Prime-Order `E(F_p)` Obstruction Audits (`12..18b`)

- **Corpus (`28` Cold Prime-Order Curves):** `4` curves at each bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$, strictly prime order $N = \#E(\mathbb{F}_p) \ne p$, $j(E) \notin \{0, 1728\}$, with `1,000` deterministic scalar-blind cold targets $Q_i = [k_i]G$ per curve (`28,000` cold targets total).
- **Panel 3A (Zero-Divisor Non-Existence & `Hom(E(F_p), E_s(F_p)) = {0}`):**
  - Audit every nonzero affine inversion denominator $d \in [1, p-1]$ encountered across all `28,000` scalar multiplications `[k_i]G`: record total inversions, count with $\gcd(d, p) = 1$, and count with $1 < \gcd(d, p) < p$.
  - For each of the `28` primes $p$, discover a $B = 29$-smooth neighbor curve $E_s(\mathbb{F}_p)$ over the exact same prime $p$ and verify $\gcd(N, \#E_s(\mathbb{F}_p)) = 1$ (certifying $\operatorname{Hom}(E(\mathbb{F}_p), E_s(\mathbb{F}_p)) = \{0\}$).
- **Panel 3B (Stage-1 `lcm(1..B)` Bijection & Coordinate Independence):**
  - For each $B \in \{11, 19, 31\}$ and each of the `28,000` targets (`84,000` total Stage-1 evaluations), execute the literal ECM Stage-1 prime-power ladder $Q_B = [M_B]Q$ ($M_B = \operatorname{lcm}(1..B)$), auditing every affine denominator for $\gcd(d, p) = 1$, checking $Q_B \ne \mathcal{O}$, and verifying exact inverse recovery $[M_B^{-1} \bmod N]Q_B = Q$.
  - Across the `1,000` targets per curve for each $B \in \{11, 19, 31\}$, compute exact Mann–Whitney `AUC` (and `Z_auc`) for predicting `MSB(k)` from `x(Q_B)` and Miller–Madow bias-corrected mutual information `MI_bc` (`8 x 8` quantile bins) between `x(Q_B)` and `k`.

## 5. Panel 4 — E2E Head-to-Head Benchmark (`112/112` Cold Negation Pollard $\rho$)

- Run $W = 16$ negation-map Pollard $\rho$ (`4` cold targets per curve across all `28` curves = `112` cold solves, verifying `[k_rec]G == Q` on `100%`, `O(1)` working memory `< 2 KiB`, exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`).
- Report unified head-to-head scaling table comparing Pollard $\rho$, live `ECM` factoring, smooth-curve resampling PH, and cold Stage-1 / smooth-neighbor probes.

## 6. Panel 5 — Pure Core Lean 4 Formalization (`>= 150` Theorems, `0 sorry`)

- File: `lean/LenstraEcmCurveRandomizationEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`).
- Proves `>= 150` public constructive theorems establishing:
  1. `prime_no_nontrivial_gcd_split` and prime-field zero-divisor non-existence vs composite `M = p * q` `gcd` factor extraction;
  2. `ecm_stage1_bijective_on_prime_order` and zero-infinity-collapse theorem for `lcm(1..B)` on prime order `N > B`;
  3. `hom_prime_to_smooth_trivial` (`gcd(N, #E_s) = 1 -> Hom(Z/NZ, Z/#E_s Z) = {0}`);
  4. Generic AM-GM / birthday lower bound and bijection information invariance;
  5. Concrete `secp256k1` certification (`gcd(secp256k1_N, M_B) = 1`, zero non-trivial `gcd` splits mod `secp256k1_P`, `Hom(secp256k1, E_smooth) = {0}`, and `2^{128}` Pollard $\rho$ barrier).

## 7. Invalidating & Censoring Conditions

- Any Panel 1 semiprime failing `p_rec * q_rec == M && 1 < p_rec && p_rec < M` invalidates Panel 1.
- Any Panel 2 smooth curve failing exact order / `B`-smoothness or Pohlig–Hellman `[k_rec]G_s == Q_s` invalidates Panel 2.
- Any Panel 3A/3B arithmetic inconsistency, missed denominator audit, or failed inverse check `[M_B^{-1}]Q_B == Q` invalidates Panel 3.
- Any Panel 4 Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
