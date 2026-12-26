# Protocol: Continued-Fraction Convergents (Wiener's Attack), Thue–Dirichlet Rational-Ratio Search (`[b]Q == [a]G`), and Why `O(log M)` RSA Breaks & `O(N^{1/4})` Small-Rational-Key Collapses Preserve `Omega(sqrt(N))` on Cold Prime-Field `E(F_p)` (`PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225`)

- **Study ID:** `PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225`
- **Expspec ID:** `EXP-PCON-001`
- **Branch:** `research/prime-wiener-cf-thue-dirichlet-ratio-20261225`
- **Base Commit:** `0f676a343`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`), public synthetic RSA moduli and synthetic prime-order curves only.

## 1. Research Questions

Legendre's continued-fraction (`CF`) theorem ($|\alpha - c/d| < 1/(2 d^2)$) breaks small-private-exponent RSA ($d < \frac{1}{3} M^{1/4}$ — Wiener's attack) in $O(\log M)$ time because RSA publishes $e = d^{-1} \bmod \varphi(M)$ as an explicit integer approximating $c M / d$. Independently, Thue's lemma guarantees that *every* prime-field elliptic-curve scalar $k \in (\mathbb{Z}/N\mathbb{Z})^*$ admits a small rational modular representation $k \equiv a \cdot b^{-1} \pmod N$ with $1 \le |a|, b \le \lfloor \sqrt{N} \rfloor$, giving the coordinate-only group identity $[b]Q = [a]G$. We test rigorously why Wiener CF recovery succeeds in $O(\log M)$ on small-$d$ RSA and why rational-ratio BSGS breaks faulty ultra-short rational keys ($|a|, b \le N^{1/4}$) in $O(N^{1/4})$, yet both mechanisms fail to break $\Omega(\sqrt{N})$ on cold prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control A — Live Wiener `O(log M)` Continued-Fraction RSA Attack & Cliff):** Across `24` balanced RSA moduli $M = p q$ (`24b..60b`, $q < p < 2q$) with $d < \frac{1}{3} M^{1/4}$, does exact zero-dep integer Euclidean CF expansion of $e / M$ recover `(d, p, q)` on `24/24` (`100.0%`) moduli in $O(\log M)$ CF steps (`OLS slope < 0.10 << 0.50`, beating trial factoring by `> 100,000x` at `60b`), while on the identical `24` moduli with $d > M^{0.35}$ the exact same raw CF convergent attack recovers `0/24` (`0.0%`) `[pcc:unverified]`?
- **Q2 (Positive Control B — Live Coordinate-Only Small-Rational-Key `E(F_p)` Attack):** On `24` prime-order $E(\mathbb{F}_p)$ curves (`12b..22b`, `4` faulty rational keys per curve = `96` targets with $1 \le |a|, b \le B = \lfloor N^{1/4} \rfloor$), does live coordinate-only rational-ratio BSGS (`[b]Q == +/- [a]G`, using ONLY `(G, Q)`) recover `96/96` (`100.0%`) exact `[k_rec]G == Q` at strictly sub-rho OLS slope `< 0.30 << 0.50` (`~0.25`), beating matched `W = 16` negation Pollard rho by `> 15x` at `22b` `[pcc:unverified]`?
- **Q3 (Core Prime-Field Cold `E(F_p)` Continued-Fraction & Thue–Dirichlet Farey Wall):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`, `1,000` cold keys/curve = `28,000` cold keys):
  - **3A (CF Audit):** Do exact CF convergents ($d_i \le \lfloor \sqrt{N} \rfloor$) of $x(Q)/p$, $y(Q)/p$, and $x(Q)/x(G)$ recover `0/28` primary cold curve targets, match random $1/N$ null expectation across `28,000` cold keys, and yield zero predictive correlation between CF partial-quotient statistics (length, max partial quotient, Khinchin geometric mean) and $k$ (`AUC in [0.490, 0.510]`, `MI_bc <= 0.0005` bits) `[pcc:unverified]`?
  - **3B (Exact Thue–Dirichlet Minimal Rational-Representation Distribution):** Using exact 2D Gauss reduction + neighbor verification on $L_k = \{(a, b) \in \mathbb{Z}^2 : a - k b \equiv 0 \pmod N\}$, do `28,000/28,000` (`100.0%`) cold keys obey $|a^*| b^* \le N$ and $\max(|a^*|, b^*) \le \lfloor \sqrt{N} \rfloor$, with $\max(|a^*|, b^*)/\sqrt{N}$ concentrating around $\Theta(1)$ (mean in `[0.58, 0.75]`), and the rare fraction having $\max(|a^*|, b^*) \le N^{1/4}$ tracking the exact Farey-box volume $\frac{12}{\pi^2} N^{-1/2} = O(N^{-1/2})$ `[pcc:unverified]`?
  - **3C (Exact Rational-Ratio Search Cost Law):** Does achieving `>= 50%` cold-key coverage with `[b]Q == +/- [a]G` require median box radius $B_{50}(N) \ge \sqrt{N / 4} = 0.5 \sqrt{N}$ (theoretically $\frac{\pi}{\sqrt{24}} \sqrt{N} \approx 0.6413 \sqrt{N}$) with OLS slope `~0.50` (`[0.47, 0.53]`) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks):** Comparing all five live arms (`wiener_rsa_cf_ologn_control`, `small_rational_ec_bsgs_n14_control`, `cold_ec_pollard_rho_w16_neg`, `cold_ec_cf_x_over_p_probe`, `cold_ec_rational_bsgs_n14_probe`), do the two positive controls verify `24/24` (`O(log M)`) and `96/96` (`O(N^{1/4})`), does cold `W = 16` negation Pollard rho verify `112/112` (`28` curves $\times$ `4` seeds, `O(sqrt(N))`, `O(1)` RAM), and do the two cold probes collapse to `0/28` and `<= 1/28` (`~0/28`) recoveries `[pcc:unverified]`?
- **Q5 (Machine-Checked Formalization):** Can we formalize continued-fraction convergent recurrences & coprimality (`p_n q_{n-1} - p_{n-1} q_n = (-1)^n`, `q_n >= Fib(n)`), exact Wiener RSA key equation & Vieta quadratic recovery, rational-ratio group-law equivalence `[b]([a b^{-1}]G) = [a]G`, the Thue–Dirichlet pigeonhole & Farey-box counting wall (`B >= sqrt(N)/2`), and concrete `secp256k1` `2^{256}` Farey-density bounds (`2 * (2^{64})^2 = 2^{129} << 2^{256}`) in zero-dependency core Lean 4 (`v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms only, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Live Wiener `O(log M)` CF RSA Attack (`24` Moduli `24b..60b`)

### 2.1 Balanced RSA Modulus Corpus (`24` Moduli)
Deterministically sampled from `SEEDS.json` (`panel1_rsa_moduli`) across bit-lengths:
`[24, 24, 28, 28, 32, 32, 36, 36, 40, 40, 44, 44, 48, 48, 52, 52, 54, 54, 56, 56, 58, 58, 60, 60]`.
Every modulus $M = p q$ uses distinct balanced primes satisfying Wiener's exact balance hypothesis $q < p < 2 q$, certified with exact deterministic Miller–Rabin for 64-bit integers.

### 2.2 Wiener Vulnerable Keys & Cliff Controls
- **Vulnerable key (`wiener_rsa_cf_ologn_control`):** Sample odd $d$ with $3 \le d < \lfloor \frac{1}{3} M^{1/4} \rfloor$ and $\gcd(d, \varphi(M)) = 1$, set $e = d^{-1} \bmod \varphi(M)$. Expand $e / M$ via exact integer Euclidean CF; for every convergent $c_i / d_i$ with $c_i > 0$, test $(e d_i - 1) \equiv 0 \pmod{c_i}$, set $\varphi_{\text{cand}} = (e d_i - 1)/c_i$, $s = M - \varphi_{\text{cand}} + 1$, check whether $\Delta = s^2 - 4 M$ is a perfect square with even $s \pm \sqrt{\Delta}$, and verify $p_{\text{rec}} q_{\text{rec}} = M$ and $e d_i \equiv 1 \pmod{\varphi(M)}$.
- **Cliff control (`d > M^{0.35}`):** On the identical `24` moduli, sample $d_{\text{cliff}} \in [\lceil M^{0.37} \rceil, \lfloor M^{0.45} \rfloor]$ coprime to $\varphi(M)$ and run the exact same raw CF convergent attack on $e_{\text{cliff}} / M$.
- **Trial-factoring reference:** Execute live odd trial division on the `10` moduli `24b..40b` verifying exact step equality `(q - 1) / 2`, and evaluate exact odd trial-division steps `(q - 1) / 2` across all `24` moduli up to `60b`.

## 3. Panel 2: Positive Control B — Coordinate-Only Small-Rational-Key `E(F_p)` Attack (`24` Curves `12b..22b`, `96` Targets)

### 3.1 Prime-Order Curve Corpus & Faulty Rational Keys
Deterministically sampled from `SEEDS.json` (`panel2_small_rat_curves`): `4` ordinary prime-order curves ($N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $j \notin \{0, 1728\}$) at each bit length $b \in \{12, 14, 16, 18, 20, 22\}$ (`24` curves). On each curve, set $B = \lfloor N^{1/4} \rfloor$ and sample `4` faulty keys $k \equiv a \cdot b^{-1} \pmod N$ with $1 \le b \le B$, $1 \le |a| \le B$, $\gcd(|a|, b) = 1$, $k \notin \{0, 1, N - 1\}$ (`96` targets).

### 3.2 Coordinate-Only Rational-Ratio BSGS vs Matched `W = 16` Negation Pollard Rho
- **`small_rational_ec_bsgs_n14_control`:** Given ONLY `(E, G, Q, N, B)`, populate baby steps $x([a]G) \mapsto (a, y([a]G))$ for $a = 1 \dots B$ (`B` group ops), then step giant multiples $[b]Q$ for $b = 1 \dots B$ checking $x([b]Q)$ collisions and resolving sign via $y([b]Q) \stackrel{?}{=} y([a]G)$ to recover $k_{\text{rec}} = \pm a b^{-1} \bmod N$. Verify $[k_{\text{rec}}]G = Q$.
- **Matched baseline (`pollard_rho_w16_neg`):** Run live `W = 16` negation-map Pollard rho on the identical `96` targets, verifying `[k_rec]G == Q` on `96/96` targets and measuring exact speedups and OLS log-log scaling slopes.

## 4. Panel 3: Cold Prime-Field `E(F_p)` CF Audit & Thue–Dirichlet Farey Wall (`28` Curves `12b..18b`, `28,000` Cold Keys)

### 4.1 Cold Prime-Order Curve Corpus
Deterministically sampled from `SEEDS.json` (`panel3_cold_fp_curves`): `4` ordinary prime-order curves at each bit length $b \in \{12, 13, 14, 15, 16, 17, 18\}$ (`28` curves), `1,000` uniformly random cold keys $k \in [2, N - 2]$ per curve (`28,000` cold keys).

### 4.2 Sub-Panel 3A: Continued-Fraction Audit of `x(Q)/p`, `y(Q)/p`, `x(Q)/x(G)`
- Expand $x(Q)/p$, $y(Q)/p$, and $x(Q)/x(G)$ into exact integer continued fractions for all `28,000` cold targets.
- Audit all convergents $c_i / d_i$ with $1 \le d_i \le \lfloor \sqrt{N} \rfloor$ for exact `[d_i]Q == +/- [c_i]G` recovery: verify `0/28` primary cold curve targets recovered and audit total random-coincidence hits across `28,000` keys against exact $1/N$ null expectation.
- Compute CF partial-quotient statistics on $x(Q)/p$ (CF length $L$, maximum partial quotient $\max a_i$, Khinchin geometric mean $K_{\text{geom}}$) and evaluate ROC-AUC and Miller–Madow bias-corrected mutual information `MI_bc` (bits) against $k \ge N/2$ and parity `k & 1`.

### 4.3 Sub-Panel 3B & 3C: Exact Thue–Dirichlet Shortest Representation & Coverage Cost Law
- For every one of the `28,000` cold keys, construct the 2D lattice $L_k = \mathbb{Z}(N, 0) + \mathbb{Z}(k, 1)$, apply exact 2D Gauss reduction to obtain reduced basis $\{v_1, v_2\}$, and exhaustively search $c_1 \in [-3, 3], c_2 \in [-2, 2]$ to extract the **exact global $\ell_\infty$-minimum** $(a^*, b^*) \in L_k \setminus \{(0, 0)\}$ with $b^* > 0$.
- Verify `28,000/28,000` (`100.0%`) satisfy $a^* \equiv k b^* \pmod N$, $|a^*| b^* \le N$, and $\max(|a^*|, b^*) \le \lfloor \sqrt{N} \rfloor$.
- Measure the exact distribution of $r(k) = \max(|a^*|, b^*) / \sqrt{N}$ (mean, median $B_{50}/\sqrt{N}$, 90th percentile $B_{90}/\sqrt{N}$), compare the $N^{1/4}$-box hit rate against exact Farey-box volume $\frac{12}{\pi^2} N^{-1/2}$, and fit the OLS log-log scaling slope of $B_{50}(N)$ vs $N$.

## 5. Panel 4: End-to-End Live Benchmarks
Compare all five arms on identical seeded instances:
1. `wiener_rsa_cf_ologn_control` (`24/24` balanced RSA `24b..60b`, `O(log M)`, plus `0/24` cliff control),
2. `small_rational_ec_bsgs_n14_control` (`96/96` faulty-rational `E(F_p)` `12b..22b`, `O(N^{1/4})`),
3. `cold_ec_pollard_rho_w16_neg` (`112/112` cold `E(F_p)` `12b..18b`, `4` seeds/curve, `O(sqrt(N))`, `O(1)` RAM),
4. `cold_ec_cf_x_over_p_probe` (`28` cold `E(F_p)` curves `12b..18b` -> `0/28` solved),
5. `cold_ec_rational_bsgs_n14_probe` (`28` cold `E(F_p)` curves `12b..18b` -> `~0/28` solved, exact Farey volume collapse $O(N^{-1/2})$).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization
- File: `lean/WienerCfThueDirichletRatioEcWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only.
- Formally certifies: (1) CF convergent recurrences, determinant `(-1)^n`, coprimality, and Fibonacci denominator growth, (2) Wiener RSA key equation, Vieta quadratic factorization, and Legendre closeness bound, (3) rational-ratio BSGS group-law equivalence `[b]([a b^{-1}]G) = [a]G` and `O(N^{1/4})` bound, (4) Thue–Dirichlet pigeonhole existence, collision-free Farey-box counting (`<= 2 B^2`), and `Omega(sqrt(N))` cold-key wall (`B >= sqrt(N)/2`), and (5) concrete `secp256k1` `2^{256}` / `P-384` `2^{384}` Farey-density impossibility bounds.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 small-$d$ RSA modulus failing exact `(d, p, q)` recovery (`< 24/24`) or any cliff control (`d > M^{0.35}`) recovered by raw CF invalidates Panel 1.
- Any Panel 2 small-rational-key target failing exact `[k_rec]G == Q` recovery (`< 96/96`) or exceeding OLS slope `0.30` invalidates Panel 2.
- Any Panel 3B key violating `a^* == k * b^* mod N`, `|a^*| * b^* <= N`, or `max(|a^*|, b^*) <= floor(sqrt(N))` invalidates Panel 3.
- Any Panel 4 cold Pollard rho solve failing `[k_rec]G == Q` (`< 112/112`) invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or `< 120` public theorem count invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
