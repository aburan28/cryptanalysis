# Protocol: Shanks Real Quadratic Infrastructure (`R_Delta`, Pell Regulator `L[1/2]`) vs Prime-Order `E(F_p)` Non-Archimedean Obstruction (`PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225`)

- **Study ID:** `PRIME-REAL-QUADRATIC-INFRASTRUCTURE-PELL-VS-EC-20261225`
- **Expspec ID:** `EXP-PRQI-001`
- **Branch:** `research/prime-real-quadratic-infrastructure-vs-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`), deterministic synthetic real quadratic discriminants and synthetic cold prime-order curves only.

## 1. Core Scientific Question

Why does distance-finding (the discrete-logarithm analogue) in the **Shanks Infrastructure** of a real quadratic field $\mathbb{Q}(\sqrt{D})$ ($D > 0$, fundamental discriminant $\Delta = 4 D$) — which is not even a group, only a metric circle of circumference equal to the Pell regulator $R_\Delta$ — drop to **sub-exponential $L_\Delta[1/2]$ complexity** via Buchmann–Vollmer index calculus over $B$-smooth reduced principal ideals ($|a| < \sqrt{\Delta}$), whereas prime-order $E(\mathbb{F}_p)$ retains its $\Omega(\sqrt{N})$ generic barrier `[pcc:unverified]`?

We test three structural mechanisms side by side in live zero-dependency Rust and zero-dependency core Lean 4:
1. **Q1 (Positive Control A — Exact Shanks Infrastructure Arithmetic & Pell Regulator):** Across `24` real quadratic fundamental discriminants $\Delta = 4 D$ (`10b..18b`, $D \equiv 3 \pmod 4$ prime so $N(\varepsilon_\Delta) = +1$), does our zero-dependency indefinite BQF engine recover `24/24` (`100.0%`) exact Pell fundamental units $x^2 - D y^2 = 1$ (via exact `BigInt` $\rho$-cycle convergents) matching $R_\Delta = \ln(x + y\sqrt{D})$, AND across `2,400` random principal-form pairs verify `100.0%` exact giant-step distance additivity $|d(f_1 * f_2) - (d(f_1) + d(f_2))| \le O(\ln \Delta)$ `[pcc:unverified]`?
2. **Q2 (Positive Control B — Live $L_\Delta[1/2]$ Buchmann–Vollmer Infrastructure Index Calculus vs $O(\sqrt{R_\Delta})$ Shanks BSGS):** Across `20` real quadratic fundamental discriminants $\Delta = 4 D$ (`22b..52b`, regulators spanning `~10b..26b`), does live Buchmann–Vollmer Infrastructure Index Calculus (`real_quad_infra_ic_control`, collecting $B$-smooth reduced principal ideals and solving exact integer HNF + fixed-point distance relations with zero oracle $R_\Delta$) recover `20/20` (`100.0%`) exact regulators and target distances (verified by giant-step landing on $I_{\text{target}}$) with OLS scaling slope `< 0.38 << 0.50`, beating matched unknown-order Shanks Infrastructure BSGS (`real_quad_infra_bsgs_control`, slope `~0.50`) cleanly on the largest regulators `[pcc:unverified]`?
3. **Q3 (Core Prime-Field `E(F_p)` Obstruction & End-to-End Benchmarks):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..18b`), do we confirm `[pcc:unverified]`:
   - **Panel 3A (Zero Real-Archimedean Metric Ordering along $k \to k+1$):** Across `28,000` consecutive pairs $(P, P + G)$, normalized steps $|x(P+G) - x(P)| / p$ match the uniform triangular distribution (`mean ~ 0.3333`, `var ~ 1/18`), lag-`1` autocorrelation `|r_1| < 0.02`, ordering `AUC in [0.493, 0.507]`, and bias-corrected mutual information `MI_bc <= 0.0002b` (contrasting with `100.0%` monotonic $d(\rho(f)) > d(f)$ and `r_1 > 0.99` in Shanks infrastructure) `[pcc:unverified]`?
   - **Panel 3B (Zero $|a| < \sqrt{\Delta}$ Norm Compression & Zero Multiplicative Norm Factorization):** Across `28,000` random point additions $(P, Q) \mapsto P + Q$, `0/28,000` satisfy exact integer multiplicative-norm equality $x(P+Q) g^2 = x(P) x(Q)$ or smooth-$x$ multiplicative ideal factorization relations, and $x(P)$ exhibits zero half-bit norm compression (contrasting with `100.0%` exact $N(I \cdot J) = N(I) N(J) / g^2$ and `100.0%` $|a| < \sqrt{\Delta}$ compression in $R_\Delta$) `[pcc:unverified]`?
   - **Panel 4 (End-to-End Benchmarks):** Both `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `O(1)` RAM) and `ec_cfrac_step_rho_w16` (continued-fraction partial-quotient partition of $x(P)/p$, `112/112` verified) scale at `~0.50`, with `ec_cfrac_step_rho_w16` incurring strict `> 1.5x` division/wall overhead, and `ec_smooth_x_norm_ic_probe` achieves `0/28` cold recoveries `[pcc:unverified]`?
4. **Q4 (Machine-Checked Structural Obstruction in Lean 4):** Can we prove Brahmagupta–Fibonacci / Pell norm multiplicativity, indefinite BQF $\rho$-step discriminant preservation, exact `Nat` norm-half-bit compression ($a^2 < D \implies 2 \log_2 a < \log_2 D$), the Finite Cyclic Group Monotonic-Metric Impossibility Theorem (for all $N \ge 2$, no $N$-periodic strictly monotonic map $f: \mathbb{Z} \to \mathbb{Z}$ exists), and the Elliptic Negation Non-Multiplicativity Theorem ($x(-P) = x(P)$ precludes any nontrivial multiplicative-norm homomorphism on $E(\mathbb{F}_p)$) in zero-dependency core Lean 4 (`v4.34.1`, `>= 105` theorems, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Exact Shanks Infrastructure Arithmetic & Pell Units (`24` Discriminants)

### 2.1 Discriminant Corpus
Deterministically sampled from `SEEDS.json` (`panel1_disc_gen`) across `24` fundamental discriminants $\Delta = 4 D$ (`10b..18b`), where $D \equiv 3 \pmod 4$ is prime. By Gauss genus theory, $N(\varepsilon_\Delta) = +1$ holds unconditionally, the fundamental unit of $\mathcal{O}_\Delta = \mathbb{Z}[\sqrt{D}]$ is $\varepsilon_\Delta = x + y\sqrt{D}$ with exact Pell norm $x^2 - D y^2 = 1$, and the regulator is $R_\Delta = \ln(x + y\sqrt{D})$.

### 2.2 Exact Indefinite BQF Arithmetic & Checks
- A primitive indefinite form $f = (a, b, c)$ of discriminant $\Delta = b^2 - 4 a c > 0$ ($s = \lfloor \sqrt{\Delta} \rfloor$) is **reduced** iff $0 < b \le s$ and $s - b < 2|a| \le s + b$ (equivalently $|\sqrt{\Delta} - 2|a|| < b < \sqrt{\Delta}$), guaranteeing $|a| < \sqrt{\Delta}$ and $a c < 0$.
- The $\rho$-operator applies $S_k = \begin{pmatrix} 0 & -1 \\ 1 & k \end{pmatrix} \in SL_2(\mathbb{Z})$ with $k = \operatorname{sgn}(c) \lfloor (b + s)/(2|c|) \rfloor$, stepping distance by $\delta(f) = \frac{1}{2} \ln \frac{\sqrt{\Delta} + b}{\sqrt{\Delta} - b} > 0$.
- Exact `BigInt` matrix composition along the principal $\rho$-cycle from $f_0 = (1, 2\lfloor\sqrt{D}\rfloor, \lfloor\sqrt{D}\rfloor^2 - D)$ back to $f_L = f_0$ recovers the exact Pell fundamental unit $(x, y)$, verified `x^2 - D * y^2 == 1` and `|R_cycle - ln(x + y*sqrt(D))| < 1e-8` `[pcc:unverified]`.
- Across `100` deterministic principal-form pairs per discriminant (`2,400` total pairs), compute `compose_reduce(f_1, f_2)` using exact ideal composition and indefinite reduction with exact distance drift $\delta_{\text{red}}$; verify `100.0%` membership in the principal cycle, exact distance additivity modulo $R_\Delta$ (`< 1e-8`), bounded reduction drift $|\delta_{\text{red}}| \le \ln \Delta$, `100.0%` monotonicity $d(\rho(f)) > d(f)$, lag-`1` autocorrelation `r_1 > 0.99`, and `100.0%` half-bit norm compression $|a| < \sqrt{\Delta}$.

## 3. Panel 2 — Positive Control B: Live $L_\Delta[1/2]$ Buchmann–Vollmer IC vs $O(\sqrt{R_\Delta})$ Shanks BSGS (`20` Discriminants)

### 3.1 Large-Regulator Corpus
Deterministically sampled from `SEEDS.json` (`panel2_disc_gen`) across `20` fundamental discriminants $\Delta = 4 D$ (`22b..52b`, $D \equiv 3 \pmod 4$ prime), with secret target reduced principal ideals $I_{\text{target}}$ generated via random infrastructure giant-step jumps `f_near(d_secret)`.

### 3.2 Two Matched Infrastructure Solvers (Zero Oracle $R_\Delta$)
1. **`real_quad_infra_ic_control` (Buchmann–Vollmer $L_\Delta[1/2]$ Index Calculus):**
   - Factor base $\mathcal{FB}$ of primes $p \le B(\Delta)$ with $(\Delta / p) \in \{0, +1\}$ (smoothness bound $B(\Delta)$ set from the standard $L_\Delta[1/2]$ scale).
   - Collect $K + 14$ smooth principal relations by composing small random factor-base products, reducing (tracking exact reduction distance), and walking `6` $\rho$-steps while trial-dividing $|a|$ over $\mathcal{FB}$.
   - Reduce the exact integer exponent matrix augmented with `BigInt` fixed-point distances ($2^{48}$ scale) to Hermite Normal Form (`HNF`), extract exact regulator multiples from the kernel rows, compute real GCD, and self-certify $R_\Delta$ via giant-step `f_near(R_cand) == f_0` (dividing out any small prime factors $q \in \{2, 3, 5, 7, 11, 13\}$ that also land on $f_0$).
   - Express $I_{\text{target}}$ via a short random smooth walk, solve over the HNF basis for $d(I_{\text{target}}) \bmod R_\Delta$, and verify `100.0%` by landing directly on $I_{\text{target}}$ via `f_near(d_rec)`.
2. **`real_quad_infra_bsgs_control` (Matched Unknown-Order Shanks BSGS):**
   - Iterative-doubling infrastructure baby-step giant-step (zero oracle $R_\Delta$): doubles the baby-step distance window $S_k$ and steps backward from $I_{\text{target}}$ with giant-step stride $S_k - (\ln \Delta + 4)$ until hitting the baby-step table, verifying `100.0%` by landing directly on $I_{\text{target}}$ via `f_near(d_rec)`.
- Compare OLS log-log scaling slopes of `ideal_ops` and `wall_ms` against $R_\Delta$ with `95%` confidence intervals (`df = 18`).

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Obstruction (`28` Curves, `12b..18b`)

Deterministically sample `28` cold non-anomalous prime-order curves $E(\mathbb{F}_p)$ (`4` curves per bit-length `12..18b`, $N = \#E(\mathbb{F}_p)$ prime, $N \ne p$, $j(E) \notin \{0, 1728\}$).
- **Panel 3A (Metric Ordering):** On `1,000` consecutive pairs $(P_k, P_{k+1})$ per curve (`28,000` total), measure normalized step $|x(P_{k+1}) - x(P_k)|/p$ mean, variance, and $Z$-score against $\text{Triangular}(1/3, 1/18)$, lag-`1` autocorrelation $r_1$, ordering `AUC`, and $4 \times 4$-bin Miller–Madow bias-corrected $\text{MI}_{\text{bc}}(x(P); x(P+G))$.
- **Panel 3B (Norm Compression & Multiplicative Factorization):** On `1,000` random point additions $(P, Q) \mapsto P + Q$ per curve (`28,000` total), measure exact integer multiplicative-norm matches $x(P+Q) g^2 = x(P) x(Q)$, modular coincidences $x(P+Q) \equiv x(P) x(Q) \pmod p$, smooth-$x$ multiplicative relations, and half-bit norm compression fraction $x(P) < \sqrt{p}$ (mean $\log_2(x(P))/\log_2(p)$).

## 5. Panel 4 — End-to-End Live Benchmarks (`5` Arms)

Head-to-head comparison across the `20` real quadratic infrastructure instances and `28` cold prime-order `E(F_p)` curves (`4` targets/curve = `112` EC solves per rho arm):
1. `real_quad_infra_ic_control` (`20/20` verified, `L_D[1/2]` scaling `< 0.38`) `[pcc:unverified]`,
2. `real_quad_infra_bsgs_control` (`20/20` verified, `~0.50` scaling) `[pcc:unverified]`,
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified, `<-1>`-reduced $W = 16$ Teske walk with bitwise partition, `~0.50` scaling, `O(1)` RAM) `[pcc:unverified]`,
4. `ec_cfrac_step_rho_w16` (`112/112` verified, identical `<-1>`-reduced $W = 16$ walk partitioned by `4`-step Euclidean continued-fraction partial quotients of $x(P)/p$, `~0.50` scaling with strict `> 1.5x` wall/division overhead) `[pcc:unverified]`,
5. `ec_smooth_x_norm_ic_probe` (attempted $B$-smooth-$x$ index calculus on all `28` cold curves -> `0/28` recoveries) `[pcc:unverified]`.

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization

File: `lean/RealQuadraticInfrastructureVsEc.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only), formalizing:
1. Brahmagupta–Fibonacci / Pell norm multiplicativity & unit-group closure,
2. Indefinite BQF $\rho$-step and general $SL_2(\mathbb{Z})$ discriminant preservation,
3. Exact `Nat` norm-half-bit compression ($a^2 < D \implies 2 \log_2 a < \log_2 D$) & ideal norm bounds,
4. Finite Cyclic Group Monotonic-Metric Impossibility Theorem (no $N$-periodic strictly monotonic map $\mathbb{Z} \to \mathbb{Z}$ exists for $N \ge 2$),
5. Elliptic Negation Non-Multiplicativity Theorem ($x(-P) = x(P)$ precludes any nontrivial multiplicative-norm homomorphism on $E(\mathbb{F}_p)$) and generic $\Omega(\sqrt{N})$ AM-GM barrier.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 Pell unit failing $x^2 - D y^2 = 1$, regulator error `> 1e-6`, or form composition failing cycle membership/additivity invalidates Panel 1.
- Any Panel 2 IC or BSGS solve failing exact giant-step landing `f_near(d_rec) == I_target` invalidates Panel 2.
- Any Panel 4 rho solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
